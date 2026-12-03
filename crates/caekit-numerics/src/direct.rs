//! The sparse direct solve: simplicial LDLᵀ of a symmetric positive definite matrix, iterative
//! refinement, a condition estimate and the acceptance of the answer.

use std::collections::BTreeMap;
use std::fmt;

use crate::ordering::{InvalidStructure, Permutation};
use crate::symbolic::SymbolicFactorization;
use crate::{Convergence, SparseAssembly, StopReason, approximate_minimum_degree, norm};

/// The unit roundoff 2⁻⁵³, LAPACK's `DLAMCH('Epsilon')`. The refinement rule, the acceptance of
/// an answer and the refusal of a near-singular matrix are stated in this unit, as LAPACK states
/// them, so that they mean the same as there (docs/conformance.md, section 1).
pub const UNIT_ROUNDOFF: f64 = f64::EPSILON / 2.0;

/// The acceptance threshold of a direct answer, LAPACK's THRESH = 30 of `TESTING/dtest.in`: an
/// answer is accepted when its scaled componentwise backward error is below it. The conformance
/// suite gates every direct solver at the same value (docs/conformance.md, criterion C3).
pub const ACCEPTANCE_THRESHOLD: f64 = 30.0;

/// The factor 1000 of the threshold `τᵢ = 1000 n u (‖Aᵢ‖∞ ‖x‖∞ + |bᵢ|)` below which a row's
/// componentwise denominator is replaced by the one of `ω₂` (Arioli, Demmel and Duff 1989, who
/// propose it; the specification of HSL MA57 cites the same paper for its error estimates).
pub const SPARSE_BACKWARD_ERROR_FACTOR: f64 = 1000.0;

/// The most refinement steps a solve takes, as LAPACK DGERFS (`ITMAX = 5`).
pub const MAX_REFINEMENT_STEPS: usize = 5;

/// Why a matrix could not be factored.
#[derive(Debug, Clone, PartialEq)]
pub enum FactorizationError {
    /// The assembly has no valid pattern.
    Structure(InvalidStructure),
    /// A stored entry is NaN or infinite.
    NotFinite,
    /// A pivot of `D` was zero, negative or not finite, so the matrix is not positive definite
    /// to working precision. LDLᵀ without pivoting stops there.
    PivotBreakdown {
        /// Zero-based position of the pivot in the elimination order.
        position: usize,
        /// Zero-based row of the original matrix that the pivot belongs to.
        row: usize,
        /// The pivot value.
        pivot: f64,
    },
    /// An LU column had no nonzero pivot candidate: in exact arithmetic its column, after the
    /// columns before it in the elimination order, is linearly dependent on them, or the
    /// candidates cancelled to exactly zero.
    ColumnBreakdown {
        /// Zero-based position of the column in the elimination order.
        position: usize,
        /// Zero-based column of the original matrix.
        column: usize,
    },
    /// An LU column grew to a value that is not finite.
    Growth {
        /// Zero-based position of the column in the elimination order.
        position: usize,
        /// Zero-based column of the original matrix.
        column: usize,
    },
}

impl fmt::Display for FactorizationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Structure(error) => error.fmt(f),
            Self::NotFinite => f.write_str("a matrix entry is not finite"),
            Self::PivotBreakdown {
                position,
                row,
                pivot,
            } => write!(
                f,
                "pivot {position} of the elimination, row {row}, is {pivot:e}; the matrix is not \
                 positive definite to working precision"
            ),
            Self::ColumnBreakdown { position, column } => write!(
                f,
                "column {column}, eliminated at position {position}, has no nonzero pivot \
                 candidate; the matrix is singular"
            ),
            Self::Growth { position, column } => write!(
                f,
                "column {column}, eliminated at position {position}, grew to a value that is not \
                 finite"
            ),
        }
    }
}

impl std::error::Error for FactorizationError {}

/// The square matrix of an assembly with every stored position, including those that hold
/// exactly 0.0, in row order with ascending columns.
pub(crate) struct StoredMatrix {
    offsets: Vec<usize>,
    columns: Vec<usize>,
    values: Vec<f64>,
    /// `‖Aᵢ‖∞`, the largest absolute entry of each row.
    row_max: Vec<f64>,
}

impl StoredMatrix {
    pub(crate) fn from_rows(rows: &[BTreeMap<usize, f64>]) -> Self {
        let mut matrix = Self {
            offsets: Vec::with_capacity(rows.len() + 1),
            columns: Vec::new(),
            values: Vec::new(),
            row_max: Vec::with_capacity(rows.len()),
        };
        matrix.offsets.push(0);
        for row in rows {
            let mut largest = 0.0_f64;
            for (&column, &value) in row {
                matrix.columns.push(column);
                matrix.values.push(value);
                largest = largest.max(value.abs());
            }
            matrix.row_max.push(largest);
            matrix.offsets.push(matrix.columns.len());
        }
        matrix
    }

    pub(crate) fn size(&self) -> usize {
        self.offsets.len() - 1
    }

    pub(crate) fn row(&self, row: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        let range = self.offsets[row]..self.offsets[row + 1];
        self.columns[range.clone()]
            .iter()
            .copied()
            .zip(self.values[range].iter().copied())
    }

    /// `b − A x` and the denominators of the sparse backward error of Arioli, Demmel and Duff
    /// (1989), each row summed in ascending column order.
    ///
    /// Row i keeps the componentwise denominator `(|A| |x| + |b|)ᵢ` (the rows of `ω₁`) unless it
    /// is at most `τᵢ = 1000 n u (‖Aᵢ‖∞ ‖x‖∞ + |bᵢ|)`; then it takes `(|A| |x|)ᵢ + ‖Aᵢ‖∞ ‖x‖∞` (the
    /// rows of `ω₂`), whose backward perturbation may also change the zeros of row i. The third
    /// vector marks the rows of `ω₂`. A row whose componentwise denominator is 0 has a zero
    /// residual and counts as exact either way. `τᵢ` is formed with its small factor first, so
    /// that it overflows only when its exact value exceeds `f64::MAX`, and then every finite
    /// componentwise denominator is below it. A denominator that overflows is replaced by
    /// `f64::MAX`: its exact value is larger, so the ratio `|rᵢ| / f64::MAX` is an upper bound
    /// of the exact one and never accepts what the exact denominator would refuse.
    pub(crate) fn residual_and_scale(
        &self,
        x: &[f64],
        b: &[f64],
    ) -> (Vec<f64>, Vec<f64>, Vec<bool>) {
        let n = self.size();
        let x_norm = x
            .iter()
            .fold(0.0_f64, |largest, value| largest.max(value.abs()));
        let mut residual = Vec::with_capacity(n);
        let mut denominator = Vec::with_capacity(n);
        let mut second = Vec::with_capacity(n);
        for (row, &b_row) in b.iter().enumerate().take(n) {
            let (product, magnitude) =
                self.row(row)
                    .fold((0.0, 0.0), |(product, magnitude), (column, value)| {
                        let term = value * x[column];
                        (product + term, magnitude + term.abs())
                    });
            let row_norm = self.row_max[row] * x_norm;
            let componentwise = magnitude + b_row.abs();
            // The small factor first, so that τᵢ overflows only when its exact value does.
            let factor = SPARSE_BACKWARD_ERROR_FACTOR * n as f64 * UNIT_ROUNDOFF;
            let tau = factor * self.row_max[row] * x_norm + factor * b_row.abs();
            let is_second = componentwise > 0.0 && componentwise <= tau;
            residual.push(b_row - product);
            let chosen = if is_second {
                magnitude + row_norm
            } else {
                componentwise
            };
            // An overflowing denominator exceeds f64::MAX exactly, so f64::MAX understates it and
            // |rᵢ| / f64::MAX stays an upper bound of the row's ratio.
            denominator.push(chosen.min(f64::MAX));
            second.push(is_second);
        }
        (residual, denominator, second)
    }

    /// The 1-norm of `S A S`, the largest absolute column sum, with `S = diag(scale)`.
    pub(crate) fn scaled_norm_one(&self, scale: &[f64]) -> f64 {
        let mut sums = vec![0.0_f64; self.size()];
        for row in 0..self.size() {
            for (column, value) in self.row(row) {
                sums[column] += (scale[row] * value * scale[column]).abs();
            }
        }
        sums.into_iter().fold(0.0, f64::max)
    }

    /// The square roots of the stored diagonal entries, `√aᵢᵢ`, 0.0 where none is stored.
    fn root_diagonal(&self) -> Vec<f64> {
        (0..self.size())
            .map(|row| {
                self.row(row)
                    .find(|&(column, _)| column == row)
                    .map_or(0.0, |(_, value)| value.sqrt())
            })
            .collect()
    }

    pub(crate) fn max_row_entries(&self) -> usize {
        self.offsets
            .windows(2)
            .map(|pair| pair[1] - pair[0])
            .max()
            .unwrap_or(0)
    }
}

/// The sparse backward error `ω = max(ω₁, ω₂) = maxᵢ |b − A x|ᵢ / dᵢ` of Arioli, Demmel and Duff
/// (1989), with the denominators `dᵢ` of [`StoredMatrix::residual_and_scale`]: the componentwise
/// error of Oettli and Prager on the rows of `ω₁`. With the underflow guard of LAPACK DGERFS: for row i with `nzᵢ` stored entries plus one,
/// `SAFE1 = nzᵢ · f64::MIN_POSITIVE` and `SAFE2 = SAFE1 / UNIT_ROUNDOFF`, a denominator above
/// SAFE2 gives `|rᵢ| / denᵢ` and any other `(|rᵢ| + SAFE1) / (denᵢ + SAFE1)`.
///
/// Two departures from DGERFS: a row whose residual is exactly 0 contributes 0, because it is
/// solved exactly (DGERFS's guard gives it 1 when its denominator is 0, which would pin ω at 1
/// for a decoupled row with zero load), as in the conformance suite's C3; and a denominator that
/// is not finite makes ω NaN, a guard only, because [`StoredMatrix::residual_and_scale`] caps
/// every finite denominator at `f64::MAX`, so only a NaN in `x` or `b` reaches it. NaN when a
/// ratio is NaN.
pub(crate) fn componentwise_backward_error(
    matrix: &StoredMatrix,
    residual: &[f64],
    scale: &[f64],
) -> f64 {
    let mut omega = 0.0_f64;
    for row in 0..matrix.size() {
        let nz = (matrix.offsets[row + 1] - matrix.offsets[row] + 1) as f64;
        let safe1 = nz * f64::MIN_POSITIVE;
        let safe2 = safe1 / UNIT_ROUNDOFF;
        let r = residual[row].abs();
        if !scale[row].is_finite() {
            return f64::NAN;
        }
        let ratio = if r == 0.0 {
            0.0
        } else if scale[row] > safe2 {
            r / scale[row]
        } else {
            (r + safe1) / (scale[row] + safe1)
        };
        if ratio.is_nan() {
            return f64::NAN;
        }
        omega = omega.max(ratio);
    }
    omega
}

/// The fixed start vector of the inverse iterations of the singularity tests,
/// `frac((i + 1)² φ) − 1/2` for `i` in `0..n`, with φ the golden ratio. `(i + 1)²` is formed in
/// binary64, not in `usize`, so that it cannot overflow on a 32-bit target (where `usize`
/// overflows from `i + 1 = 65 536`): it is exact up to `2⁵³` and above rounded once, as the
/// conversion of an exact 64-bit product would be, so every target computes the same bits.
pub(crate) fn singularity_start_vector(n: usize) -> Vec<f64> {
    const PHI: f64 = 1.618_033_988_749_895;
    (0..n)
        .map(|i| {
            let k = (i + 1) as f64;
            let t = k * k * PHI;
            t - t.floor() - 0.5
        })
        .collect()
}

/// `ω₂` alone: the largest ratio over the rows marked in `second`, 0 when there is none.
pub(crate) fn omega_two(residual: &[f64], denominator: &[f64], second: &[bool]) -> f64 {
    residual
        .iter()
        .zip(denominator)
        .zip(second)
        .filter(|(_, second)| **second)
        .fold(0.0_f64, |largest, ((r, d), _)| {
            if *r == 0.0 {
                largest
            } else {
                largest.max(r.abs() / d)
            }
        })
}

/// The largest componentwise backward error accepted for an answer: [`ACCEPTANCE_THRESHOLD`]
/// times the unit of LAPACK DGET07, `(m+1) ε + (m+1) UNFL / max(AXBI, (m+1) UNFL)`, with `m`
/// the largest number of stored entries in a row, `UNFL = f64::MIN_POSITIVE` and `AXBI` the
/// smallest positive denominator `dᵢ` of the sparse backward error
/// ([`StoredMatrix::residual_and_scale`]). The second term only matters near underflow. A
/// zero entry is left out of AXBI, unlike in DGET07: its row has a zero residual, which
/// [`componentwise_backward_error`] counts as exact, and with it the limit would grow to about
/// [`ACCEPTANCE_THRESHOLD`] and accept any answer.
pub(crate) fn backward_error_limit(matrix: &StoredMatrix, scale: &[f64]) -> f64 {
    let nz1 = (matrix.max_row_entries() + 1) as f64;
    let unfl = f64::MIN_POSITIVE;
    let axbi = scale
        .iter()
        .copied()
        .filter(|&s| s > 0.0)
        .fold(f64::INFINITY, f64::min);
    ACCEPTANCE_THRESHOLD * (nz1 * UNIT_ROUNDOFF + nz1 * unfl / axbi.max(nz1 * unfl))
}

/// The normwise acceptance ratios of LAPACK, in units of [`UNIT_ROUNDOFF`], that the
/// conformance suite applies to every direct answer: C1, `‖r‖₁ / (‖A‖₁ ‖x‖₁ u)` of DGET02, and C2,
/// `‖r‖∞ / ((‖A‖∞ ‖x‖∞ + ‖b‖∞) u)` (Rigal and Gaches). Both are 0 for an exactly zero residual;
/// C1 is `1/u` when `‖A‖₁` or `‖x‖₁` is zero and C2 is infinite when its denominator is.
pub(crate) fn normwise_ratios(
    matrix: &StoredMatrix,
    x: &[f64],
    b: &[f64],
    residual: &[f64],
) -> [f64; 2] {
    let norm_one = |v: &[f64]| v.iter().fold(0.0_f64, |sum, value| sum + value.abs());
    let norm_inf = |v: &[f64]| {
        v.iter()
            .fold(0.0_f64, |largest, value| largest.max(value.abs()))
    };
    if residual.iter().all(|&r| r == 0.0) {
        return [0.0, 0.0];
    }
    let ones = vec![1.0; matrix.size()];
    let a_one = matrix.scaled_norm_one(&ones);
    let a_inf = (0..matrix.size())
        .map(|row| {
            matrix
                .row(row)
                .fold(0.0, |sum, (_, value)| sum + value.abs())
        })
        .fold(0.0_f64, f64::max);
    let x_one = norm_one(x);
    let residual_ratio = if a_one > 0.0 && x_one > 0.0 {
        ((norm_one(residual) / a_one) / x_one) / UNIT_ROUNDOFF
    } else {
        1.0 / UNIT_ROUNDOFF
    };
    let denominator = a_inf * norm_inf(x) + norm_inf(b);
    let backward_ratio = if denominator > 0.0 {
        (norm_inf(residual) / denominator) / UNIT_ROUNDOFF
    } else {
        f64::INFINITY
    };
    [residual_ratio, backward_ratio]
}

/// The factorization `P A Pᵀ = L D Lᵀ` of a symmetric positive definite matrix, with `L` unit
/// lower triangular and `D` diagonal and positive, computed without pivoting in a fill-reducing
/// order.
///
/// The factorization reads, for each pair of rows, the entry in the row that is eliminated
/// later: row `k` of `P A Pᵀ` left of the diagonal. It never reads the other triangle, so for a
/// matrix that is not symmetric it factors a different, symmetric matrix; the refinement and
/// the acceptance of [`SparseAssembly::solve_direct`] judge the answer against the whole matrix
/// and refuse it then. Row `k` of `L` is computed from the rows before it (up-looking): its
/// pattern is the set of tree paths from the entries of row `k` up to `k`, and its entries are
/// eliminated in ascending column order, so every sum is taken in a fixed order and the factor
/// is bitwise identical on every platform.
#[derive(Debug, Clone, PartialEq)]
pub struct LdltFactorization {
    symbolic: SymbolicFactorization,
    column_offsets: Vec<usize>,
    rows: Vec<usize>,
    values: Vec<f64>,
    diagonal: Vec<f64>,
}

impl LdltFactorization {
    /// Factors the matrix of `assembly` in the order `permutation`.
    ///
    /// # Errors
    ///
    /// [`FactorizationError::Structure`] for an invalid assembly or a permutation of another
    /// size, [`FactorizationError::NotFinite`] for a stored entry that is NaN or infinite, and
    /// [`FactorizationError::PivotBreakdown`] at the first pivot that is not positive and finite.
    pub fn factor(
        assembly: &SparseAssembly,
        permutation: Permutation,
    ) -> Result<Self, FactorizationError> {
        let pattern = assembly.pattern().map_err(FactorizationError::Structure)?;
        if assembly
            .rows
            .iter()
            .any(|row| row.values().any(|value| !value.is_finite()))
        {
            return Err(FactorizationError::NotFinite);
        }
        let symbolic = SymbolicFactorization::analyze(&pattern, permutation)
            .map_err(FactorizationError::Structure)?;
        numeric(&assembly.rows, symbolic, None)
    }

    /// Factors a matrix whose pivots must have given signs: the pivot of original row `i` must
    /// be positive where `negative[i]` is false and negative where it is true. This is the
    /// factorization of a symmetric quasidefinite matrix, which exists in every symmetric order
    /// (Vanderbei 1995); [`SparseAssembly::solve_quasidefinite`] builds one by regularization.
    pub(crate) fn factor_signed(
        assembly: &SparseAssembly,
        permutation: Permutation,
        negative: &[bool],
    ) -> Result<Self, FactorizationError> {
        let pattern = assembly.pattern().map_err(FactorizationError::Structure)?;
        if assembly
            .rows
            .iter()
            .any(|row| row.values().any(|value| !value.is_finite()))
        {
            return Err(FactorizationError::NotFinite);
        }
        let symbolic = SymbolicFactorization::analyze(&pattern, permutation)
            .map_err(FactorizationError::Structure)?;
        numeric(&assembly.rows, symbolic, Some(negative))
    }

    /// The symbolic factorization, with the permutation, that this factor follows.
    pub fn symbolic(&self) -> &SymbolicFactorization {
        &self.symbolic
    }

    /// The diagonal `D`, in the elimination order; every entry is positive and finite.
    pub fn diagonal(&self) -> &[f64] {
        &self.diagonal
    }

    /// The rows and values of column `column` of `L` below the diagonal, rows ascending, in the
    /// elimination order; `None` when `column` is at or beyond the size.
    pub fn lower_column(&self, column: usize) -> Option<(&[usize], &[f64])> {
        let start = *self.column_offsets.get(column)?;
        let end = *self.column_offsets.get(column + 1)?;
        Some((&self.rows[start..end], &self.values[start..end]))
    }

    /// Solves `A x = b` with the factors: `x = Pᵀ L⁻ᵀ D⁻¹ L⁻¹ P b`. `None` when `rhs` does not
    /// have one entry per row.
    pub fn solve(&self, rhs: &[f64]) -> Option<Vec<f64>> {
        let order = self.symbolic.permutation().new_to_old();
        if rhs.len() != order.len() {
            return None;
        }
        let mut y: Vec<f64> = order.iter().map(|&old| rhs[old]).collect();
        let n = y.len();
        for j in 0..n {
            let yj = y[j];
            for p in self.column_offsets[j]..self.column_offsets[j + 1] {
                y[self.rows[p]] -= self.values[p] * yj;
            }
        }
        for (value, d) in y.iter_mut().zip(&self.diagonal) {
            *value /= d;
        }
        for j in (0..n).rev() {
            let mut yj = y[j];
            for p in self.column_offsets[j]..self.column_offsets[j + 1] {
                yj -= self.values[p] * y[self.rows[p]];
            }
            y[j] = yj;
        }
        let mut x = vec![0.0; n];
        for (k, &old) in order.iter().enumerate() {
            x[old] = y[k];
        }
        Some(x)
    }
}

/// Up-looking numeric factorization on the pattern of `symbolic`. Every pivot must be finite and
/// positive, or, with `negative`, of the sign that it gives for the pivot's original row.
fn numeric(
    rows: &[BTreeMap<usize, f64>],
    symbolic: SymbolicFactorization,
    negative: Option<&[bool]>,
) -> Result<LdltFactorization, FactorizationError> {
    let n = rows.len();
    let permutation = symbolic.permutation().clone();
    let parent = symbolic.parent();
    let mut column_offsets = Vec::with_capacity(n + 1);
    column_offsets.push(0);
    for &count in symbolic.column_counts() {
        column_offsets.push(column_offsets.last().copied().unwrap_or(0) + count);
    }
    let entries = column_offsets[n];
    let mut l_rows = vec![0; entries];
    let mut l_values = vec![0.0; entries];
    let mut filled = column_offsets[..n].to_vec();
    let mut diagonal = vec![0.0; n];
    let mut work = vec![0.0; n];
    let mut visited = vec![usize::MAX; n];
    let mut pattern = Vec::new();
    for k in 0..n {
        let old = permutation.new_to_old()[k];
        visited[k] = k;
        pattern.clear();
        let mut d = 0.0;
        for (&old_column, &value) in &rows[old] {
            let mut j = permutation.old_to_new()[old_column];
            if j == k {
                d += value;
                continue;
            }
            if j > k {
                continue;
            }
            work[j] += value;
            while visited[j] != k {
                visited[j] = k;
                pattern.push(j);
                j = parent[j].expect("k is an ancestor of every earlier neighbour of k");
            }
        }
        // A parent is greater than its child, so ascending order eliminates every column after
        // the columns it depends on, and fixes the order of every sum.
        pattern.sort_unstable();
        for &j in &pattern {
            let yj = work[j];
            work[j] = 0.0;
            for p in column_offsets[j]..filled[j] {
                work[l_rows[p]] -= l_values[p] * yj;
            }
            let lkj = yj / diagonal[j];
            d -= lkj * yj;
            let p = filled[j];
            l_rows[p] = k;
            l_values[p] = lkj;
            filled[j] += 1;
        }
        let expected_negative = negative.is_some_and(|negative| negative[old]);
        let signed = if expected_negative { -d } else { d };
        if !(signed > 0.0 && signed.is_finite()) {
            return Err(FactorizationError::PivotBreakdown {
                position: k,
                row: old,
                pivot: d,
            });
        }
        diagonal[k] = d;
    }
    Ok(LdltFactorization {
        symbolic,
        column_offsets,
        rows: l_rows,
        values: l_values,
        diagonal,
    })
}

/// The iterates of a refined solve and their componentwise backward errors.
#[derive(Debug, Clone, PartialEq)]
pub struct RefinedSolution {
    /// The returned iterate: the first one with the smallest componentwise backward error.
    pub x: Vec<f64>,
    /// The componentwise backward error of the initial solve and of each refinement step, in
    /// order; one entry more than the steps taken.
    pub backward_errors: Vec<f64>,
    /// The 2-norm of `b − A x` of the same iterates.
    pub residual_l2: Vec<f64>,
    /// Index in `backward_errors` of the returned iterate.
    pub returned: usize,
}

impl LdltFactorization {
    /// Solves `A x = b` and refines the answer by the rule of LAPACK DGERFS (C10 of
    /// docs/conformance.md): with `r = b − A x` and `ω` its componentwise backward error, another
    /// step `x ← x + A⁻¹ r` is taken while `ω > UNIT_ROUNDOFF`, `2ω` is at most the previous `ω`
    /// (3 before the first step) and fewer than [`MAX_REFINEMENT_STEPS`] steps were taken. `ω` is
    /// not monotone, so the first iterate with the smallest `ω` is returned.
    ///
    /// `assembly` must be the matrix this factorization was computed from; the residuals are
    /// taken with every stored entry of it, both triangles. `None` when `rhs` does not have one
    /// entry per row or `assembly` is of another size.
    pub fn solve_refined(&self, assembly: &SparseAssembly, rhs: &[f64]) -> Option<RefinedSolution> {
        if assembly.rows.len() != self.diagonal.len() {
            return None;
        }
        let matrix = StoredMatrix::from_rows(&assembly.rows);
        self.refine(&matrix, rhs)
    }

    fn refine(&self, matrix: &StoredMatrix, rhs: &[f64]) -> Option<RefinedSolution> {
        refine_with(matrix, rhs, &|v| self.solve(v), MAX_REFINEMENT_STEPS, false)
    }
}

/// Solves `A x = b` with an approximate inverse `solve` and refines against `matrix`, by the rule
/// of [`LdltFactorization::solve_refined`] with at most `max_steps` steps. `None` when `solve`
/// returns `None`.
///
/// With `residual_progress`, a step is also taken when ω did not halve but the residual 2-norm
/// did: the rule for an approximate inverse that contracts the error by a fixed factor, such as
/// the regularized one of [`SparseAssembly::solve_quasidefinite`]. There ω can stay put for a
/// step while a row passes from the rows of ω₁ to those of ω₂, and the halving rule alone would
/// stop a converging refinement.
pub(crate) fn refine_with(
    matrix: &StoredMatrix,
    rhs: &[f64],
    solve: &dyn Fn(&[f64]) -> Option<Vec<f64>>,
    max_steps: usize,
    residual_progress: bool,
) -> Option<RefinedSolution> {
    let mut x = solve(rhs)?;
    let mut best = x.clone();
    let mut backward_errors = Vec::new();
    let mut residual_l2 = Vec::new();
    let mut returned = 0;
    let mut previous = 3.0;
    let mut previous_residual = f64::INFINITY;
    loop {
        let (residual, scale, _) = matrix.residual_and_scale(&x, rhs);
        let omega = componentwise_backward_error(matrix, &residual, &scale);
        let residual_norm = norm(&residual);
        backward_errors.push(omega);
        residual_l2.push(residual_norm);
        let step = backward_errors.len() - 1;
        if omega < backward_errors[returned] {
            returned = step;
            best.clone_from(&x);
        }
        let progress = 2.0 * omega <= previous
            || (residual_progress && 2.0 * residual_norm <= previous_residual);
        let refine = omega > UNIT_ROUNDOFF && progress && step < max_steps;
        if !refine {
            break;
        }
        previous = omega;
        previous_residual = residual_norm;
        let correction = solve(&residual)?;
        for (value, delta) in x.iter_mut().zip(&correction) {
            *value += delta;
        }
    }
    Some(RefinedSolution {
        x: best,
        backward_errors,
        residual_l2,
        returned,
    })
}

impl LdltFactorization {
    /// An estimate of `‖(S A S)⁻¹‖₁ = ‖S⁻¹ A⁻¹ S⁻¹‖₁`, with `S⁻¹ = diag(root_diagonal)`, from at
    /// most nine solves with the factors and one more for Higham's alternating vector, by
    /// Higham's (1988) method (LAPACK DLACN2), which refines Hager (1984); both are cited
    /// in docs/provenance.md. In exact arithmetic it is a lower bound, usually within a factor of
    /// 3; computed from rounded factors it can fall on either side of the true value when the
    /// matrix is near singular to working precision. The matrix is symmetric, so solves with its
    /// transpose are solves with it. The
    /// starting vectors and the choice of the largest entry (the first one on a tie) are fixed,
    /// so the estimate is deterministic.
    fn inverse_norm_one_estimate(&self, root_diagonal: &[f64]) -> f64 {
        let solve = |v: &[f64]| {
            let scaled: Vec<f64> = v.iter().zip(root_diagonal).map(|(v, r)| v * r).collect();
            let mut y = self.solve(&scaled)?;
            for (y, r) in y.iter_mut().zip(root_diagonal) {
                *y *= r;
            }
            Some(y)
        };
        estimate_inverse_norm_one(self.diagonal.len(), &solve, &solve)
            .expect("every vector has one entry per row, so every solve succeeds")
    }
}

/// Higham's (1988) method (LAPACK DLACN2) for a matrix of size `n` whose inverse is applied by
/// `solve` and the inverse of its transpose by `solve_transpose`; see
/// [`LdltFactorization::inverse_norm_one_estimate`]. A symmetric matrix passes the same solve
/// twice. `None` as soon as a solve returns `None`.
pub(crate) fn estimate_inverse_norm_one(
    n: usize,
    solve: &dyn Fn(&[f64]) -> Option<Vec<f64>>,
    solve_transpose: &dyn Fn(&[f64]) -> Option<Vec<f64>>,
) -> Option<f64> {
    if n == 0 {
        return Some(0.0);
    }
    let sign = |value: f64| if value >= 0.0 { 1.0 } else { -1.0 };
    let norm_one = |v: &[f64]| v.iter().fold(0.0, |sum, value| sum + value.abs());

    let mut x = vec![1.0 / n as f64; n];
    let mut y = solve(&x)?;
    let mut estimate = norm_one(&y);
    if n > 1 {
        let mut signs: Vec<f64> = y.iter().copied().map(sign).collect();
        let mut z = solve_transpose(&signs)?;
        // Higham (1988), as LAPACK DLACN2: the first pass always moves to a
        // unit vector, because a constant z passes the convergence test at x = e/n.
        for pass in 0..4 {
            let (j, largest) = z.iter().enumerate().fold((0, -1.0), |best, (i, value)| {
                if value.abs() > best.1 {
                    (i, value.abs())
                } else {
                    best
                }
            });
            let along_x: f64 = z.iter().zip(&x).fold(0.0, |sum, (z, x)| sum + z * x);
            if pass > 0 && largest <= along_x {
                break;
            }
            x = vec![0.0; n];
            x[j] = 1.0;
            y = solve(&x)?;
            let next = norm_one(&y);
            let next_signs: Vec<f64> = y.iter().copied().map(sign).collect();
            if next <= estimate || next_signs == signs {
                estimate = estimate.max(next);
                break;
            }
            estimate = next;
            signs = next_signs;
            if pass == 3 {
                break;
            }
            z = solve_transpose(&signs)?;
        }
    }
    // Higham's extra vector with alternating signs and growing size guards against the
    // cases where the gradient iteration stalls.
    let denominator = (n.max(2) - 1) as f64;
    let alternating: Vec<f64> = (0..n)
        .map(|i| {
            let magnitude = 1.0 + i as f64 / denominator;
            if i % 2 == 0 { magnitude } else { -magnitude }
        })
        .collect();
    let extra = 2.0 * norm_one(&solve(&alternating)?) / (3.0 * n as f64);
    Some(estimate.max(extra))
}

/// Whether an estimated reciprocal condition number allows an answer: at least
/// [`UNIT_ROUNDOFF`], the boundary included. NaN does not (decision 4 of docs/conformance.md).
pub(crate) fn condition_is_acceptable(rcond: f64) -> bool {
    rcond >= UNIT_ROUNDOFF
}

/// Marks a direct stage refused, with the reason.
pub(crate) fn breakdown(mut record: Convergence, diagnostic: String) -> Convergence {
    record.stop_reason = StopReason::NumericalBreakdown;
    record.diagnostic = Some(diagnostic);
    record
}

impl SparseAssembly {
    /// Solves `A x = b` for a symmetric positive definite `A` by simplicial LDLᵀ in the
    /// approximate minimum degree order ([`approximate_minimum_degree`]), with refinement.
    ///
    /// The stage is accepted, with [`StopReason::Converged`], only when all of these hold:
    ///
    /// - every pivot of `D` is positive and finite;
    /// - the estimated reciprocal condition number `1 / (‖S A S‖₁ est‖(S A S)⁻¹‖₁)` of the
    ///   equilibrated matrix, `S = diag(1/√aᵢᵢ)`, is at least [`UNIT_ROUNDOFF`], so the matrix is
    ///   not singular to working precision. The equilibration is that of LAPACK DPOSVX: a
    ///   badly scaled but well-posed matrix is solved, not refused;
    /// - the sparse backward error ω of the returned iterate is below
    ///   [`ACCEPTANCE_THRESHOLD`] times the unit of LAPACK DGET07, recomputed from every stored
    ///   entry of the matrix, both triangles, so an answer to the triangle that the
    ///   factorization reads is accepted only if it also answers the whole matrix;
    /// - the recomputed residual 2-norm is at most the threshold that this bound implies,
    ///   `residual_threshold = ‖ω_max d‖₂`, with `d` the denominators of the sparse backward
    ///   error, which must be finite;
    /// - the normwise ratios of LAPACK, `‖r‖₁ / (‖A‖₁ ‖x‖₁ u)` and
    ///   `‖r‖∞ / ((‖A‖∞ ‖x‖∞ + ‖b‖∞) u)`, are below [`ACCEPTANCE_THRESHOLD`], as the conformance
    ///   suite requires of every direct answer (C1 and C2).
    ///
    /// Otherwise the stage stops with [`StopReason::NumericalBreakdown`], a diagnostic, and a
    /// vector of zeros: no field of a refused solve is returned. `iterations` counts refinement
    /// steps, and `residual_l2_history` holds the residual norm of the initial solve and of each
    /// step. A pivot breakdown sets `pivot_breakdown_row`; a completed factorization sets
    /// `reciprocal_condition_estimate`, and a completed solve `componentwise_backward_error`.
    /// The matrix and the right-hand side are dimensionless to the solver; `residual_unit`
    /// names their unit in the record.
    pub fn solve_direct(
        self,
        rhs: &[f64],
        stage: &str,
        residual_unit: &str,
    ) -> (Vec<f64>, Convergence) {
        let ordering = match self.pattern() {
            Ok(pattern) => approximate_minimum_degree(&pattern),
            Err(_) => Permutation::identity(self.rows.len()),
        };
        self.solve_direct_ordered(rhs, ordering, stage, residual_unit)
    }

    /// [`SparseAssembly::solve_direct`] in a given elimination order instead of the approximate
    /// minimum degree one. Row `k` of `P A Pᵀ` is row `ordering.new_to_old()[k]` of the matrix.
    /// Elimination in the natural order ([`Permutation::identity`]) meets a zero pivot where
    /// elimination without pivoting does, which the conformance suite checks (C8).
    pub fn solve_direct_ordered(
        self,
        rhs: &[f64],
        ordering: Permutation,
        stage: &str,
        residual_unit: &str,
    ) -> (Vec<f64>, Convergence) {
        let n = self.rows.len();
        let mut record = Convergence::new(stage, "simplicial_ldlt", residual_unit);
        let refused = vec![0.0; n];
        if rhs.len() != n {
            let diagnostic = format!("the right-hand side has {} entries, not {n}", rhs.len());
            return (refused, breakdown(record, diagnostic));
        }
        if !rhs.iter().all(|value| value.is_finite()) {
            let diagnostic = "a right-hand side entry is not finite".to_owned();
            return (refused, breakdown(record, diagnostic));
        }
        let factor = match LdltFactorization::factor(&self, ordering) {
            Ok(factor) => factor,
            Err(error) => {
                if let FactorizationError::PivotBreakdown { row, .. } = error {
                    record.pivot_breakdown_row = Some(row);
                }
                return (refused, breakdown(record, error.to_string()));
            }
        };
        let matrix = StoredMatrix::from_rows(&self.rows);
        let solution = factor
            .refine(&matrix, rhs)
            .expect("the right-hand side and the matrix have one entry per row");
        let (residual, scale, second) = matrix.residual_and_scale(&solution.x, rhs);
        let omega = solution.backward_errors[solution.returned];
        let limit = backward_error_limit(&matrix, &scale);
        let threshold_terms: Vec<f64> = scale.iter().map(|s| limit * s).collect();
        let threshold = norm(&threshold_terms);
        let true_residual = norm(&residual);
        record.iterations = solution.backward_errors.len() - 1;
        record.residual_l2_history = solution.residual_l2.clone();
        record.residual_threshold = threshold.is_finite().then_some(threshold);
        record.final_true_residual_l2 = true_residual.is_finite().then_some(true_residual);
        record.componentwise_backward_error = Some(omega).filter(|omega| omega.is_finite());
        record.backward_error_omega2 =
            Some(omega_two(&residual, &scale, &second)).filter(|omega| omega.is_finite());

        if n > 0 {
            // The condition of the symmetrically equilibrated matrix S A S, S = diag(1/√aᵢᵢ), as
            // LAPACK DPOSVX reports it after equilibration: a diagonal scaling that the
            // factorization does not need must not refuse a well-posed problem. Every pivot is
            // positive, and a pivot never exceeds its diagonal entry, so every aᵢᵢ is positive.
            let root_diagonal = matrix.root_diagonal();
            let scale: Vec<f64> = root_diagonal.iter().map(|r| 1.0 / r).collect();
            let rcond = 1.0
                / (matrix.scaled_norm_one(&scale)
                    * factor.inverse_norm_one_estimate(&root_diagonal));
            record.reciprocal_condition_estimate = Some(rcond).filter(|rcond| rcond.is_finite());
            if !condition_is_acceptable(rcond) {
                let diagnostic = format!(
                    "the estimated reciprocal condition number {rcond:e} is below the unit \
                     roundoff {UNIT_ROUNDOFF:e}; the matrix is singular to working precision"
                );
                return (refused, breakdown(record, diagnostic));
            }
        }
        if !(omega < limit && threshold.is_finite() && true_residual <= threshold) {
            let diagnostic = format!(
                "the componentwise backward error {omega:e} is not below {limit:e}, or the \
                 residual is above its threshold; the answer is not accurate to working precision"
            );
            return (refused, breakdown(record, diagnostic));
        }
        let [residual_ratio, backward_ratio] =
            normwise_ratios(&matrix, &solution.x, rhs, &residual);
        if !(residual_ratio < ACCEPTANCE_THRESHOLD && backward_ratio < ACCEPTANCE_THRESHOLD) {
            let diagnostic = format!(
                "the normwise residual ratio {residual_ratio:e} or backward error ratio \
                 {backward_ratio:e} is not below {ACCEPTANCE_THRESHOLD}; the answer is not \
                 accurate to working precision"
            );
            return (refused, breakdown(record, diagnostic));
        }
        record.stop_reason = StopReason::Converged;
        (solution.x, record)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `[[4, 2, 0], [2, 5, 3], [0, 3, 10]]`. In natural order, derived by hand:
    /// `d₀ = 4`, `l₁₀ = 2/4 = 1/2`, `d₁ = 5 − (1/2)·2 = 4`, `l₂₁ = 3/4`,
    /// `d₂ = 10 − (3/4)·3 = 7.75`, all exact in binary64.
    fn tridiagonal() -> SparseAssembly {
        let mut assembly = SparseAssembly::new(3);
        for (row, column, value) in [
            (0, 0, 4.0),
            (0, 1, 2.0),
            (1, 0, 2.0),
            (1, 1, 5.0),
            (1, 2, 3.0),
            (2, 1, 3.0),
            (2, 2, 10.0),
        ] {
            assembly.add(row, column, value);
        }
        assembly
    }

    #[test]
    fn the_factors_of_a_small_matrix_are_exact() {
        let factor = LdltFactorization::factor(&tridiagonal(), Permutation::identity(3))
            .expect("positive definite");
        assert_eq!(factor.diagonal(), &[4.0, 4.0, 7.75]);
        assert_eq!(factor.lower_column(0), Some((&[1][..], &[0.5][..])));
        assert_eq!(factor.lower_column(1), Some((&[2][..], &[0.75][..])));
        assert_eq!(factor.lower_column(2), Some((&[][..], &[][..])));
        assert_eq!(factor.lower_column(3), None);
        // b = A (1, 2, 3) = (8, 21, 36) is solved exactly: every intermediate is a dyadic
        // rational of few bits.
        assert_eq!(factor.solve(&[8.0, 21.0, 36.0]), Some(vec![1.0, 2.0, 3.0]));
        assert_eq!(factor.solve(&[1.0]), None);
    }

    #[test]
    fn a_converged_direct_solve_fills_the_direct_record() {
        let (x, record) = tridiagonal().solve_direct(&[8.0, 21.0, 36.0], "test", "N");
        assert_eq!(x, vec![1.0, 2.0, 3.0]);
        assert_eq!(record.stop_reason, StopReason::Converged);
        assert_eq!(record.algorithm, "simplicial_ldlt");
        assert_eq!(record.residual_unit, "N");
        assert_eq!(record.iterations, 0, "ω = 0 needs no refinement");
        assert_eq!(record.residual_l2_history, vec![0.0]);
        assert_eq!(record.final_true_residual_l2, Some(0.0));
        assert_eq!(record.componentwise_backward_error, Some(0.0));
        assert_eq!(record.pivot_breakdown_row, None);
        assert!(
            record
                .reciprocal_condition_estimate
                .is_some_and(|r| r > 0.1)
        );
    }

    #[test]
    fn a_negative_pivot_is_reported_in_the_numbering_of_the_system() {
        // [[1, 2], [2, 1]] in the order (1, 0): d₀ = a₁₁ = 1, d₁ = 1 − 4 = −3, at row 0.
        let mut assembly = SparseAssembly::new(2);
        for (row, column, value) in [(0, 0, 1.0), (0, 1, 2.0), (1, 0, 2.0), (1, 1, 1.0)] {
            assembly.add(row, column, value);
        }
        let order = Permutation::from_new_to_old(vec![1, 0]).expect("bijection");
        let (x, record) = assembly.solve_direct_ordered(&[1.0, 1.0], order, "test", "1");
        assert_eq!(x, vec![0.0, 0.0]);
        assert_eq!(record.stop_reason, StopReason::NumericalBreakdown);
        assert_eq!(record.pivot_breakdown_row, Some(0));
        assert_eq!(record.reciprocal_condition_estimate, None);
        assert!(record.diagnostic.is_some());
    }

    #[test]
    fn invalid_inputs_are_refused_before_factoring() {
        let mut invalid = SparseAssembly::new(2);
        invalid.add(0, 2, 1.0);
        let mut infinite = SparseAssembly::new(1);
        infinite.add(0, 0, f64::INFINITY);
        for (assembly, rhs) in [
            (invalid, vec![1.0, 1.0]),
            (infinite, vec![1.0]),
            (tridiagonal(), vec![1.0]),
            (tridiagonal(), vec![1.0, f64::NAN, 1.0]),
        ] {
            let (x, record) = assembly.solve_direct(&rhs, "test", "1");
            assert!(x.iter().all(|&value| value == 0.0));
            assert_eq!(record.stop_reason, StopReason::NumericalBreakdown);
            assert_eq!(record.residual_threshold, None);
            assert!(record.diagnostic.is_some());
        }
        assert_eq!(
            LdltFactorization::factor(&tridiagonal(), Permutation::identity(2)),
            Err(FactorizationError::Structure(
                InvalidStructure::SizeMismatch {
                    pattern: 3,
                    permutation: 2
                }
            ))
        );
    }

    #[test]
    fn the_condition_threshold_includes_its_boundary() {
        assert!(condition_is_acceptable(UNIT_ROUNDOFF));
        assert!(condition_is_acceptable(1.0));
        // The next smaller double: a positive normal value minus one unit in its bit pattern.
        // `f64::next_down` would say the same, but it is newer than the minimum Rust version.
        let below = f64::from_bits(UNIT_ROUNDOFF.to_bits() - 1);
        assert!(below < UNIT_ROUNDOFF);
        assert!(!condition_is_acceptable(below));
        assert!(!condition_is_acceptable(0.0));
        assert!(!condition_is_acceptable(f64::NAN));
    }

    /// `2^e`, exact for a normal result; `powi` has unspecified precision.
    fn pow2(e: i32) -> f64 {
        f64::from_bits(((1023 + e) as u64) << 52)
    }

    /// `D [[1, c], [c, 1]] D` with `D = diag(2^s, 2^−s)`: the scaling is exact, and the
    /// equilibrated matrix is `[[1, c], [c, 1]]`, whose 1-norm condition number is
    /// `‖A‖₁ ‖A⁻¹‖₁ = (1 + c)/(1 − c)`. The estimator reaches `‖A⁻¹‖₁ = 1/(1 − c)` exactly
    /// through Higham's alternating vector `(1, −2)`: `A⁻¹ (1, −2) = (1 + 2c, −c − 2)/(1 − c²)`,
    /// of 1-norm `3/(1 − c)`, times `2/(3·2)`.
    fn correlated(c: f64, s: i32) -> SparseAssembly {
        let d = [pow2(s), pow2(-s)];
        let mut assembly = SparseAssembly::new(2);
        for (row, column, value) in [(0, 0, 1.0), (0, 1, c), (1, 0, c), (1, 1, 1.0)] {
            assembly.add(row, column, d[row] * value * d[column]);
        }
        assembly
    }

    #[test]
    fn the_condition_estimate_is_taken_after_equilibration() {
        for s in [0, 20] {
            // c = 1 − 2⁻⁴⁸: RCOND = 2⁻⁴⁸/(2 − 2⁻⁴⁸) ≈ 2⁻⁴⁹, 16 times above 2⁻⁵³: accepted. The
            // right-hand side A (1, 1) is exact for s = 0 and both scalings are exact.
            let c = 1.0 - pow2(-48);
            let b = [
                pow2(s) * (pow2(s) + c * pow2(-s)),
                pow2(-s) * (c * pow2(s) + pow2(-s)),
            ];
            let (_, record) = correlated(c, s).solve_direct(&b, "test", "1");
            let rcond = record
                .reciprocal_condition_estimate
                .expect("the factorization completes");
            let exact = (1.0 - c) / (1.0 + c);
            assert!(
                (rcond - exact).abs() <= 1e-12 * exact,
                "s={s}: {rcond} {exact}"
            );
            assert_eq!(
                record.stop_reason,
                StopReason::Converged,
                "s={s}: {record:?}"
            );

            // c = 1 − 2⁻⁵³: RCOND ≈ 2⁻⁵⁴, half the threshold: refused, although every pivot is
            // positive (d₁ = 1 − fl(c²) = 2⁻⁵²).
            let c = 1.0 - UNIT_ROUNDOFF;
            let (x, record) = correlated(c, s).solve_direct(&b, "test", "1");
            assert_eq!(record.stop_reason, StopReason::NumericalBreakdown, "s={s}");
            assert_eq!(record.pivot_breakdown_row, None, "s={s}");
            let rcond = record
                .reciprocal_condition_estimate
                .expect("the factorization completes");
            assert!(
                rcond < UNIT_ROUNDOFF && rcond > UNIT_ROUNDOFF / 4.0,
                "s={s}: {rcond}"
            );
            assert!(x.iter().all(|&value| value == 0.0));
        }
    }

    /// From the independent review: a decoupled row with zero load made `|A||x| + |b|` zero in
    /// that row, which pinned ω at 1, set the acceptance limit near 30 and let the answer to the
    /// lower triangle of a nonsymmetric matrix through. A = [[2, 1, 0], [0, 2, 0], [0, 0, 1]],
    /// b = (1, 1, 0), exact x = (1/4, 1/2, 0); the lower triangle gives (1/2, 1/2, 0).
    #[test]
    fn a_decoupled_zero_row_does_not_disable_the_acceptance() {
        let mut assembly = SparseAssembly::new(3);
        for (row, column, value) in [(0, 0, 2.0), (0, 1, 1.0), (1, 1, 2.0), (2, 2, 1.0)] {
            assembly.add(row, column, value);
        }
        let (x, record) =
            assembly.solve_direct_ordered(&[1.0, 1.0, 0.0], Permutation::identity(3), "test", "1");
        // Refinement against the whole matrix reaches the exact answer, which is then accepted;
        // the answer to the triangle alone is never returned.
        assert_eq!(record.stop_reason, StopReason::Converged, "{record:?}");
        assert_eq!(x, vec![0.25, 0.5, 0.0]);
        assert_eq!(record.componentwise_backward_error, Some(0.0));

        // The symmetric positive definite counterpart reports the ω of its exact answer, 0.
        let mut spd = SparseAssembly::new(3);
        for (row, column, value) in [
            (0, 0, 4.0),
            (0, 1, 1.0),
            (1, 0, 1.0),
            (1, 1, 3.0),
            (2, 2, 1.0),
        ] {
            spd.add(row, column, value);
        }
        let (x, record) = spd.solve_direct(&[5.0, 4.0, 0.0], "test", "1");
        assert_eq!(x, vec![1.0, 1.0, 0.0]);
        assert_eq!(record.componentwise_backward_error, Some(0.0));
        assert!(record.residual_threshold.is_some_and(|t| t < 1e-12));
    }

    /// From the independent reviews: when `|A||x| + |b|` overflowed, ω was first 0 for any
    /// answer, then NaN, which refused correct answers too. The overflowing denominator is now
    /// `f64::MAX`, an underestimate, so the ratio bounds the exact one from above. The exact
    /// answer `(1.2·10³⁰⁸, −1.2·10³⁰⁸)` is accepted. The wrong answer `(1.2·10³⁰⁸, −10³⁰⁸)` has
    /// both denominators overflowing and the residual `(−0.1·10³⁰⁸, −0.2·10³⁰⁸)`, so
    /// ω = 0.2·10³⁰⁸ / f64::MAX ≈ 0.11, far above the limit.
    #[test]
    fn an_overflowing_denominator_still_bounds_the_backward_error() {
        let mut assembly = SparseAssembly::new(2);
        for (row, column, value) in [(0, 0, 1.0), (0, 1, 0.5), (1, 0, 0.5), (1, 1, 1.0)] {
            assembly.add(row, column, value);
        }
        let b = [0.6e308, -0.6e308];
        let matrix = StoredMatrix::from_rows(&assembly.rows);
        let (x, record) = assembly.solve_direct(&b, "test", "1");
        assert_eq!(record.stop_reason, StopReason::Converged, "{record:?}");
        assert!((x[0] / 1.2e308 - 1.0).abs() <= 4.0 * f64::EPSILON, "{x:?}");
        assert!((x[1] / -1.2e308 - 1.0).abs() <= 4.0 * f64::EPSILON, "{x:?}");
        let (residual, scale, _) = matrix.residual_and_scale(&[1.2e308, -1.0e308], &b);
        assert_eq!(scale, [f64::MAX, f64::MAX]);
        let omega = componentwise_backward_error(&matrix, &residual, &scale);
        assert_eq!(omega, residual[1].abs() / f64::MAX);
        assert!((omega - 0.2e308 / f64::MAX).abs() <= 1e-15, "{omega}");
        assert!(omega > backward_error_limit(&matrix, &scale));
    }

    /// The underflow guard counts the stored entries of the row plus one: a row with one entry
    /// has SAFE1 = 2 · f64::MIN_POSITIVE. A = [1], x = 10⁻³⁰⁰, b = 3·10⁻³⁰⁰.
    #[test]
    fn the_underflow_guard_uses_the_row_count_plus_one() {
        let mut assembly = SparseAssembly::new(1);
        assembly.add(0, 0, 1.0);
        let matrix = StoredMatrix::from_rows(&assembly.rows);
        let (residual, scale, _) = matrix.residual_and_scale(&[1.0e-300], &[3.0e-300]);
        let safe1 = 2.0 * f64::MIN_POSITIVE;
        assert_eq!(
            componentwise_backward_error(&matrix, &residual, &scale),
            (residual[0].abs() + safe1) / (scale[0] + safe1)
        );
    }

    /// Factors of `1.4 A` used to refine with `A`: each step multiplies the error by
    /// `1 − 1/1.4 = 2/7`, so ω keeps falling by more than half and only the step limit of five
    /// ends the refinement (LAPACK DGERFS, `ITMAX = 5`).
    #[test]
    fn refinement_stops_at_the_step_limit() {
        let exact = tridiagonal();
        let mut scaled = SparseAssembly::new(3);
        for (row, entries) in exact.rows.iter().enumerate() {
            for (&column, &value) in entries {
                scaled.add(row, column, 1.4 * value);
            }
        }
        let factor = LdltFactorization::factor(&scaled, Permutation::identity(3))
            .expect("positive definite");
        let refined = factor
            .solve_refined(&exact, &[8.0, 21.0, 36.0])
            .expect("sizes agree");
        // Five steps, LAPACK's ITMAX, written out so that the test does not follow the constant.
        assert_eq!(refined.backward_errors.len(), 6);
        assert_eq!(refined.returned, 5);
        for pair in refined.backward_errors.windows(2) {
            assert!(2.0 * pair[1] <= pair[0], "{:?}", refined.backward_errors);
        }
    }

    /// From the independent review: unit diagonal, off-diagonal `−β vᵢ vⱼ` with
    /// `v = (1, 1, −1, −1)` and `β = 1/4 − 2⁻²⁰`. `A⁻¹ e` is constant, so an estimator that tests
    /// for convergence at its first pass stops at `‖A⁻¹ e‖₁ / n`, five times too low. Higham's
    /// algorithm moves to a unit vector first and reaches the exact `‖A⁻¹‖₁`. The matrix is
    /// `(1 + β) I − β v vᵀ` on unit diagonal; on `v` its eigenvalue is `1 − 3β`, on `v⊥` it is
    /// `1 + β`. Equilibration is the identity, `‖A‖₁ = 1 + 3β`, and
    /// `A⁻¹ = I/(1 + β) + β v vᵀ/((1 + β)(1 − 3β))`, whose largest absolute column sum is
    /// `1/(1 + β) + 4β/((1 + β)(1 − 3β))`.
    #[test]
    fn the_condition_estimate_takes_a_unit_vector_first() {
        let beta = 0.25 - pow2(-20);
        let v = [1.0, 1.0, -1.0, -1.0];
        let mut assembly = SparseAssembly::new(4);
        for i in 0..4 {
            for j in 0..4 {
                let value = if i == j { 1.0 } else { -beta * v[i] * v[j] };
                assembly.add(i, j, value);
            }
        }
        let b = [1.0, 2.0, 3.0, 4.0];
        let (_, record) = assembly.solve_direct(&b, "test", "1");
        let inverse_norm = 1.0 / (1.0 + beta) + 4.0 * beta / ((1.0 + beta) * (1.0 - 3.0 * beta));
        let exact = 1.0 / ((1.0 + 3.0 * beta) * inverse_norm);
        let rcond = record
            .reciprocal_condition_estimate
            .expect("the factorization completes");
        assert!(
            (rcond - exact).abs() <= 1e-9 * exact,
            "{rcond} against {exact}"
        );
    }

    /// A row below `τᵢ` takes the denominator of ω₂. A = I, x = (10⁻²⁰, 1), b = (0, 1): row 0
    /// has `(|A||x| + |b|)₀ = 10⁻²⁰`, below `τ₀ = 1000 · 2 · u · (1 · 1 + 0) ≈ 2.2e-13`, so its
    /// denominator is `10⁻²⁰ + ‖A₀‖∞ ‖x‖∞ = 1` (rounded) and its ratio `10⁻²⁰`, where the
    /// componentwise error of DGERFS would give 1.
    #[test]
    fn a_row_below_tau_uses_the_denominator_of_omega_two() {
        let mut assembly = SparseAssembly::new(2);
        assembly.add(0, 0, 1.0);
        assembly.add(1, 1, 1.0);
        let matrix = StoredMatrix::from_rows(&assembly.rows);
        let (residual, denominator, second) =
            matrix.residual_and_scale(&[1.0e-20, 1.0], &[0.0, 1.0]);
        assert_eq!(second, vec![true, false]);
        assert_eq!(denominator, vec![1.0e-20 + 1.0, 1.0 + 1.0]);
        let omega = componentwise_backward_error(&matrix, &residual, &denominator);
        assert_eq!(omega, 1.0e-20 / (1.0e-20 + 1.0));
        assert_eq!(omega_two(&residual, &denominator, &second), omega);
    }

    /// The solver's `τ₀ = 1000 · 2 · u` for A = I₂, x = (x₀, 1), b = (0, 1): a row just above it
    /// keeps the componentwise denominator, and the conformance suite's C3 uses the same
    /// boundary (`c3_sparse_denominators_switch_at_tau`).
    #[test]
    fn the_rows_of_omega_two_end_at_tau() {
        let mut assembly = SparseAssembly::new(2);
        assembly.add(0, 0, 1.0);
        assembly.add(1, 1, 1.0);
        let matrix = StoredMatrix::from_rows(&assembly.rows);
        let tau = SPARSE_BACKWARD_ERROR_FACTOR * 2.0 * UNIT_ROUNDOFF;
        let (_, _, second) = matrix.residual_and_scale(&[tau, 1.0], &[0.0, 1.0]);
        assert_eq!(second, vec![true, false]);
        let above = f64::from_bits(tau.to_bits() + 1);
        let (_, denominator, second) = matrix.residual_and_scale(&[above, 1.0], &[0.0, 1.0]);
        assert_eq!(second, vec![false, false]);
        assert_eq!(denominator, vec![above, 2.0]);
    }

    #[test]
    fn an_empty_system_converges() {
        let (x, record) = SparseAssembly::new(0).solve_direct(&[], "test", "1");
        assert!(x.is_empty());
        assert_eq!(record.stop_reason, StopReason::Converged);
        assert_eq!(record.reciprocal_condition_estimate, None);
    }

    #[test]
    fn records_without_direct_fields_serialize_as_before() {
        let record = Convergence::new("stage", "jacobi_preconditioned_conjugate_gradient", "W");
        let json = serde_json::to_string(&record).expect("serializable");
        for key in [
            "pivot_breakdown_row",
            "reciprocal_condition_estimate",
            "componentwise_backward_error",
        ] {
            assert!(!json.contains(key), "{json}");
        }
    }

    /// Review finding of 3 December 2026: `(i + 1) * (i + 1)` in `usize` overflowed on wasm32
    /// from `i + 1 = 65 536` (a panic in debug, wrapped values in release). The start vector must
    /// equal the exact 64-bit square rounded once, on every target.
    #[test]
    fn the_singularity_start_vector_has_no_integer_overflow() {
        const PHI: f64 = 1.618_033_988_749_895;
        let w = singularity_start_vector(70_001);
        for i in [0_usize, 1, 65_534, 65_535, 65_536, 70_000] {
            let k = (i as u64 + 1) * (i as u64 + 1);
            let t = k as f64 * PHI;
            assert_eq!(w[i].to_bits(), (t - t.floor() - 0.5).to_bits(), "i = {i}");
        }
    }

    /// Review of 3 December 2026: with `τᵢ` formed as `1000 n u (‖Aᵢ‖∞ ‖x‖∞ + |bᵢ|)`, row 0
    /// of this system overflowed `‖A₀‖∞ ‖x‖∞ = 3·10³¹⁰` and kept `ω₁` with the denominator
    /// 2.5·10⁻³⁰⁷, which raised the DGET07 limit to about 8 and accepted the wrong answer
    /// `(0, 1.5, 3·10¹⁰)`. The exact τ₀ ≈ 10²⁹⁸ is finite, so the row is a row of `ω₂`; its
    /// overflowing denominator is `f64::MAX`, and the limit stays at the level of u.
    #[test]
    fn an_overflowing_row_norm_does_not_relax_the_limit() {
        let mut assembly = SparseAssembly::new(3);
        for (row, column, value) in [(0, 0, 1e300), (0, 1, 1e-307), (1, 1, 1.0), (2, 2, 1.0)] {
            assembly.add(row, column, value);
        }
        let matrix = StoredMatrix::from_rows(&assembly.rows);
        let b = [1e-307, 1.0, 1e10];
        let (residual, scale, second) = matrix.residual_and_scale(&[0.0, 1.5, 3e10], &b);
        assert!(second[0]);
        assert_eq!(scale[0], f64::MAX);
        let limit = backward_error_limit(&matrix, &scale);
        assert!(limit < 1e-13, "{limit}");
        assert!(componentwise_backward_error(&matrix, &residual, &scale) > limit);
    }
}
