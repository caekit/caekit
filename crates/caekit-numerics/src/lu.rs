//! The direct solve of nonsymmetric systems: a left-looking sparse LU with threshold partial
//! pivoting by rows, refinement, a condition estimate, a singularity test and the acceptance of
//! the answer on the original system.

use core::cmp::Ordering;

use crate::direct::{
    ACCEPTANCE_THRESHOLD, FactorizationError, MAX_REFINEMENT_STEPS, RefinedSolution, StoredMatrix,
    UNIT_ROUNDOFF, backward_error_limit, breakdown, condition_is_acceptable,
    estimate_inverse_norm_one, normwise_ratios, omega_two, refine_with, singularity_start_vector,
};
use crate::ordering::{InvalidStructure, Permutation, SymmetricPattern};
use crate::{Convergence, SparseAssembly, StopReason, approximate_minimum_degree, norm};

/// The pivot threshold τ = 2⁻³: the original diagonal entry of a column is kept as its pivot
/// when its magnitude is at least τ times the largest candidate, otherwise the largest candidate
/// is taken. Each elimination step can then multiply an entry by at most `1 + 1/τ = 9`, against
/// 2 for strict partial pivoting (τ = 1); a smaller τ keeps more diagonal pivots, which keeps the
/// fill of the fill-reducing order. The value was chosen from a design study whose measurements
/// used another solver; docs/conformance.md, section 3e, records what CAEKit's own LU measures.
pub const PIVOT_THRESHOLD: f64 = 0.125;

/// The number of inverse iteration steps of the singularity test of
/// [`SparseAssembly::solve_lu`].
pub const LU_SINGULARITY_ITERATIONS: usize = 8;

/// The refusal band of the singularity test of [`SparseAssembly::solve_lu`]: the stage is refused
/// when the estimated smallest singular value of the computed factors is at most this many times
/// the backward-error bound β of the factorization. The factor 2 is a margin over β for the
/// rounding of the solves inside the inverse iteration, which is not bounded: it was chosen, not
/// derived, and docs/conformance.md, section 3e, measures it at the boundary.
pub const LU_SINGULARITY_BAND: f64 = 2.0;

const NONE: usize = usize::MAX;

/// The exponent e of a positive finite `value`, with `2^e ≤ value < 2^(e+1)`, from its bits.
fn binary_exponent(value: f64) -> i32 {
    let bits = value.to_bits();
    let biased = ((bits >> 52) & 0x7ff) as i32;
    if biased == 0 {
        // Subnormal: value = fraction · 2⁻¹⁰⁷⁴, and the leading bit of the fraction is bit
        // 63 − leading_zeros.
        let fraction = bits & ((1 << 52) - 1);
        63 - fraction.leading_zeros() as i32 - 1074
    } else {
        biased - 1023
    }
}

/// `2^e` for `e` in the normal range `−1022..=1023`.
fn power_of_two(e: i32) -> f64 {
    f64::from_bits(((1023 + e) as u64) << 52)
}

/// The scale `2^s` that brings a positive finite `largest` into `[1, 2)`, with `s` clamped to
/// the normal range so that the scale itself is a normal number.
fn scale_for(largest: f64) -> f64 {
    power_of_two((-binary_exponent(largest)).clamp(-1022, 1022))
}

/// `value · 2^exponent`, applied in steps of at most `2^±1022` that all move the magnitude in
/// the same direction, so that every intermediate lies between `value` and the exact result. The
/// result is therefore exact whenever the exact value `value · 2^exponent` is a normal number,
/// whatever the range of the two scales that make up `exponent`. An exact value below the normal
/// range is rounded, possibly up to `2⁻¹⁰²²`, with an absolute error below `2⁻¹⁰⁷⁴`: each step
/// rounds by at most `2⁻¹⁰⁷⁵` and halves, at least, the error of the steps before it.
fn scale_by_power_of_two(mut value: f64, mut exponent: i32) -> f64 {
    while exponent != 0 {
        let step = exponent.clamp(-1022, 1022);
        value *= power_of_two(step);
        exponent -= step;
    }
    value
}

/// The factorization `P Â Q = L U` of the equilibrated matrix `Â = R A C`, with `L` unit lower
/// triangular, `U` upper triangular, both stored by columns in the elimination order.
///
/// - `R` and `C` are diagonal powers of two (in the manner of LAPACK DGEEQUB): each row of `A` is
///   scaled so that its largest entry lies in `[1, 2)`, then each column of the result, with
///   the exponents clamped to `±1022` so that both scales are normal numbers. Each entry is
///   multiplied by its single power `2^(eᵣ + e_c)` in steps of one direction, which is exact
///   while the entry stays a normal number; an entry of `Â` below the normal range is rounded
///   with an absolute error below `2⁻¹⁰⁷⁴`. No entry overflows: the scaled row maxima are below
///   4, and each column's scale brings the largest of them below 2.
/// - `Q` is the column order, given by the caller ([`SparseAssembly::lu_column_order`]).
/// - `P` is the row order chosen by threshold partial pivoting with [`PIVOT_THRESHOLD`]: the
///   original diagonal entry of a column is its pivot when its magnitude is at least τ times the
///   largest candidate; otherwise the largest candidate is, the one of the smallest original row
///   on a tie.
///
/// The factorization is left-looking (Gilbert and Peierls 1988, cited in docs/provenance.md):
/// column k of `L` and `U` is the solution of a sparse triangular system with the columns
/// before it, whose pattern is the set of rows reachable from column k of `Â` through them,
/// found by a depth-first search with an explicit stack. Every traversal order is fixed by
/// integer indices, so the factors are bitwise identical on every platform. The pattern of the
/// factors depends on the values through the pivot sequence, and keeps exact zeros.
#[derive(Debug, Clone, PartialEq)]
pub struct LuFactorization {
    row_scale: Vec<f64>,
    column_scale: Vec<f64>,
    column_order: Permutation,
    row_order: Permutation,
    l_offsets: Vec<usize>,
    l_rows: Vec<usize>,
    l_values: Vec<f64>,
    u_offsets: Vec<usize>,
    u_rows: Vec<usize>,
    u_values: Vec<f64>,
    u_diagonal: Vec<f64>,
    /// The largest absolute entry of each column of `Â`, in the elimination order.
    column_max: Vec<f64>,
}

/// The equilibrated matrix by columns: for column j, its rows ascending and values.
struct Equilibrated {
    row_scale: Vec<f64>,
    column_scale: Vec<f64>,
    offsets: Vec<usize>,
    rows: Vec<usize>,
    values: Vec<f64>,
}

impl Equilibrated {
    fn new(matrix: &StoredMatrix) -> Self {
        let n = matrix.size();
        let mut row_scale = vec![1.0; n];
        for (row, scale) in row_scale.iter_mut().enumerate() {
            let largest = matrix
                .row(row)
                .fold(0.0_f64, |largest, (_, value)| largest.max(value.abs()));
            if largest > 0.0 {
                *scale = scale_for(largest);
            }
        }
        let mut column_max = vec![0.0_f64; n];
        for (row, &scale) in row_scale.iter().enumerate() {
            for (column, value) in matrix.row(row) {
                column_max[column] = column_max[column].max((scale * value).abs());
            }
        }
        // The column maxima only choose the powers of two; their own rounding, below the normal
        // range, changes no entry of Â beyond what `scale_by_power_of_two` states.
        let column_scale: Vec<f64> = column_max
            .iter()
            .map(|&largest| {
                if largest > 0.0 {
                    scale_for(largest)
                } else {
                    1.0
                }
            })
            .collect();
        let row_exponent: Vec<i32> = row_scale.iter().map(|&r| binary_exponent(r)).collect();
        let column_exponent: Vec<i32> = column_scale.iter().map(|&c| binary_exponent(c)).collect();
        // Columns: count, then fill in ascending row order.
        let mut counts = vec![0_usize; n];
        for row in 0..n {
            for (column, _) in matrix.row(row) {
                counts[column] += 1;
            }
        }
        let mut offsets = Vec::with_capacity(n + 1);
        offsets.push(0);
        for count in &counts {
            offsets.push(offsets.last().copied().unwrap_or(0) + count);
        }
        let entries = offsets[n];
        let mut rows = vec![0; entries];
        let mut values = vec![0.0; entries];
        let mut next = offsets[..n].to_vec();
        for (row, &exponent) in row_exponent.iter().enumerate() {
            for (column, value) in matrix.row(row) {
                let p = next[column];
                rows[p] = row;
                values[p] = scale_by_power_of_two(value, exponent + column_exponent[column]);
                next[column] += 1;
            }
        }
        Self {
            row_scale,
            column_scale,
            offsets,
            rows,
            values,
        }
    }

    fn column(&self, column: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        let range = self.offsets[column]..self.offsets[column + 1];
        self.rows[range.clone()]
            .iter()
            .copied()
            .zip(self.values[range].iter().copied())
    }
}

/// The pattern of `AᵀA`: columns j and l of `A` are adjacent when a row of `A` stores an entry in
/// both. Built one column at a time with a marker array, so no list of repeated pairs is formed.
fn normal_equations_pattern(matrix: &StoredMatrix) -> SymmetricPattern {
    let n = matrix.size();
    let mut column_rows: Vec<Vec<usize>> = vec![Vec::new(); n];
    for row in 0..n {
        for (column, _) in matrix.row(row) {
            column_rows[column].push(row);
        }
    }
    let mut mark = vec![NONE; n];
    let mut lists = Vec::with_capacity(n);
    for (j, rows) in column_rows.iter().enumerate() {
        let mut list = Vec::new();
        mark[j] = j;
        for &row in rows {
            for (column, _) in matrix.row(row) {
                if mark[column] != j {
                    mark[column] = j;
                    list.push(column);
                }
            }
        }
        list.sort_unstable();
        lists.push(list);
    }
    SymmetricPattern::from_adjacency(lists)
}

impl SparseAssembly {
    /// The column order of [`SparseAssembly::solve_lu`]: the approximate minimum degree order of
    /// the pattern of `AᵀA`, which bounds the fill of an LU with row pivoting independently of
    /// the pivots chosen (George and Ng 1985, cited in docs/provenance.md). It depends on the
    /// stored positions only, so a sequence of systems with the same pattern, such as the Newton
    /// steps of one nonlinear solve, can compute it once and pass it to
    /// [`SparseAssembly::solve_lu_ordered`].
    ///
    /// # Errors
    ///
    /// [`InvalidStructure::InvalidAssembly`] when an earlier `add` named an index out of range.
    pub fn lu_column_order(&self) -> Result<Permutation, InvalidStructure> {
        if self.invalid {
            return Err(InvalidStructure::InvalidAssembly);
        }
        let matrix = StoredMatrix::from_rows(&self.rows);
        Ok(approximate_minimum_degree(&normal_equations_pattern(
            &matrix,
        )))
    }
}

impl LuFactorization {
    /// Factors the matrix of `assembly` with the columns in the order `column_order`.
    ///
    /// # Errors
    ///
    /// [`FactorizationError::Structure`] for an invalid assembly or a column order of another
    /// size, [`FactorizationError::NotFinite`] for a stored entry that is NaN or infinite,
    /// [`FactorizationError::ColumnBreakdown`] for a column without a nonzero pivot candidate and
    /// [`FactorizationError::Growth`] for a column that grows to a value that is not finite.
    pub fn factor(
        assembly: &SparseAssembly,
        column_order: Permutation,
    ) -> Result<Self, FactorizationError> {
        if assembly.invalid {
            return Err(FactorizationError::Structure(
                InvalidStructure::InvalidAssembly,
            ));
        }
        let n = assembly.rows.len();
        if column_order.size() != n {
            return Err(FactorizationError::Structure(
                InvalidStructure::SizeMismatch {
                    pattern: n,
                    permutation: column_order.size(),
                },
            ));
        }
        if assembly
            .rows
            .iter()
            .any(|row| row.values().any(|value| !value.is_finite()))
        {
            return Err(FactorizationError::NotFinite);
        }
        let matrix = StoredMatrix::from_rows(&assembly.rows);
        numeric(&Equilibrated::new(&matrix), column_order)
    }

    /// The column order `Q`: position k of the elimination is column `new_to_old()[k]`.
    pub fn column_order(&self) -> &Permutation {
        &self.column_order
    }

    /// The row order `P`: the pivot of position k is row `new_to_old()[k]` of the matrix.
    pub fn row_order(&self) -> &Permutation {
        &self.row_order
    }

    /// The row scale `R`, a power of two per row, and the column scale `C`, per column, of
    /// `Â = R A C`, in the numbering of the matrix.
    pub fn equilibration(&self) -> (&[f64], &[f64]) {
        (&self.row_scale, &self.column_scale)
    }

    /// The rows, as positions in the elimination order, and values of column `position` of `L`
    /// below its unit diagonal, listed in ascending order of their original rows; `None` beyond
    /// the size.
    pub fn lower_column(&self, position: usize) -> Option<(&[usize], &[f64])> {
        let start = *self.l_offsets.get(position)?;
        let end = *self.l_offsets.get(position + 1)?;
        Some((&self.l_rows[start..end], &self.l_values[start..end]))
    }

    /// The rows (positions) and values of column `position` of `U` above its diagonal; `None`
    /// beyond the size.
    pub fn upper_column(&self, position: usize) -> Option<(&[usize], &[f64])> {
        let start = *self.u_offsets.get(position)?;
        let end = *self.u_offsets.get(position + 1)?;
        Some((&self.u_rows[start..end], &self.u_values[start..end]))
    }

    /// The diagonal of `U`, the pivots, in the elimination order; every entry is nonzero.
    pub fn upper_diagonal(&self) -> &[f64] {
        &self.u_diagonal
    }

    /// The reciprocal pivot growth of LAPACK DGESVX, `minⱼ maxᵢ|(P Â Q)ᵢⱼ| / maxᵢ|Uᵢⱼ|`, on the
    /// equilibrated matrix: below 1 when elimination grew entries. It explains an inaccurate
    /// factor; the solve does not gate on it. 1 for an empty matrix.
    pub fn reciprocal_pivot_growth(&self) -> f64 {
        (0..self.u_diagonal.len()).fold(1.0_f64, |smallest, k| {
            let (_, values) = self.upper_column(k).expect("k < n");
            let u_max = values
                .iter()
                .fold(self.u_diagonal[k].abs(), |m, v| m.max(v.abs()));
            smallest.min(self.column_max[k] / u_max)
        })
    }

    /// Solves `L U w = c` in the elimination numbering, in place.
    fn solve_positions(&self, w: &mut [f64]) {
        let n = w.len();
        for k in 0..n {
            let wk = w[k];
            for p in self.l_offsets[k]..self.l_offsets[k + 1] {
                w[self.l_rows[p]] -= self.l_values[p] * wk;
            }
        }
        for k in (0..n).rev() {
            w[k] /= self.u_diagonal[k];
            let wk = w[k];
            for p in self.u_offsets[k]..self.u_offsets[k + 1] {
                w[self.u_rows[p]] -= self.u_values[p] * wk;
            }
        }
    }

    /// Solves `(L U)ᵀ w = s` in the elimination numbering, in place.
    fn solve_positions_transpose(&self, w: &mut [f64]) {
        let n = w.len();
        for k in 0..n {
            let mut wk = w[k];
            for p in self.u_offsets[k]..self.u_offsets[k + 1] {
                wk -= self.u_values[p] * w[self.u_rows[p]];
            }
            w[k] = wk / self.u_diagonal[k];
        }
        for k in (0..n).rev() {
            let mut wk = w[k];
            for p in self.l_offsets[k]..self.l_offsets[k + 1] {
                wk -= self.l_values[p] * w[self.l_rows[p]];
            }
            w[k] = wk;
        }
    }

    /// Solves `Â y = c` in the numbering of the matrix.
    fn solve_equilibrated(&self, c: &[f64]) -> Vec<f64> {
        let mut w: Vec<f64> = self.row_order.new_to_old().iter().map(|&r| c[r]).collect();
        self.solve_positions(&mut w);
        let mut y = vec![0.0; w.len()];
        for (k, &column) in self.column_order.new_to_old().iter().enumerate() {
            y[column] = w[k];
        }
        y
    }

    /// Solves `Âᵀ v = e` in the numbering of the matrix.
    fn solve_equilibrated_transpose(&self, e: &[f64]) -> Vec<f64> {
        let mut w: Vec<f64> = self
            .column_order
            .new_to_old()
            .iter()
            .map(|&c| e[c])
            .collect();
        self.solve_positions_transpose(&mut w);
        let mut v = vec![0.0; w.len()];
        for (k, &row) in self.row_order.new_to_old().iter().enumerate() {
            v[row] = w[k];
        }
        v
    }

    /// Solves `A x = b`: `x = C Â⁻¹ R b`. `None` when `rhs` does not have one entry per row.
    pub fn solve(&self, rhs: &[f64]) -> Option<Vec<f64>> {
        if rhs.len() != self.u_diagonal.len() {
            return None;
        }
        let c: Vec<f64> = rhs
            .iter()
            .zip(&self.row_scale)
            .map(|(b, r)| b * r)
            .collect();
        let mut x = self.solve_equilibrated(&c);
        for (x, s) in x.iter_mut().zip(&self.column_scale) {
            *x *= s;
        }
        Some(x)
    }

    /// Solves `Aᵀ y = d`: `y = R Â⁻ᵀ C d`. `None` when `rhs` does not have one entry per row.
    pub fn solve_transpose(&self, rhs: &[f64]) -> Option<Vec<f64>> {
        if rhs.len() != self.u_diagonal.len() {
            return None;
        }
        let e: Vec<f64> = rhs
            .iter()
            .zip(&self.column_scale)
            .map(|(d, s)| d * s)
            .collect();
        let mut y = self.solve_equilibrated_transpose(&e);
        for (y, r) in y.iter_mut().zip(&self.row_scale) {
            *y *= r;
        }
        Some(y)
    }

    /// Solves `A x = b` and refines the answer against every stored entry of `assembly` by the
    /// rule of LAPACK DGERFS, as [`crate::LdltFactorization::solve_refined`] does. `None` when
    /// `rhs` or `assembly` is of another size.
    pub fn solve_refined(&self, assembly: &SparseAssembly, rhs: &[f64]) -> Option<RefinedSolution> {
        if assembly.rows.len() != self.u_diagonal.len() {
            return None;
        }
        let matrix = StoredMatrix::from_rows(&assembly.rows);
        refine_with(
            &matrix,
            rhs,
            &|v| self.solve(v),
            MAX_REFINEMENT_STEPS,
            false,
        )
    }

    /// The bound β of the backward error of the factorization in the 2-norm: the computed
    /// factors are exact for `P Â Q + E` with `|E| ≤ γₘ |L| |U|`, `γₘ = m u / (1 − m u)`, where m
    /// is the largest number of entries in a row of `L` with its unit diagonal, which bounds the
    /// number of products in each entry of `L U` (Higham 2002, theorem 9.3, for the inner
    /// products of a sparse factorization). Then
    /// `‖E‖₂ ≤ √(‖E‖₁ ‖E‖∞) ≤ γₘ √(‖|L||U|‖₁ ‖|L||U|‖∞) = β`.
    pub fn backward_error_bound(&self) -> f64 {
        let n = self.u_diagonal.len();
        let mut row_entries = vec![1_usize; n];
        for &row in &self.l_rows {
            row_entries[row] += 1;
        }
        let m = row_entries.iter().copied().max().unwrap_or(1) as f64;
        let gamma = m * UNIT_ROUNDOFF / (1.0 - m * UNIT_ROUNDOFF);
        // ‖|L||U|‖₁ = max over columns of 1ᵀ|L||U|; ‖|L||U|‖∞ = max over rows of |L||U| 1.
        let mut l_column_sums = vec![1.0_f64; n];
        for (k, sum) in l_column_sums.iter_mut().enumerate() {
            let column = &self.l_values[self.l_offsets[k]..self.l_offsets[k + 1]];
            *sum = column.iter().fold(*sum, |sum, value| sum + value.abs());
        }
        let mut norm_one = 0.0_f64;
        let mut u_row_sums: Vec<f64> = self.u_diagonal.iter().map(|d| d.abs()).collect();
        for k in 0..n {
            let mut sum = l_column_sums[k] * self.u_diagonal[k].abs();
            for p in self.u_offsets[k]..self.u_offsets[k + 1] {
                sum += l_column_sums[self.u_rows[p]] * self.u_values[p].abs();
                u_row_sums[self.u_rows[p]] += self.u_values[p].abs();
            }
            norm_one = norm_one.max(sum);
        }
        let mut lu_row_sums = u_row_sums.clone();
        for (k, &u_row_sum) in u_row_sums.iter().enumerate() {
            for p in self.l_offsets[k]..self.l_offsets[k + 1] {
                lu_row_sums[self.l_rows[p]] += self.l_values[p].abs() * u_row_sum;
            }
        }
        let norm_inf = lu_row_sums.into_iter().fold(0.0_f64, f64::max);
        gamma * (norm_one * norm_inf).sqrt()
    }

    /// An upper bound σ̂ of the smallest singular value of the computed factors `L U`, from
    /// [`LU_SINGULARITY_ITERATIONS`] steps of inverse iteration `w ← (LU)⁻ᵀ (LU)⁻¹ w / ‖·‖₂` from
    /// the fixed vector `frac((i + 1)² φ) − 1/2`. With solves in exact arithmetic, the growth g of
    /// the last step is at most `‖(LU)⁻¹‖₂²`, so `σ̂ = 1/√g ≥ σ_min(L U)`, and σ̂ approaches
    /// `σ_min` as the iteration converges, at the squared ratio of the two smallest singular
    /// values per step. The computed solves are rounded, so the computed σ̂ can fall below
    /// `σ_min(L U)` by an amount this bound does not cover, and that 8 steps have converged is not
    /// proven; docs/conformance.md, section 3e, measures both. +∞ for an empty matrix.
    pub fn smallest_singular_value_estimate(&self) -> f64 {
        let n = self.u_diagonal.len();
        if n == 0 {
            return f64::INFINITY;
        }
        let mut w = singularity_start_vector(n);
        let mut growth = 0.0;
        for _ in 0..LU_SINGULARITY_ITERATIONS {
            let w_norm = norm(&w);
            let mut y = w.clone();
            self.solve_positions(&mut y);
            self.solve_positions_transpose(&mut y);
            let y_norm = norm(&y);
            growth = y_norm / w_norm;
            if !(growth.is_finite() && y_norm > 0.0) {
                return 0.0;
            }
            w = y.into_iter().map(|value| value / y_norm).collect();
        }
        1.0 / growth.sqrt()
    }
}

/// Left-looking numeric factorization with threshold partial pivoting.
fn numeric(
    matrix: &Equilibrated,
    column_order: Permutation,
) -> Result<LuFactorization, FactorizationError> {
    let n = matrix.offsets.len() - 1;
    let mut pivot_of_row = vec![NONE; n];
    let mut row_of_pivot = Vec::with_capacity(n);
    let mut l_offsets = Vec::with_capacity(n + 1);
    l_offsets.push(0);
    let mut l_rows: Vec<usize> = Vec::with_capacity(matrix.rows.len());
    let mut l_values: Vec<f64> = Vec::with_capacity(matrix.rows.len());
    let mut u_offsets = Vec::with_capacity(n + 1);
    u_offsets.push(0);
    let mut u_rows: Vec<usize> = Vec::with_capacity(matrix.rows.len());
    let mut u_values: Vec<f64> = Vec::with_capacity(matrix.rows.len());
    let mut u_diagonal = Vec::with_capacity(n);
    let mut column_max = Vec::with_capacity(n);

    let mut x = vec![0.0; n];
    let mut visited = vec![NONE; n];
    let mut postorder: Vec<usize> = Vec::new();
    let mut stack: Vec<(usize, usize)> = Vec::new();
    let mut candidates: Vec<usize> = Vec::new();

    for k in 0..n {
        let column = column_order.new_to_old()[k];
        postorder.clear();
        let mut largest_entry = 0.0_f64;
        // Scatter and search, from the rows of the column in ascending order.
        for (row, value) in matrix.column(column) {
            x[row] = value;
            largest_entry = largest_entry.max(value.abs());
            if visited[row] == k {
                continue;
            }
            visited[row] = k;
            stack.push((row, 0));
            while let Some(top) = stack.last_mut() {
                let (node, next) = *top;
                let position = pivot_of_row[node];
                if position != NONE {
                    let start = l_offsets[position];
                    let end = l_offsets[position + 1];
                    if start + next < end {
                        top.1 += 1;
                        let child = l_rows[start + next];
                        if visited[child] != k {
                            visited[child] = k;
                            stack.push((child, 0));
                        }
                        continue;
                    }
                }
                stack.pop();
                postorder.push(node);
            }
        }
        column_max.push(largest_entry);
        // Sparse triangular solve in reverse postorder, a topological order of the search.
        let u_start = u_rows.len();
        for &node in postorder.iter().rev() {
            let position = pivot_of_row[node];
            if position == NONE {
                continue;
            }
            let value = x[node];
            u_rows.push(position);
            u_values.push(value);
            for p in l_offsets[position]..l_offsets[position + 1] {
                x[l_rows[p]] -= l_values[p] * value;
            }
        }
        // Candidates: the unpivoted rows of the reach, ascending.
        candidates.clear();
        candidates.extend(
            postorder
                .iter()
                .copied()
                .filter(|&row| pivot_of_row[row] == NONE),
        );
        candidates.sort_unstable();
        if postorder.iter().any(|&row| !x[row].is_finite())
            || u_values[u_start..].iter().any(|v| !v.is_finite())
        {
            return Err(FactorizationError::Growth {
                position: k,
                column,
            });
        }
        let largest = candidates
            .iter()
            .fold(0.0_f64, |largest, &row| largest.max(x[row].abs()));
        if largest == 0.0 {
            return Err(FactorizationError::ColumnBreakdown {
                position: k,
                column,
            });
        }
        let diagonal_kept = candidates.binary_search(&column).is_ok()
            && x[column].abs() >= PIVOT_THRESHOLD * largest;
        let pivot_row = if diagonal_kept {
            column
        } else {
            *candidates
                .iter()
                .find(|&&row| x[row].abs() == largest)
                .expect("the largest magnitude belongs to a candidate")
        };
        let pivot = x[pivot_row];
        for &row in &candidates {
            if row != pivot_row {
                l_rows.push(row);
                l_values.push(x[row] / pivot);
            }
        }
        for &row in &postorder {
            x[row] = 0.0;
        }
        pivot_of_row[pivot_row] = k;
        row_of_pivot.push(pivot_row);
        u_diagonal.push(pivot);
        l_offsets.push(l_rows.len());
        u_offsets.push(u_rows.len());
    }
    // L was stored with the original rows; every one of them was pivoted later.
    for row in &mut l_rows {
        *row = pivot_of_row[*row];
    }
    Ok(LuFactorization {
        row_scale: matrix.row_scale.clone(),
        column_scale: matrix.column_scale.clone(),
        column_order,
        row_order: Permutation::from_new_to_old(row_of_pivot)
            .expect("every row is pivoted once, as every column found a pivot"),
        l_offsets,
        l_rows,
        l_values,
        u_offsets,
        u_rows,
        u_values,
        u_diagonal,
        column_max,
    })
}

impl SparseAssembly {
    /// Solves `A x = b` for a square, possibly nonsymmetric `A` by sparse LU with threshold
    /// partial pivoting ([`LuFactorization`]) in the column order of
    /// [`SparseAssembly::lu_column_order`], with refinement.
    ///
    /// The stage is accepted, with [`StopReason::Converged`], only when all of these hold, in
    /// this order, the first failure giving the diagnostic:
    ///
    /// 1. every column has a nonzero pivot and every value stays finite;
    /// 2. the sparse backward error of the returned iterate, after refinement against `A` by the
    ///    rule of LAPACK DGERFS, is below its limit, and the residual is at most its threshold,
    ///    as for [`SparseAssembly::solve_direct`];
    /// 3. the normwise ratios C1 and C2 are below [`ACCEPTANCE_THRESHOLD`];
    /// 4. the singularity test: the estimate σ̂ of the smallest singular value of the computed
    ///    factors ([`LuFactorization::smallest_singular_value_estimate`]) exceeds
    ///    [`LU_SINGULARITY_BAND`] times the backward-error bound β of the factorization
    ///    ([`LuFactorization::backward_error_bound`]). If `A` is singular, `σ_min(L U) ≤ β`, so a
    ///    converged estimate refuses it, even with a consistent `b`; if the smallest singular
    ///    value of `Â` exceeds `3β`, `σ̂ ≥ σ_min(L U) > 2β` with solves in exact arithmetic, and
    ///    it is not refused. Between the two the matrix may be refused. Neither the rounding of
    ///    the solves nor the convergence of the inverse iteration after
    ///    [`LU_SINGULARITY_ITERATIONS`] steps is bounded; both are measured, not proven, in
    ///    docs/conformance.md, section 3e. It decides for a singular system
    ///    with a consistent `b`, whose answer passes 2 and 3 with an arbitrary component in the
    ///    null space; an inconsistent one fails 2 first;
    /// 5. the estimated reciprocal condition number of `Â = R A C` in the 1-norm, from solves
    ///    with `Â` and `Âᵀ`, is at least [`UNIT_ROUNDOFF`] (decision 4 of docs/conformance.md).
    ///
    /// Otherwise the stage stops with [`StopReason::NumericalBreakdown`], a diagnostic and a
    /// vector of zeros. A column without a nonzero pivot candidate sets `pivot_breakdown_column`
    /// to its index in the numbering of the system. A completed factorization sets
    /// `reciprocal_pivot_growth`, report-only.
    pub fn solve_lu(
        self,
        rhs: &[f64],
        stage: &str,
        residual_unit: &str,
    ) -> (Vec<f64>, Convergence) {
        let order = match self.lu_column_order() {
            Ok(order) => order,
            Err(_) => Permutation::identity(self.rows.len()),
        };
        self.solve_lu_ordered(rhs, order, stage, residual_unit)
    }

    /// [`SparseAssembly::solve_lu`] with a given column order, such as one computed once for a
    /// sequence of systems with the same pattern. With [`Permutation::identity`], a column
    /// without a pivot is the first column that is linearly dependent on the columns before it,
    /// which the conformance suite checks (C8).
    pub fn solve_lu_ordered(
        self,
        rhs: &[f64],
        column_order: Permutation,
        stage: &str,
        residual_unit: &str,
    ) -> (Vec<f64>, Convergence) {
        let n = self.rows.len();
        let mut record = Convergence::new(stage, "left_looking_threshold_lu", residual_unit);
        let refused = vec![0.0; n];
        if rhs.len() != n {
            let diagnostic = format!("the right-hand side has {} entries, not {n}", rhs.len());
            return (refused, breakdown(record, diagnostic));
        }
        if !rhs.iter().all(|value| value.is_finite()) {
            let diagnostic = "a right-hand side entry is not finite".to_owned();
            return (refused, breakdown(record, diagnostic));
        }
        let factor = match LuFactorization::factor(&self, column_order) {
            Ok(factor) => factor,
            Err(error) => {
                if let FactorizationError::ColumnBreakdown { column, .. } = error {
                    record.pivot_breakdown_column = Some(column);
                }
                return (refused, breakdown(record, error.to_string()));
            }
        };
        let growth = factor.reciprocal_pivot_growth();
        record.reciprocal_pivot_growth = Some(growth).filter(|g| g.is_finite());

        // 2. Refinement and acceptance on the original system.
        let matrix = StoredMatrix::from_rows(&self.rows);
        let solution = refine_with(
            &matrix,
            rhs,
            &|v| factor.solve(v),
            MAX_REFINEMENT_STEPS,
            false,
        )
        .expect("the right-hand side and the matrix have one entry per row");
        let (residual, magnitude, second) = matrix.residual_and_scale(&solution.x, rhs);
        let omega = solution.backward_errors[solution.returned];
        let limit = backward_error_limit(&matrix, &magnitude);
        let threshold_terms: Vec<f64> = magnitude.iter().map(|m| limit * m).collect();
        let threshold = norm(&threshold_terms);
        let true_residual = norm(&residual);
        record.iterations = solution.backward_errors.len() - 1;
        record.residual_l2_history = solution.residual_l2.clone();
        record.residual_threshold = threshold.is_finite().then_some(threshold);
        record.final_true_residual_l2 = true_residual.is_finite().then_some(true_residual);
        record.componentwise_backward_error = Some(omega).filter(|omega| omega.is_finite());
        record.backward_error_omega2 =
            Some(omega_two(&residual, &magnitude, &second)).filter(|omega| omega.is_finite());
        if !(omega < limit && threshold.is_finite() && true_residual <= threshold) {
            let diagnostic = format!(
                "the componentwise backward error {omega:e} is not below {limit:e}, or the \
                 residual is above its threshold; the answer is not accurate to working precision"
            );
            return (refused, breakdown(record, diagnostic));
        }
        // 3. Normwise ratios.
        let [residual_ratio, backward_ratio] =
            normwise_ratios(&matrix, &solution.x, rhs, &residual);
        if !(residual_ratio < ACCEPTANCE_THRESHOLD && backward_ratio < ACCEPTANCE_THRESHOLD) {
            let diagnostic = format!(
                "the normwise residual ratio {residual_ratio:e} or backward error ratio \
                 {backward_ratio:e} is not below {ACCEPTANCE_THRESHOLD}"
            );
            return (refused, breakdown(record, diagnostic));
        }
        // 4. Singularity.
        let beta = factor.backward_error_bound();
        let sigma = factor.smallest_singular_value_estimate();
        // A NaN estimate is refused as well, hence no `<=`.
        if n > 0 && sigma.partial_cmp(&(LU_SINGULARITY_BAND * beta)) != Some(Ordering::Greater) {
            let diagnostic = format!(
                "the estimated smallest singular value of the factors, {sigma:e}, is not above \
                 {LU_SINGULARITY_BAND} times their backward-error bound {beta:e}: the matrix is \
                 singular to working precision, for example with an undetermined pressure level"
            );
            return (refused, breakdown(record, diagnostic));
        }

        // 5. Condition of the equilibrated matrix.
        if n > 0 {
            let solve = |v: &[f64]| Some(factor.solve_equilibrated(v));
            let solve_transpose = |v: &[f64]| Some(factor.solve_equilibrated_transpose(v));
            let inverse_norm = estimate_inverse_norm_one(n, &solve, &solve_transpose)
                .expect("the equilibrated solves always return a vector");
            let (row_scale, column_scale) = factor.equilibration();
            let mut column_sums = vec![0.0_f64; n];
            for (row, entries) in self.rows.iter().enumerate() {
                for (&column, &value) in entries {
                    column_sums[column] += (row_scale[row] * value * column_scale[column]).abs();
                }
            }
            let norm_one = column_sums.into_iter().fold(0.0_f64, f64::max);
            let rcond = 1.0 / (norm_one * inverse_norm);
            record.reciprocal_condition_estimate = Some(rcond).filter(|r| r.is_finite());
            if !condition_is_acceptable(rcond) {
                let diagnostic = format!(
                    "the estimated reciprocal condition number {rcond:e} is below the unit \
                     roundoff {UNIT_ROUNDOFF:e}; the matrix is singular to working precision"
                );
                return (refused, breakdown(record, diagnostic));
            }
        }

        record.stop_reason = StopReason::Converged;
        (solution.x, record)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn assembly(n: usize, entries: &[(usize, usize, f64)]) -> SparseAssembly {
        let mut assembly = SparseAssembly::new(n);
        for &(row, column, value) in entries {
            assembly.add(row, column, value);
        }
        assembly
    }

    #[test]
    fn binary_exponents_cover_normal_and_subnormal_values() {
        assert_eq!(binary_exponent(1.0), 0);
        assert_eq!(binary_exponent(1.5), 0);
        assert_eq!(binary_exponent(2.0), 1);
        assert_eq!(binary_exponent(0.75), -1);
        assert_eq!(binary_exponent(f64::MIN_POSITIVE), -1022);
        assert_eq!(binary_exponent(f64::from_bits(1)), -1074);
        assert_eq!(binary_exponent(f64::from_bits(1 << 51)), -1023);
        assert_eq!(binary_exponent(f64::MAX), 1023);
        assert_eq!(scale_for(3.0), 0.5);
        assert_eq!(scale_for(0.25), 4.0);
    }

    /// `[[0, 1], [1, 0]]`: row pivoting is mandatory. In the natural column order, column 0 has
    /// the single candidate row 1, column 1 the single candidate row 0; L = I and U = I.
    #[test]
    fn a_zero_diagonal_is_pivoted_off() {
        let a = assembly(2, &[(0, 1, 1.0), (1, 0, 1.0)]);
        let factor = LuFactorization::factor(&a, Permutation::identity(2)).expect("nonsingular");
        assert_eq!(factor.row_order().new_to_old(), &[1, 0]);
        assert_eq!(factor.upper_diagonal(), &[1.0, 1.0]);
        assert_eq!(factor.lower_column(0), Some((&[][..], &[][..])));
        assert_eq!(factor.solve(&[2.0, 3.0]), Some(vec![3.0, 2.0]));
        assert_eq!(factor.solve_transpose(&[2.0, 3.0]), Some(vec![3.0, 2.0]));
    }

    /// `[[1, 2], [4, 3]]` in the natural order. Equilibration scales row 0 by 1/2 and row 1 by
    /// 1/4, giving `[[1/2, 1], [1, 3/4]]`, then column 0 by 1 and column 1 by 1. Column 0 has
    /// the candidates 1/2 (the diagonal) and 1; 1/2 ≥ τ · 1, so the diagonal is kept. Every
    /// intermediate is a dyadic rational of few bits, so both solves are exact.
    #[test]
    fn solves_and_transposed_solves_are_exact_on_a_small_matrix() {
        let a = assembly(2, &[(0, 0, 1.0), (0, 1, 2.0), (1, 0, 4.0), (1, 1, 3.0)]);
        let factor = LuFactorization::factor(&a, Permutation::identity(2)).expect("nonsingular");
        // A (1, 2) = (5, 10); Aᵀ (1, 2) = (9, 8).
        assert_eq!(factor.solve(&[5.0, 10.0]), Some(vec![1.0, 2.0]));
        assert_eq!(factor.solve_transpose(&[9.0, 8.0]), Some(vec![1.0, 2.0]));
        assert_eq!(factor.solve(&[1.0]), None);
    }

    /// The threshold: the diagonal is kept at exactly τ times the largest candidate and not
    /// just below it. Column 0 is `(d, 1)ᵀ`; with d = 1/8 the diagonal is kept, with the next
    /// smaller double the row 1 is the pivot. The rows are equilibrated first, so each row is
    /// built with its largest entry 1 to keep the values unchanged.
    #[test]
    fn the_pivot_threshold_includes_its_boundary() {
        for (d, pivot_row) in [(0.125, 0), (f64::from_bits(0.125_f64.to_bits() - 1), 1)] {
            let a = assembly(2, &[(0, 0, d), (0, 1, 1.0), (1, 0, 1.0), (1, 1, 1.0)]);
            let factor =
                LuFactorization::factor(&a, Permutation::identity(2)).expect("nonsingular");
            let (rows, _) = factor.equilibration();
            assert_eq!(rows, &[1.0, 1.0]);
            assert_eq!(factor.row_order().new_to_old()[0], pivot_row, "d = {d:e}");
        }
    }

    /// Ties go to the smallest original row: column 0 is `(0, 1, 1)ᵀ` with a zero diagonal, so
    /// rows 1 and 2 tie and row 1 is the pivot.
    #[test]
    fn a_tie_goes_to_the_smallest_row() {
        let a = assembly(
            3,
            &[
                (0, 0, 0.0),
                (0, 1, 1.0),
                (1, 0, 1.0),
                (1, 1, 1.0),
                (2, 0, 1.0),
                (2, 2, 1.0),
            ],
        );
        let factor = LuFactorization::factor(&a, Permutation::identity(3)).expect("nonsingular");
        assert_eq!(factor.row_order().new_to_old()[0], 1);
    }

    #[test]
    fn a_dependent_column_breaks_down_at_its_index() {
        // Column 2 = column 0 + column 1.
        let a = assembly(
            3,
            &[
                (0, 0, 1.0),
                (0, 2, 1.0),
                (1, 1, 1.0),
                (1, 2, 1.0),
                (2, 0, 1.0),
                (2, 1, 1.0),
                (2, 2, 2.0),
            ],
        );
        assert_eq!(
            LuFactorization::factor(&a, Permutation::identity(3)),
            Err(FactorizationError::ColumnBreakdown {
                position: 2,
                column: 2
            })
        );
        let (x, record) = a.solve_lu_ordered(&[1.0, 1.0, 2.0], Permutation::identity(3), "t", "1");
        assert_eq!(x, vec![0.0; 3]);
        assert_eq!(record.pivot_breakdown_column, Some(2));
        assert_eq!(record.stop_reason, StopReason::NumericalBreakdown);
    }

    #[test]
    fn a_nonsymmetric_system_is_solved_and_recorded() {
        // [[4, 1, 0], [2, 5, 1], [0, 3, 6]] (1, 2, 3) = (6, 15, 24).
        let a = assembly(
            3,
            &[
                (0, 0, 4.0),
                (0, 1, 1.0),
                (1, 0, 2.0),
                (1, 1, 5.0),
                (1, 2, 1.0),
                (2, 1, 3.0),
                (2, 2, 6.0),
            ],
        );
        let (x, record) = a.solve_lu(&[6.0, 15.0, 24.0], "test", "1");
        assert_eq!(record.stop_reason, StopReason::Converged, "{record:?}");
        assert_eq!(record.algorithm, "left_looking_threshold_lu");
        for (x, e) in x.iter().zip([1.0, 2.0, 3.0]) {
            assert!((x - e).abs() <= 4.0 * f64::EPSILON * e, "{x} {e}");
        }
        assert!(record.reciprocal_pivot_growth.is_some_and(|g| g > 0.0));
        assert!(record.reciprocal_condition_estimate.is_some());
        assert_eq!(record.pivot_breakdown_column, None);
    }

    /// `[[1, 1], [1, 1]]` scaled by `2^±40`: the second pivot is `1 − 1 = 0` exactly, a column
    /// breakdown, whatever the scale. Matrices whose last pivot is a rounding residue instead
    /// reach the singularity test, which the conformance suite checks.
    #[test]
    fn an_exactly_singular_matrix_breaks_down() {
        for s in [-40, 0, 40] {
            let v = power_of_two(s);
            let a = assembly(2, &[(0, 0, v), (0, 1, v), (1, 0, v), (1, 1, v)]);
            let (_, record) = a.solve_lu(&[v, v], "t", "1");
            assert_eq!(record.stop_reason, StopReason::NumericalBreakdown);
        }
    }

    #[test]
    fn an_empty_system_converges() {
        let (x, record) = SparseAssembly::new(0).solve_lu(&[], "t", "1");
        assert!(x.is_empty());
        assert_eq!(record.stop_reason, StopReason::Converged);
    }

    /// The pattern of AᵀA: A = [[1, 1, 0], [0, 1, 1], [0, 0, 1]] joins columns 0–1 (row 0) and
    /// 1–2 (row 1), not 0–2.
    #[test]
    fn the_normal_equations_pattern_joins_columns_sharing_a_row() {
        let a = assembly(
            3,
            &[
                (0, 0, 1.0),
                (0, 1, 1.0),
                (1, 1, 1.0),
                (1, 2, 1.0),
                (2, 2, 1.0),
            ],
        );
        let matrix = StoredMatrix::from_rows(&a.rows);
        let pattern = normal_equations_pattern(&matrix);
        assert_eq!(pattern.neighbours(0), Some(&[1][..]));
        assert_eq!(pattern.neighbours(1), Some(&[0, 2][..]));
        assert_eq!(pattern.neighbours(2), Some(&[1][..]));
    }

    /// Review finding of 3 December 2026: the row scale 2⁻¹⁰⁰⁰ took `t` below the normal range
    /// before the column scale 2¹⁰²² brought it back, which lost 3 % of `Â₀₁`. The single power
    /// `2⁻¹⁰⁰⁰⁺¹⁰²² = 2²²` is exact: `t · 2²²` is normal.
    #[test]
    fn equilibration_is_exact_when_the_row_scale_alone_would_underflow() {
        let t = (1.0 + 2f64.powi(-5) + 2f64.powi(-20)) * 2f64.powi(-70);
        let a = assembly(2, &[(0, 0, 2f64.powi(1000)), (0, 1, t), (1, 0, 1.0)]);
        let equilibrated = Equilibrated::new(&StoredMatrix::from_rows(&a.rows));
        assert_eq!(equilibrated.row_scale, [2f64.powi(-1000), 1.0]);
        assert_eq!(equilibrated.column_scale, [1.0, 2f64.powi(1022)]);
        // Column 1 holds the single entry of row 0.
        assert_eq!(&equilibrated.rows[2..], &[0]);
        assert_eq!(
            equilibrated.values[2].to_bits(),
            (t * 2f64.powi(22)).to_bits()
        );
    }

    /// Review finding of 3 December 2026: the entry 0.5 beside `f64::MAX` scales below the normal
    /// range, which used to switch all scaling off, after which column 1 overflowed and the
    /// well-conditioned system was refused. Rows 0 and 1 give `2 x₀ + 0.5 = 2` and `x₂ = 1`.
    #[test]
    fn one_entry_below_the_normal_range_keeps_the_equilibration() {
        let m = f64::MAX;
        let a = assembly(
            3,
            &[
                (0, 0, 1.0),
                (0, 1, m),
                (0, 2, 0.5),
                (1, 0, 1.0),
                (1, 1, -m),
                (2, 2, 1.0),
            ],
        );
        let (x, record) = a.solve_lu(&[1.0, 1.0, 1.0], "s", "u");
        assert_eq!(record.stop_reason, StopReason::Converged, "{record:?}");
        assert_eq!((x[0], x[2]), (0.75, 1.0));
        assert!((x[1] * m + 0.25).abs() <= 1e-12, "x₁ M = {}", x[1] * m);
    }

    /// Review finding of 3 December 2026: for `diag(10¹⁶⁰, 10⁻¹⁶⁰)` with b = (1, 1),
    /// `‖A₀‖∞ ‖x‖∞ = 10³²⁰` overflows, and the row, sent to `ω₂` with an infinite denominator,
    /// made ω NaN and refused the solve. Its `ω₂` denominator is now `f64::MAX`, and the exact
    /// answer has ω = 0.
    #[test]
    fn an_overflowing_row_norm_keeps_a_finite_omega() {
        for solve in [SparseAssembly::solve_lu, SparseAssembly::solve_direct] {
            let a = assembly(2, &[(0, 0, 1e160), (1, 1, 1e-160)]);
            let (x, record) = solve(a, &[1.0, 1.0], "s", "u");
            assert_eq!(record.stop_reason, StopReason::Converged, "{record:?}");
            assert_eq!(x, [1e-160, 1e160]);
            assert_eq!(record.componentwise_backward_error, Some(0.0));
            assert_eq!(record.backward_error_omega2, Some(0.0));
        }
    }

    /// Review of 3 December 2026: rows 0 and 1 are rows of `ω₂` with a finite `τᵢ`, but their
    /// `ω₂` denominator `2⁹⁷⁶ + f64::MAX` overflowed and made ω NaN, which refused the exact,
    /// representable answer `(2⁹⁷⁵, 2⁹⁷⁵, f64::MAX)`; the denominator is now `f64::MAX`.
    #[test]
    fn an_overflowing_omega_two_denominator_keeps_a_finite_omega() {
        for solve in [SparseAssembly::solve_lu, SparseAssembly::solve_direct] {
            let a = assembly(
                3,
                &[
                    (0, 0, 1.0),
                    (0, 1, -1.0),
                    (1, 0, -1.0),
                    (1, 1, 2.0),
                    (2, 2, 0.25),
                ],
            );
            let p = 2f64.powi(975);
            let (x, record) = solve(a, &[0.0, p, 0.25 * f64::MAX], "s", "u");
            assert_eq!(record.stop_reason, StopReason::Converged, "{record:?}");
            assert_eq!(x, [p, p, f64::MAX]);
        }
    }
}
