//! The harness's own copy of a suite matrix.

use std::collections::BTreeMap;

use caekit_numerics::SparseAssembly;

/// Square sparse matrix in compressed rows, held by the harness independently of the solver
/// under test.
///
/// Columns are ascending within each row. The matrix keeps its structural pattern: every
/// position given to [`SparseMatrix::from_triplets`] is stored, also when its accumulated
/// value is exactly 0.0, as [`SparseAssembly`] does (decision 6 of docs/conformance.md).
/// Every product is summed in ascending column order, starting from 0.0, so it is
/// deterministic on every platform.
#[derive(Debug, Clone, PartialEq)]
pub struct SparseMatrix {
    size: usize,
    offsets: Vec<usize>,
    columns: Vec<usize>,
    values: Vec<f64>,
}

/// A triplet passed to [`SparseMatrix::from_triplets`] whose row or column lies outside the
/// matrix.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct IndexOutOfRange {
    /// Zero-based row of the rejected triplet.
    pub row: usize,
    /// Zero-based column of the rejected triplet.
    pub column: usize,
}

impl SparseMatrix {
    /// Accumulates `(row, column, value)` triplets into a `size` × `size` matrix.
    ///
    /// Repeated positions are summed in the order given. Indices are zero-based; the first
    /// triplet outside the matrix is returned as an error. Values are not checked, so a suite
    /// problem may hold a non-finite entry on purpose.
    pub fn from_triplets(
        size: usize,
        triplets: impl IntoIterator<Item = (usize, usize, f64)>,
    ) -> Result<Self, IndexOutOfRange> {
        let mut rows = vec![BTreeMap::<usize, f64>::new(); size];
        for (row, column, value) in triplets {
            if row >= size || column >= size {
                return Err(IndexOutOfRange { row, column });
            }
            *rows[row].entry(column).or_insert(0.0) += value;
        }
        let mut matrix = Self {
            size,
            offsets: Vec::with_capacity(size + 1),
            columns: Vec::new(),
            values: Vec::new(),
        };
        matrix.offsets.push(0);
        for row in rows {
            for (column, value) in row {
                matrix.columns.push(column);
                matrix.values.push(value);
            }
            matrix.offsets.push(matrix.columns.len());
        }
        Ok(matrix)
    }

    /// Builds a matrix from dense rows, storing only the entries that are not exactly 0.0.
    ///
    /// Every row must have `rows.len()` entries; a shorter or longer row is reported as an
    /// [`IndexOutOfRange`] at its first missing or surplus column.
    pub fn from_dense(rows: &[Vec<f64>]) -> Result<Self, IndexOutOfRange> {
        let size = rows.len();
        for (i, row) in rows.iter().enumerate() {
            if row.len() != size {
                return Err(IndexOutOfRange {
                    row: i,
                    column: row.len().min(size),
                });
            }
        }
        Self::from_triplets(
            size,
            rows.iter().enumerate().flat_map(|(i, row)| {
                row.iter()
                    .enumerate()
                    .filter(|(_, value)| **value != 0.0)
                    .map(move |(j, &value)| (i, j, value))
            }),
        )
    }

    /// Number of rows, equal to the number of columns.
    pub fn size(&self) -> usize {
        self.size
    }

    /// Number of stored positions, including those whose value is exactly 0.0.
    pub fn structural_entries(&self) -> usize {
        self.columns.len()
    }

    /// Number of stored positions whose value is exactly 0.0.
    pub fn zero_entries(&self) -> usize {
        self.values.iter().filter(|&&value| value == 0.0).count()
    }

    /// Columns and values of zero-based row `row`, columns ascending.
    ///
    /// # Panics
    ///
    /// If `row` is not less than [`SparseMatrix::size`].
    pub fn row(&self, row: usize) -> (&[usize], &[f64]) {
        let range = self.offsets[row]..self.offsets[row + 1];
        (&self.columns[range.clone()], &self.values[range])
    }

    /// Every stored entry as `(row, column, value)`, rows ascending, columns ascending within a
    /// row.
    pub fn entries(&self) -> impl Iterator<Item = (usize, usize, f64)> + '_ {
        (0..self.size).flat_map(move |row| {
            let (columns, values) = self.row(row);
            columns
                .iter()
                .zip(values)
                .map(move |(&column, &value)| (row, column, value))
        })
    }

    /// Value at zero-based `row` and `column`; 0.0 for a position that is not stored or is
    /// outside the matrix.
    pub fn get(&self, row: usize, column: usize) -> f64 {
        if row >= self.size {
            return 0.0;
        }
        let (columns, values) = self.row(row);
        columns
            .binary_search(&column)
            .map_or(0.0, |index| values[index])
    }

    /// Whether every stored value equals the value at the transposed position, exactly.
    pub fn is_symmetric(&self) -> bool {
        self.entries()
            .all(|(row, column, value)| self.get(column, row) == value)
    }

    /// Replays the stored entries, rows and columns ascending, into a new [`SparseAssembly`].
    ///
    /// Every structural position is replayed, also those whose value is exactly 0.0, so the
    /// assembly holds the same pattern.
    pub fn to_assembly(&self) -> SparseAssembly {
        let mut assembly = SparseAssembly::new(self.size);
        for (row, column, value) in self.entries() {
            assembly.add(row, column, value);
        }
        assembly
    }

    /// The product `A x`.
    ///
    /// # Panics
    ///
    /// If `x` does not have [`SparseMatrix::size`] entries.
    pub fn multiply(&self, x: &[f64]) -> Vec<f64> {
        assert_eq!(
            x.len(),
            self.size,
            "vector length must equal the matrix size"
        );
        (0..self.size)
            .map(|row| {
                let (columns, values) = self.row(row);
                columns
                    .iter()
                    .zip(values)
                    .fold(0.0, |sum, (&j, &a)| sum + a * x[j])
            })
            .collect()
    }

    /// The product `|A| |x|` of the entrywise absolute values.
    ///
    /// # Panics
    ///
    /// If `x` does not have [`SparseMatrix::size`] entries.
    pub fn abs_multiply(&self, x: &[f64]) -> Vec<f64> {
        assert_eq!(
            x.len(),
            self.size,
            "vector length must equal the matrix size"
        );
        (0..self.size)
            .map(|row| {
                let (columns, values) = self.row(row);
                columns
                    .iter()
                    .zip(values)
                    .fold(0.0, |sum, (&j, &a)| sum + (a * x[j]).abs())
            })
            .collect()
    }

    /// The residual `b − A x`, each row summed in ascending column order and subtracted from
    /// `b` last.
    ///
    /// # Panics
    ///
    /// If `x` or `b` does not have [`SparseMatrix::size`] entries.
    pub fn residual(&self, x: &[f64], b: &[f64]) -> Vec<f64> {
        assert_eq!(
            b.len(),
            self.size,
            "vector length must equal the matrix size"
        );
        self.multiply(x)
            .into_iter()
            .zip(b)
            .map(|(ax, b)| b - ax)
            .collect()
    }

    /// Per-row bound on the rounding error of [`SparseMatrix::residual`] or of a right-hand
    /// side computed as `A x` in binary64.
    ///
    /// Row `i` gets `(2 kᵢ + 1) ε (|bᵢ| + Σⱼ |aᵢⱼ xⱼ|) + (kᵢ + 1) 2⁻¹⁰⁷⁴`, where `kᵢ` counts the
    /// stored entries of the row and ε is `f64::EPSILON`. With gradual underflow each product is
    /// `fl(a x) = a x (1 + δ) + η` with `|δ| ≤ u = ε/2` and `|η| ≤ 2⁻¹⁰⁷⁵`, and additions and
    /// subtractions round only relatively (Higham 2002, section 2.1). A sum of `kᵢ` products
    /// followed by one subtraction therefore has an error of at most `γ_(kᵢ+1)` times the scale
    /// plus `kᵢ · 2⁻¹⁰⁷⁵` (amplified by at most `1 + γ_(kᵢ+1)`), and `(2 kᵢ + 1) ε` exceeds
    /// `γ_(kᵢ+1) = (kᵢ+1)u / (1 − (kᵢ+1)u)` for every matrix that fits in memory. The first term
    /// is the scale that `caekit-numerics` uses for its own stagnation test. Pass `b = 0` to bound
    /// the rounding of a product `A x` alone.
    ///
    /// # Panics
    ///
    /// If `x` or `b` does not have [`SparseMatrix::size`] entries.
    pub fn residual_rounding_bounds(&self, x: &[f64], b: &[f64]) -> Vec<f64> {
        assert_eq!(
            b.len(),
            self.size,
            "vector length must equal the matrix size"
        );
        // 2⁻¹⁰⁷⁴, the smallest subnormal: twice the absolute error of an underflowing product.
        let underflow = f64::from_bits(1);
        self.abs_multiply(x)
            .into_iter()
            .zip(b)
            .enumerate()
            .map(|(row, (scale, b))| {
                let entries = (self.offsets[row + 1] - self.offsets[row]) as f64;
                (2.0 * entries + 1.0) * f64::EPSILON * (b.abs() + scale)
                    + (entries + 1.0) * underflow
            })
            .collect()
    }

    /// An upper bound on the exact `‖b − A x‖∞`: the largest `|rᵢ| + eᵢ`, where `r` is
    /// [`SparseMatrix::residual`] and `e` is [`SparseMatrix::residual_rounding_bounds`]. The one
    /// rounding of each sum `|rᵢ| + eᵢ`, a relative `ε/2`, is left to the margin of the caller.
    ///
    /// # Panics
    ///
    /// If `x` or `b` does not have [`SparseMatrix::size`] entries.
    pub fn residual_norm_inf_bound(&self, x: &[f64], b: &[f64]) -> f64 {
        let residual = self.residual(x, b);
        let rounding = self.residual_rounding_bounds(x, b);
        vector_norm_inf(
            &residual
                .iter()
                .zip(&rounding)
                .map(|(r, e)| r.abs() + e)
                .collect::<Vec<_>>(),
        )
    }

    /// A rigorous upper bound on `‖A⁻¹‖∞` from approximate inverse columns, or `None`.
    ///
    /// `column(j)` returns an approximation `xⱼ` of `A⁻¹ eⱼ`, from any solver; `None` aborts.
    /// With `X = [x₀ … xₙ₋₁]` and `R = I − A X`, `A X = I − R`, so `A⁻¹ = X (I − R)⁻¹` and
    /// `‖A⁻¹‖∞ ≤ ‖X‖∞ / (1 − ‖R‖∞)` whenever `‖R‖∞ < 1` (Higham 2002, section 14.1). `‖R‖∞` is
    /// bounded above by the row sums of `|rᵢⱼ| + eᵢⱼ`, the computed residuals plus their
    /// [rounding bounds](SparseMatrix::residual_rounding_bounds), and both row sums of at most
    /// `n` terms are enlarged by `1 + 2 n ε` to cover their own rounding. The bound is refused,
    /// `None`, when `‖R‖∞` reaches 1/2: an inverse that poor gives a bound too loose to use,
    /// and the limit keeps `1 − ‖R‖∞` far from cancellation. The quotient and the products that
    /// follow round by a few `ε`, which is left to the margin of the caller.
    pub fn inverse_norm_inf_upper_bound(
        &self,
        mut column: impl FnMut(usize) -> Option<Vec<f64>>,
    ) -> Option<f64> {
        let n = self.size;
        let mut inverse_rows = vec![0.0_f64; n];
        let mut residual_rows = vec![0.0_f64; n];
        let mut unit = vec![0.0; n];
        for j in 0..n {
            let x = column(j)?;
            if x.len() != n {
                return None;
            }
            unit[j] = 1.0;
            let residual = self.residual(&x, &unit);
            let rounding = self.residual_rounding_bounds(&x, &unit);
            unit[j] = 0.0;
            for i in 0..n {
                inverse_rows[i] += x[i].abs();
                residual_rows[i] += residual[i].abs() + rounding[i];
            }
        }
        let slack = 1.0 + 2.0 * n as f64 * f64::EPSILON;
        let rho = vector_norm_inf(&residual_rows) * slack;
        if rho.is_nan() || rho >= 0.5 {
            return None;
        }
        let bound = vector_norm_inf(&inverse_rows) * slack / (1.0 - rho);
        bound.is_finite().then_some(bound)
    }

    /// The 1-norm, the largest absolute column sum; NaN when an entry is NaN.
    pub fn norm_one(&self) -> f64 {
        let mut sums = vec![0.0_f64; self.size];
        for (_, column, value) in self.entries() {
            sums[column] += value.abs();
        }
        vector_norm_inf(&sums)
    }

    /// The ∞-norm, the largest absolute row sum; NaN when an entry is NaN.
    pub fn norm_inf(&self) -> f64 {
        let sums: Vec<f64> = (0..self.size)
            .map(|row| self.row(row).1.iter().map(|value| value.abs()).sum::<f64>())
            .collect();
        vector_norm_inf(&sums)
    }

    /// The largest number of stored entries in a row.
    pub fn max_row_entries(&self) -> usize {
        self.offsets
            .windows(2)
            .map(|pair| pair[1] - pair[0])
            .max()
            .unwrap_or(0)
    }
}

/// The 1-norm `Σ |xᵢ|` of a vector.
pub fn vector_norm_one(x: &[f64]) -> f64 {
    x.iter().map(|value| value.abs()).sum()
}

/// The ∞-norm `max |xᵢ|` of a vector; zero for an empty slice. A NaN entry gives NaN.
pub fn vector_norm_inf(x: &[f64]) -> f64 {
    x.iter().fold(0.0, |norm: f64, value| {
        if value.is_nan() || norm.is_nan() {
            f64::NAN
        } else {
            norm.max(value.abs())
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn diagonal(values: &[f64]) -> SparseMatrix {
        SparseMatrix::from_triplets(
            values.len(),
            values.iter().enumerate().map(|(i, &v)| (i, i, v)),
        )
        .expect("indices are in range")
    }

    #[test]
    fn the_inverse_norm_bound_covers_the_exact_norm_and_refuses_a_poor_inverse() {
        let a = diagonal(&[4.0, 0.5, 2.0]);
        // ‖A⁻¹‖∞ = 2 exactly. An exact inverse has zero computed residuals, but each column adds
        // its rounding bound 3ε · 2, so ‖R‖∞ ≤ 6ε (1 + 6ε) and the bound is
        // 2 (1 + 6ε) / (1 − 6ε) ≈ 2 (1 + 12ε) (measured: 12ε), well below the 1e-14 allowed.
        let exact = |j: usize| {
            let mut x = vec![0.0; 3];
            x[j] = 1.0 / a.row(j).1[0];
            Some(x)
        };
        let bound = a.inverse_norm_inf_upper_bound(exact).expect("R is tiny");
        assert!((2.0..2.0 * (1.0 + 1e-14)).contains(&bound), "{bound}");
        // A 10 % error in each column gives ‖R‖∞ = 0.1, so the bound is 2.2 / 0.9, up to the
        // slack and the rounding of the residuals, a few ε, well below the 1e-12 allowed.
        let perturbed = |j: usize| exact(j).map(|x| x.iter().map(|v| v * 1.1).collect());
        let bound = a.inverse_norm_inf_upper_bound(perturbed).expect("R = 0.1");
        assert!(bound >= 2.0 && (bound - 2.2 / 0.9).abs() < 1e-12, "{bound}");
        // A zero inverse leaves R = I, and an aborted column aborts the bound.
        assert_eq!(a.inverse_norm_inf_upper_bound(|_| Some(vec![0.0; 3])), None);
        assert_eq!(a.inverse_norm_inf_upper_bound(|_| None), None);
        assert_eq!(a.inverse_norm_inf_upper_bound(|_| Some(vec![1.0])), None);
    }

    #[test]
    fn the_residual_norm_bound_covers_the_computed_residual() {
        let a = diagonal(&[3.0, 1.0]);
        let bound = a.residual_norm_inf_bound(&[1.0, 1.0], &[1.0, 1.0]);
        // ‖b − A x‖∞ = 2 exactly, enlarged by the rounding bound of row 0, 3ε · 4 + 2⁻¹⁰⁷³.
        assert!((2.0..2.0 + 1e-14).contains(&bound), "{bound}");
    }
}
