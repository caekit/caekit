//! G8, the accuracy traps: matrices on which a solver can return a wrong answer without noticing,
//! each with an exactly known answer.
//!
//! - [`wilkinson`]: Gaussian elimination with partial pivoting grows its entries by `2^(n−1)`.
//! - [`ScaledHilbert`]: the Hilbert matrix as exact integers, with its exact inverse.
//! - [`power_of_two_scaling`]: `S A S` with `S` a diagonal of powers of two, exact in binary64.
//! - [`TwoByTwo`]: the 2 × 2 matrices of docs/conformance.md section 3, indefinite, singular in
//!   the diagonal, nonsymmetric and badly scaled.
//!
//! Every generator uses only `+`, `−`, `×` and `÷` on exactly representable values, or exact
//! integer arithmetic, so its output is the same bits on every platform.

use crate::harness::{ExactSolution, Problem};
use crate::matrix::SparseMatrix;

/// The largest integer below which every integer is exactly representable in binary64, `2^53`.
const EXACT_INTEGER_LIMIT: i128 = 1 << 53;

/// The Wilkinson matrix `W_n`: 1 on the diagonal, −1 below it, 1 in the last column, 0 elsewhere
/// (Wilkinson 1961; Higham 2002, section 9.4).
///
/// Gaussian elimination with partial pivoting does not swap rows on `W_n` when ties are broken
/// towards the first candidate, as LAPACK's `IDAMAX` does, because every candidate of a column
/// has magnitude 1. Step k adds row k to every later row, which leaves the −1 entries below the
/// diagonal unchanged and doubles the last column, so after step k the last column holds `2^k`
/// below row k and `U_(n−1,n−1) = 2^(n−1)`. The growth factor `max |uᵢⱼ| / max |aᵢⱼ|` is
/// therefore exactly `2^(n−1)`, the largest possible for partial pivoting. W_n is nevertheless
/// well conditioned: `‖W_n‖∞ = n` and `‖W_n⁻¹‖∞ = 1`, so `κ∞(W_n) = n`, which
/// `tests/traps.rs` verifies with the exact inverse for n ≤ 60. The error of a computed solution
/// therefore comes from the growth alone.
///
/// Returns `None` unless `1 ≤ n ≤ 1024`; above that `2^(n−1)` overflows binary64.
pub fn wilkinson(n: usize) -> Option<SparseMatrix> {
    if !(1..=1024).contains(&n) {
        return None;
    }
    let triplets = (0..n).flat_map(move |i| {
        (0..n).filter_map(move |j| {
            let value = if j == n - 1 || i == j {
                1.0
            } else if j < i {
                -1.0
            } else {
                return None;
            };
            Some((i, j, value))
        })
    });
    Some(SparseMatrix::from_triplets(n, triplets).expect("indices below n lie inside W_n"))
}

/// The Hilbert matrix `Hᵢⱼ = 1/(i + j − 1)` (one-based) scaled to exact integers,
/// `H' = L H` with `L = lcm(1, …, 2n − 1)`, together with its exact inverse.
///
/// `1/(i + j − 1)` is not representable in binary64, so the binary64 Hilbert matrix is a
/// different matrix with a different answer; `H'` has every entry `L/(i + j − 1)` an exact
/// integer below `2^53`. The inverse of H has the closed form (Choi 1983; Higham 2002,
/// section 28.1)
///
/// ```text
/// (H⁻¹)ᵢⱼ = (−1)^(i+j) (i + j − 1) C(n + i − 1, n − j) C(n + j − 1, n − i) C(i + j − 2, i − 1)²,
/// ```
///
/// an integer matrix, and `H'⁻¹ = H⁻¹ / L`, so `‖H'⁻¹‖∞` is the exact rational
/// `maxᵢ Σⱼ |(H⁻¹)ᵢⱼ| / L`.
#[derive(Debug, Clone)]
pub struct ScaledHilbert {
    /// The order n.
    pub order: usize,
    /// The scale `L = lcm(1, …, 2n − 1)`.
    pub scale: i128,
    /// `H' = L H`, dense, every entry an exact integer.
    pub matrix: SparseMatrix,
    /// The integer matrix `H⁻¹ = L H'⁻¹`, rows in order.
    pub inverse: Vec<Vec<i128>>,
}

impl ScaledHilbert {
    /// Builds `H'` of order `n` and its exact inverse.
    ///
    /// Returns `None` when n is 0, when `L` reaches `2^53` (so an entry `L/(i+j−1)` might not be
    /// exact), or when an entry of `H⁻¹` or its absolute row sum overflows `i128`. The first
    /// condition limits n to at most 20, since `lcm(1, …, 39) ≈ 5.34e15 < 2^53` and
    /// `lcm(1, …, 41) ≈ 2.19e17`. `tests/traps.rs` checks `H' H⁻¹ = L I` exactly in `i128` for
    /// n ≤ 18, where the products fit.
    pub fn new(n: usize) -> Option<Self> {
        if n == 0 {
            return None;
        }
        let mut scale: i128 = 1;
        for k in 1..(2 * n as i128) {
            scale = scale.checked_mul(k / gcd(scale, k))?;
        }
        if scale >= EXACT_INTEGER_LIMIT {
            return None;
        }
        let matrix = SparseMatrix::from_triplets(
            n,
            (0..n).flat_map(|i| (0..n).map(move |j| (i, j, (scale / (i + j + 1) as i128) as f64))),
        )
        .expect("indices below n lie inside H'");
        let size = n as i128;
        let mut inverse = vec![vec![0_i128; n]; n];
        for (i, row) in inverse.iter_mut().enumerate() {
            for (j, entry) in row.iter_mut().enumerate() {
                let (i1, j1) = (i as i128 + 1, j as i128 + 1);
                let magnitude = (i1 + j1 - 1)
                    .checked_mul(binomial(size + i1 - 1, size - j1)?)?
                    .checked_mul(binomial(size + j1 - 1, size - i1)?)?
                    .checked_mul(binomial(i1 + j1 - 2, i1 - 1)?.checked_pow(2)?)?;
                *entry = if (i + j) % 2 == 0 {
                    magnitude
                } else {
                    -magnitude
                };
            }
            row.iter()
                .try_fold(0_i128, |sum, value| sum.checked_add(value.abs()))?;
        }
        Some(Self {
            order: n,
            scale,
            matrix,
            inverse,
        })
    }

    /// The integer `maxᵢ Σⱼ |(H⁻¹)ᵢⱼ|`; `‖H'⁻¹‖∞` is this divided by [`ScaledHilbert::scale`].
    pub fn inverse_row_sum_max(&self) -> i128 {
        self.inverse
            .iter()
            .map(|row| row.iter().map(|value| value.abs()).sum::<i128>())
            .max()
            .unwrap_or(0)
    }

    /// The integer `‖H'‖∞ = Σⱼ L/j`, the absolute sum of the first row, the largest because each
    /// entry decreases down its column.
    pub fn row_sum_max(&self) -> i128 {
        (1..=self.order as i128).map(|j| self.scale / j).sum()
    }

    /// An upper bound of `‖H'⁻¹‖∞` in binary64, at most a few units in the last place above the
    /// exact rational.
    ///
    /// The numerator and the scale are each rounded once to binary64 and divided, so the quotient
    /// `q` satisfies `q ≥ (S/L)(1 − u)²/(1 + u) ≥ (S/L)(1 − 3u)` with `u = ε/2`. Multiplying by
    /// `1 + 4ε` and rounding gives at least `(S/L)(1 − 3u)(1 + 8u)(1 − u) > S/L`.
    pub fn inverse_norm_inf_upper(&self) -> f64 {
        let quotient = self.inverse_row_sum_max() as f64 / self.scale as f64;
        quotient * (1.0 + 4.0 * f64::EPSILON)
    }

    /// The reciprocal condition number `1/(‖H'‖∞ ‖H'⁻¹‖∞) = L / (‖H'‖∞ · maxᵢ Σⱼ |(H⁻¹)ᵢⱼ|)`,
    /// exact up to the rounding of the two integers and of one product and one quotient (a
    /// relative error below 2ε).
    pub fn rcond(&self) -> f64 {
        self.scale as f64 / (self.row_sum_max() as f64 * self.inverse_row_sum_max() as f64)
    }

    /// The problem `H' x = b` for the integer solution `x`, with b computed exactly in `i128`.
    ///
    /// Returns `None` when `x` does not have n entries or when `Σⱼ |H'ᵢⱼ xⱼ|` reaches `2^53` in
    /// some row. Below that every partial sum of `H' x` is an integer below `2^53`, so b, and the
    /// product `H' x` in binary64 summed in any order, are exact: the problem has
    /// `rhs_rounded = false`, the bound [`ScaledHilbert::inverse_norm_inf_upper`] and
    /// [`ScaledHilbert::rcond`].
    pub fn problem(&self, x: &[i64]) -> Option<Problem> {
        let n = self.order;
        if x.len() != n {
            return None;
        }
        let mut rhs = Vec::with_capacity(n);
        for i in 0..n {
            let mut sum: i128 = 0;
            let mut magnitude: i128 = 0;
            for (j, &xj) in x.iter().enumerate() {
                let term = (self.scale / (i + j + 1) as i128).checked_mul(i128::from(xj))?;
                sum = sum.checked_add(term)?;
                magnitude = magnitude.checked_add(term.abs())?;
            }
            if magnitude >= EXACT_INTEGER_LIMIT {
                return None;
            }
            rhs.push(sum as f64);
        }
        Some(Problem {
            singular_pivot: None,
            name: format!("G8 scaled Hilbert n={n}"),
            matrix: self.matrix.clone(),
            rhs,
            exact: Some(ExactSolution {
                x: x.iter().map(|&value| value as f64).collect(),
                rhs_rounded: false,
                inverse_norm_inf: Some(self.inverse_norm_inf_upper()),
                rcond: Some(self.rcond()),
            }),
        })
    }
}

fn gcd(mut a: i128, mut b: i128) -> i128 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a.abs()
}

/// `C(m, k)`, exact, by the product `Πᵢ (m − k + i)/i`, which is an integer after every step.
/// `None` when `k < 0`, `k > m` or an intermediate overflows.
fn binomial(m: i128, k: i128) -> Option<i128> {
    if k < 0 || k > m {
        return None;
    }
    let k = k.min(m - k);
    let mut value: i128 = 1;
    for i in 1..=k {
        value = value.checked_mul(m - k + i)? / i;
    }
    Some(value)
}

/// `2^exponent` as a normal binary64 value, built from its bit pattern so that no library
/// function is involved. `None` outside the normal range `−1022 ≤ exponent ≤ 1023`.
pub fn power_of_two(exponent: i32) -> Option<f64> {
    if !(-1022..=1023).contains(&exponent) {
        return None;
    }
    Some(f64::from_bits(((exponent + 1023) as u64) << 52))
}

/// The diagonal scaling `S A S` with `S = diag(2^e₀, …, 2^e_(n−1))`, entry `aᵢⱼ 2^(eᵢ+eⱼ)`.
///
/// Scaling by a power of two only changes the exponent, so every entry is exact as long as it
/// stays a normal binary64 number. The generator checks this for every stored nonzero entry by
/// scaling back and comparing bits (a stored 0.0 stays 0.0), and returns `None` when it fails,
/// which includes a non-finite or subnormal entry, when `exponents` does not have one entry per
/// row, or when an exponent is outside [`power_of_two`]'s range.
///
/// Jacobi-preconditioned CG is algebraically invariant under this scaling: with `A' = SAS` and
/// `b' = Sb`, the preconditioner is `D' = SDS`, so the residual `r' = Sr`, the preconditioned
/// residual `z' = S⁻¹z`, the direction `p' = S⁻¹p`, the product `A'p' = S A p` and the scalars
/// `r'·z' = r·z` and `p'·A'p' = p·Ap` all map exactly, and the iterate is `x' = S⁻¹x`. Every
/// product and sum is the unscaled one times a power of two, which commutes with rounding, so the
/// map holds bitwise. The stopping test compares `‖r'‖₂ = ‖Sr‖₂` with `rtol ‖Sb‖₂`, which is not
/// invariant, so the two runs may stop, or restart their recurrence, at different iterations.
pub fn power_of_two_scaling(a: &SparseMatrix, exponents: &[i32]) -> Option<SparseMatrix> {
    if exponents.len() != a.size() {
        return None;
    }
    let factors: Vec<f64> = exponents
        .iter()
        .map(|&e| power_of_two(e))
        .collect::<Option<_>>()?;
    let mut triplets = Vec::with_capacity(a.structural_entries());
    for (i, j, value) in a.entries() {
        let scaled = value * factors[i] * factors[j];
        let exact = scaled == 0.0 && value == 0.0
            || (scaled.is_normal()
                && (scaled / factors[j] / factors[i]).to_bits() == value.to_bits());
        if !exact {
            return None;
        }
        triplets.push((i, j, scaled));
    }
    SparseMatrix::from_triplets(a.size(), triplets).ok()
}

/// The 2 × 2 matrices of docs/conformance.md section 3.
///
/// Eigenvalues and inertia are derived from the characteristic polynomial
/// `λ² − tr λ + det = 0` of each matrix and stated per variant.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TwoByTwo {
    /// `[[1, 2], [2, 1]]`: trace 2, determinant −3, eigenvalues 3 (eigenvector (1, 1)) and −1
    /// (eigenvector (1, −1)); inertia (1, 1, 0). Its diagonal is positive, so a diagonal test
    /// does not reveal that it is indefinite.
    Indefinite,
    /// `diag(1, −1)`: inertia (1, 1, 0), one negative diagonal entry.
    DiagonalIndefinite,
    /// `−I`: inertia (0, 2, 0), negative definite.
    NegativeIdentity,
    /// The saddle point matrix `[[2, 1], [1, 0]]`: trace 2, determinant −1, eigenvalues
    /// `1 ± √2`; inertia (1, 1, 0), with a zero diagonal entry.
    Saddle,
    /// `[[2, 1], [−1, 2]]`: nonsymmetric, eigenvalues `2 ± i`. Its symmetric part is `2I`, so
    /// `pᵀ A p = 2 ‖p‖²` is positive for every p ≠ 0 and the conjugate gradient never meets a
    /// nonpositive curvature.
    Nonsymmetric,
    /// `[[2^40, 1], [1, 2^−30]]`: symmetric positive definite (positive diagonal, determinant
    /// `2^10 − 1 = 1023`), with the exact inverse `(1/1023) [[2^−30, −1], [−1, 2^40]]`, so
    /// `‖A‖∞ = 2^40 + 1` and `‖A⁻¹‖∞ = (2^40 + 1)/1023`, a condition number of about 1.18e21.
    /// Its Jacobi scaling `D^(−1/2) A D^(−1/2) = [[1, 2^−5], [2^−5, 1]]` is well conditioned.
    BadlyScaled,
}

impl TwoByTwo {
    /// Every variant, in declaration order.
    pub const ALL: [Self; 6] = [
        Self::Indefinite,
        Self::DiagonalIndefinite,
        Self::NegativeIdentity,
        Self::Saddle,
        Self::Nonsymmetric,
        Self::BadlyScaled,
    ];

    /// The matrix as dense rows; every entry is exact in binary64.
    pub fn rows(self) -> [[f64; 2]; 2] {
        match self {
            Self::Indefinite => [[1.0, 2.0], [2.0, 1.0]],
            Self::DiagonalIndefinite => [[1.0, 0.0], [0.0, -1.0]],
            Self::NegativeIdentity => [[-1.0, 0.0], [0.0, -1.0]],
            Self::Saddle => [[2.0, 1.0], [1.0, 0.0]],
            Self::Nonsymmetric => [[2.0, 1.0], [-1.0, 2.0]],
            Self::BadlyScaled => [
                [power_of_two(40).expect("2^40 is normal"), 1.0],
                [1.0, power_of_two(-30).expect("2^-30 is normal")],
            ],
        }
    }

    /// The matrix as a [`SparseMatrix`]; entries that are exactly 0.0 are not stored, so the
    /// saddle matrix has no `(1, 1)` position.
    pub fn matrix(self) -> SparseMatrix {
        SparseMatrix::from_dense(&self.rows().map(Vec::from))
            .expect("every row of a 2 x 2 matrix has two entries")
    }

    /// The problem `A x = b` with `b = A x` computed in binary64, recorded with
    /// `rhs_rounded = true` and no inverse bound. For a solution of small integers the product
    /// is in fact exact; [`TwoByTwo::exact_problem`] records that and the inverse bound where
    /// they are proven.
    pub fn problem(self, x: [f64; 2]) -> Problem {
        let matrix = self.matrix();
        let rhs = matrix.multiply(&x);
        Problem {
            singular_pivot: None,
            name: format!("G8 2x2 {self:?}"),
            matrix,
            rhs,
            exact: Some(ExactSolution {
                x: x.to_vec(),
                rhs_rounded: true,
                inverse_norm_inf: None,
                rcond: None,
            }),
        }
    }

    /// [`TwoByTwo::BadlyScaled`] with `x* = (1, 1)`, so `b = (2^40 + 1, 1 + 2^−30)`, both exact
    /// (41 and 31 significant bits), and the exact `‖A⁻¹‖∞ = (2^40 + 1)/1023` rounded up by the
    /// argument of [`ScaledHilbert::inverse_norm_inf_upper`] (here one quotient of exact
    /// operands, so the margin is larger still), and RCOND `= 1023/(2^40 + 1)²`, formed with one
    /// product and one quotient. Other variants give `None`.
    pub fn exact_problem(self) -> Option<Problem> {
        if self != Self::BadlyScaled {
            return None;
        }
        let mut problem = self.problem([1.0, 1.0]);
        let top = power_of_two(40).expect("2^40 is normal") + 1.0;
        let inverse_norm = top / 1023.0 * (1.0 + 4.0 * f64::EPSILON);
        let exact = problem.exact.as_mut().expect("problem sets x*");
        exact.rhs_rounded = false;
        exact.inverse_norm_inf = Some(inverse_norm);
        exact.rcond = Some(1023.0 / (top * top));
        Some(problem)
    }
}
