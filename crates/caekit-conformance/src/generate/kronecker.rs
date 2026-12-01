//! G2, the Kronecker Laplacians of `T = tridiag(−1, 2, −1)` in one, two and three dimensions,
//! and the shifted indefinite operator `T − σ I`.
//!
//! The matrices are dimensionless. Every entry is an integer, and every right-hand side of
//! [`manufactured`] is the exact product of the matrix with an integer vector, so those problems
//! are generated with `+`, `−` and `×` alone and are bitwise identical on every platform (C11).
//! The eigenvalues are computed with `+`, `−`, `×` and `÷` only ([`tridiagonal_eigenvalue`]), so
//! the shift of [`shifted`] is bitwise reproducible as well.

use crate::harness::{ExactSolution, Problem};
use crate::matrix::SparseMatrix;

/// Number of axes of a Kronecker Laplacian.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Dimension {
    /// `T` itself, k unknowns.
    One,
    /// `T ⊗ I + I ⊗ T`, the 5-point Laplacian of a k × k grid, k² unknowns.
    Two,
    /// `T ⊗ I ⊗ I + I ⊗ T ⊗ I + I ⊗ I ⊗ T`, the 7-point Laplacian of a k × k × k grid, k³
    /// unknowns.
    Three,
}

impl Dimension {
    /// The number of axes d: 1, 2 or 3.
    pub fn axes(self) -> u32 {
        match self {
            Self::One => 1,
            Self::Two => 2,
            Self::Three => 3,
        }
    }
}

/// Number of unknowns `k^d`, or `None` when it overflows `usize`.
pub fn unknowns(dimension: Dimension, k: usize) -> Option<usize> {
    k.checked_pow(dimension.axes())
}

/// Number of stored entries of [`laplacian`]: `3k − 2`, `5k² − 4k` and `7k³ − 6k²` for one, two
/// and three axes, and 0 for k = 0. `None` when it overflows `usize`.
///
/// Derivation: the `k^d` diagonal entries, plus two off-diagonal entries per grid edge. Each of
/// the d axes has `k^(d−1)` lines of `k − 1` edges, so the count is
/// `k^d + 2 d k^(d−1) (k − 1) = (2d + 1) k^d − 2d k^(d−1)`.
pub fn structural_entries(dimension: Dimension, k: usize) -> Option<usize> {
    let d = dimension.axes();
    let lines = k.checked_pow(d - 1)?;
    let edges = lines.checked_mul(k.saturating_sub(1))?;
    unknowns(dimension, k)?.checked_add(edges.checked_mul(2 * d as usize)?)
}

/// The Kronecker Laplacian with k points per axis: `2d` on the diagonal and `−1` for each grid
/// neighbour, `None` when `k^d` overflows `usize`.
///
/// Unknown `(a, b, c)`, each zero-based and below k, has the index `(a k + b) k + c` in three
/// dimensions, `a k + b` in two and `a` in one; the last index varies fastest. The matrix is
/// symmetric, positive definite for k ≥ 1, an M-matrix, and its eigenvalues are the sums of d
/// eigenvalues of `T` ([`tridiagonal_eigenvalue`]). The valid range is every k for which the
/// matrix fits in memory; the CI tier uses at most 512 unknowns, the local tier 32768.
pub fn laplacian(dimension: Dimension, k: usize) -> Option<SparseMatrix> {
    let n = unknowns(dimension, k)?;
    let d = dimension.axes();
    // The stride of axis `axis` is k^(d − 1 − axis).
    let strides: Vec<usize> = (0..d).map(|axis| k.pow(d - 1 - axis)).collect();
    let mut triplets = Vec::with_capacity(structural_entries(dimension, k)?);
    for index in 0..n {
        triplets.push((index, index, 2.0 * f64::from(d)));
        for &stride in &strides {
            let coordinate = index / stride % k;
            if coordinate > 0 {
                triplets.push((index, index - stride, -1.0));
            }
            if coordinate + 1 < k {
                triplets.push((index, index + stride, -1.0));
            }
        }
    }
    Some(
        SparseMatrix::from_triplets(n, triplets)
            .expect("every grid neighbour index lies inside the k^d unknowns"),
    )
}

/// Absolute error bound of [`tridiagonal_eigenvalue`] against the exact `2 − 2 cos(jπ/(k+1))`:
/// 256 ε, about 5.7e-14.
///
/// Derivation, to first order in u = ε/2: `x̂ = fl(fl(j π̂) / (2(k+1)))` carries the relative
/// error of `f64::consts::PI` and two roundings, so `|x̂ − x| ≤ 3u x < 5u` for `x ≤ π/2`, and
/// `|sin x̂ − sin x| < 5u`. The series term `tₙ = x^(2n+1)/(2n+1)!` is formed from `tₙ₋₁` by a
/// product with `fl(x̂²)` and a quotient, three roundings per step, so it carries at most `3n u`
/// relative error, and the 14 terms are summed with 13 roundings of at most `u Σ|tₙ|` each.
/// For `x ≤ π/2`, `Σ|tₙ| = sinh x ≤ 2.31` and `Σ 3n|tₙ| ≤ 2.47`, and the first omitted term is
/// below 1e-25, so `|ŝ − sin x| ≤ (5 + 2.47 + 13 · 2.31) u < 38 u`. Then
/// `|4ŝ² − 4 sin²x| ≤ 4 · 38u · 2 = 304 u`, and the rounding of `ŝ²` adds at most `4u`
/// (the factor 4 is exact): `|λ̂ − λ| ≤ 308 u = 154 ε`. The constant 256 ε leaves room for the
/// second-order terms. The tests measure the error against `std` `cos`.
pub const EIGENVALUE_ERROR: f64 = 256.0 * f64::EPSILON;

/// Eigenvalue `λⱼ = 2 − 2 cos(jπ/(k+1)) = 4 sin²(jπ/(2(k+1)))` of the k × k matrix `T`, for
/// `1 ≤ j ≤ k`, ascending in j; `None` for j outside that range.
///
/// The value is computed as `4 sin²` with the Taylor series of the sine, using `+`, `−`, `×`
/// and `÷` only, so it is bitwise identical on every platform, unlike `std` `sin` and `cos`,
/// whose precision is unspecified. The argument lies in `(0, π/2)`, where the 14 terms used leave
/// a truncation error below 1e-25. Its error is at most [`EIGENVALUE_ERROR`]. The eigenvector is
/// `vᵢ = sin(ijπ/(k+1))`, i = 1..k.
pub fn tridiagonal_eigenvalue(k: usize, j: usize) -> Option<f64> {
    if j == 0 || j > k {
        return None;
    }
    let x = j as f64 * std::f64::consts::PI / (2.0 * (k + 1) as f64);
    let sine = taylor_sine(x);
    Some(4.0 * (sine * sine))
}

/// sin x for x in [0, π/2] by its Taylor series, 14 terms summed smallest first.
fn taylor_sine(x: f64) -> f64 {
    const TERMS: usize = 14;
    let square = x * x;
    let mut terms = [0.0; TERMS];
    terms[0] = x;
    for n in 1..TERMS {
        // t_n = −t_(n−1) x² / ((2n)(2n+1)).
        let denominator = ((2 * n) * (2 * n + 1)) as f64;
        terms[n] = -terms[n - 1] * square / denominator;
    }
    terms.iter().rev().fold(0.0, |sum, term| sum + term)
}

/// Every eigenvalue of [`laplacian`], with multiplicity, ascending; `None` when `k^d` overflows.
///
/// The eigenvalue of the tensor eigenvector `v_a ⊗ v_b ⊗ v_c` is `λ_a + λ_b + λ_c`, summed in
/// that order from [`tridiagonal_eigenvalue`]. The list is sorted with `f64::total_cmp`, so its
/// order is deterministic. Each entry is within `d` [`EIGENVALUE_ERROR`] plus two roundings of
/// the exact eigenvalue.
pub fn eigenvalues(dimension: Dimension, k: usize) -> Option<Vec<f64>> {
    let n = unknowns(dimension, k)?;
    let one: Vec<f64> = (1..=k)
        .map(|j| tridiagonal_eigenvalue(k, j).expect("j lies in 1..=k"))
        .collect();
    let d = dimension.axes();
    let mut values = Vec::with_capacity(n);
    for index in 0..n {
        let mut value = 0.0;
        for axis in 0..d {
            value += one[index / k.pow(d - 1 - axis) % k];
        }
        values.push(value);
    }
    values.sort_by(f64::total_cmp);
    Some(values)
}

/// `(k+1) (T⁻¹)ᵢⱼ = min(i, j) (k + 1 − max(i, j))` for one-based i and j in `1..=k`, an integer;
/// `None` outside that range.
///
/// Derivation: the vector `wᵢ = i (k + 1 − j)` for i ≤ j and `j (k + 1 − i)` for i ≥ j is linear
/// in i on each side of j and vanishes at i = 0 and i = k + 1, so `(T w)ᵢ = 0` for i ≠ j, and at
/// i = j the kink gives `(T w)ⱼ = (k + 1 − j) + j = k + 1`. Hence `T w = (k+1) e_j`.
pub fn scaled_inverse_entry(k: usize, i: usize, j: usize) -> Option<usize> {
    if i == 0 || j == 0 || i > k || j > k {
        return None;
    }
    Some(i.min(j) * (k + 1 - i.max(j)))
}

/// `‖T⁻¹‖∞ = ⌊(k+1)/2⌋ ⌈(k+1)/2⌉ / 2` for the k × k matrix `T`, exactly; also an upper bound of
/// `‖A⁻¹‖∞` for the two- and three-dimensional [`laplacian`]. Zero for k = 0.
///
/// Derivation in one dimension: `T⁻¹` is nonnegative ([`scaled_inverse_entry`]), so its ∞-norm
/// is its largest row sum, `Σⱼ (T⁻¹)ᵢⱼ = i (k + 1 − i) / 2`, the discrete solution of `−u'' = 1`;
/// the maximum is at `i = ⌊(k+1)/2⌋`. The value is an integer or half an integer, so it is exact
/// in binary64.
///
/// Derivation in d dimensions: A is a nonsingular M-matrix, so `A⁻¹ ≥ 0` entrywise and
/// `‖A⁻¹‖∞ = ‖A⁻¹ 1‖∞`. With `vᵢ = i (k + 1 − i) / 2`, `T v = 1`, and `T 1 = e₁ + e_k ≥ 0`, so
/// in two dimensions `w = v ⊗ 1` satisfies `A w = (T v) ⊗ 1 + v ⊗ (T 1) = 1 + v ⊗ (e₁ + e_k) ≥ 1`,
/// and likewise `w = v ⊗ 1 ⊗ 1` in three. Then `w − A⁻¹ 1 = A⁻¹ (A w − 1) ≥ 0`, so
/// `‖A⁻¹‖∞ ≤ ‖w‖∞ = ‖T⁻¹‖∞`. The value is exact for k below 10⁸, where the product of the two
/// integer factors stays below 2⁵³.
pub fn inverse_norm_inf(k: usize) -> f64 {
    // ⌊(k+1)/2⌋ and ⌈(k+1)/2⌉, written without k + 1 so that no k overflows.
    let floor = k / 2 + k % 2;
    let ceiling = k / 2 + 1;
    if k == 0 {
        0.0
    } else {
        floor as f64 * ceiling as f64 / 2.0
    }
}

/// The integer vector `x*ᵢ = ((7i + 3) mod 11) − 5`, with entries in `[−5, 5]`, used as the
/// manufactured solution of the spectral families.
///
/// Its entries are small integers, so a product with an integer matrix of a few entries per row
/// is exact in binary64. The pattern has period 11, so it is not an eigenvector of a grid
/// operator, but it does not excite every mode of the Kronecker Laplacians. In one dimension it
/// has no component along some sine modes of `T` exactly when k ≡ 0 (mod 11) with k ≥ 11, where
/// it is antisymmetric about the centre and misses the ⌈k/2⌉ modes of odd j, or k ≡ 10 (mod 11)
/// with k ≥ 21; at k = 32, a golden size, 11 of the 32 modes are missing, and CG with the scalar
/// Jacobi preconditioner of `T` converges there in 32 − 11 = 21 iterations. The golden sizes
/// 1D k = 8, 2D k = 16 and 3D k = 8 excite every mode. `tests/kronecker.rs`
/// (`the_integer_field_misses_the_stated_sine_modes`) measures this for 1D k ≤ 100 and those
/// golden sizes.
pub fn integer_field(n: usize) -> Vec<f64> {
    (0..n).map(|i| ((7 * i + 3) % 11) as f64 - 5.0).collect()
}

/// The must-solve problem of G2: [`laplacian`] with `x*` = [`integer_field`] and `b = A x*`,
/// named `G2 <d>D k=<k>`; `None` when `k^d` overflows.
///
/// The right-hand side is exact: its entries are integers of magnitude at most `4d · 5`, formed
/// from integers. `inverse_norm_inf` is [`inverse_norm_inf`], exact in one dimension and an
/// upper bound in two and three. `rcond` is given in one dimension only, where the exact
/// `1 / (‖T‖∞ ‖T⁻¹‖∞)` is known; it is a quotient of exact values, rounded once.
pub fn manufactured(dimension: Dimension, k: usize) -> Option<Problem> {
    let matrix = laplacian(dimension, k)?;
    let x = integer_field(matrix.size());
    let rhs = matrix.multiply(&x);
    let inverse = inverse_norm_inf(k);
    let rcond = (dimension == Dimension::One && k > 0).then(|| 1.0 / (matrix.norm_inf() * inverse));
    Some(Problem {
        singular_pivot: None,
        name: format!("G2 {}D k={k}", dimension.axes()),
        matrix,
        rhs,
        exact: Some(ExactSolution {
            x,
            rhs_rounded: false,
            inverse_norm_inf: Some(inverse),
            rcond,
        }),
    })
}

/// The shifted indefinite problem of G2 and what is known of it.
#[derive(Debug, Clone)]
pub struct Shifted {
    /// `T − σ I` with `x*` = [`integer_field`] and `b = fl((T − σ I) x*)`, so `rhs_rounded` is
    /// true. `inverse_norm_inf` is the bound of [`Shifted::inverse_norm_bound`].
    pub problem: Problem,
    /// The shift σ, midway between `λ_below` and `λ_(below+1)` of `T`.
    pub shift: f64,
    /// The number of eigenvalues of `T` below σ, which is the number of negative eigenvalues of
    /// `T − σ I`; the inertia is `(k − below, below, 0)`.
    pub below: usize,
    /// Half the gap `λ_(below+1) − λ_below` as computed, the distance from σ to the nearest
    /// eigenvalue of `T` up to [`EIGENVALUE_ERROR`].
    pub half_gap: f64,
}

impl Shifted {
    /// An upper bound of `‖(T − σ I)⁻¹‖∞`: `√k / (half_gap − 2 EIGENVALUE_ERROR)`, raised by
    /// 4 ε for its own rounding.
    ///
    /// Derivation: `‖M‖∞ ≤ √k ‖M‖₂` for any k × k matrix, and `‖(T − σ I)⁻¹‖₂` is the reciprocal
    /// of the smallest `|λⱼ − σ|`. That distance is at least the computed half gap minus the
    /// errors of the two eigenvalues and of rounding `2 − σ` into the stored diagonal (below
    /// 4 ε), which `2 EIGENVALUE_ERROR` covers.
    pub fn inverse_norm_bound(&self) -> f64 {
        let k = self.problem.matrix.size() as f64;
        k.sqrt() / (self.half_gap - 2.0 * EIGENVALUE_ERROR) * (1.0 + 4.0 * f64::EPSILON)
    }
}

/// `T − σ I` of size k with σ midway between the eigenvalues `λ_below` and `λ_(below+1)` of `T`,
/// for `1 ≤ below < k`; `None` otherwise.
///
/// σ is computed from [`tridiagonal_eigenvalue`] with `+`, `−`, `×` and `÷` only, so it is
/// bitwise reproducible. The stored diagonal is `fl(2 − σ)`, positive when σ < 2, which holds
/// for `below < k/2`; the off-diagonal entries are −1. The inertia is `(k − below, below, 0)`:
/// the stored matrix is `T − σ' I` with `|σ' − σ| ≤ 2 ε`, far smaller than the half gap.
pub fn shifted(k: usize, below: usize) -> Option<Shifted> {
    if below == 0 || below >= k {
        return None;
    }
    let lower = tridiagonal_eigenvalue(k, below)?;
    let upper = tridiagonal_eigenvalue(k, below + 1)?;
    let shift = 0.5 * (lower + upper);
    let half_gap = (shift - lower).min(upper - shift);
    let diagonal = 2.0 - shift;
    let mut triplets = Vec::with_capacity(3 * k);
    for i in 0..k {
        triplets.push((i, i, diagonal));
        if i > 0 {
            triplets.push((i, i - 1, -1.0));
        }
        if i + 1 < k {
            triplets.push((i, i + 1, -1.0));
        }
    }
    let matrix = SparseMatrix::from_triplets(k, triplets)
        .expect("tridiagonal neighbours lie inside the k unknowns");
    let x = integer_field(k);
    let rhs = matrix.multiply(&x);
    let mut shifted = Shifted {
        problem: Problem {
            singular_pivot: None,
            name: format!("G2 1D k={k} shifted below={below}"),
            matrix,
            rhs,
            exact: None,
        },
        shift,
        below,
        half_gap,
    };
    shifted.problem.exact = Some(ExactSolution {
        x,
        rhs_rounded: true,
        inverse_norm_inf: Some(shifted.inverse_norm_bound()),
        rcond: None,
    });
    Some(shifted)
}
