//! Acceptance criteria C1 to C10 and C12 of docs/conformance.md, recomputed from the original
//! matrix, right-hand side and solution.
//!
//! The ratios C1, C3, C4, C5 and C9 follow the LAPACK test routines DGET02, DGET07, DSYT01,
//! DGET04 and DGET07 (Reference-LAPACK, `TESTING/LIN`); docs/provenance.md cites them. A ratio
//! passes when it is below [`THRESH`]; C9 passes below 1. Every ratio and every guard taken from
//! LAPACK divides by [`LAPACK_EPS`], the unit LAPACK's own tests use, so that THRESH means the
//! same here as there.
//!
//! Every function that takes vectors panics when a vector does not have `a.size()` entries, or,
//! without a matrix, when `x` and `x_exact` differ in length. The harness checks the lengths of a
//! problem before it calls them.

use caekit_numerics::norm;

use crate::matrix::{SparseMatrix, vector_norm_inf, vector_norm_one};

/// Threshold of the scaled ratios C1, C2 (direct solvers), C3, C4 and C5: a ratio passes when it
/// is strictly below 30.
///
/// 30.0 is the THRESH that Reference-LAPACK ships in `TESTING/dtest.in`, and its drivers flag a
/// test ratio that reaches it. Adopting the same value makes a pass mean what it means for
/// LAPACK (decision 1 of docs/conformance.md).
pub const THRESH: f64 = 30.0;

/// Relative slack applied to a bound before it is compared with the quantity it bounds.
///
/// A bound and the measured error are each formed by a handful of binary64 operations, each
/// rounding by at most u = ε/2. Sixteen ε exceeds the accumulated rounding of those operations
/// with margin, so the comparison never fails because of the rounding of the comparison itself.
const BOUND_SLACK: f64 = 16.0 * f64::EPSILON;

/// The ε of every LAPACK-derived ratio and guard (C1, C2 for direct solvers, C3, C4, C5, C9 and
/// C10): `2⁻⁵³`, the unit roundoff of binary64.
///
/// Reference-LAPACK's `DLAMCH('Epsilon')` returns `EPSILON(0d0) * 0.5` under rounding to
/// nearest (`INSTALL/dlamch.f`), and DGET02, DGET04, DGET07, DSYT01 and DGERFS all divide by it.
/// `f64::EPSILON` is `2⁻⁵²`, twice as large; using it would make [`THRESH`] = 30 as lax as 60 in
/// LAPACK's units. Rounding-error bounds of this crate keep `f64::EPSILON`, which is not a LAPACK
/// quantity.
pub const LAPACK_EPS: f64 = f64::EPSILON / 2.0;

/// C1, the solution residual ratio `‖b − A x‖₁ / (‖A‖₁ ‖x‖₁ ε)` of LAPACK DGET02, with
/// ε = [`LAPACK_EPS`] and no factor n.
///
/// As in DGET02, the ratio is 0 for an empty matrix and `1/ε` when `‖A‖₁` or `‖x‖₁` is zero or
/// NaN. It is also 0 when the recomputed residual is exactly zero, checked first: x then solves
/// the binary64 system exactly, for example x = 0 for b = 0. DGET02 does not need that case,
/// because LAPACK never tests a zero solution; CAEKit departs from it so that an exact answer is
/// never judged wrong. A zero x with a nonzero b still gives `1/ε`.
pub fn residual_ratio(a: &SparseMatrix, x: &[f64], b: &[f64]) -> f64 {
    if a.size() == 0 {
        return 0.0;
    }
    let r_norm = vector_norm_one(&a.residual(x, b));
    if r_norm == 0.0 {
        return 0.0;
    }
    let a_norm = a.norm_one();
    let x_norm = vector_norm_one(x);
    if a_norm.is_nan() || a_norm <= 0.0 || x_norm.is_nan() || x_norm <= 0.0 {
        return 1.0 / LAPACK_EPS;
    }
    ((r_norm / a_norm) / x_norm) / LAPACK_EPS
}

/// C2, the normwise backward error `η = ‖b − A x‖∞ / (‖A‖∞ ‖x‖∞ + ‖b‖∞)` (Rigal and Gaches
/// 1967).
///
/// η is the smallest relative perturbation of A and b, measured in the ∞-norm, for which x is an
/// exact solution. It is 0 for a zero residual and +∞ for a nonzero residual with a zero
/// denominator. A direct solver passes when `η / ε` is below [`THRESH`], with ε =
/// [`LAPACK_EPS`]. An iterative solver is gated by [`iterative_residual_gate`] instead, in the
/// 2-norm: with zero absolute tolerance it bounds `‖r‖₂ / ‖b‖₂` by rtol. Because
/// `‖r‖∞ ≤ ‖r‖₂ ≤ rtol ‖b‖₂ ≤ rtol √n ‖b‖∞` and the denominator of η is at least `‖b‖∞`, the
/// reported η of an iterative answer is then at most `√n · rtol`, not rtol (decision 2).
pub fn normwise_backward_error(a: &SparseMatrix, x: &[f64], b: &[f64]) -> f64 {
    let r_norm = vector_norm_inf(&a.residual(x, b));
    if r_norm == 0.0 {
        return 0.0;
    }
    let denominator = a.norm_inf() * vector_norm_inf(x) + vector_norm_inf(b);
    if denominator > 0.0 {
        r_norm / denominator
    } else {
        f64::INFINITY
    }
}

/// The factor of `τᵢ`, 1000 as Arioli, Demmel and Duff (1989) propose; the same as
/// `caekit_numerics::SPARSE_BACKWARD_ERROR_FACTOR`.
pub const SPARSE_BACKWARD_ERROR_FACTOR: f64 = 1000.0;

/// The denominators of the sparse backward error of Arioli, Demmel and Duff (1989): row i keeps
/// `(|A| |x| + |b|)ᵢ` (a row of `ω₁`) unless it is positive and at most
/// `τᵢ = 1000 n ε (‖Aᵢ‖∞ ‖x‖∞ + |bᵢ|)`, with ε = [`LAPACK_EPS`]; then it takes
/// `(|A| |x|)ᵢ + ‖Aᵢ‖∞ ‖x‖∞` (a row of `ω₂`), and the second vector marks it. `τᵢ` is formed
/// with its small factor first, so that it overflows only when its exact value does. A
/// denominator that overflows is replaced by `f64::MAX`, which understates it, so the ratio stays
/// an upper bound of the exact one.
pub fn sparse_denominators(a: &SparseMatrix, x: &[f64], b: &[f64]) -> (Vec<f64>, Vec<bool>) {
    let n = a.size();
    let x_norm = vector_norm_inf(x);
    let magnitude = a.abs_multiply(x);
    (0..n)
        .map(|row| {
            let row_max = a.row(row).1.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
            let row_norm = row_max * x_norm;
            let componentwise = magnitude[row] + b[row].abs();
            let factor = SPARSE_BACKWARD_ERROR_FACTOR * n as f64 * LAPACK_EPS;
            let tau = factor * row_max * x_norm + factor * b[row].abs();
            if componentwise > 0.0 && componentwise <= tau {
                ((magnitude[row] + row_norm).min(f64::MAX), true)
            } else {
                (componentwise.min(f64::MAX), false)
            }
        })
        .unzip()
}

/// C3, the sparse backward error `ω = max(ω₁, ω₂) = maxᵢ |b − A x|ᵢ / dᵢ` of Arioli, Demmel and
/// Duff (1989), with the denominators `dᵢ` of [`sparse_denominators`]. On the rows of `ω₁` it is
/// the componentwise backward error of Oettli and Prager (1964).
///
/// With the underflow guard of LAPACK DGERFS: for row i, with `nzᵢ` its number of stored entries
/// plus one, `SAFE1 = nzᵢ · f64::MIN_POSITIVE` (DLAMCH's safe minimum) and `SAFE2 = SAFE1 / ε`
/// with ε = [`LAPACK_EPS`], a denominator above SAFE2 gives `|rᵢ| / dᵢ`, any other
/// `(|rᵢ| + SAFE1) / (dᵢ + SAFE1)`. DGERFS uses `NZ = N + 1` for every row; the row count plus
/// one is the CAEKit adaptation for sparse rows. A row whose residual is exactly 0 gives 0,
/// because it is solved exactly. The rows of `ω₂` are the CAEKit adaptation decided on
/// 2 December 2026 (docs/conformance.md, decision 3): with DGERFS's denominator, a row such as a
/// homogeneous constraint `x_v = 0` gives `ω = 1` for any computed `x_v` of the order of the
/// rounding, however small the residual.
pub fn componentwise_backward_error(a: &SparseMatrix, x: &[f64], b: &[f64]) -> f64 {
    let residual = a.residual(x, b);
    let (denominators, _) = sparse_denominators(a, x, b);
    let mut omega = 0.0_f64;
    for row in 0..a.size() {
        let nz = (a.row(row).0.len() + 1) as f64;
        let safe1 = nz * f64::MIN_POSITIVE;
        let safe2 = safe1 / LAPACK_EPS;
        let denominator = denominators[row];
        let r = residual[row].abs();
        let ratio = if r == 0.0 {
            0.0
        } else if denominator > safe2 {
            r / denominator
        } else {
            (r + safe1) / (denominator + safe1)
        };
        if ratio.is_nan() {
            return f64::NAN;
        }
        omega = omega.max(ratio);
    }
    omega
}

/// The scaled form of C3 that LAPACK DGET07 uses for its second test, `ω / ((nz+1) ε + (nz+1)
/// UNFL / max(AXBI, (nz+1) UNFL))`.
///
/// ε is [`LAPACK_EPS`], `UNFL` is `f64::MIN_POSITIVE` and `AXBI` the smallest positive
/// denominator of [`sparse_denominators`] (zero entries left out, as the rows they belong to are
/// exact). DGET07 uses N where this uses `nz`, the largest number of stored entries in a row, for
/// the same reason as [`componentwise_backward_error`]. A direct solver passes below [`THRESH`];
/// for an iterative solver the value is reported only (decision 3).
pub fn componentwise_ratio(a: &SparseMatrix, x: &[f64], b: &[f64], omega: f64) -> f64 {
    let nz1 = (a.max_row_entries() + 1) as f64;
    let unfl = f64::MIN_POSITIVE;
    let (denominators, _) = sparse_denominators(a, x, b);
    let axbi = denominators
        .into_iter()
        // A zero entry belongs to a row with a zero residual, which ω counts as exact; left in,
        // it would make the unit about 1 and the check vacuous.
        .filter(|&denominator| denominator > 0.0)
        .fold(f64::INFINITY, f64::min);
    omega / (nz1 * LAPACK_EPS + nz1 * unfl / axbi.max(nz1 * unfl))
}

/// C5, the forward error ratio `‖x − x*‖∞ · RCOND / (‖x*‖∞ ε)` of LAPACK DGET04, with ε =
/// [`LAPACK_EPS`].
///
/// `rcond` must be the exact reciprocal condition number, analytic or from an explicit inverse,
/// never an estimate. As in DGET04, a negative `rcond` gives `1/ε`; a zero `x*` gives 0 when `x`
/// equals it and `1/ε` otherwise.
pub fn forward_error_ratio(x: &[f64], x_exact: &[f64], rcond: f64) -> f64 {
    let epsilon = LAPACK_EPS;
    if rcond < 0.0 {
        return 1.0 / epsilon;
    }
    let x_norm = vector_norm_inf(x_exact);
    let difference = difference_norm_inf(x, x_exact);
    if x_norm.is_nan() || x_norm <= 0.0 {
        return if difference > 0.0 { 1.0 / epsilon } else { 0.0 };
    }
    let ratio = (difference / x_norm) * rcond;
    if ratio * epsilon < 1.0 {
        ratio / epsilon
    } else {
        ratio
    }
}

/// The forward error check that replaces C5 for an iterative solver (decision 2).
///
/// With `r = b − A x̂` and `A x_true = b`, the error is `x̂ − x_true = −A⁻¹ r`, so
/// `‖x̂ − x*‖∞ ≤ ‖A⁻¹‖∞ (‖r‖∞ + ‖b − A x*‖∞)`. The exact residual is bounded by the computed one
/// plus [`SparseMatrix::residual_rounding_bounds`]. When `rhs_rounded` is true, b was computed in
/// binary64 as `A x*`, and the same bound limits `‖b − A x*‖∞`; when false, b is exactly `A x*`.
/// Those bounds include gradual underflow, so the check holds for subnormal values too.
/// `inverse_norm_inf` must be an upper bound of `‖A⁻¹‖∞`, so the check needs no estimate.
pub fn forward_error_bound(
    a: &SparseMatrix,
    x: &[f64],
    b: &[f64],
    x_exact: &[f64],
    inverse_norm_inf: f64,
    rhs_rounded: bool,
) -> Check {
    let residual = vector_norm_inf(&a.residual(x, b));
    let residual_rounding = vector_norm_inf(&a.residual_rounding_bounds(x, b));
    let rhs_rounding = if rhs_rounded {
        vector_norm_inf(&a.residual_rounding_bounds(x_exact, &vec![0.0; b.len()]))
    } else {
        0.0
    };
    let bound = inverse_norm_inf * (residual + residual_rounding + rhs_rounding);
    let error = difference_norm_inf(x, x_exact);
    Check::at_most(
        Criterion::ForwardErrorBound,
        error,
        bound * (1.0 + BOUND_SLACK),
    )
}

/// Outcome of a check: the criterion, the measured value and the limit it is held to.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Check {
    /// What was checked.
    pub criterion: Criterion,
    /// The recomputed value.
    pub value: f64,
    /// The limit: a strict upper bound for the ratios, an inclusive one for residuals and
    /// forward errors, as each constructor states.
    pub limit: f64,
    /// Whether the value meets the limit. For a gated check ([`Check::below`],
    /// [`Check::at_most`]) a NaN value never does; a [`Check::reported`] value always holds, NaN
    /// included, because it is not gated (decision 3).
    pub holds: bool,
}

impl Check {
    /// A check that holds when `value < limit`.
    pub fn below(criterion: Criterion, value: f64, limit: f64) -> Self {
        Self {
            criterion,
            value,
            limit,
            holds: value < limit,
        }
    }

    /// A check that holds when `value <= limit`.
    pub fn at_most(criterion: Criterion, value: f64, limit: f64) -> Self {
        Self {
            criterion,
            value,
            limit,
            holds: value <= limit,
        }
    }

    /// A value that is reported but not gated; it always holds.
    pub fn reported(criterion: Criterion, value: f64) -> Self {
        Self {
            criterion,
            value,
            limit: f64::INFINITY,
            holds: true,
        }
    }
}

/// The criteria of docs/conformance.md that a [`Check`] can record.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Criterion {
    /// C1, [`residual_ratio`].
    ResidualRatio,
    /// C2 for a direct solver, [`normwise_backward_error`] divided by [`LAPACK_EPS`].
    BackwardErrorRatio,
    /// C2 reported for an iterative solver, [`normwise_backward_error`].
    NormwiseBackwardError,
    /// C2 for an iterative solver, [`iterative_residual_gate`].
    ResidualThreshold,
    /// C3, [`componentwise_ratio`].
    ComponentwiseRatio,
    /// C4, [`reconstruction_ratio`].
    ReconstructionRatio,
    /// C5 for a direct solver, [`forward_error_ratio`].
    ForwardErrorRatio,
    /// C5 replaced for an iterative solver, [`forward_error_bound`].
    ForwardErrorBound,
    /// C9, [`forward_error_estimate_ratio`].
    ForwardErrorEstimate,
    /// C12, [`residual_agreement`].
    ResidualAgreement,
    /// The threshold in the convergence record against the one the solver's declared settings
    /// define.
    ThresholdAgreement,
    /// The tolerances an iterative solver declares are valid: `0 < relative < 1` and `absolute`
    /// finite and nonnegative, as `LinearSettings::validate` requires. The value is 0 when they
    /// are and 1 when they are not.
    DeclaredTolerance,
    /// C8, the pivot at which a direct solver refused a singular problem against the predicted
    /// one. The value is the reported pivot, or NaN when none was reported.
    BreakdownPivot,
}

/// C12, agreement of the residual norm a solver reports with the one the harness recomputes.
///
/// Both are 2-norms of `b − A x` for the same x, summed in possibly different orders. Each
/// computed residual vector differs from the exact one by at most
/// [`SparseMatrix::residual_rounding_bounds`] per row, so the two vectors differ by at most
/// twice the 2-norm of those bounds. [`caekit_numerics::norm`] sums n scaled squares, each
/// rounded once, and takes a correctly rounded square root, which halves the relative error of the
/// sum: about `(n/4 + 1/2) ε`, below n ε for every n ≥ 1, in each norm. The allowance is the sum
/// of both terms. A reported value that is not finite never agrees.
pub fn residual_agreement(a: &SparseMatrix, x: &[f64], b: &[f64], reported: f64) -> Check {
    let recomputed = norm(&a.residual(x, b));
    let rounding = norm(&a.residual_rounding_bounds(x, b));
    let n = a.size() as f64;
    let allowance = 2.0 * rounding + 2.0 * n * f64::EPSILON * reported.max(recomputed);
    let difference = (reported - recomputed).abs();
    let mut check = Check::at_most(Criterion::ResidualAgreement, difference, allowance);
    check.holds &= reported.is_finite() && recomputed.is_finite();
    check
}

/// The convergence threshold `max(atol, rtol ‖b‖₂)` that `caekit-numerics` promises for its
/// iterative solves.
pub fn residual_threshold(b: &[f64], relative: f64, absolute: f64) -> f64 {
    absolute.max(relative * norm(b))
}

/// C2 for an iterative solver: the recomputed `‖b − A x‖₂` is at most the threshold the settings
/// define, plus the rounding allowance of [`residual_agreement`].
///
/// The allowance covers a solver whose own residual lies just below the threshold while the
/// harness's, summed in another order, lies just above it. With zero absolute tolerance the gate
/// bounds `‖r‖₂ / ‖b‖₂` by rtol up to that allowance, which bounds the ∞-norm η of
/// [`normwise_backward_error`] by `√n · rtol` (decision 2).
pub fn iterative_residual_gate(a: &SparseMatrix, x: &[f64], b: &[f64], threshold: f64) -> Check {
    let recomputed = norm(&a.residual(x, b));
    let rounding = norm(&a.residual_rounding_bounds(x, b));
    let n = a.size() as f64;
    let limit = threshold + 2.0 * rounding + 2.0 * n * f64::EPSILON * recomputed;
    Check::at_most(Criterion::ResidualThreshold, recomputed, limit)
}

/// C9, the ratio `‖x − x*‖∞ / (‖x‖∞ FERR)` of the first test of LAPACK DGET07, which passes below
/// 1.
///
/// As in DGET07, `‖x‖∞` is raised to at least `f64::MIN_POSITIVE`, and the ratio is
/// `1/ε` (ε = [`LAPACK_EPS`]) when the relative error exceeds the bound or would overflow. The
/// test passes when the ratio is strictly below 1, so an error equal to FERR fails.
pub fn forward_error_estimate_ratio(x: &[f64], x_exact: &[f64], ferr: f64) -> f64 {
    let epsilon = LAPACK_EPS;
    let unfl = f64::MIN_POSITIVE;
    let x_norm = vector_norm_inf(x).max(unfl);
    let difference = difference_norm_inf(x, x_exact);
    if !(x_norm > 1.0 || difference <= x_norm / unfl) {
        return 1.0 / epsilon;
    }
    if difference / x_norm <= ferr {
        (difference / x_norm) / ferr
    } else {
        1.0 / epsilon
    }
}

/// A diagonal block of the D factor of `P A Pᵀ = L D Lᵀ`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum DiagonalBlock {
    /// A 1 × 1 pivot.
    One(f64),
    /// A symmetric 2 × 2 pivot `[[a, b], [b, c]]`, given as `[a, b, c]`.
    Two([f64; 3]),
}

impl DiagonalBlock {
    fn width(self) -> usize {
        match self {
            Self::One(_) => 1,
            Self::Two(_) => 2,
        }
    }
}

/// A symmetric factorization `P A Pᵀ = L D Lᵀ` to be checked by C4 and C6.
#[derive(Debug, Clone)]
pub struct LdltFactors {
    /// Row `i` of `P A Pᵀ` is row `permutation[i]` of A.
    pub permutation: Vec<usize>,
    /// The strictly lower part of the unit lower triangular L; its diagonal of ones is implied
    /// and stored entries on or above the diagonal are an error of the factorization.
    pub lower: SparseMatrix,
    /// The blocks of D in order along the diagonal; their widths add up to n.
    pub blocks: Vec<DiagonalBlock>,
}

/// C4, the reconstruction ratio `‖P A Pᵀ − L D Lᵀ‖₁ / (n ‖A‖₁ ε)` of LAPACK DSYT01, with ε =
/// [`LAPACK_EPS`].
///
/// Returns `None` when the factors are malformed: the permutation is not a bijection of
/// `0..n`, L has an entry on or above the diagonal or a value that is not finite, a block of D
/// is not finite, the block widths do not add up to n, or a size disagrees. A NaN in A gives a
/// NaN ratio, which fails the threshold. As in DSYT01, a zero `‖A‖₁` gives 0 for an exact
/// reconstruction and `1/ε` otherwise.
pub fn reconstruction_ratio(a: &SparseMatrix, factors: &LdltFactors) -> Option<f64> {
    let n = a.size();
    if factors.lower.size() != n
        || !crate::symbolic::is_permutation(&factors.permutation, n)
        || factors
            .lower
            .entries()
            .any(|(i, j, value)| j >= i || !value.is_finite())
        || !factors.blocks.iter().all(|block| match *block {
            DiagonalBlock::One(d) => d.is_finite(),
            DiagonalBlock::Two(entries) => entries.iter().all(|value| value.is_finite()),
        })
        || factors
            .blocks
            .iter()
            .map(|block| block.width())
            .sum::<usize>()
            != n
    {
        return None;
    }
    // Columns of the unit lower triangular factor, diagonal first.
    let mut columns: Vec<Vec<(usize, f64)>> = (0..n).map(|j| vec![(j, 1.0)]).collect();
    for (i, j, value) in factors.lower.entries() {
        columns[j].push((i, value));
    }
    let mut product = std::collections::BTreeMap::<(usize, usize), f64>::new();
    let mut add_outer = |left: &[(usize, f64)], right: &[(usize, f64)], scale: f64| {
        for &(i, li) in left {
            for &(j, rj) in right {
                *product.entry((i, j)).or_insert(0.0) += li * scale * rj;
            }
        }
    };
    let mut k = 0;
    for block in &factors.blocks {
        match *block {
            DiagonalBlock::One(d) => add_outer(&columns[k], &columns[k], d),
            DiagonalBlock::Two([p, q, s]) => {
                add_outer(&columns[k], &columns[k], p);
                add_outer(&columns[k], &columns[k + 1], q);
                add_outer(&columns[k + 1], &columns[k], q);
                add_outer(&columns[k + 1], &columns[k + 1], s);
            }
        }
        k += block.width();
    }
    let mut inverse = vec![0; n];
    for (new, &old) in factors.permutation.iter().enumerate() {
        inverse[old] = new;
    }
    for (i, j, value) in a.entries() {
        *product.entry((inverse[i], inverse[j])).or_insert(0.0) -= value;
    }
    let mut column_sums = vec![0.0_f64; n];
    for ((_, j), value) in product {
        column_sums[j] += value.abs();
    }
    let difference = crate::matrix::vector_norm_inf(&column_sums);
    let a_norm = a.norm_one();
    let epsilon = LAPACK_EPS;
    Some(if a_norm.is_nan() || difference.is_nan() {
        f64::NAN
    } else if a_norm > 0.0 {
        ((difference / n as f64) / a_norm) / epsilon
    } else if difference == 0.0 {
        0.0
    } else {
        1.0 / epsilon
    })
}

/// A factorization `P A Q = L U` to be checked by C4 in its LU form.
#[derive(Debug, Clone)]
pub struct LuFactors {
    /// Row `k` of `P A Q` is row `row_order[k]` of A.
    pub row_order: Vec<usize>,
    /// Column `k` of `P A Q` is column `column_order[k]` of A.
    pub column_order: Vec<usize>,
    /// The strictly lower part of the unit lower triangular L, in the elimination numbering.
    pub lower: SparseMatrix,
    /// U with its diagonal, in the elimination numbering; entries below the diagonal are an
    /// error of the factorization.
    pub upper: SparseMatrix,
}

/// C4 in the LU form of LAPACK DGET01, `‖P A Q − L U‖₁ / (n ‖A‖₁ ε)`, with ε = [`LAPACK_EPS`].
///
/// Returns `None` when the factors are malformed: a permutation is not a bijection of `0..n`, L
/// has an entry on or above the diagonal, U one below it, a value is not finite, or a size
/// disagrees. A zero `‖A‖₁` gives 0 for an exact reconstruction and `1/ε` otherwise, as in DGET01.
pub fn lu_reconstruction_ratio(a: &SparseMatrix, factors: &LuFactors) -> Option<f64> {
    let n = a.size();
    if factors.lower.size() != n
        || factors.upper.size() != n
        || !crate::symbolic::is_permutation(&factors.row_order, n)
        || !crate::symbolic::is_permutation(&factors.column_order, n)
        || factors
            .lower
            .entries()
            .any(|(i, j, value)| j >= i || !value.is_finite())
        || factors
            .upper
            .entries()
            .any(|(i, j, value)| i > j || !value.is_finite())
    {
        return None;
    }
    // Columns of L with the unit diagonal, and rows of U.
    let mut l_columns: Vec<Vec<(usize, f64)>> = (0..n).map(|k| vec![(k, 1.0)]).collect();
    for (i, k, value) in factors.lower.entries() {
        l_columns[k].push((i, value));
    }
    let mut u_rows: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
    for (k, j, value) in factors.upper.entries() {
        u_rows[k].push((j, value));
    }
    let mut product = std::collections::BTreeMap::<(usize, usize), f64>::new();
    for k in 0..n {
        for &(i, l) in &l_columns[k] {
            for &(j, u) in &u_rows[k] {
                *product.entry((i, j)).or_insert(0.0) += l * u;
            }
        }
    }
    let mut row_position = vec![0; n];
    for (k, &row) in factors.row_order.iter().enumerate() {
        row_position[row] = k;
    }
    let mut column_position = vec![0; n];
    for (k, &column) in factors.column_order.iter().enumerate() {
        column_position[column] = k;
    }
    for (i, j, value) in a.entries() {
        *product
            .entry((row_position[i], column_position[j]))
            .or_insert(0.0) -= value;
    }
    let mut column_sums = vec![0.0_f64; n];
    for ((_, j), value) in product {
        column_sums[j] += value.abs();
    }
    let difference = crate::matrix::vector_norm_inf(&column_sums);
    let a_norm = a.norm_one();
    Some(if a_norm.is_nan() || difference.is_nan() {
        f64::NAN
    } else if a_norm > 0.0 {
        ((difference / n as f64) / a_norm) / LAPACK_EPS
    } else if difference == 0.0 {
        0.0
    } else {
        1.0 / LAPACK_EPS
    })
}

/// The inertia of a symmetric matrix: the numbers of positive, negative and zero eigenvalues.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Inertia {
    /// Number of positive eigenvalues.
    pub positive: usize,
    /// Number of negative eigenvalues.
    pub negative: usize,
    /// Number of zero eigenvalues.
    pub zero: usize,
}

/// C6, the inertia of D, which equals that of A by Sylvester's law of inertia.
///
/// A 2 × 2 block `[[a, b], [b, c]]` is counted by the signs of its eigenvalues: a negative
/// determinant `ac − b²` gives one of each sign; a positive one gives two of the sign of `a + c`;
/// a zero determinant gives one zero and one eigenvalue of the sign of `a + c` (two zeros when
/// that is zero too). The sign of the determinant is decided exactly, from the integer mantissas
/// and exponents of a, b and c, because a rounded `a * c − b * b` can have the wrong sign: for
/// `[[3, 1], [1, fl(1/3)]]` it is 0 although the determinant is −2⁻⁵⁴. The sign of `a + c` is that
/// of its rounded sum, which rounding never changes. Bunch–Kaufman 2 × 2 pivots always have a
/// negative determinant; other pivoting rules need not.
///
/// Returns `None` when a pivot is not finite, which is a malformed factor, not a zero eigenvalue.
pub fn inertia(blocks: &[DiagonalBlock]) -> Option<Inertia> {
    let mut inertia = Inertia::default();
    let mut count = |sign: std::cmp::Ordering| match sign {
        std::cmp::Ordering::Greater => inertia.positive += 1,
        std::cmp::Ordering::Less => inertia.negative += 1,
        std::cmp::Ordering::Equal => inertia.zero += 1,
    };
    let sign = |value: f64| value.partial_cmp(&0.0).expect("finite values were checked");
    for block in blocks {
        match *block {
            DiagonalBlock::One(d) => {
                if !d.is_finite() {
                    return None;
                }
                count(sign(d));
            }
            DiagonalBlock::Two([a, b, c]) => {
                if !(a.is_finite() && b.is_finite() && c.is_finite()) {
                    return None;
                }
                let trace = sign(a + c);
                match determinant_sign(a, b, c) {
                    std::cmp::Ordering::Less => {
                        count(std::cmp::Ordering::Greater);
                        count(std::cmp::Ordering::Less);
                    }
                    std::cmp::Ordering::Greater => {
                        count(trace);
                        count(trace);
                    }
                    std::cmp::Ordering::Equal => {
                        count(std::cmp::Ordering::Equal);
                        count(trace);
                    }
                }
            }
        }
    }
    Some(inertia)
}

/// The exact sign of `a c − b²` for finite a, b and c.
fn determinant_sign(a: f64, b: f64, c: f64) -> std::cmp::Ordering {
    use std::cmp::Ordering;
    let ac_sign = sign_of(a) * sign_of(c);
    if b == 0.0 {
        return ac_sign.cmp(&0);
    }
    // b² > 0, so a c ≤ 0 makes the determinant negative.
    if ac_sign <= 0 {
        return Ordering::Less;
    }
    let (ma, ea) = mantissa_exponent(a);
    let (mb, eb) = mantissa_exponent(b);
    let (mc, ec) = mantissa_exponent(c);
    // |a c| = mp 2^ep and b² = mq 2^eq exactly; the mantissas have at most 106 bits.
    let (mp, ep) = (u128::from(ma) * u128::from(mc), ea + ec);
    let (mq, eq) = (u128::from(mb) * u128::from(mb), 2 * eb);
    let top = |m: u128, e: i32| (128 - m.leading_zeros()) as i32 + e;
    match top(mp, ep).cmp(&top(mq, eq)) {
        Ordering::Equal => {
            // Same leading bit position: shift the one with the larger exponent down to the
            // other's exponent, which cannot overflow because both then have the same length.
            if ep >= eq {
                (mp << (ep - eq) as u32).cmp(&mq)
            } else {
                mp.cmp(&(mq << (eq - ep) as u32))
            }
        }
        unequal => unequal,
    }
}

/// −1, 0 or 1 for a finite value.
fn sign_of(value: f64) -> i32 {
    if value > 0.0 {
        1
    } else if value < 0.0 {
        -1
    } else {
        0
    }
}

/// `|value| = m · 2^e` exactly, for a finite nonzero value.
fn mantissa_exponent(value: f64) -> (u64, i32) {
    let bits = value.abs().to_bits();
    let exponent = (bits >> 52) as i32;
    let fraction = bits & ((1 << 52) - 1);
    if exponent == 0 {
        (fraction, -1074)
    } else {
        (fraction | (1 << 52), exponent - 1075)
    }
}

/// A violation of the refinement rule C10.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RefinementViolation {
    /// The history is empty or holds a NaN.
    Malformed,
    /// More than five refinement steps were taken.
    TooManySteps,
    /// A step was taken although the rule required stopping before it; the index is the step.
    StepAfterStop(usize),
    /// The refinement stopped although the rule allowed another step.
    StoppedEarly,
    /// The returned iterate is not the one with the smallest backward error.
    NotTheBest,
}

/// C10, the iterative refinement rule of LAPACK DGERFS, with the smallest backward error
/// returned.
///
/// `omegas[0]` is the componentwise backward error of the initial solve and `omegas[s]` that
/// after refinement step s. DGERFS takes another step only while `ω > ε` (ε =
/// [`LAPACK_EPS`]), `2ω ≤ ω_prev` (with
/// `ω_prev = 3` before the first step) and at most five steps have been taken. The rule does not
/// make ω monotone, so `returned` must index the first smallest entry.
pub fn refinement_rule(omegas: &[f64], returned: usize) -> Result<(), RefinementViolation> {
    if omegas.is_empty() || omegas.iter().any(|omega| omega.is_nan()) {
        return Err(RefinementViolation::Malformed);
    }
    const MAX_STEPS: usize = 5;
    let steps = omegas.len() - 1;
    if steps > MAX_STEPS {
        return Err(RefinementViolation::TooManySteps);
    }
    let continues = |s: usize| {
        let previous = if s == 0 { 3.0 } else { omegas[s - 1] };
        omegas[s] > LAPACK_EPS && 2.0 * omegas[s] <= previous && s < MAX_STEPS
    };
    if let Some(s) = (0..steps).find(|&s| !continues(s)) {
        return Err(RefinementViolation::StepAfterStop(s + 1));
    }
    if continues(steps) {
        return Err(RefinementViolation::StoppedEarly);
    }
    let best = omegas.iter().enumerate().fold(
        0,
        |best, (s, &omega)| if omega < omegas[best] { s } else { best },
    );
    if returned != best {
        return Err(RefinementViolation::NotTheBest);
    }
    Ok(())
}

fn difference_norm_inf(x: &[f64], y: &[f64]) -> f64 {
    assert_eq!(x.len(), y.len(), "vectors must have the same length");
    x.iter().zip(y).fold(0.0, |norm: f64, (x, y)| {
        let difference = (x - y).abs();
        if difference.is_nan() || norm.is_nan() {
            f64::NAN
        } else {
            norm.max(difference)
        }
    })
}
