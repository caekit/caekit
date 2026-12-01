//! Acceptance criteria C1 to C10 and C12 of docs/conformance.md, recomputed from the original
//! matrix, right-hand side and solution.
//!
//! The ratios C1, C3, C4, C5 and C9 follow the LAPACK test routines DGET02, DGET07, DSYT01,
//! DGET04 and DGET07 (Reference-LAPACK, `TESTING/LIN`); docs/provenance.md cites them. A ratio
//! passes when it is below [`THRESH`]; C9 passes below 1.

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

/// C1, the solution residual ratio `‖b − A x‖₁ / (‖A‖₁ ‖x‖₁ ε)` of LAPACK DGET02.
///
/// As in DGET02, the ratio is `1/ε` when `‖A‖₁` or `‖x‖₁` is zero, and it has no factor n.
pub fn residual_ratio(a: &SparseMatrix, x: &[f64], b: &[f64]) -> f64 {
    let epsilon = f64::EPSILON;
    let a_norm = a.norm_one();
    let x_norm = vector_norm_one(x);
    if a_norm.is_nan() || a_norm <= 0.0 || x_norm.is_nan() || x_norm <= 0.0 {
        return 1.0 / epsilon;
    }
    let r_norm = vector_norm_one(&a.residual(x, b));
    ((r_norm / a_norm) / x_norm) / epsilon
}

/// C2, the normwise backward error `η = ‖b − A x‖∞ / (‖A‖∞ ‖x‖∞ + ‖b‖∞)` (Rigal and Gaches
/// 1967).
///
/// η is the smallest relative perturbation of A and b, measured in the ∞-norm, for which x is an
/// exact solution. It is 0 for a zero residual and +∞ for a nonzero residual with a zero
/// denominator. A direct solver passes when `η / ε` is below [`THRESH`]. An iterative solver is
/// gated by [`iterative_residual_gate`] instead, which implies `η ≤ rtol` for zero absolute
/// tolerance because the denominator is at least `‖b‖` (decision 2).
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

/// C3, the componentwise backward error `ω = maxᵢ |b − A x|ᵢ / (|A| |x| + |b|)ᵢ` (Oettli and
/// Prager 1964), with the underflow guard of LAPACK DGERFS.
///
/// For row i, with `nzᵢ` its number of stored entries plus one, `SAFE1 = nzᵢ · f64::MIN_POSITIVE`
/// and `SAFE2 = SAFE1 / ε`: a denominator above SAFE2 gives `|rᵢ| / denᵢ`, any other gives
/// `(|rᵢ| + SAFE1) / (denᵢ + SAFE1)`. DGERFS uses `NZ = N + 1` for every row; the row count plus
/// one is the CAEKit adaptation for sparse rows, documented in docs/conformance.md.
pub fn componentwise_backward_error(a: &SparseMatrix, x: &[f64], b: &[f64]) -> f64 {
    let residual = a.residual(x, b);
    let scale = a.abs_multiply(x);
    let mut omega = 0.0_f64;
    for row in 0..a.size() {
        let nz = (a.row(row).0.len() + 1) as f64;
        let safe1 = nz * f64::MIN_POSITIVE;
        let safe2 = safe1 / f64::EPSILON;
        let denominator = scale[row] + b[row].abs();
        let r = residual[row].abs();
        let ratio = if denominator > safe2 {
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
/// `UNFL` is `f64::MIN_POSITIVE` and `AXBI` the smallest entry of `|A| |x| + |b|`. DGET07 uses N
/// where this uses `nz`, the largest number of stored entries in a row, for the same reason as
/// [`componentwise_backward_error`]. A direct solver passes below [`THRESH`]; for an iterative
/// solver the value is reported only (decision 3).
pub fn componentwise_ratio(a: &SparseMatrix, x: &[f64], b: &[f64], omega: f64) -> f64 {
    let nz1 = (a.max_row_entries() + 1) as f64;
    let unfl = f64::MIN_POSITIVE;
    let axbi = a
        .abs_multiply(x)
        .into_iter()
        .zip(b)
        .map(|(scale, b)| scale + b.abs())
        .fold(f64::INFINITY, f64::min);
    omega / (nz1 * f64::EPSILON + nz1 * unfl / axbi.max(nz1 * unfl))
}

/// C5, the forward error ratio `‖x − x*‖∞ · RCOND / (‖x*‖∞ ε)` of LAPACK DGET04.
///
/// `rcond` must be the exact reciprocal condition number, analytic or from an explicit inverse,
/// never an estimate. As in DGET04, a negative `rcond` gives `1/ε`; a zero `x*` gives 0 when `x`
/// equals it and `1/ε` otherwise.
pub fn forward_error_ratio(x: &[f64], x_exact: &[f64], rcond: f64) -> f64 {
    let epsilon = f64::EPSILON;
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
    /// Whether the value meets the limit. A NaN value never does.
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
    /// C2 for a direct solver, [`normwise_backward_error`] divided by ε.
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
    /// The threshold in the convergence record against the one the settings define.
    ThresholdAgreement,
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
/// implies `η ≤ rtol` up to that allowance (decision 2).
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
/// As in DGET07, `‖x‖∞` is raised to at least `f64::MIN_POSITIVE`, and the ratio is `1/ε` when
/// the relative error exceeds the bound or would overflow.
pub fn forward_error_estimate_ratio(x: &[f64], x_exact: &[f64], ferr: f64) -> f64 {
    let epsilon = f64::EPSILON;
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

/// C4, the reconstruction ratio `‖P A Pᵀ − L D Lᵀ‖₁ / (n ‖A‖₁ ε)` of LAPACK DSYT01.
///
/// Returns `None` when the factors are malformed: the permutation is not a bijection of
/// `0..n`, L has an entry on or above the diagonal, the block widths do not add up to n, or a
/// size disagrees. As in DSYT01, a zero `‖A‖₁` gives 0 for an exact reconstruction and `1/ε`
/// otherwise.
pub fn reconstruction_ratio(a: &SparseMatrix, factors: &LdltFactors) -> Option<f64> {
    let n = a.size();
    if factors.lower.size() != n
        || !crate::symbolic::is_permutation(&factors.permutation, n)
        || factors.lower.entries().any(|(i, j, _)| j >= i)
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
    let difference = column_sums.into_iter().fold(0.0, f64::max);
    let a_norm = a.norm_one();
    let epsilon = f64::EPSILON;
    Some(if a_norm > 0.0 {
        ((difference / n as f64) / a_norm) / epsilon
    } else if difference == 0.0 {
        0.0
    } else {
        1.0 / epsilon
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
/// that is zero too). Bunch–Kaufman 2 × 2 pivots always have a negative determinant; other
/// pivoting rules need not.
pub fn inertia(blocks: &[DiagonalBlock]) -> Inertia {
    let mut inertia = Inertia::default();
    let mut count = |value: f64| {
        if value > 0.0 {
            inertia.positive += 1;
        } else if value < 0.0 {
            inertia.negative += 1;
        } else {
            inertia.zero += 1;
        }
    };
    for block in blocks {
        match *block {
            DiagonalBlock::One(d) => count(d),
            DiagonalBlock::Two([a, b, c]) => {
                let determinant = a * c - b * b;
                let trace = a + c;
                if determinant < 0.0 {
                    count(1.0);
                    count(-1.0);
                } else if determinant > 0.0 {
                    count(trace);
                    count(trace);
                } else {
                    count(0.0);
                    count(trace);
                }
            }
        }
    }
    inertia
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
/// after refinement step s. DGERFS takes another step only while `ω > ε`, `2ω ≤ ω_prev` (with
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
        omegas[s] > f64::EPSILON && 2.0 * omegas[s] <= previous && s < MAX_STEPS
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
