//! The direct solve of symmetric indefinite systems with a known sign structure, such as saddle
//! point and constraint systems, by a regularized quasidefinite LDLᵀ factorization.

use crate::direct::{
    ACCEPTANCE_THRESHOLD, FactorizationError, LdltFactorization, StoredMatrix, UNIT_ROUNDOFF,
    backward_error_limit, breakdown, condition_is_acceptable, estimate_inverse_norm_one,
    normwise_ratios, omega_two, refine_with,
};
use crate::{Convergence, SparseAssembly, StopReason, approximate_minimum_degree, norm};

/// The sign that an unknown takes in a symmetric quasidefinite system `[[H, Bᵀ], [B, −G]]`:
/// positive for the unknowns of `H` (for example velocities or displacements), negative for
/// those of `−G` (for example pressures or Lagrange multipliers). The caller knows the structure
/// of its equations; the solver does not infer it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum UnknownSign {
    /// The unknown belongs to the positive block.
    Positive,
    /// The unknown belongs to the negative block.
    Negative,
}

/// The static regularization `δ = 2⁻²⁶ ≈ 1.5e-8`, about the square root of `f64::EPSILON`, added
/// to the diagonal of the equilibrated matrix with the sign of each unknown.
///
/// It makes the factored matrix quasidefinite, so its LDLᵀ factorization exists in every
/// symmetric order. The refinement against the original matrix removes its effect: each step
/// multiplies the error by about `δ ‖Â⁻¹‖`, where `Â` is the equilibrated original matrix, so
/// the answer converges when `Â` is well conditioned against `1/δ`, and is refused otherwise.
/// A larger δ stabilizes the factorization more and converges more slowly. The square root of
/// the unit roundoff is CAEKit's choice between the two, a common one for regularized
/// quasidefinite factorizations; its measured limit is stated at
/// [`SparseAssembly::solve_quasidefinite`].
pub const STATIC_REGULARIZATION: f64 = 1.0 / 67_108_864.0;

/// The most refinement steps of a regularized solve. Each step contracts the error by about
/// `δ ‖Â⁻¹‖` instead of by the rounding of an exact factorization, so the five steps of LAPACK
/// DGERFS reach working precision only for a contraction below about 0.002; ten steps allow
/// about 0.03, that is `‖Â⁻¹‖` up to about 2·10⁶ (measured limit at
/// [`SparseAssembly::solve_quasidefinite`]).
pub const MAX_REGULARIZED_REFINEMENT_STEPS: usize = 10;

/// The number of inverse iteration steps of the singularity test of
/// [`SparseAssembly::solve_quasidefinite`].
pub const SINGULARITY_ITERATIONS: usize = 8;

/// The growth `‖K⁻¹ w‖₂ / ‖w‖₂` of inverse iteration with `K = Â + δ diag(sᵢ)` above which the
/// equilibrated matrix `Â` is refused as singular: `1/(2δ)`.
///
/// Derivation. `K` and `Â` are symmetric and differ by `δ diag(sᵢ)`, of 2-norm δ, so by Weyl's
/// inequality every eigenvalue of `K` lies within δ of one of `Â`. A singular `Â` therefore gives
/// `K` an eigenvalue of magnitude at most δ, and `‖K⁻¹‖₂ ≥ 1/δ`. If instead every eigenvalue of
/// `Â` is at least `3δ` in magnitude, every eigenvalue of `K` is at least `2δ`, so
/// `‖K⁻¹‖₂ ≤ 1/(2δ)` and the growth, a lower bound of `‖K⁻¹‖₂`, cannot exceed the limit. Between
/// the two the matrix is refused or not; the refinement of such a matrix contracts by a third or
/// more per step and would not reach working precision anyway.
pub const SINGULARITY_GROWTH_LIMIT: f64 = 0.5 / STATIC_REGULARIZATION;

/// The growth of inverse iteration with the factors of `K` after [`SINGULARITY_ITERATIONS`]
/// steps, from a fixed vector without structure; `None` for `n = 0`.
///
/// Inverse iteration converges to the eigenvector of the eigenvalue of `K` smallest in magnitude,
/// at the ratio of the two smallest magnitudes per step. For a singular `Â` that eigenvalue is
/// at most δ, and the next is in practice orders of magnitude larger, so even a start vector
/// orthogonal to the null space converges within a few steps: the rounding of each solve adds a
/// component of order u along it, which the next steps amplify by the ratio. The start vector,
/// `frac((i + 1)² φ) − 1/2` with φ the golden ratio, is fixed, so the test is deterministic; it is
/// not linear in i, so that no integer null vector with a simple pattern, such as
/// `(1, −1, −1, 1)` on consecutive unknowns, is exactly orthogonal to it.
fn inverse_iteration_growth(factor: &LdltFactorization, n: usize) -> Option<f64> {
    if n == 0 {
        return None;
    }
    const PHI: f64 = 1.618_033_988_749_895;
    let mut w: Vec<f64> = (0..n)
        .map(|i| {
            let t = ((i + 1) * (i + 1)) as f64 * PHI;
            t - t.floor() - 0.5
        })
        .collect();
    let mut growth = 0.0;
    for _ in 0..SINGULARITY_ITERATIONS {
        let w_norm = norm(&w);
        let y = factor.solve(&w)?;
        let y_norm = norm(&y);
        growth = y_norm / w_norm;
        if !(growth.is_finite() && y_norm > 0.0) {
            return Some(f64::INFINITY);
        }
        w = y.into_iter().map(|value| value / y_norm).collect();
    }
    Some(growth)
}

impl SparseAssembly {
    /// Solves `A x = b` for a symmetric indefinite `A` whose unknowns have the signs `signs`, by
    /// a regularized quasidefinite LDLᵀ factorization with refinement against `A` itself.
    ///
    /// Method, in order:
    ///
    /// 1. Equilibrate symmetrically, `Â = S A S` with `S = diag(1/√maxⱼ|aᵢⱼ|)`, so that every
    ///    entry of `Â` is at most 1 in magnitude (for a symmetric `A`,
    ///    `|âᵢⱼ| ≤ √(|aᵢⱼ| / maxₖ|aᵢₖ|) · √(|aᵢⱼ| / maxₖ|aⱼₖ|)`), and a row whose largest entry is
    ///    on the diagonal has largest entry 1. One pass does not normalize every row. The diagonal
    ///    of a saddle point system can be zero, so the diagonal scaling of
    ///    [`SparseAssembly::solve_direct`] does not apply. A row with no nonzero entry is refused.
    /// 2. Factor `Â + δ diag(sᵢ)`, `sᵢ = ±1` from `signs` and `δ =` [`STATIC_REGULARIZATION`],
    ///    in the approximate minimum degree order. A pivot whose sign differs from that of its
    ///    unknown refuses the solve with `pivot_breakdown_row`: the matrix does not have the
    ///    declared structure.
    /// 3. Refine `x` against `A`, at most [`MAX_REGULARIZED_REFINEMENT_STEPS`] steps. The rule
    ///    of [`LdltFactorization::solve_refined`] applies, with one departure: a step is also
    ///    taken when ω did not halve but the residual 2-norm did, because a row passing from ω₁
    ///    to ω₂ can hold ω for a step while the regularized refinement still contracts.
    /// 4. Accept the answer as [`SparseAssembly::solve_direct`] does, from the original `A` and
    ///    `b`: the sparse backward error, the residual threshold and the normwise ratios.
    /// 5. Test for singularity: [`SINGULARITY_ITERATIONS`] steps of inverse iteration with the
    ///    regularized matrix, refused above [`SINGULARITY_GROWTH_LIMIT`], whose derivation shows
    ///    that a singular `Â` exceeds it once the iteration has converged. A singular `A`, such
    ///    as a Stokes system whose pressure is determined only up to a constant, is therefore
    ///    refused even when `b` is consistent, instead of being answered with the solution that
    ///    the regularization picks.
    /// 6. Estimate the reciprocal condition number of `Â` (not of the regularized matrix): each
    ///    solve of the estimator is itself refined against `Â`, and a solve that does not reach
    ///    the backward error limit refuses the stage. An estimate below [`UNIT_ROUNDOFF`]
    ///    refuses as well; step 5 and this refinement already refuse every matrix that would
    ///    fail it, so the threshold is kept as decision 4 requires but does not decide in
    ///    practice.
    ///
    /// **Limit.** Each refinement step contracts the error by about `δ ‖Â⁻¹‖`, so a nonsingular
    /// but ill-conditioned `Â` is refused, not solved. Measured on 36,000 generated saddle
    /// point systems (docs/conformance.md, section 3d): every one with `‖Â⁻¹‖₁` below 10⁶ was
    /// solved, 201 of 217 between 10⁶ and 10⁷, and none above. A general indefinite solve
    /// with pivoting, planned after release 0.1.0, will not have this limit.
    ///
    /// The signs of `D` are those of `Â + δ diag(sᵢ)` by construction; they are not the inertia
    /// of `A`, and the record does not report them as such. On refusal the stage stops with
    /// [`StopReason::NumericalBreakdown`], a diagnostic and a vector of zeros. The record sets
    /// `static_regularization` to δ once the factorization completed.
    pub fn solve_quasidefinite(
        self,
        rhs: &[f64],
        signs: &[UnknownSign],
        stage: &str,
        residual_unit: &str,
    ) -> (Vec<f64>, Convergence) {
        let n = self.rows.len();
        let mut record = Convergence::new(stage, "regularized_quasidefinite_ldlt", residual_unit);
        let refused = vec![0.0; n];
        if rhs.len() != n || signs.len() != n {
            let diagnostic = format!(
                "the right-hand side has {} entries and the signs {}, not {n}",
                rhs.len(),
                signs.len()
            );
            return (refused, breakdown(record, diagnostic));
        }
        if !rhs.iter().all(|value| value.is_finite()) {
            let diagnostic = "a right-hand side entry is not finite".to_owned();
            return (refused, breakdown(record, diagnostic));
        }
        if self.invalid {
            let diagnostic =
                FactorizationError::Structure(crate::InvalidStructure::InvalidAssembly).to_string();
            return (refused, breakdown(record, diagnostic));
        }
        if self
            .rows
            .iter()
            .any(|row| row.values().any(|value| !value.is_finite()))
        {
            let diagnostic = FactorizationError::NotFinite.to_string();
            return (refused, breakdown(record, diagnostic));
        }
        let matrix = StoredMatrix::from_rows(&self.rows);

        // 1. Equilibration.
        let mut scale = Vec::with_capacity(n);
        for row in 0..n {
            let largest = matrix
                .row(row)
                .fold(0.0_f64, |largest, (_, value)| largest.max(value.abs()));
            if largest == 0.0 {
                let diagnostic = format!("row {row} has no nonzero entry; the matrix is singular");
                return (refused, breakdown(record, diagnostic));
            }
            scale.push(1.0 / largest.sqrt());
        }
        let negative: Vec<bool> = signs
            .iter()
            .map(|&sign| sign == UnknownSign::Negative)
            .collect();
        let mut equilibrated = SparseAssembly::new(n);
        let mut regularized = SparseAssembly::new(n);
        for row in 0..n {
            for (column, value) in matrix.row(row) {
                let entry = scale[row] * value * scale[column];
                equilibrated.add(row, column, entry);
                regularized.add(row, column, entry);
            }
            let shift = if negative[row] {
                -STATIC_REGULARIZATION
            } else {
                STATIC_REGULARIZATION
            };
            regularized.add(row, row, shift);
        }

        // 2. Factorization of the regularized matrix.
        let ordering = match regularized.pattern() {
            Ok(pattern) => approximate_minimum_degree(&pattern),
            Err(error) => {
                return (refused, breakdown(record, error.to_string()));
            }
        };
        let factor = match LdltFactorization::factor_signed(&regularized, ordering, &negative) {
            Ok(factor) => factor,
            Err(error) => {
                let diagnostic = match error {
                    FactorizationError::PivotBreakdown { row, pivot, .. } => {
                        record.pivot_breakdown_row = Some(row);
                        let expected = if negative[row] {
                            "negative"
                        } else {
                            "positive"
                        };
                        format!(
                            "the pivot of row {row} is {pivot:e}, not {expected} as its declared \
                             sign requires; the matrix is not quasidefinite with these signs \
                             after regularization"
                        )
                    }
                    other => other.to_string(),
                };
                return (refused, breakdown(record, diagnostic));
            }
        };
        record.static_regularization = Some(STATIC_REGULARIZATION);
        // A⁻¹ = S Â⁻¹ S, approximated with the factors of the regularized Â.
        let approximate_inverse = |v: &[f64]| {
            let scaled: Vec<f64> = v.iter().zip(&scale).map(|(v, s)| v * s).collect();
            let mut y = factor.solve(&scaled)?;
            for (y, s) in y.iter_mut().zip(&scale) {
                *y *= s;
            }
            Some(y)
        };

        // 3. Refinement against the original matrix.
        let solution = refine_with(
            &matrix,
            rhs,
            &approximate_inverse,
            MAX_REGULARIZED_REFINEMENT_STEPS,
            true,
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

        // 4. Acceptance of the answer on the original system.
        if !(omega < limit && threshold.is_finite() && true_residual <= threshold) {
            let diagnostic = format!(
                "the componentwise backward error {omega:e} is not below {limit:e}, or the \
                 residual is above its threshold; the regularized solve did not converge to \
                 working precision"
            );
            return (refused, breakdown(record, diagnostic));
        }
        let [residual_ratio, backward_ratio] =
            normwise_ratios(&matrix, &solution.x, rhs, &residual);
        if !(residual_ratio < ACCEPTANCE_THRESHOLD && backward_ratio < ACCEPTANCE_THRESHOLD) {
            let diagnostic = format!(
                "the normwise residual ratio {residual_ratio:e} or backward error ratio \
                 {backward_ratio:e} is not below {ACCEPTANCE_THRESHOLD}"
            );
            return (refused, breakdown(record, diagnostic));
        }

        // 5. Singularity, by inverse iteration with the regularized matrix.
        if let Some(growth) = inverse_iteration_growth(&factor, n) {
            // NaN growth refuses as well.
            if growth.is_nan() || growth > SINGULARITY_GROWTH_LIMIT {
                let diagnostic = format!(
                    "inverse iteration with the regularized matrix grows by {growth:e}, at \
                     least 1/(2δ) = {SINGULARITY_GROWTH_LIMIT:e}: the equilibrated matrix has \
                     an eigenvalue within about 3δ of zero, so it is singular, for example with \
                     an undetermined pressure level, or too ill-conditioned for the \
                     regularization"
                );
                return (refused, breakdown(record, diagnostic));
            }
        }

        // 6. Condition of the equilibrated original matrix, from refined solves.
        let equilibrated_matrix = StoredMatrix::from_rows(&equilibrated.rows);
        let refined_inverse = |v: &[f64]| {
            let refined = refine_with(
                &equilibrated_matrix,
                v,
                &|w: &[f64]| factor.solve(w),
                MAX_REGULARIZED_REFINEMENT_STEPS,
                true,
            )?;
            let (_, magnitude, _) = equilibrated_matrix.residual_and_scale(&refined.x, v);
            let accepted = refined.backward_errors[refined.returned]
                < backward_error_limit(&equilibrated_matrix, &magnitude);
            accepted.then_some(refined.x)
        };
        let Some(inverse_norm) = estimate_inverse_norm_one(n, &refined_inverse, &refined_inverse)
        else {
            let diagnostic = "a refined solve with the equilibrated matrix did not reach working \
                              precision: the matrix is singular, for example with an undetermined \
                              pressure level, or too ill-conditioned for the regularization"
                .to_owned();
            return (refused, breakdown(record, diagnostic));
        };
        if n > 0 {
            let ones = vec![1.0; n];
            let rcond = 1.0 / (equilibrated_matrix.scaled_norm_one(&ones) * inverse_norm);
            record.reciprocal_condition_estimate = Some(rcond).filter(|rcond| rcond.is_finite());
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

    /// The saddle point `[[2, 1], [1, 0]]`, signs (+, −), with `b = A (1, 2) = (4, 1)`: the
    /// regularized factorization is not exact, and the refinement against `A` reaches `(1, 2)`.
    #[test]
    fn a_saddle_point_is_solved_through_its_regularization() {
        let mut assembly = SparseAssembly::new(2);
        for (row, column, value) in [(0, 0, 2.0), (0, 1, 1.0), (1, 0, 1.0)] {
            assembly.add(row, column, value);
        }
        let signs = [UnknownSign::Positive, UnknownSign::Negative];
        let (x, record) = assembly.solve_quasidefinite(&[4.0, 1.0], &signs, "test", "1");
        assert_eq!(record.stop_reason, StopReason::Converged, "{record:?}");
        assert_eq!(x, vec![1.0, 2.0]);
        assert_eq!(record.static_regularization, Some(STATIC_REGULARIZATION));
        assert!(
            record.iterations >= 1,
            "the regularized solve alone is not exact"
        );
    }

    /// `[[1, 1], [1, 1]]` with signs (+, −) and a consistent `b = (1, 1)`: the regularized
    /// matrix `[[1 + δ, 1], [1, 1 − δ]]` factors with the second pivot
    /// `1 − δ − 1/(1 + δ) = −δ²/(1 + δ)`, of the declared sign, but `A` is singular: here the
    /// refinement of the answer already stalls and the acceptance refuses it; where it does not,
    /// the inverse iteration does (`tests/quasidefinite.rs` of the conformance suite). A row of
    /// zeros is refused earlier, at the equilibration.
    #[test]
    fn a_singular_matrix_with_a_consistent_right_hand_side_is_refused() {
        let mut assembly = SparseAssembly::new(2);
        for (row, column) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
            assembly.add(row, column, 1.0);
        }
        let signs = [UnknownSign::Positive, UnknownSign::Negative];
        let (x, record) = assembly.solve_quasidefinite(&[1.0, 1.0], &signs, "test", "1");
        assert_eq!(record.stop_reason, StopReason::NumericalBreakdown);
        assert_eq!(x, vec![0.0, 0.0]);
        assert_eq!(record.static_regularization, Some(STATIC_REGULARIZATION));
        let diagnostic = record.diagnostic.expect("a reason");
        assert!(
            diagnostic.contains("backward error") || diagnostic.contains("inverse iteration"),
            "{diagnostic}"
        );

        let mut zero_row = SparseAssembly::new(2);
        zero_row.add(0, 0, 1.0);
        zero_row.add(1, 1, 0.0);
        let (_, record) = zero_row.solve_quasidefinite(&[1.0, 0.0], &signs, "test", "1");
        assert!(
            record
                .diagnostic
                .is_some_and(|d| d.contains("row 1 has no nonzero entry"))
        );
    }

    #[test]
    fn the_regularization_is_two_to_the_minus_twenty_six() {
        assert_eq!(STATIC_REGULARIZATION, f64::from_bits((1023 - 26) << 52));
    }
}
