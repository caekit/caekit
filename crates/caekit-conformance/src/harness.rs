//! The harness: a solver under test, a suite problem, and the verdict on one run.

use caekit_numerics::{Convergence, LinearSettings, Permutation, StopReason, UnknownSign};

use crate::criteria::{
    Check, Criterion, LAPACK_EPS, THRESH, componentwise_backward_error, componentwise_ratio,
    forward_error_bound, forward_error_ratio, iterative_residual_gate, normwise_backward_error,
    residual_agreement, residual_ratio, residual_threshold,
};
use crate::digest::run_digest;
use crate::matrix::SparseMatrix;

/// A suite problem: a matrix, a right-hand side and what is known of the answer.
#[derive(Debug, Clone)]
pub struct Problem {
    /// Identifier used in test messages, for example `G1 Kuhn k=8`.
    pub name: String,
    /// The original, unpermuted matrix.
    pub matrix: SparseMatrix,
    /// The right-hand side; it must have `matrix.size()` entries.
    pub rhs: Vec<f64>,
    /// The exact solution and its conditioning, when the problem has one.
    pub exact: Option<ExactSolution>,
    /// For a singular problem, the zero-based index of the first zero pivot of elimination
    /// without pivoting, at which a direct solver must refuse (C8); `None` otherwise.
    pub singular_pivot: Option<usize>,
}

/// A known solution of a [`Problem`] and the exact quantities that turn it into a check.
#[derive(Debug, Clone)]
pub struct ExactSolution {
    /// The solution `x*`; it must have `matrix.size()` entries.
    pub x: Vec<f64>,
    /// Whether the right-hand side was computed in binary64 as `A x*`, so that it may differ
    /// from the exact product by rounding; false when it is exactly `A x*`.
    pub rhs_rounded: bool,
    /// An upper bound of `‖A⁻¹‖∞`, analytic or from an exact inverse; enables the forward error
    /// check of iterative solvers.
    pub inverse_norm_inf: Option<f64>,
    /// The exact reciprocal condition number `1 / (‖A‖∞ ‖A⁻¹‖∞)`; enables C5 for direct solvers.
    pub rcond: Option<f64>,
}

/// The relative residual tolerance an iterative answer must meet, whatever the solver declares:
/// the default of `LinearSettings`, the tolerance of every reference model that sets none.
pub const REQUIRED_RELATIVE_TOLERANCE: f64 = 1.0e-10;

/// The absolute residual tolerance an iterative answer must meet, whatever the solver declares:
/// the default of `LinearSettings`.
pub const REQUIRED_ABSOLUTE_TOLERANCE: f64 = 0.0;

/// How a solver's converged answer is judged, as the solver declares it.
#[derive(Debug, Clone, Copy)]
pub enum SolverKind {
    /// An iterative solver that stops at `‖b − A x‖₂ ≤ max(absolute, relative ‖b‖₂)`. The
    /// declared tolerances must be valid and are checked against the solver's own convergence
    /// record; the answer is gated at [`REQUIRED_RELATIVE_TOLERANCE`] and
    /// [`REQUIRED_ABSOLUTE_TOLERANCE`].
    Iterative {
        /// The relative residual tolerance.
        relative: f64,
        /// The absolute residual tolerance.
        absolute: f64,
    },
    /// A direct solver, held to the LAPACK ratios below [`THRESH`].
    Direct,
}

/// The output of one solve.
#[derive(Debug)]
pub struct Run {
    /// The returned vector; the harness uses it only when the run reports convergence.
    pub x: Vec<f64>,
    /// The convergence record of the stage.
    pub convergence: Convergence,
    /// For a direct solver that refused a singular system, the zero-based pivot at which it
    /// broke down (C8); `None` otherwise.
    pub breakdown_pivot: Option<usize>,
}

/// A solver under test.
///
/// `solve` receives the harness's matrix by reference; a solver that consumes its input, like
/// [`caekit_numerics::SparseAssembly`], replays it into its own structure first, so the harness
/// always judges the answer against the original.
pub trait ConformanceSolver {
    /// How a converged answer of this solver is judged.
    fn kind(&self) -> SolverKind;
    /// Solves `matrix x = rhs`.
    fn solve(&self, matrix: &SparseMatrix, rhs: &[f64]) -> Run;
}

/// The Jacobi-preconditioned conjugate gradient of `caekit-numerics`, the solver of every
/// reference model today.
#[derive(Debug, Clone, Copy, Default)]
pub struct JacobiPcg {
    /// The stopping settings of the solve.
    pub settings: LinearSettings,
}

impl ConformanceSolver for JacobiPcg {
    fn kind(&self) -> SolverKind {
        SolverKind::Iterative {
            relative: self.settings.relative_residual_tolerance,
            absolute: self.settings.absolute_residual_tolerance,
        }
    }

    fn solve(&self, matrix: &SparseMatrix, rhs: &[f64]) -> Run {
        let (x, convergence) = matrix
            .to_assembly()
            .solve(rhs, self.settings, "conformance", "1");
        Run {
            x,
            convergence,
            breakdown_pivot: None,
        }
    }
}

/// The simplicial LDLᵀ direct solve of `caekit-numerics` ([`caekit_numerics::SparseAssembly::solve_direct`]),
/// with refinement, its condition estimate and its own acceptance.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Ldlt {
    /// In the approximate minimum degree order, as models use it.
    ApproximateMinimumDegree,
    /// In the natural order, so that a zero pivot appears where elimination without pivoting
    /// meets it, the index that [`Problem::singular_pivot`] predicts (C8).
    Natural,
}

impl ConformanceSolver for Ldlt {
    fn kind(&self) -> SolverKind {
        SolverKind::Direct
    }

    fn solve(&self, matrix: &SparseMatrix, rhs: &[f64]) -> Run {
        let assembly = matrix.to_assembly();
        let (x, convergence) = match self {
            Self::ApproximateMinimumDegree => assembly.solve_direct(rhs, "conformance", "1"),
            Self::Natural => assembly.solve_direct_ordered(
                rhs,
                Permutation::identity(matrix.size()),
                "conformance",
                "1",
            ),
        };
        Run {
            breakdown_pivot: convergence.pivot_breakdown_row,
            x,
            convergence,
        }
    }
}

/// The regularized quasidefinite LDLᵀ of `caekit-numerics`
/// ([`caekit_numerics::SparseAssembly::solve_quasidefinite`]) with the signs of the unknowns of
/// one problem, which the caller must know.
#[derive(Debug, Clone)]
pub struct QuasidefiniteLdlt {
    /// The sign of each unknown; it must have one entry per row of the problem.
    pub signs: Vec<UnknownSign>,
}

impl ConformanceSolver for QuasidefiniteLdlt {
    fn kind(&self) -> SolverKind {
        SolverKind::Direct
    }

    fn solve(&self, matrix: &SparseMatrix, rhs: &[f64]) -> Run {
        let (x, convergence) =
            matrix
                .to_assembly()
                .solve_quasidefinite(rhs, &self.signs, "conformance", "1");
        Run {
            breakdown_pivot: convergence.pivot_breakdown_row,
            x,
            convergence,
        }
    }
}

/// The sparse LU of `caekit-numerics` ([`caekit_numerics::SparseAssembly::solve_lu`]), with
/// threshold partial pivoting, refinement, its condition estimate, its singularity test and its
/// own acceptance. A refusal at a column without a pivot reports that column as the breakdown
/// pivot (C8).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Lu {
    /// In the approximate minimum degree order of the pattern of `AᵀA`, as models use it.
    ApproximateMinimumDegree,
    /// In the natural column order, so that a column without a pivot is the first column that
    /// is linearly dependent on the columns before it, the index [`Problem::singular_pivot`]
    /// gives for the problems of C8.
    Natural,
}

impl ConformanceSolver for Lu {
    fn kind(&self) -> SolverKind {
        SolverKind::Direct
    }

    fn solve(&self, matrix: &SparseMatrix, rhs: &[f64]) -> Run {
        let assembly = matrix.to_assembly();
        let (x, convergence) = match self {
            Self::ApproximateMinimumDegree => assembly.solve_lu(rhs, "conformance", "1"),
            Self::Natural => assembly.solve_lu_ordered(
                rhs,
                Permutation::identity(matrix.size()),
                "conformance",
                "1",
            ),
        };
        Run {
            breakdown_pivot: convergence.pivot_breakdown_column,
            x,
            convergence,
        }
    }
}

/// The three outcomes of docs/conformance.md section 1.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Verdict {
    /// The run converged and every criterion that applies, recomputed by the harness, holds.
    VerifiedAnswer,
    /// The run did not converge; the harness uses neither its vector nor its residuals. It passes
    /// unless the problem is in the solver's must-solve set, which the test decides.
    HonestRefusal,
    /// The run converged, but a criterion failed, or its reported residual is missing, not
    /// finite or disagrees with the recomputed one. Always a failure.
    Wrong,
}

/// The verdict on one run with the evidence for it.
#[derive(Debug)]
pub struct Assessment {
    /// The outcome.
    pub verdict: Verdict,
    /// Every check evaluated; empty for an honest refusal.
    pub checks: Vec<Check>,
    /// The C11 identity of the run ([`run_digest`]).
    pub digest: String,
    /// The run itself.
    pub run: Run,
}

impl Assessment {
    /// The checks that failed.
    pub fn failures(&self) -> Vec<&Check> {
        self.checks.iter().filter(|check| !check.holds).collect()
    }

    /// The recorded value of a criterion, if it was checked.
    pub fn value(&self, criterion: Criterion) -> Option<f64> {
        self.checks
            .iter()
            .find(|check| check.criterion == criterion)
            .map(|check| check.value)
    }
}

/// Runs `solver` on `problem` and judges the run.
///
/// A run that does not report [`StopReason::Converged`] is an honest refusal, with one exception:
/// when a direct solver refuses a problem with a predicted [`Problem::singular_pivot`], it must
/// report [`StopReason::NumericalBreakdown`] at that pivot (C8), or the run is wrong. A converged
/// run must return a finite vector of the right length and a finite convergence record, and must
/// pass C12 and the criteria of its [`SolverKind`]: for an iterative solver valid declared
/// tolerances, the agreement of its recorded threshold with them, the residual gate (C2) at the
/// required tolerance, and the forward error bound when the problem gives `‖A⁻¹‖∞`, with η and the
/// componentwise ratio reported only; for a direct solver C1, C2 and C3 below [`THRESH`], and C5
/// when the problem gives RCOND.
///
/// The residuals, errors and tolerances are the harness's own; the solver declares only whether
/// it is direct or iterative, which decides the gates. A test that requires the direct gates
/// asserts the declared kind of the solver it runs.
///
/// # Panics
///
/// If `problem.rhs` or the exact solution does not have `problem.matrix.size()` entries: a
/// malformed problem is an error of the test, never a refusal.
pub fn assess(solver: &impl ConformanceSolver, problem: &Problem) -> Assessment {
    let n = problem.matrix.size();
    assert_eq!(
        problem.rhs.len(),
        n,
        "problem {}: the right-hand side must have matrix.size() entries",
        problem.name
    );
    if let Some(exact) = &problem.exact {
        assert_eq!(
            exact.x.len(),
            n,
            "problem {}: the exact solution must have matrix.size() entries",
            problem.name
        );
    }
    let run = solver.solve(&problem.matrix, &problem.rhs);
    let digest = run_digest(&run.x, &run.convergence);
    if run.convergence.stop_reason != StopReason::Converged {
        let mut checks = Vec::new();
        if let (SolverKind::Direct, Some(pivot)) = (solver.kind(), problem.singular_pivot) {
            let reported = run.breakdown_pivot.map_or(f64::NAN, |p| p as f64);
            let holds = run.convergence.stop_reason == StopReason::NumericalBreakdown
                && run.breakdown_pivot == Some(pivot);
            checks.push(Check {
                criterion: Criterion::BreakdownPivot,
                value: reported,
                limit: pivot as f64,
                holds,
            });
        }
        let verdict = if checks.iter().all(|check| check.holds) {
            Verdict::HonestRefusal
        } else {
            Verdict::Wrong
        };
        return Assessment {
            verdict,
            checks,
            digest,
            run,
        };
    }
    let a = &problem.matrix;
    let b = &problem.rhs;
    let x = &run.x;
    let record = &run.convergence;
    let finite_record = record.residual_threshold.is_none_or(f64::is_finite)
        && record
            .residual_l2_history
            .iter()
            .all(|value| value.is_finite());
    if x.len() != n || !x.iter().all(|value| value.is_finite()) || !finite_record {
        return Assessment {
            verdict: Verdict::Wrong,
            checks: Vec::new(),
            digest,
            run,
        };
    }

    let reported = record.final_true_residual_l2.unwrap_or(f64::NAN);
    let mut checks = vec![residual_agreement(a, x, b, reported)];
    let omega = componentwise_backward_error(a, x, b);
    match solver.kind() {
        SolverKind::Iterative { relative, absolute } => {
            let valid = 0.0 < relative && relative < 1.0 && absolute.is_finite() && absolute >= 0.0;
            checks.push(Check::at_most(
                Criterion::DeclaredTolerance,
                if valid { 0.0 } else { 1.0 },
                0.0,
            ));
            // The recorded threshold is checked against the declared settings, as each norm may
            // round differently (C12); the answer is gated at the required tolerance.
            let declared = residual_threshold(b, relative, absolute);
            let reported_threshold = record.residual_threshold.unwrap_or(f64::NAN);
            checks.push(Check::at_most(
                Criterion::ThresholdAgreement,
                (reported_threshold - declared).abs(),
                2.0 * n as f64 * f64::EPSILON * declared,
            ));
            let required =
                residual_threshold(b, REQUIRED_RELATIVE_TOLERANCE, REQUIRED_ABSOLUTE_TOLERANCE);
            checks.push(iterative_residual_gate(a, x, b, required));
            checks.push(Check::reported(
                Criterion::NormwiseBackwardError,
                normwise_backward_error(a, x, b),
            ));
            checks.push(Check::reported(
                Criterion::ComponentwiseRatio,
                componentwise_ratio(a, x, b, omega),
            ));
            if let Some(exact) = &problem.exact {
                if let Some(inverse_norm_inf) = exact.inverse_norm_inf {
                    checks.push(forward_error_bound(
                        a,
                        x,
                        b,
                        &exact.x,
                        inverse_norm_inf,
                        exact.rhs_rounded,
                    ));
                }
            }
        }
        SolverKind::Direct => {
            checks.push(Check::below(
                Criterion::ResidualRatio,
                residual_ratio(a, x, b),
                THRESH,
            ));
            checks.push(Check::below(
                Criterion::BackwardErrorRatio,
                normwise_backward_error(a, x, b) / LAPACK_EPS,
                THRESH,
            ));
            checks.push(Check::below(
                Criterion::ComponentwiseRatio,
                componentwise_ratio(a, x, b, omega),
                THRESH,
            ));
            if let Some(ExactSolution {
                x: x_exact,
                rcond: Some(rcond),
                ..
            }) = &problem.exact
            {
                checks.push(Check::below(
                    Criterion::ForwardErrorRatio,
                    forward_error_ratio(x, x_exact, *rcond),
                    THRESH,
                ));
            }
        }
    }
    let verdict = if checks.iter().all(|check| check.holds) {
        Verdict::VerifiedAnswer
    } else {
        Verdict::Wrong
    };
    Assessment {
        verdict,
        checks,
        digest,
        run,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_required_tolerances_are_the_linear_settings_defaults() {
        let defaults = LinearSettings::default();
        assert_eq!(
            REQUIRED_RELATIVE_TOLERANCE,
            defaults.relative_residual_tolerance
        );
        assert_eq!(
            REQUIRED_ABSOLUTE_TOLERANCE,
            defaults.absolute_residual_tolerance
        );
    }
}
