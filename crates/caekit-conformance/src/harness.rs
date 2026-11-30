//! The harness: a solver under test, a suite problem, and the verdict on one run.

use caekit_numerics::{Convergence, LinearSettings, StopReason};

use crate::criteria::{
    Check, Criterion, THRESH, componentwise_backward_error, componentwise_ratio,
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
    /// The right-hand side.
    pub rhs: Vec<f64>,
    /// The exact solution and its conditioning, when the problem has one.
    pub exact: Option<ExactSolution>,
}

/// A known solution of a [`Problem`] and the exact quantities that turn it into a check.
#[derive(Debug, Clone)]
pub struct ExactSolution {
    /// The solution `x*`.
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

/// How a solver's converged answer is judged.
#[derive(Debug, Clone, Copy)]
pub enum SolverKind {
    /// An iterative solver that stops at `‖b − A x‖₂ ≤ max(absolute, relative ‖b‖₂)`.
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
/// A run that does not report [`StopReason::Converged`] is an honest refusal. A converged run
/// must return a finite vector of the right length and a finite convergence record, and must
/// pass C12 and the criteria of its [`SolverKind`]: for an iterative solver the threshold
/// agreement and the residual gate (C2), and the forward error bound when the problem gives
/// `‖A⁻¹‖∞`, with η and the componentwise ratio reported only; for a direct solver C1, C2 and
/// C3 below [`THRESH`], and C5 when the problem gives RCOND.
pub fn assess(solver: &impl ConformanceSolver, problem: &Problem) -> Assessment {
    let run = solver.solve(&problem.matrix, &problem.rhs);
    let digest = run_digest(&run.x, &run.convergence);
    if run.convergence.stop_reason != StopReason::Converged {
        return Assessment {
            verdict: Verdict::HonestRefusal,
            checks: Vec::new(),
            digest,
            run,
        };
    }
    let a = &problem.matrix;
    let b = &problem.rhs;
    let x = &run.x;
    let n = a.size();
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
            let threshold = residual_threshold(b, relative, absolute);
            let reported_threshold = record.residual_threshold.unwrap_or(f64::NAN);
            checks.push(Check::at_most(
                Criterion::ThresholdAgreement,
                (reported_threshold - threshold).abs(),
                2.0 * n as f64 * f64::EPSILON * threshold,
            ));
            checks.push(iterative_residual_gate(a, x, b, threshold));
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
                normwise_backward_error(a, x, b) / f64::EPSILON,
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
