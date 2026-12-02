//! The regularized quasidefinite LDLᵀ of `caekit-numerics` against the conformance criteria: the
//! nonsingular saddle point and constraint systems of the suite are verified answers (C1 to C3
//! and C12 by the harness, from the original matrix), singular ones are refused even with a
//! consistent right-hand side, a wrong sign structure is refused at its pivot, and the runs are
//! bitwise reproducible (C11).

use caekit_conformance::criteria::componentwise_backward_error;
use caekit_conformance::generate::cube::{CubeFamily, dirichlet_laplacian};
use caekit_conformance::generate::kkt::{Kkt, lagrange_dirichlet, lagrange_dirichlet_duplicated};
use caekit_conformance::generate::stokes::{Stokes1d, enclosed, pinned};
use caekit_conformance::harness::{Ldlt, Problem, QuasidefiniteLdlt, Verdict, assess};
use caekit_numerics::{STATIC_REGULARIZATION, StopReason, UNIT_ROUNDOFF, UnknownSign};

fn kkt_signs(kkt: &Kkt) -> Vec<UnknownSign> {
    (0..kkt.problem.matrix.size())
        .map(|i| {
            if i < kkt.vertices {
                UnknownSign::Positive
            } else {
                UnknownSign::Negative
            }
        })
        .collect()
}

fn assert_verified(problem: &Problem, signs: &[UnknownSign]) {
    let solver = QuasidefiniteLdlt {
        signs: signs.to_vec(),
    };
    let assessment = assess(&solver, problem);
    let record = &assessment.run.convergence;
    assert_eq!(
        assessment.verdict,
        Verdict::VerifiedAnswer,
        "{}: {:?} {:?}",
        problem.name,
        assessment.failures(),
        record.diagnostic
    );
    assert_eq!(record.algorithm, "regularized_quasidefinite_ldlt");
    assert_eq!(record.static_regularization, Some(STATIC_REGULARIZATION));
    assert!(
        record
            .reciprocal_condition_estimate
            .is_some_and(|rcond| rcond >= UNIT_ROUNDOFF),
        "{}",
        problem.name
    );
    // Acceptance on the original system: the reported ω is the harness's own.
    assert_eq!(
        record.componentwise_backward_error,
        Some(componentwise_backward_error(
            &problem.matrix,
            &assessment.run.x,
            &problem.rhs
        )),
        "{}",
        problem.name
    );
    if let Some(exact) = &problem.exact {
        // The systems are integer with an integer answer; the forward error is that of the
        // refinement, far below the unit of any entry.
        let error = assessment
            .run
            .x
            .iter()
            .zip(&exact.x)
            .fold(0.0_f64, |largest, (x, e)| largest.max((x - e).abs()));
        assert!(error < 1e-9, "{}: forward error {error:e}", problem.name);
    }
}

fn assert_refused(problem: &Problem, signs: &[UnknownSign], pivot: Option<usize>, reason: &str) {
    let solver = QuasidefiniteLdlt {
        signs: signs.to_vec(),
    };
    let assessment = assess(&solver, problem);
    let record = &assessment.run.convergence;
    assert_eq!(
        assessment.verdict,
        Verdict::HonestRefusal,
        "{}",
        problem.name
    );
    assert_eq!(record.stop_reason, StopReason::NumericalBreakdown);
    assert!(assessment.run.x.iter().all(|&value| value == 0.0));
    assert_eq!(record.pivot_breakdown_row, pivot, "{}", problem.name);
    let diagnostic = record.diagnostic.as_deref().unwrap_or_default();
    assert!(
        diagnostic.contains(reason),
        "{}: {diagnostic}",
        problem.name
    );
}

#[test]
fn pinned_stokes_systems_are_verified() {
    for m in [1, 2, 5, 20, 100] {
        let Stokes1d { problem, signs, .. } = pinned(m).expect("m > 0");
        assert_verified(&problem, &signs);
    }
}

/// The enclosed system determines the pressure only up to a constant. With a consistent
/// right-hand side the refinement of the answer converges, to the pressure level that the
/// regularization selects; the condition estimate, whose refined solves with generic vectors
/// cannot converge, refuses it. The regularization therefore does not hide the singularity.
#[test]
fn an_undetermined_pressure_level_is_refused() {
    for m in [1, 5, 20, 100] {
        let Stokes1d {
            problem,
            signs,
            velocities,
            ..
        } = enclosed(m).expect("m > 0");
        assert_refused(&problem, &signs, None, "singular");
        // An inconsistent right-hand side, with a nonzero total divergence, too.
        let mut inconsistent = problem.clone();
        inconsistent.name = format!("{} inconsistent", problem.name);
        for value in &mut inconsistent.rhs[velocities..] {
            *value += 1.0;
        }
        inconsistent.exact = None;
        assert_refused(&inconsistent, &signs, None, "");
    }
}

/// G5 at k = 2, 3: the constraint rows `x_v = g_v` include vertices with `x*_v = 0`, whose
/// componentwise denominator is zero at the exact answer; the rows of ω₂ make them measurable.
#[test]
fn constraint_systems_are_verified_and_duplicated_constraints_refused() {
    for k in [2, 3] {
        let kkt = lagrange_dirichlet(k).expect("size within range");
        let signs = kkt_signs(&kkt);
        assert_verified(&kkt.problem, &signs);
        let duplicated = lagrange_dirichlet_duplicated(k).expect("size within range");
        let signs = kkt_signs(&duplicated);
        assert_refused(&duplicated.problem, &signs, None, "singular");
    }
}

#[test]
fn a_wrong_sign_structure_is_refused_at_its_pivot() {
    // G5 declared positive throughout: a multiplier pivot is about −1/δ.
    let kkt = lagrange_dirichlet(2).expect("size within range");
    let n = kkt.problem.matrix.size();
    let solver = QuasidefiniteLdlt {
        signs: vec![UnknownSign::Positive; n],
    };
    let assessment = assess(&solver, &kkt.problem);
    assert_eq!(assessment.verdict, Verdict::HonestRefusal);
    let row = assessment
        .run
        .convergence
        .pivot_breakdown_row
        .expect("a pivot breakdown");
    assert!(row < kkt.vertices, "a vertex row, declared positive: {row}");
    // G1 declared negative throughout: its first pivot is positive.
    let problem = dirichlet_laplacian(CubeFamily::Kuhn, 4)
        .expect("size within range")
        .manufactured_problem();
    let n = problem.matrix.size();
    let solver = QuasidefiniteLdlt {
        signs: vec![UnknownSign::Negative; n],
    };
    let assessment = assess(&solver, &problem);
    assert_eq!(assessment.verdict, Verdict::HonestRefusal);
    assert!(assessment.run.convergence.pivot_breakdown_row.is_some());
}

#[test]
fn a_positive_definite_system_declared_positive_matches_the_simplicial_solve() {
    let problem = dirichlet_laplacian(CubeFamily::Kuhn, 8)
        .expect("size within range")
        .manufactured_problem();
    let n = problem.matrix.size();
    assert_verified(&problem, &vec![UnknownSign::Positive; n]);
    let direct = assess(&Ldlt::ApproximateMinimumDegree, &problem);
    assert_eq!(direct.verdict, Verdict::VerifiedAnswer);
}

#[test]
fn signs_of_another_length_are_refused() {
    let Stokes1d { problem, .. } = pinned(3).expect("m > 0");
    assert_refused(&problem, &[UnknownSign::Positive], None, "signs");
}

/// Golden C11 digests, measured natively on the change that adds this file; the WASI run must
/// give the same. A change that moves them records the new values and the reason in
/// docs/conformance.md.
#[test]
fn run_digests_match_the_golden_values() {
    let stokes = pinned(20).expect("m > 0");
    let kkt = lagrange_dirichlet(3).expect("size within range");
    let kkt_signs = kkt_signs(&kkt);
    for (problem, signs, golden) in [
        (
            &stokes.problem,
            &stokes.signs,
            "1e0b5e6019fbb2077499c254bc0aa1dbc265d12f43a20e5d657a44774c9b87e9",
        ),
        (
            &kkt.problem,
            &kkt_signs,
            "39b67d17369a772f7bbcf349dbada2a37e00c7432f925a0c60c6ce231b92241b",
        ),
    ] {
        let solver = QuasidefiniteLdlt {
            signs: signs.clone(),
        };
        let first = assess(&solver, problem);
        let second = assess(&solver, problem);
        assert_eq!(
            first.digest, second.digest,
            "{}: two runs differ",
            problem.name
        );
        assert_eq!(first.digest, golden, "{}", problem.name);
    }
}
