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
use caekit_conformance::matrix::SparseMatrix;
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
        assert_refused(&inconsistent, &signs, None, "componentwise backward error");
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
    // G5 declared positive throughout: a multiplier, regularized to +δ as declared, is
    // eliminated before a vertex it constrains, whose pivot then becomes about −1/δ (measured
    // −6.7e7 for row 2), negative against its declared sign.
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

/// From the second independent review: singular systems whose null vector is orthogonal to the
/// structured vectors of the condition estimate (the constant, sign and unit vectors and
/// Higham's alternating vector) were accepted with a consistent right-hand side. Both cases have
/// the null vector z = (1, 1, −1, −1) on four consecutive unknowns, which is orthogonal to the
/// constant and to the alternating vector. The inverse iteration of the singularity test refuses
/// them.
#[test]
fn null_vectors_orthogonal_to_the_estimator_vectors_are_refused() {
    // K = tridiag(−1, 2, −1) of order 7 and four multipliers with the dependent constraints
    // r0 = e0, r1 = e1, r2 = e0 − e2, r3 = e1 + e2 (r0 + r1 = r2 + r3): rank 10 of 11.
    let mut triplets = Vec::new();
    for i in 0..7 {
        triplets.push((i, i, 2.0));
        if i > 0 {
            triplets.push((i, i - 1, -1.0));
            triplets.push((i - 1, i, -1.0));
        }
    }
    for (multiplier, entries) in [
        (7, vec![(0, 1.0)]),
        (8, vec![(1, 1.0)]),
        (9, vec![(0, 1.0), (2, -1.0)]),
        (10, vec![(1, 1.0), (2, 1.0)]),
    ] {
        for (vertex, value) in entries {
            triplets.push((multiplier, vertex, value));
            triplets.push((vertex, multiplier, value));
        }
    }
    let matrix = SparseMatrix::from_triplets(11, triplets).expect("indices below 11");
    let x = [-2.0, -5.0, 5.0, 5.0, 3.0, 1.0, -5.0, -3.0, 4.0, 0.0, 3.0];
    let problem = Problem {
        singular_pivot: None,
        name: "dependent constraints, 11 x 11".to_owned(),
        rhs: matrix.multiply(&x),
        matrix,
        exact: None,
    };
    let mut signs = vec![UnknownSign::Positive; 7];
    signs.extend([UnknownSign::Negative; 4]);
    assert_refused(&problem, &signs, None, "inverse iteration");

    // diag(2) ⊕ (4 I − z zᵀ), all positive: N z = 0.
    let n_block = [
        [3.0, -1.0, 1.0, 1.0],
        [-1.0, 3.0, 1.0, 1.0],
        [1.0, 1.0, 3.0, -1.0],
        [1.0, 1.0, -1.0, 3.0],
    ];
    let mut triplets = vec![(0, 0, 2.0)];
    for (i, row) in n_block.iter().enumerate() {
        for (j, &value) in row.iter().enumerate() {
            triplets.push((i + 1, j + 1, value));
        }
    }
    let matrix = SparseMatrix::from_triplets(5, triplets).expect("indices below 5");
    let problem = Problem {
        singular_pivot: None,
        name: "positive semidefinite block, 5 x 5".to_owned(),
        rhs: matrix.multiply(&[-2.0, -1.0, 0.0, 1.0, 2.0]),
        matrix,
        exact: None,
    };
    assert_refused(
        &problem,
        &[UnknownSign::Positive; 5],
        None,
        "inverse iteration",
    );
}

/// `[[1, s], [s, 0]]`, signs (+, −): the row scaling gives `Â = [[1, √s], [√s, 0]]`, with
/// `Â⁻¹ = [[0, 1/√s], [1/√s, −1/s]]` and `‖Â⁻¹‖ ≈ 1/s`, so each refinement step contracts the
/// error by about `δ/s`. At `s = 20 δ` the contraction is about 0.05: the refinement takes 6
/// steps, more than the five of DGERFS, within the ten allowed. Measured from `s = 3δ` to `15δ`
/// the refined solves of the condition estimate do not reach working precision in ten steps and
/// the stage is refused; at `s = 2δ` the matrix is within 3δ of singular. That is the documented
/// limit of the regularization, `‖Â⁻¹‖` of about `1/(20 δ) ≈ 3·10⁶`.
#[test]
fn the_regularization_limit_is_where_the_documentation_puts_it() {
    let solve = |s: f64| {
        let matrix =
            SparseMatrix::from_triplets(2, [(0, 0, 1.0), (0, 1, s), (1, 0, s)]).expect("2 x 2");
        let problem = Problem {
            singular_pivot: None,
            name: format!("[[1, s], [s, 0]] s={s:e}"),
            rhs: matrix.multiply(&[1.0, 1.0]),
            matrix,
            exact: None,
        };
        let solver = QuasidefiniteLdlt {
            signs: vec![UnknownSign::Positive, UnknownSign::Negative],
        };
        assess(&solver, &problem)
    };
    let slow = solve(20.0 * STATIC_REGULARIZATION);
    assert_eq!(
        slow.verdict,
        Verdict::VerifiedAnswer,
        "{:?}",
        slow.run.convergence
    );
    assert!(
        slow.run.convergence.iterations > 5,
        "{} steps",
        slow.run.convergence.iterations
    );
    let limit = solve(2.0 * STATIC_REGULARIZATION);
    assert_eq!(
        limit.verdict,
        Verdict::HonestRefusal,
        "{:?}",
        limit.run.convergence
    );
}

/// From the second independent review's fuzzer (seed 12, case 4611): a well-conditioned saddle
/// point of 7 unknowns (equilibrated `‖Â⁻¹‖₁ ≈ 7.0e2`, measured by the review's dense
/// computation) whose refined solves of the condition estimate stalled under the halving rule of
/// DGERFS alone: ω did not halve for a step while the residual still contracted. With the rule
/// that also continues on a halved residual, it is a verified answer.
#[test]
fn a_well_conditioned_saddle_point_is_not_refused_by_a_stalled_omega() {
    let triplets = [
        (0, 0, 0.0),
        (0, 3, 0.015625),
        (1, 1, -16.0),
        (1, 2, 512.0),
        (2, 1, 512.0),
        (2, 2, 16384.0),
        (2, 3, 256.0),
        (2, 4, -48.0),
        (2, 5, -64.0),
        (3, 0, 0.015625),
        (3, 2, 256.0),
        (3, 3, -5.0),
        (3, 4, 0.25),
        (3, 5, -1.5),
        (3, 6, 0.0),
        (4, 2, -48.0),
        (4, 3, 0.25),
        (4, 4, -0.078125),
        (4, 5, 0.125),
        (5, 2, -64.0),
        (5, 3, -1.5),
        (5, 4, 0.125),
        (5, 5, 0.25),
        (5, 6, 6.0),
        (6, 3, 0.0),
        (6, 5, 6.0),
        (6, 6, -16.0),
    ];
    let matrix = SparseMatrix::from_triplets(7, triplets).expect("indices below 7");
    let problem = Problem {
        singular_pivot: None,
        name: "review fuzz seed 12 case 4611".to_owned(),
        rhs: vec![-0.046875, -28.0, 640.0, -17.0, 4.625, -1.5, 48.0],
        matrix,
        exact: None,
    };
    use UnknownSign::{Negative, Positive};
    let signs = [
        Positive, Negative, Positive, Negative, Negative, Positive, Negative,
    ];
    let solver = QuasidefiniteLdlt {
        signs: signs.to_vec(),
    };
    let assessment = assess(&solver, &problem);
    assert_eq!(
        assessment.verdict,
        Verdict::VerifiedAnswer,
        "{:?}",
        assessment.run.convergence
    );
}
