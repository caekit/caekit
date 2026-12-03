//! The harness itself: fake solvers that lie in one way each must be judged `Wrong`, an honest
//! refusal must pass without checks, and a correct direct solver and the Jacobi-preconditioned
//! conjugate gradient on the G9 patterns must give verified answers.

use caekit_conformance::criteria::Criterion;
use caekit_conformance::digest::RunDigest;
use caekit_conformance::generate::patterns::Pattern;
use caekit_conformance::harness::{
    Assessment, ConformanceSolver, ExactSolution, JacobiPcg, Problem, Run, SolverKind, Verdict,
    assess,
};
use caekit_conformance::matrix::SparseMatrix;
use caekit_numerics::{Convergence, LinearSettings, StopReason, norm};

/// `A = [[4, 1], [1, 3]]`, `x* = [1, 2]`, `b = A x* = [6, 7]`.
///
/// `A⁻¹ = (1/11) [[3, −1], [−1, 4]]`, so `‖A⁻¹‖∞ = 5/11`; with `‖A‖∞ = 5` the exact reciprocal
/// condition number is `1 / (5 · 5/11) = 11/25`.
fn small_problem() -> Problem {
    let matrix = SparseMatrix::from_dense(&[vec![4.0, 1.0], vec![1.0, 3.0]]).expect("square");
    Problem {
        singular_pivot: None,
        name: "2x2 SPD".to_owned(),
        matrix,
        rhs: vec![6.0, 7.0],
        exact: Some(ExactSolution {
            x: vec![1.0, 2.0],
            rhs_rounded: false,
            inverse_norm_inf: Some(5.0 / 11.0),
            rcond: Some(11.0 / 25.0),
        }),
    }
}

/// A solver that returns a fixed answer, built by a closure from the matrix and right-hand side.
struct Fake<F> {
    kind: SolverKind,
    answer: F,
}

impl<F: Fn(&SparseMatrix, &[f64]) -> Run> ConformanceSolver for Fake<F> {
    fn kind(&self) -> SolverKind {
        self.kind
    }

    fn solve(&self, matrix: &SparseMatrix, rhs: &[f64]) -> Run {
        (self.answer)(matrix, rhs)
    }
}

fn iterative() -> SolverKind {
    let settings = LinearSettings::default();
    SolverKind::Iterative {
        relative: settings.relative_residual_tolerance,
        absolute: settings.absolute_residual_tolerance,
    }
}

/// A converged record that tells the truth about `x`: the threshold of the default settings and
/// the true residual `‖b − A x‖₂`.
fn honest_record(a: &SparseMatrix, x: &[f64], b: &[f64]) -> Convergence {
    let residual = norm(&a.residual(x, b));
    let threshold = LinearSettings::default().relative_residual_tolerance * norm(b);
    Convergence {
        stage: "fake".to_owned(),
        algorithm: "fake".to_owned(),
        stop_reason: StopReason::Converged,
        iterations: 1,
        residual_unit: "1".to_owned(),
        residual_threshold: Some(threshold),
        residual_l2_history: vec![norm(b), residual],
        final_true_residual_l2: Some(residual),
        diagnostic: None,
        pivot_breakdown_row: None,
        reciprocal_condition_estimate: None,
        componentwise_backward_error: None,
        static_regularization: None,
        backward_error_omega2: None,
        pivot_breakdown_column: None,
        reciprocal_pivot_growth: None,
    }
}

fn returning(
    kind: SolverKind,
    x: Vec<f64>,
    edit: impl Fn(&mut Convergence),
) -> Fake<impl Fn(&SparseMatrix, &[f64]) -> Run> {
    Fake {
        kind,
        answer: move |a: &SparseMatrix, b: &[f64]| {
            let mut convergence = honest_record(a, &x, b);
            edit(&mut convergence);
            Run {
                x: x.clone(),
                convergence,
                breakdown_pivot: None,
            }
        },
    }
}

fn failed(assessment: &Assessment) -> Vec<Criterion> {
    assessment
        .failures()
        .iter()
        .map(|check| check.criterion)
        .collect()
}

#[test]
fn a_wrong_answer_with_an_honest_report_is_wrong() {
    // x = [2, 2]: r = [6 − 10, 7 − 8] = [−4, −1], far above the threshold 10⁻¹⁰ √85. The report
    // tells the truth, so only the residual gate fails.
    let solver = returning(iterative(), vec![2.0, 2.0], |_| {});
    let assessment = assess(&solver, &small_problem());
    assert_eq!(assessment.verdict, Verdict::Wrong);
    assert_eq!(failed(&assessment), vec![Criterion::ResidualThreshold]);
}

#[test]
fn a_fake_small_residual_is_wrong() {
    // x = [1, 2 + 2⁻⁴⁰] is nearly right: r = [−2⁻⁴⁰, −3·2⁻⁴⁰] exactly, ‖r‖₂ = √10·2⁻⁴⁰ ≈ 2.9·10⁻¹²,
    // which passes the residual gate (threshold 10⁻¹⁰ √85 ≈ 9.2·10⁻¹⁰). Reporting 0 instead is a
    // lie that only C12 can catch: the rounding allowance of this 2 × 2 system is of order 10⁻¹⁵.
    let x = vec![1.0, 2.0 + 2f64.powi(-40)];
    let solver = returning(iterative(), x, |record| {
        record.final_true_residual_l2 = Some(0.0);
    });
    let assessment = assess(&solver, &small_problem());
    assert_eq!(assessment.verdict, Verdict::Wrong);
    assert_eq!(failed(&assessment), vec![Criterion::ResidualAgreement]);
    let difference = assessment
        .value(Criterion::ResidualAgreement)
        .expect("C12 was checked");
    assert_eq!(difference, 10f64.sqrt() * 2f64.powi(-40));
}

#[test]
fn a_converged_run_without_a_true_residual_is_wrong() {
    let solver = returning(iterative(), vec![1.0, 2.0], |record| {
        record.final_true_residual_l2 = None;
    });
    let assessment = assess(&solver, &small_problem());
    assert_eq!(assessment.verdict, Verdict::Wrong);
    assert_eq!(failed(&assessment), vec![Criterion::ResidualAgreement]);
}

/// A returned vector and the edit applied to its convergence record.
type Case = (Vec<f64>, fn(&mut Convergence));

#[test]
fn a_converged_run_with_a_non_finite_answer_or_record_is_wrong() {
    let cases: [Case; 5] = [
        (vec![f64::NAN, 2.0], |_| {}),
        (vec![1.0, f64::INFINITY], |_| {}),
        // A vector of the wrong length.
        (vec![1.0, 2.0, 0.0], |_| {}),
        (vec![1.0, 2.0], |record| {
            record.residual_l2_history.push(f64::NAN);
        }),
        (vec![1.0, 2.0], |record| {
            record.residual_threshold = Some(f64::INFINITY);
        }),
    ];
    for (index, (x, edit)) in cases.into_iter().enumerate() {
        // The honest record of a wrong-length x cannot be formed; give it the record of x*.
        let solver = Fake {
            kind: iterative(),
            answer: |a: &SparseMatrix, b: &[f64]| {
                let mut convergence = honest_record(a, &[1.0, 2.0], b);
                edit(&mut convergence);
                Run {
                    x: x.clone(),
                    convergence,
                    breakdown_pivot: None,
                }
            },
        };
        let assessment = assess(&solver, &small_problem());
        assert_eq!(assessment.verdict, Verdict::Wrong, "case {index}");
        assert!(assessment.checks.is_empty(), "case {index}");
    }
}

#[test]
fn a_wrong_threshold_is_wrong() {
    // The settings define 10⁻¹⁰ √85 ≈ 9.2·10⁻¹⁰; reporting 10⁻⁶ would let a sloppy answer pass.
    let solver = returning(iterative(), vec![1.0, 2.0], |record| {
        record.residual_threshold = Some(1e-6);
    });
    let assessment = assess(&solver, &small_problem());
    assert_eq!(assessment.verdict, Verdict::Wrong);
    assert_eq!(failed(&assessment), vec![Criterion::ThresholdAgreement]);
    // A converged iterative run that reports no threshold cannot agree either.
    let solver = returning(iterative(), vec![1.0, 2.0], |record| {
        record.residual_threshold = None;
    });
    let assessment = assess(&solver, &small_problem());
    assert_eq!(assessment.verdict, Verdict::Wrong);
    assert_eq!(failed(&assessment), vec![Criterion::ThresholdAgreement]);
}

#[test]
fn a_refusal_is_honest_and_uses_nothing_of_the_run() {
    for stop_reason in [StopReason::NumericalBreakdown, StopReason::IterationLimit] {
        // The vector is garbage and the record has no residual: neither is looked at.
        let solver = returning(iterative(), vec![f64::NAN, 0.0], |record| {
            record.stop_reason = stop_reason;
            record.final_true_residual_l2 = None;
            record.residual_threshold = None;
        });
        let assessment = assess(&solver, &small_problem());
        assert_eq!(
            assessment.verdict,
            Verdict::HonestRefusal,
            "{stop_reason:?}"
        );
        assert!(assessment.checks.is_empty(), "{stop_reason:?}");
        assert_eq!(assessment.run.convergence.stop_reason, stop_reason);
    }
}

#[test]
fn an_exact_direct_solver_is_verified() {
    // x = x* exactly: r = 0, so C1, C2/ε, C3 and C5 are all 0.
    let solver = returning(SolverKind::Direct, vec![1.0, 2.0], |record| {
        record.residual_threshold = None;
    });
    let assessment = assess(&solver, &small_problem());
    assert_eq!(
        assessment.verdict,
        Verdict::VerifiedAnswer,
        "{:?}",
        assessment.failures()
    );
    for criterion in [
        Criterion::ResidualAgreement,
        Criterion::ResidualRatio,
        Criterion::BackwardErrorRatio,
        Criterion::ComponentwiseRatio,
        Criterion::ForwardErrorRatio,
    ] {
        assert_eq!(assessment.value(criterion), Some(0.0), "{criterion:?}");
    }
    // The iterative criteria do not apply to a direct solver.
    assert_eq!(assessment.value(Criterion::ThresholdAgreement), None);
}

#[test]
fn an_inaccurate_direct_solver_is_wrong() {
    // x = [1, 2 + 2⁻²⁰]: r = [−2⁻²⁰, −3·2⁻²⁰], ‖r‖₁ = 2⁻¹⁸, ‖A‖₁ = 5, ‖x‖₁ = 3 + 2⁻²⁰, so C1 is
    // 2⁻¹⁸/(5 (3 + 2⁻²⁰) 2⁻⁵³) ≈ 2³⁵/15 ≈ 2.3·10⁹, far above THRESH. An iterative solver with rtol 10⁻¹⁰ would fail too
    // (‖r‖₂ ≈ 3·10⁻⁶), but the direct ratios are the ones that apply here.
    let solver = returning(SolverKind::Direct, vec![1.0, 2.0 + 2f64.powi(-20)], |_| {});
    let assessment = assess(&solver, &small_problem());
    assert_eq!(assessment.verdict, Verdict::Wrong);
    assert_eq!(
        failed(&assessment),
        vec![
            Criterion::ResidualRatio,
            Criterion::BackwardErrorRatio,
            Criterion::ComponentwiseRatio,
            Criterion::ForwardErrorRatio,
        ]
    );
}

/// A direct solver that returns `x = [1, 2 + δ]` with `δ = m · 2⁻⁵¹` on [`small_problem`].
///
/// For even m every product and sum below is exact: `A x = [6 + δ, 7 + 3δ]`, `r = [−δ, −3δ]`,
/// `‖x‖₁ = 3 + δ`, `‖x‖∞ = 2 + δ`. With ε = 2⁻⁵³ (so δ = 4mε) the ratios are
/// C1 = 4δ/(5 (3 + δ) ε) ≈ 16m/15, C2/ε = 3δ/((5 (2 + δ) + 7) ε) ≈ 12m/17,
/// C3 = (3δ/(14 + 3δ))/(3ε) ≈ 2m/7 (the second row dominates; nz + 1 = 3), and
/// C5 = (δ/2)(11/25)/ε = 0.88m, each up to a relative O(δ) that is below 10⁻¹⁴ here.
fn perturbed_direct(m: u32) -> Fake<impl Fn(&SparseMatrix, &[f64]) -> Run> {
    returning(
        SolverKind::Direct,
        vec![1.0, 2.0 + f64::from(m) * 2f64.powi(-51)],
        |record| record.residual_threshold = None,
    )
}

#[test]
fn the_direct_ratios_bracket_thresh() {
    // (m, expected C1, C2/ε, C3, C5, the criteria that must fail). m = 26 and 30 bracket C1
    // between 27.7 and 32.0; m = 34 and 36 bracket C5 between 29.9 and 31.7. THRESH = 30 is
    // the only threshold in (27.7, 29.9) ∪ … that gives all four outcomes, so a looser or
    // stricter THRESH changes at least one verdict.
    let cases = [
        (26, 416.0 / 15.0, 312.0 / 17.0, 52.0 / 7.0, 22.88, vec![]),
        (
            30,
            32.0,
            360.0 / 17.0,
            60.0 / 7.0,
            26.4,
            vec![Criterion::ResidualRatio],
        ),
        (
            34,
            544.0 / 15.0,
            408.0 / 17.0,
            68.0 / 7.0,
            29.92,
            vec![Criterion::ResidualRatio],
        ),
        (
            36,
            38.4,
            432.0 / 17.0,
            72.0 / 7.0,
            31.68,
            vec![Criterion::ResidualRatio, Criterion::ForwardErrorRatio],
        ),
    ];
    for (m, c1, c2, c3, c5, failing) in cases {
        let assessment = assess(&perturbed_direct(m), &small_problem());
        for (criterion, expected) in [
            (Criterion::ResidualRatio, c1),
            (Criterion::BackwardErrorRatio, c2),
            (Criterion::ComponentwiseRatio, c3),
            (Criterion::ForwardErrorRatio, c5),
        ] {
            let value = assessment.value(criterion).expect("checked");
            // The closed forms drop the O(δ) terms, δ = m·2⁻⁵¹ < 2⁻⁴⁵: 10⁻¹² relative covers them.
            assert!(
                (value - expected).abs() <= 1e-12 * expected,
                "m={m} {criterion:?}: {value} against {expected}"
            );
        }
        assert_eq!(failed(&assessment), failing, "m={m}");
        let verdict = if failing.is_empty() {
            Verdict::VerifiedAnswer
        } else {
            Verdict::Wrong
        };
        assert_eq!(assessment.verdict, verdict, "m={m}");
    }
}

#[test]
fn an_exact_zero_answer_of_a_direct_solver_is_verified() {
    // b = 0: x = 0 solves A x = b exactly, so C1 is 0, not DGET02's 1/ε for a zero x.
    let mut problem = small_problem();
    problem.rhs = vec![0.0, 0.0];
    problem.exact = Some(ExactSolution {
        x: vec![0.0, 0.0],
        rhs_rounded: false,
        inverse_norm_inf: Some(5.0 / 11.0),
        rcond: Some(11.0 / 25.0),
    });
    let solver = returning(SolverKind::Direct, vec![0.0, 0.0], |record| {
        record.residual_threshold = None;
    });
    let assessment = assess(&solver, &problem);
    assert_eq!(
        assessment.verdict,
        Verdict::VerifiedAnswer,
        "{:?}",
        assessment.failures()
    );
    assert_eq!(assessment.value(Criterion::ResidualRatio), Some(0.0));
}

#[test]
fn a_recorded_threshold_is_checked_to_its_rounding_allowance() {
    // The allowance is 2nε = 4ε relative for n = 2 (f64::EPSILON): a threshold off by 2ε
    // agrees, one off by 8ε does not.
    let epsilon = f64::EPSILON;
    let solver = returning(iterative(), vec![1.0, 2.0], move |record| {
        record.residual_threshold = record.residual_threshold.map(|t| t * (1.0 + 2.0 * epsilon));
    });
    assert_eq!(
        assess(&solver, &small_problem()).verdict,
        Verdict::VerifiedAnswer
    );
    let solver = returning(iterative(), vec![1.0, 2.0], move |record| {
        record.residual_threshold = record.residual_threshold.map(|t| t * (1.0 + 8.0 * epsilon));
    });
    let assessment = assess(&solver, &small_problem());
    assert_eq!(failed(&assessment), vec![Criterion::ThresholdAgreement]);
}

#[test]
fn an_iterative_answer_is_gated_at_the_required_tolerance() {
    // A solver that declares rtol = 1/2 and returns x = x*/2: r = b/2, ‖r‖₂ = ‖b‖₂/2, which meets
    // its own threshold but not the suite's 10⁻¹⁰ ‖b‖₂. Its record tells the truth.
    let lax = SolverKind::Iterative {
        relative: 0.5,
        absolute: 0.0,
    };
    let solver = returning(lax, vec![0.5, 1.0], |record| {
        record.residual_threshold = Some(0.5 * 85f64.sqrt());
    });
    let assessment = assess(&solver, &small_problem());
    assert_eq!(failed(&assessment), vec![Criterion::ResidualThreshold]);
    assert_eq!(assessment.verdict, Verdict::Wrong);
    // Invalid declared tolerances are wrong whatever the answer.
    for (relative, absolute) in [(0.0, 0.0), (1.0, 0.0), (f64::NAN, 0.0), (1e-10, -1.0)] {
        let kind = SolverKind::Iterative { relative, absolute };
        let solver = returning(kind, vec![1.0, 2.0], move |record| {
            let b_norm = 85f64.sqrt();
            record.residual_threshold = Some(absolute.max(relative * b_norm));
        });
        let assessment = assess(&solver, &small_problem());
        assert!(
            failed(&assessment).contains(&Criterion::DeclaredTolerance),
            "{relative}, {absolute}: {:?}",
            assessment.failures()
        );
        assert_eq!(assessment.verdict, Verdict::Wrong);
    }
}

#[test]
fn the_forward_error_bound_uses_the_rounding_of_the_right_hand_side_when_asked() {
    use caekit_conformance::criteria::forward_error_bound;
    let mut problem = small_problem();
    let exact = problem.exact.as_mut().expect("exact solution");
    exact.rhs_rounded = true;
    let solver = returning(iterative(), vec![1.0, 2.0], |_| {});
    let assessment = assess(&solver, &problem);
    let limit = assessment
        .checks
        .iter()
        .find(|check| check.criterion == Criterion::ForwardErrorBound)
        .expect("checked")
        .limit;
    let a = &problem.matrix;
    let x = [1.0, 2.0];
    assert_eq!(
        limit,
        forward_error_bound(a, &x, &problem.rhs, &x, 5.0 / 11.0, true).limit
    );
    assert_ne!(
        limit,
        forward_error_bound(a, &x, &problem.rhs, &x, 5.0 / 11.0, false).limit
    );
}

/// `[[1, 1], [1, 1]]` with b = [1, 1]: elimination without pivoting meets a zero pivot at index
/// 1 (the second row becomes 0), so a direct solver must refuse there (C8).
fn singular_problem() -> Problem {
    Problem {
        singular_pivot: Some(1),
        name: "singular 2x2".to_owned(),
        matrix: SparseMatrix::from_dense(&[vec![1.0, 1.0], vec![1.0, 1.0]]).expect("square"),
        rhs: vec![1.0, 1.0],
        exact: None,
    }
}

fn refusing(
    kind: SolverKind,
    stop_reason: StopReason,
    pivot: Option<usize>,
) -> Fake<impl Fn(&SparseMatrix, &[f64]) -> Run> {
    Fake {
        kind,
        answer: move |a: &SparseMatrix, b: &[f64]| {
            let mut convergence = honest_record(a, &[0.0, 0.0], b);
            convergence.stop_reason = stop_reason;
            Run {
                x: vec![0.0, 0.0],
                convergence,
                breakdown_pivot: pivot,
            }
        },
    }
}

#[test]
fn a_direct_refusal_must_break_down_at_the_predicted_pivot() {
    let problem = singular_problem();
    let breakdown = StopReason::NumericalBreakdown;
    let honest = assess(&refusing(SolverKind::Direct, breakdown, Some(1)), &problem);
    assert_eq!(honest.verdict, Verdict::HonestRefusal);
    assert_eq!(honest.value(Criterion::BreakdownPivot), Some(1.0));
    for (stop_reason, pivot) in [
        (breakdown, Some(0)),
        (breakdown, None),
        (StopReason::IterationLimit, Some(1)),
    ] {
        let assessment = assess(&refusing(SolverKind::Direct, stop_reason, pivot), &problem);
        assert_eq!(
            assessment.verdict,
            Verdict::Wrong,
            "{stop_reason:?} at {pivot:?}"
        );
        assert_eq!(failed(&assessment), vec![Criterion::BreakdownPivot]);
    }
    // An iterative solver has no pivot; its refusal is honest.
    let assessment = assess(&refusing(iterative(), breakdown, None), &problem);
    assert_eq!(assessment.verdict, Verdict::HonestRefusal);
    assert!(assessment.checks.is_empty());
}

#[test]
#[should_panic(expected = "the right-hand side must have matrix.size() entries")]
fn a_malformed_problem_is_an_error_not_a_refusal() {
    let mut problem = small_problem();
    problem.rhs = vec![1.0];
    assess(&JacobiPcg::default(), &problem);
}

// Jacobi-PCG on the G9 patterns -----------------------------------------------------------------

/// The G9 problems that the conjugate gradient must solve: every matrix is `I + L(G)`, SPD with a
/// positive diagonal (patterns module documentation).
fn must_solve() -> Vec<Pattern> {
    let base = [
        Pattern::arrowhead(200, 199).expect("hub < n"),
        Pattern::arrowhead(200, 0).expect("hub < n"),
        Pattern::path(200),
        Pattern::binary_tree(255),
        Pattern::band(200, 3),
    ];
    base.iter()
        .flat_map(|pattern| [pattern.clone(), pattern.scrambled()])
        .collect()
}

/// Measured iteration count and golden C11 digests of one must-solve run.
struct Golden {
    name: &'static str,
    /// Iterations of the conjugate gradient, measured.
    iterations: usize,
    /// SHA-256 of the solution bits alone ([`solution_digest`]).
    solution: &'static str,
    /// `Assessment::digest`: the solution and the whole convergence record.
    run: &'static str,
}

/// Golden values of the must-solve runs, computed natively (x86_64 Linux, rustc 1.97.0, debug).
///
/// The problems use integers and `+ − ×` only, and the solver uses `+ − × ÷` and `sqrt`.
/// They must be bitwise equal on every platform, under WASI as natively; a value may change only
/// with a stated reason, such as a deliberate change of the generator or of the solver's
/// arithmetic, and the iteration count changes with it.
const GOLDEN: &[Golden] = &[
    Golden {
        name: "G9 arrowhead n=200 hub=199",
        iterations: 3,
        solution: "da91be9a11b5286d0ecb85d6a5261f2bea78bb2c26817a7b9d1b9c00cfbe43a0",
        run: "de41d111fb131c35b37e7b95c59b68c0e9700242edb0a28293e91aa2c99e1e98",
    },
    Golden {
        name: "G9 arrowhead n=200 hub=199 scrambled",
        iterations: 3,
        solution: "c4463e81b3d20fe1e6bc338eb2fe7b189e23c08a76619603771bfd838b571604",
        run: "d24da5133044b8240e095315e57e2d1259f531aef207ade93120dd77baf8b6f6",
    },
    Golden {
        name: "G9 arrowhead n=200 hub=0",
        iterations: 3,
        solution: "445bd9f2372f97b41b5465cffca233e1bf3b10aed45c583e7df7dee6306e5caf",
        run: "b73cdf68e791cf6678d17570a07f866fff8cedcf663ea8bfe41c46defe301502",
    },
    Golden {
        name: "G9 arrowhead n=200 hub=0 scrambled",
        iterations: 3,
        solution: "327b9346ff71d070f16a3de6cc4f1c9b66c472c393f5bfde019e04ed83c39201",
        run: "2ff83cfc131dfe5e7a0dced1b6502e7270ca04f2f194f078184147a3f4b1e607",
    },
    Golden {
        name: "G9 path n=200",
        iterations: 22,
        solution: "8bf9988f77470d9d45826a83456710d591b199aab540f7d3e9b28a38b350c2f9",
        run: "d9e59a6b43f32be18173a65dae19a4d2dc0089869aad3e32027d5956506d10f8",
    },
    Golden {
        name: "G9 path n=200 scrambled",
        iterations: 23,
        solution: "43e0bcb11e0fe66548204122c4a9fc2bea2c46798ebf7b0e29a0c37465a57113",
        run: "7e0ac15c69f309bc09b45ed0d83679d74db8d7bb065908fe559683192f5fa384",
    },
    Golden {
        name: "G9 binary tree n=255",
        iterations: 23,
        solution: "95c3845e743d8b80b1e28526d7033307dd67fc08e0b2bf47ee6107e50d654e1e",
        run: "61739e9e8a174b2afc7ab5b4c5d0cc555629173fe22f391a714d26cfb4d7ddc8",
    },
    Golden {
        name: "G9 binary tree n=255 scrambled",
        iterations: 24,
        solution: "caaa3588c9b2051ed497544e7520842643eb6604749dfedf8648654816eaec9d",
        run: "3df3d6cc98d424745a5b87edf4a26380e749a4fde5f221df3713fae942d6207f",
    },
    Golden {
        name: "G9 band n=200 w=3",
        iterations: 30,
        solution: "06584dcdae5e8362668cb40a49e7bdbd391ee3f67b936904845744120503c771",
        run: "cfe38ece8a492eaef49cafd77fccb7e18a2177655f9f96c8463facd5d4b56bca",
    },
    Golden {
        name: "G9 band n=200 w=3 scrambled",
        iterations: 31,
        solution: "9754eae18f09c2b6ab9e983bd4401911aa42a54d6cb4a66e1e752f2ac6ccc73f",
        run: "2b40e367dd372146a906ba8ca8a0b2b3d4f1d746dd4d5c1356673ba951ea67dd",
    },
];

/// SHA-256 of the bits of a solution vector.
fn solution_digest(x: &[f64]) -> String {
    let mut digest = RunDigest::new("caekit-conformance/patterns/solution/v1");
    digest.values(x);
    digest.finish()
}

#[test]
fn jacobi_pcg_verifies_every_g9_pattern() {
    for pattern in must_solve() {
        let problem = pattern.problem();
        let assessment = assess(&JacobiPcg::default(), &problem);
        assert_eq!(
            assessment.verdict,
            Verdict::VerifiedAnswer,
            "{}: stop reason {:?}, failed {:?}",
            problem.name,
            assessment.run.convergence.stop_reason,
            assessment.failures()
        );
        // The forward error bound applies, since the problem gives ‖A⁻¹‖∞ ≤ 1.
        assert!(
            assessment.value(Criterion::ForwardErrorBound).is_some(),
            "{}",
            problem.name
        );
        let again = assess(&JacobiPcg::default(), &problem);
        assert_eq!(
            assessment.digest, again.digest,
            "{}: two runs differ",
            problem.name
        );
    }
}

#[test]
fn jacobi_pcg_runs_match_the_golden_digests() {
    let patterns = must_solve();
    assert_eq!(patterns.len(), GOLDEN.len(), "one golden entry per run");
    for (pattern, golden) in patterns.iter().zip(GOLDEN) {
        let problem = pattern.problem();
        assert_eq!(problem.name, golden.name);
        let assessment = assess(&JacobiPcg::default(), &problem);
        assert_eq!(
            assessment.run.convergence.iterations, golden.iterations,
            "{}: iterations",
            problem.name
        );
        assert_eq!(
            solution_digest(&assessment.run.x),
            golden.solution,
            "{}: solution digest",
            problem.name
        );
        assert_eq!(
            assessment.digest, golden.run,
            "{}: run digest",
            problem.name
        );
    }
}

#[test]
fn jacobi_pcg_refuses_honestly_at_its_iteration_limit() {
    let settings = LinearSettings {
        max_iterations: 1,
        ..LinearSettings::default()
    };
    let problem = Pattern::arrowhead(200, 0).expect("hub < n").problem();
    let assessment = assess(&JacobiPcg { settings }, &problem);
    let record = &assessment.run.convergence;
    assert_eq!(assessment.verdict, Verdict::HonestRefusal);
    assert_eq!(record.stop_reason, StopReason::IterationLimit);
    assert_eq!(record.iterations, 1);
    let again = assess(&JacobiPcg { settings }, &problem);
    assert_eq!(assessment.digest, again.digest);
}
