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
    // x = [1, 2 + 2⁻²⁰]: r = [−2⁻²⁰, −3·2⁻²⁰], ‖r‖₁ = 2⁻¹⁸, ‖A‖₁ = 5, ‖x‖₁ ≈ 3, so C1 is about
    // 2⁻¹⁸/(15ε) ≈ 2.7·10⁹, far above THRESH. An iterative solver with rtol 10⁻¹⁰ would fail too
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
