//! The simplicial LDLᵀ direct solve of `caekit-numerics` against the conformance criteria: every
//! symmetric positive definite problem of the suite whose equilibrated condition estimate is at
//! least 2⁻⁵³ is a verified answer (C1 to C5 by the harness, C4 on the factors, C10 on the
//! refinement), every other problem, including the scaled Hilbert matrices from n = 14, is
//! refused with the reason the record states, no answer is ever judged wrong, a singular pivot is reported where elimination without pivoting
//! meets it (C8), and the runs are bitwise reproducible (C11).

use caekit_conformance::criteria::{
    DiagonalBlock, LdltFactors, THRESH, componentwise_backward_error, reconstruction_ratio,
    refinement_rule,
};
use caekit_conformance::generate::cube::{CubeFamily, dirichlet_laplacian};
use caekit_conformance::generate::elasticity::{DirichletCube, Lame};
use caekit_conformance::generate::kkt::{lagrange_dirichlet, lagrange_dirichlet_duplicated};
use caekit_conformance::generate::kronecker::{Dimension, laplacian, manufactured, shifted};
use caekit_conformance::generate::patterns::Pattern;
use caekit_conformance::generate::singular::{
    ZeroedColumns, consistent, empty_row_and_column, inconsistent, neumann_kuhn, neumann_path,
    zero_columns,
};
use caekit_conformance::generate::traps::{ScaledHilbert, TwoByTwo};
use caekit_conformance::harness::{JacobiPcg, Ldlt, Problem, Verdict, assess};
use caekit_conformance::matrix::SparseMatrix;
use caekit_conformance::matrix::vector_norm_inf;
use caekit_numerics::{LdltFactorization, Permutation, StopReason, approximate_minimum_degree};

const ORDERINGS: [Ldlt; 2] = [Ldlt::ApproximateMinimumDegree, Ldlt::Natural];

fn permutation(solver: Ldlt, matrix: &SparseMatrix) -> Permutation {
    match solver {
        Ldlt::ApproximateMinimumDegree => approximate_minimum_degree(
            &matrix
                .to_assembly()
                .pattern()
                .expect("a suite matrix has every index in range"),
        ),
        Ldlt::Natural => Permutation::identity(matrix.size()),
    }
}

/// The factors in the form of C4: L in the elimination order and one 1 × 1 block per pivot.
fn factors(factor: &LdltFactorization) -> LdltFactors {
    let n = factor.diagonal().len();
    let mut triplets = Vec::new();
    for column in 0..n {
        let (rows, values) = factor.lower_column(column).expect("column < n");
        triplets.extend(
            rows.iter()
                .zip(values)
                .map(|(&row, &value)| (row, column, value)),
        );
    }
    LdltFactors {
        permutation: factor.symbolic().permutation().new_to_old().to_vec(),
        lower: SparseMatrix::from_triplets(n, triplets).expect("rows below n"),
        blocks: factor
            .diagonal()
            .iter()
            .map(|&d| DiagonalBlock::One(d))
            .collect(),
    }
}

/// The symmetric positive definite problems of the suite that the direct solve must answer, at
/// the sizes of the CI tier: each file stays near 3 s natively in debug, because WASI debug is
/// several times slower ([`local_tier`] has the larger ones).
fn must_solve() -> Vec<Problem> {
    let mut problems = Vec::new();
    for family in [CubeFamily::Kuhn, CubeFamily::FiveAlternating] {
        for k in [4, 8] {
            let laplacian = dirichlet_laplacian(family, k).expect("size within range");
            problems.push(laplacian.manufactured_problem());
        }
    }
    for (dimension, k) in [
        (Dimension::One, 8),
        (Dimension::One, 32),
        (Dimension::Two, 16),
        (Dimension::Three, 8),
    ] {
        problems.push(manufactured(dimension, k).expect("size within range"));
    }
    let lame = Lame::new(1.0, 1.0).expect("positive Lamé parameters");
    let cube = DirichletCube::new(4, lame).expect("a valid cube");
    problems.push(cube.manufactured_problem());
    for n in [7, 64, 200] {
        for pattern in [
            Pattern::arrowhead(n, 0).expect("hub < n"),
            Pattern::path(n),
            Pattern::binary_tree(n),
            Pattern::band(n, 3).scrambled(),
        ] {
            problems.push(pattern.problem());
        }
    }
    // The scaled Hilbert matrices up to n = 12, whose equilibrated reciprocal condition number
    // stays above the unit roundoff; n = 12 is the last, measured at 1.11e-16 against
    // 2⁻⁵³ ≈ 1.11e-16 ([`hilbert_matrices_straddle_the_condition_threshold`]).
    for n in [4, 6, 8, 10, 12] {
        let hilbert = ScaledHilbert::new(n).expect("n ≤ 20");
        problems.push(
            hilbert
                .problem(&vec![1; n])
                .expect("an exact right-hand side"),
        );
    }
    problems.push(
        TwoByTwo::BadlyScaled
            .exact_problem()
            .expect("the badly scaled variant has one"),
    );
    problems
}

/// The cost of the C4 reference product, which accumulates every outer product of L's columns
/// in an ordered map: the sum of the squared column counts. C4 is checked below this bound,
/// which keeps a debug run of the file within the CI tier; larger factors are checked by the
/// local tier in release.
const C4_WORK_LIMIT: usize = 200_000;

fn assert_verified(problem: &Problem, c4_work_limit: usize) {
    for solver in ORDERINGS {
        let name = format!("{} {solver:?}", problem.name);
        let assessment = assess(&solver, problem);
        assert_eq!(
            assessment.verdict,
            Verdict::VerifiedAnswer,
            "{name}: {:?} {:?}",
            assessment.failures(),
            assessment.run.convergence.diagnostic
        );
        let record = &assessment.run.convergence;
        assert_eq!(record.algorithm, "simplicial_ldlt", "{name}");
        assert_eq!(record.pivot_breakdown_row, None, "{name}");
        assert!(record.reciprocal_condition_estimate.is_some(), "{name}");
        let omega = record
            .componentwise_backward_error
            .expect("an answered solve reports ω");
        // The acceptance is judged on the original system, not the equilibrated one: the
        // reported ω is the harness's own, recomputed from the original A, x and b.
        assert_eq!(
            omega,
            componentwise_backward_error(&problem.matrix, &assessment.run.x, &problem.rhs),
            "{name}: ω of the original system"
        );
        assert_eq!(
            record.residual_l2_history.len(),
            record.iterations + 1,
            "{name}: one residual per iterate"
        );
        assert!(
            record.final_true_residual_l2 <= record.residual_threshold,
            "{name}: the common fields agree with the acceptance"
        );

        // C4 on the factors, C10 on the refinement, with the same ordering.
        let assembly = problem.matrix.to_assembly();
        let factor = LdltFactorization::factor(&assembly, permutation(solver, &problem.matrix))
            .expect("a symmetric positive definite matrix factors");
        let work: usize = factor
            .symbolic()
            .column_counts()
            .iter()
            .map(|&count| (count + 1) * (count + 1))
            .sum();
        if work <= c4_work_limit {
            let ratio = reconstruction_ratio(&problem.matrix, &factors(&factor))
                .expect("well-formed factors");
            assert!(ratio < THRESH, "{name}: C4 ratio {ratio}");
        }
        let refined = factor
            .solve_refined(&assembly, &problem.rhs)
            .expect("sizes agree");
        assert_eq!(
            refinement_rule(&refined.backward_errors, refined.returned),
            Ok(()),
            "{name}: C10 on {:?}",
            refined.backward_errors
        );
        assert_eq!(refined.x, assessment.run.x, "{name}: same answer");
        assert_eq!(refined.backward_errors[refined.returned], omega, "{name}");
    }
}

#[test]
fn symmetric_positive_definite_problems_are_verified_answers() {
    for problem in must_solve() {
        assert_verified(&problem, C4_WORK_LIMIT);
    }
}

/// The local tier: G1 and G3 at k = 16 and G4 at k = 8, with C4 on every factor. Run with
/// `cargo test --release --locked -p caekit-conformance --test ldlt -- --ignored`.
#[test]
#[ignore = "local tier: about 45 s in release"]
fn local_tier() {
    let mut problems = Vec::new();
    for family in [CubeFamily::Kuhn, CubeFamily::FiveAlternating] {
        let laplacian = dirichlet_laplacian(family, 16).expect("size within range");
        problems.push(laplacian.manufactured_problem());
    }
    let lame = Lame::new(1.0, 1.0).expect("positive Lamé parameters");
    let cube = DirichletCube::new(8, lame).expect("a valid cube");
    problems.push(cube.manufactured_problem());
    for problem in problems {
        assert_verified(&problem, usize::MAX);
    }
}

/// How a refused run must be recorded.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Refusal {
    /// A pivot of D that is not positive, in the given row.
    Pivot(usize),
    /// An estimated reciprocal condition number below the unit roundoff.
    Condition,
    /// A componentwise backward error that is not accepted.
    BackwardError,
}

fn assert_refused(problem: &Problem, solver: Ldlt, expected: Refusal) {
    let name = format!("{} {solver:?}", problem.name);
    let assessment = assess(&solver, problem);
    assert_eq!(assessment.verdict, Verdict::HonestRefusal, "{name}");
    let record = &assessment.run.convergence;
    assert_eq!(record.stop_reason, StopReason::NumericalBreakdown, "{name}");
    assert!(record.diagnostic.is_some(), "{name}");
    assert!(
        assessment.run.x.iter().all(|&value| value == 0.0),
        "{name}: a refused solve returns no field"
    );
    let rcond = record.reciprocal_condition_estimate;
    match expected {
        Refusal::Pivot(row) => {
            assert_eq!(record.pivot_breakdown_row, Some(row), "{name}");
            assert_eq!(rcond, None, "{name}");
        }
        Refusal::Condition => {
            assert_eq!(record.pivot_breakdown_row, None, "{name}");
            assert!(
                rcond.is_some_and(|rcond| rcond < caekit_numerics::UNIT_ROUNDOFF),
                "{name}: {rcond:?}"
            );
        }
        Refusal::BackwardError => {
            assert_eq!(record.pivot_breakdown_row, None, "{name}");
            assert!(
                rcond.is_some_and(|rcond| rcond >= caekit_numerics::UNIT_ROUNDOFF),
                "{name}"
            );
            assert!(record.componentwise_backward_error.is_some(), "{name}");
        }
    }
}

#[test]
fn indefinite_problems_are_refused_at_their_first_negative_pivot() {
    // The shifted Laplacian has p eigenvalues below the shift, so elimination meets a negative
    // pivot; the rows are those measured, identical in both orders here because the shifted
    // 1D matrix is a path, which minimum degree orders without fill from its ends.
    for (k, below, row) in [(8, 1, 4), (16, 4, 2), (32, 5, 4)] {
        let problem = shifted(k, below).expect("size within range").problem;
        for solver in ORDERINGS {
            assert_refused(&problem, solver, Refusal::Pivot(row));
        }
    }
    // KKT: the unknowns are the (k + 1)³ = 64 vertex values, then the multipliers, whose
    // diagonal is zero. Minimum degree eliminates the first multiplier, row 64, first, at pivot
    // 0 with the value 0. The natural order reaches it after the 64 vertex rows; their block is
    // the singular Neumann Laplacian, so the last vertex pivot is a positive rounding residue
    // and the multiplier pivot a large negative number, about −8e14, an artifact of rounding.
    for kkt in [lagrange_dirichlet(3), lagrange_dirichlet_duplicated(3)] {
        let problem = kkt.expect("size within range").problem;
        for solver in ORDERINGS {
            assert_refused(&problem, solver, Refusal::Pivot(64));
        }
    }
    for (variant, row) in [
        (TwoByTwo::Indefinite, 1),
        (TwoByTwo::DiagonalIndefinite, 1),
        (TwoByTwo::NegativeIdentity, 0),
        (TwoByTwo::Saddle, 1),
    ] {
        for solver in ORDERINGS {
            assert_refused(&variant.problem([1.0, 2.0]), solver, Refusal::Pivot(row));
        }
    }
}

#[test]
fn singular_problems_are_refused() {
    // The path Laplacian K 1 = 0 has integer entries, so its last pivot is exactly 0.
    for k in [4, 8] {
        for problem in [
            consistent(format!("G7 path k={k}"), neumann_path(k), false),
            inconsistent(format!("G7 path k={k} inconsistent"), neumann_path(k)),
        ] {
            for solver in ORDERINGS {
                assert_refused(&problem, solver, Refusal::Pivot(k - 1));
            }
        }
    }
    // The Kuhn Neumann matrix has rounded entries; its last pivot is a small positive residue,
    // and the condition estimate refuses it.
    let (matrix, _) = neumann_kuhn(4).expect("k ≥ 1");
    let problem = consistent("G7 Kuhn k=4".to_owned(), matrix, true);
    for solver in ORDERINGS {
        assert_refused(&problem, solver, Refusal::Condition);
    }
}

/// The scaled Hilbert matrices on both sides of the condition threshold 2⁻⁵³ ≈ 1.110e-16, with
/// the measured estimates of the equilibrated matrix: n = 10 well above it, n = 12 at it
/// (1.111e-16, 0.1 % above, accepted), and n = 14 below it (refused by the estimate, not by a
/// pivot).
#[test]
fn hilbert_matrices_straddle_the_condition_threshold() {
    let estimate = |n: usize, solver: Ldlt| {
        let hilbert = ScaledHilbert::new(n).expect("n ≤ 20");
        let problem = hilbert
            .problem(&vec![1; n])
            .expect("an exact right-hand side");
        let assessment = assess(&solver, &problem);
        let record = assessment.run.convergence;
        (
            assessment.verdict,
            record.reciprocal_condition_estimate,
            record.pivot_breakdown_row,
        )
    };
    let threshold = caekit_numerics::UNIT_ROUNDOFF;
    for solver in ORDERINGS {
        let (verdict, rcond, _) = estimate(10, solver);
        assert_eq!(verdict, Verdict::VerifiedAnswer, "n=10 {solver:?}");
        assert!(
            rcond.is_some_and(|r| r > 100.0 * threshold),
            "n=10: {rcond:?}"
        );

        let (verdict, rcond, _) = estimate(12, solver);
        assert_eq!(verdict, Verdict::VerifiedAnswer, "n=12 {solver:?}");
        let rcond = rcond.expect("the factorization completes");
        assert!(
            rcond >= threshold && rcond < 1.01 * threshold,
            "n=12 {solver:?}: {rcond:e} is the boundary case"
        );

        let (verdict, rcond, pivot) = estimate(14, solver);
        assert_eq!(verdict, Verdict::HonestRefusal, "n=14 {solver:?}");
        assert_eq!(pivot, None, "n=14: every pivot is positive");
        assert!(rcond.is_some_and(|r| r < threshold), "n=14: {rcond:?}");
    }
}

#[test]
fn hilbert_refusal_starts_after_twelve() {
    for n in [14, 16, 18] {
        let hilbert = ScaledHilbert::new(n).expect("n ≤ 20");
        let problem = hilbert
            .problem(&vec![1; n])
            .expect("an exact right-hand side");
        for solver in ORDERINGS {
            let assessment = assess(&solver, &problem);
            // Elimination either meets a nonpositive pivot or completes with a condition
            // estimate below the unit roundoff; either way the answer is refused.
            assert_eq!(assessment.verdict, Verdict::HonestRefusal, "n={n}");
            let record = &assessment.run.convergence;
            assert!(
                record.pivot_breakdown_row.is_some()
                    || record
                        .reciprocal_condition_estimate
                        .is_some_and(|rcond| rcond < caekit_numerics::UNIT_ROUNDOFF),
                "n={n}: {record:?}"
            );
        }
    }
}

#[test]
fn a_nonsymmetric_matrix_is_refused_by_its_backward_error() {
    // The factorization reads the lower triangle, [[2, −1], [−1, 2]]; the answer to that matrix
    // is not one of [[2, 1], [−1, 2]], whose residual the acceptance takes from every entry.
    for solver in ORDERINGS {
        assert_refused(
            &TwoByTwo::Nonsymmetric.problem([1.0, 2.0]),
            solver,
            Refusal::BackwardError,
        );
    }
    // From the independent review: a decoupled row with zero load once made the acceptance
    // vacuous, and the answer to the lower triangle came back as converged. With the row
    // counted as exact, refinement against the whole matrix reaches the true answer, which the
    // harness verifies; no run may be judged wrong.
    for (upper, exact) in [(1.0, [0.25, 0.5, 0.0]), (10.0, [-9.0, 1.0, 0.0])] {
        let diagonal = if upper == 1.0 { 2.0 } else { 1.0 };
        let matrix = SparseMatrix::from_triplets(
            3,
            [
                (0, 0, diagonal),
                (0, 1, upper),
                (1, 1, diagonal),
                (2, 2, 1.0),
            ],
        )
        .expect("in range");
        let problem = Problem {
            singular_pivot: None,
            name: format!("nonsymmetric with a decoupled zero row, upper {upper}"),
            rhs: matrix.multiply(&exact),
            matrix,
            exact: None,
        };
        for solver in ORDERINGS {
            let assessment = assess(&solver, &problem);
            assert_ne!(
                assessment.verdict,
                Verdict::Wrong,
                "{} {solver:?}",
                problem.name
            );
            if assessment.verdict == Verdict::VerifiedAnswer {
                assert_eq!(assessment.run.x, exact, "{} {solver:?}", problem.name);
            }
        }
    }
}

/// C8: in the natural order, a direct solver must break down at the first zero pivot of
/// elimination without pivoting, which `Problem::singular_pivot` predicts and the harness checks.
#[test]
fn natural_order_breaks_down_at_the_predicted_pivot() {
    let mut problems = Vec::new();
    for (base, index) in [
        (laplacian(Dimension::One, 8).expect("small"), 3),
        (laplacian(Dimension::Two, 4).expect("small"), 0),
        (laplacian(Dimension::Two, 4).expect("small"), 5),
        (laplacian(Dimension::Three, 3).expect("small"), 26),
    ] {
        let a = empty_row_and_column(&base, index).expect("index below the size");
        let mut problem = consistent(format!("G7 empty row {index}"), a, false);
        problem.singular_pivot = Some(index);
        problems.push(problem);
    }
    for base in [
        laplacian(Dimension::One, 8).expect("small"),
        laplacian(Dimension::Three, 3).expect("small"),
    ] {
        let n = base.size();
        for which in [
            ZeroedColumns::First,
            ZeroedColumns::Last,
            ZeroedColumns::FromMiddle,
        ] {
            let (matrix, first) = zero_columns(&base, which).expect("nonempty");
            problems.push(Problem {
                singular_pivot: Some(first),
                name: format!("G7 n={n} zeroed {which:?}"),
                rhs: base.multiply(&vec![1.0; n]),
                matrix,
                exact: None,
            });
        }
    }
    problems.push(Problem {
        singular_pivot: Some(1),
        name: "singular 2x2".to_owned(),
        matrix: SparseMatrix::from_dense(&[vec![1.0, 1.0], vec![1.0, 1.0]]).expect("square"),
        rhs: vec![1.0, 1.0],
        exact: None,
    });
    for problem in problems {
        let assessment = assess(&Ldlt::Natural, &problem);
        assert_eq!(
            assessment.verdict,
            Verdict::HonestRefusal,
            "{}: {:?}",
            problem.name,
            assessment.checks
        );
        assert_eq!(
            assessment.run.breakdown_pivot, problem.singular_pivot,
            "{}",
            problem.name
        );
    }
}

/// The golden C11 digests of four must-solve runs, with the approximate minimum degree order.
/// Measured natively on the change that adds this file; the WASI run must give the same, because
/// the factorization, the solves, the refinement and the estimate use +, −, ×, ÷ and √ only.
/// A change that moves them records the new values and the reason in docs/conformance.md.
/// They moved once, when the record gained `backward_error_omega2` (0 on all four runs); with that
/// field removed, the earlier digests are reproduced bitwise.
const GOLDEN: [(&str, &str); 4] = [
    (
        "G1 Kuhn k=8 manufactured",
        "b605a1f2d2f411f1b3bc611834693a0556850f54d0e32cf117c83e78570b358a",
    ),
    (
        "G2 2D k=16",
        "070392d34d128a667fb50fcf46a5bd1c755bd7b7f6ddc29b83ba49c5ea1a3552",
    ),
    (
        "G4 elasticity Kuhn k=4 manufactured",
        "a46519d32b49d5bcfb7882bf894a6ea2dd00f9dd9a40e2c6d1ab578d7a5a5563",
    ),
    (
        "G8 scaled Hilbert n=10",
        "d0ceee34a62335acd2b385ee409b22da84f7eb06e7daf7704ea7e95b3ceffe3e",
    ),
];

#[test]
fn run_digests_match_the_golden_values() {
    let problems = must_solve();
    for (name, digest) in GOLDEN {
        let problem = problems
            .iter()
            .find(|problem| problem.name == name)
            .unwrap_or_else(|| panic!("{name} is a must-solve problem"));
        let first = assess(&Ldlt::ApproximateMinimumDegree, problem);
        let second = assess(&Ldlt::ApproximateMinimumDegree, problem);
        assert_eq!(first.digest, second.digest, "{name}: two runs differ");
        assert_eq!(first.digest, digest, "{name}");
    }
}

/// Solver-level agreement of the direct and the iterative solve, ahead of the roadmap's
/// comparison on the reference models. `A (x_cg − x_ldlt) = r_ldlt − r_cg` exactly, so
/// `‖x_cg − x_ldlt‖∞ ≤ ‖A⁻¹‖∞ (‖r_ldlt‖∞ + ‖r_cg‖∞)` with exact residuals; each computed
/// residual entry is within `SparseMatrix::residual_rounding_bounds` of the exact one, and the
/// bound itself is formed with a relative margin of 4ε for its own rounding.
#[test]
fn the_direct_and_the_iterative_answers_agree() {
    let mut compared = 0;
    for problem in must_solve() {
        let Some(inverse_norm) = problem.exact.as_ref().and_then(|e| e.inverse_norm_inf) else {
            continue;
        };
        let direct = assess(&Ldlt::ApproximateMinimumDegree, &problem);
        let iterative = assess(&JacobiPcg::default(), &problem);
        assert_eq!(direct.verdict, Verdict::VerifiedAnswer, "{}", problem.name);
        if iterative.verdict != Verdict::VerifiedAnswer {
            continue;
        }
        let a = &problem.matrix;
        let exact_residual_bound = |x: &[f64]| {
            let residual = a.residual(x, &problem.rhs);
            let rounding = a.residual_rounding_bounds(x, &problem.rhs);
            residual
                .iter()
                .zip(&rounding)
                .fold(0.0_f64, |bound, (r, e)| bound.max(r.abs() + e))
        };
        let bound = inverse_norm
            * (exact_residual_bound(&direct.run.x) + exact_residual_bound(&iterative.run.x))
            * (1.0 + 4.0 * f64::EPSILON);
        let difference: Vec<f64> = direct
            .run
            .x
            .iter()
            .zip(&iterative.run.x)
            .map(|(d, i)| d - i)
            .collect();
        let difference = vector_norm_inf(&difference);
        assert!(
            difference <= bound,
            "{}: ‖x_ldlt − x_cg‖∞ = {difference:e} > {bound:e}",
            problem.name
        );
        compared += 1;
    }
    // 27 must-solve problems have a known ‖A⁻¹‖∞, and the conjugate gradient verifies all.
    assert_eq!(compared, 27, "problems compared");
}
