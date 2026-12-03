//! The sparse LU of `caekit-numerics` against the conformance criteria: every nonsingular
//! problem of the suite that it accepts is a verified answer (C1 to C3 and C12 by the harness,
//! C4 on the factors, C10 on the refinement), singular and near-singular ones are refused with
//! the reason the record states, a column without a pivot is reported where elimination in the
//! natural order meets it (C8), no answer is ever judged wrong, the singularity test is measured
//! against matrices whose smallest singular value is known, and the runs are bitwise
//! reproducible (C11).

use caekit_conformance::criteria::{
    LuFactors, THRESH, componentwise_backward_error, lu_reconstruction_ratio, refinement_rule,
};
use caekit_conformance::generate::convection::{
    convection_diffusion_1d, convection_diffusion_cube,
};
use caekit_conformance::generate::cube::{CubeFamily, dirichlet_laplacian};
use caekit_conformance::generate::elasticity::{DirichletCube, Lame};
use caekit_conformance::generate::kkt::{lagrange_dirichlet, lagrange_dirichlet_duplicated};
use caekit_conformance::generate::kronecker::{Dimension, laplacian, manufactured};
use caekit_conformance::generate::patterns::Pattern;
use caekit_conformance::generate::singular::{
    ZeroedColumns, consistent, empty_row_and_column, neumann_kuhn, neumann_path, zero_columns,
};
use caekit_conformance::generate::stokes::{
    Stokes1d, enclosed, oseen_enclosed, oseen_pinned, pinned,
};
use caekit_conformance::generate::traps::{ScaledHilbert, TwoByTwo, wilkinson};
use caekit_conformance::harness::{Ldlt, Lu, Problem, Verdict, assess};
use caekit_conformance::matrix::{SparseMatrix, vector_norm_inf};
use caekit_numerics::{
    LU_SINGULARITY_BAND, LuFactorization, Permutation, StopReason, UNIT_ROUNDOFF,
};

const ORDERINGS: [Lu; 2] = [Lu::ApproximateMinimumDegree, Lu::Natural];

fn column_order(solver: Lu, matrix: &SparseMatrix) -> Permutation {
    match solver {
        Lu::ApproximateMinimumDegree => matrix
            .to_assembly()
            .lu_column_order()
            .expect("a suite matrix has every index in range"),
        Lu::Natural => Permutation::identity(matrix.size()),
    }
}

/// An integer field of length n, as the generators use for manufactured answers.
fn field(n: usize) -> Vec<f64> {
    (0..n).map(|i| ((7 * i + 3) % 11) as f64 - 5.0).collect()
}

fn manufactured_problem(name: String, matrix: SparseMatrix) -> Problem {
    let rhs = matrix.multiply(&field(matrix.size()));
    Problem {
        name,
        matrix,
        rhs,
        exact: None,
        singular_pivot: None,
    }
}

/// The equilibrated matrix `R A C` of a factorization; exact, as R and C are powers of two.
fn equilibrated(matrix: &SparseMatrix, factor: &LuFactorization) -> SparseMatrix {
    let (rows, columns) = factor.equilibration();
    SparseMatrix::from_triplets(
        matrix.size(),
        matrix
            .entries()
            .map(|(i, j, value)| (i, j, rows[i] * value * columns[j])),
    )
    .expect("indices in range")
}

/// The factors in the form of C4.
fn factors(factor: &LuFactorization) -> LuFactors {
    let n = factor.upper_diagonal().len();
    let mut lower = Vec::new();
    let mut upper = Vec::new();
    for k in 0..n {
        let (rows, values) = factor.lower_column(k).expect("k < n");
        lower.extend(rows.iter().zip(values).map(|(&i, &v)| (i, k, v)));
        let (rows, values) = factor.upper_column(k).expect("k < n");
        upper.extend(rows.iter().zip(values).map(|(&i, &v)| (i, k, v)));
        upper.push((k, k, factor.upper_diagonal()[k]));
    }
    LuFactors {
        row_order: factor.row_order().new_to_old().to_vec(),
        column_order: factor.column_order().new_to_old().to_vec(),
        lower: SparseMatrix::from_triplets(n, lower).expect("positions below n"),
        upper: SparseMatrix::from_triplets(n, upper).expect("positions below n"),
    }
}

/// The nonsingular problems of the suite that the LU must answer, at the sizes of the CI tier.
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
        (Dimension::Two, 16),
        (Dimension::Three, 8),
    ] {
        problems.push(manufactured(dimension, k).expect("size within range"));
    }
    let lame = Lame::new(1.0, 1.0).expect("positive Lamé parameters");
    problems.push(
        DirichletCube::new(4, lame)
            .expect("a valid cube")
            .manufactured_problem(),
    );
    // G6, nonsymmetric convection-diffusion, up to a cell Péclet number of 2.5 in 1D.
    for (cells, velocity) in [(50, 0.5), (50, 50.0), (200, 1000.0)] {
        let system =
            convection_diffusion_1d(cells, 1.0, velocity, 1.0, 2.0).expect("valid parameters");
        problems.push(Problem {
            name: format!("G6 1D cells={cells} w={velocity}"),
            matrix: system.matrix,
            rhs: system.rhs,
            exact: None,
            singular_pivot: None,
        });
    }
    for s in [1.0, 10.0, 100.0] {
        let system =
            convection_diffusion_cube(4, 1.0, [s, 0.5 * s, 0.25 * s]).expect("valid parameters");
        problems.push(manufactured_problem(
            format!("G6 3D k=4 s={s}"),
            system.matrix,
        ));
    }
    for n in [7, 64] {
        for pattern in [
            Pattern::arrowhead(n, 0).expect("hub < n"),
            Pattern::path(n),
            Pattern::binary_tree(n),
            Pattern::band(n, 3).scrambled(),
        ] {
            problems.push(pattern.problem());
        }
    }
    // The scaled Hilbert matrices up to n = 10; n = 12 is refused by the singularity test
    // ([`near_singular_matrices_are_refused`]).
    for n in [4, 6, 8, 10] {
        let hilbert = ScaledHilbert::new(n).expect("n ≤ 20");
        problems.push(
            hilbert
                .problem(&vec![1; n])
                .expect("an exact right-hand side"),
        );
    }
    // Every 2×2 of G8, including the indefinite and the nonsymmetric ones that the LDLᵀ refuses.
    for variant in TwoByTwo::ALL {
        problems.push(variant.problem([1.0, 2.0]));
    }
    problems.push(
        TwoByTwo::BadlyScaled
            .exact_problem()
            .expect("the badly scaled variant has one"),
    );
    // Saddle points: no sign declaration, row pivoting handles the zero diagonal.
    for k in [2, 3] {
        problems.push(lagrange_dirichlet(k).expect("size within range").problem);
    }
    for m in [5, 20, 100] {
        problems.push(pinned(m).expect("m > 0").problem);
        for gamma in [1, 5] {
            problems.push(oseen_pinned(m, gamma).expect("m > 0").problem);
        }
    }
    // Wilkinson's growth matrix below the size where the growth reaches the unit roundoff.
    problems.push(manufactured_problem(
        "G8 Wilkinson n=20".to_owned(),
        wilkinson(20).expect("n ≤ 1024"),
    ));
    problems
}

/// The cost of the C4 reference product: the number of products in `L U`. C4 is checked below
/// this bound, which keeps a debug run of the file within the CI tier.
const C4_WORK_LIMIT: usize = 400_000;

#[test]
fn nonsingular_problems_are_verified_answers() {
    for problem in must_solve() {
        for solver in ORDERINGS {
            let name = format!("{} {solver:?}", problem.name);
            let assessment = assess(&solver, &problem);
            let record = &assessment.run.convergence;
            assert_eq!(
                assessment.verdict,
                Verdict::VerifiedAnswer,
                "{name}: {:?} {:?}",
                assessment.failures(),
                record.diagnostic
            );
            assert_eq!(record.algorithm, "left_looking_threshold_lu", "{name}");
            assert!(record.reciprocal_pivot_growth.is_some(), "{name}");
            assert!(
                record
                    .reciprocal_condition_estimate
                    .is_some_and(|rcond| rcond >= UNIT_ROUNDOFF),
                "{name}"
            );
            assert_eq!(
                record.componentwise_backward_error,
                Some(componentwise_backward_error(
                    &problem.matrix,
                    &assessment.run.x,
                    &problem.rhs
                )),
                "{name}: ω of the original system"
            );

            let assembly = problem.matrix.to_assembly();
            let factor = LuFactorization::factor(&assembly, column_order(solver, &problem.matrix))
                .expect("a nonsingular matrix factors");
            let work: usize = (0..factor.upper_diagonal().len())
                .map(|k| {
                    let lower = factor.lower_column(k).expect("k < n").0.len() + 1;
                    let upper = factor.upper_column(k).expect("k < n").0.len() + 1;
                    lower * upper
                })
                .sum();
            if work <= C4_WORK_LIMIT {
                let a_hat = equilibrated(&problem.matrix, &factor);
                let ratio = lu_reconstruction_ratio(&a_hat, &factors(&factor))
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
        }
    }
}

/// How a refusal must be recorded.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Refusal {
    /// A column without a nonzero pivot candidate.
    Column(usize),
    /// The singularity test, with every column pivoted.
    Singular,
}

fn assert_refused(problem: &Problem, solver: Lu, expected: Option<Refusal>) {
    let name = format!("{} {solver:?}", problem.name);
    let assessment = assess(&solver, problem);
    assert_eq!(assessment.verdict, Verdict::HonestRefusal, "{name}");
    let record = &assessment.run.convergence;
    assert_eq!(record.stop_reason, StopReason::NumericalBreakdown, "{name}");
    assert!(assessment.run.x.iter().all(|&value| value == 0.0), "{name}");
    let diagnostic = record.diagnostic.as_deref().unwrap_or_default();
    match expected {
        Some(Refusal::Column(column)) => {
            assert_eq!(record.pivot_breakdown_column, Some(column), "{name}");
        }
        Some(Refusal::Singular) => {
            assert_eq!(record.pivot_breakdown_column, None, "{name}");
            assert!(
                diagnostic.contains("smallest singular value"),
                "{name}: {diagnostic}"
            );
        }
        None => {}
    }
}

#[test]
fn singular_problems_are_refused() {
    // The path Laplacian has integer entries: its last column meets an exact zero.
    for k in [4, 8] {
        let problem = consistent(format!("G7 path k={k}"), neumann_path(k), false);
        for solver in ORDERINGS {
            assert_refused(&problem, solver, Some(Refusal::Column(k - 1)));
        }
    }
    // The Kuhn Neumann matrix has rounded entries: every column finds a pivot, and the
    // singularity test refuses it.
    let (matrix, _) = neumann_kuhn(4).expect("k ≥ 1");
    let problem = consistent("G7 Kuhn k=4".to_owned(), matrix, true);
    for solver in ORDERINGS {
        assert_refused(&problem, solver, Some(Refusal::Singular));
    }
    // Enclosed Stokes and Oseen analogues, consistent and inconsistent, and a duplicated
    // constraint: refused, by a column without a pivot or by the singularity test.
    for m in [5, 20, 100] {
        let mut systems = vec![enclosed(m).expect("m > 0")];
        for gamma in [1, 5] {
            systems.push(oseen_enclosed(m, gamma).expect("m > 0"));
        }
        for Stokes1d {
            problem,
            velocities,
            ..
        } in systems
        {
            let mut inconsistent = problem.clone();
            inconsistent.name = format!("{} inconsistent", problem.name);
            for value in &mut inconsistent.rhs[velocities..] {
                *value += 1.0;
            }
            inconsistent.exact = None;
            for solver in ORDERINGS {
                assert_refused(&problem, solver, None);
                assert_refused(&inconsistent, solver, None);
            }
        }
    }
    for k in [2, 3] {
        let problem = lagrange_dirichlet_duplicated(k)
            .expect("size within range")
            .problem;
        for solver in ORDERINGS {
            assert_refused(&problem, solver, None);
        }
    }
}

/// Near-singular and growth-dominated matrices are refused by the singularity test rather than
/// answered: the scaled Hilbert matrices from n = 12 (the simplicial LDLᵀ still solves n = 12,
/// a documented difference), and Wilkinson's matrix from n = 54, whose growth `2^(n−1)` makes
/// the backward-error bound of the factors larger than their smallest singular value.
#[test]
fn near_singular_matrices_are_refused() {
    for n in [12, 14] {
        let hilbert = ScaledHilbert::new(n).expect("n ≤ 20");
        let problem = hilbert
            .problem(&vec![1; n])
            .expect("an exact right-hand side");
        for solver in ORDERINGS {
            assert_refused(&problem, solver, Some(Refusal::Singular));
        }
    }
    for n in [54, 55, 60] {
        let problem = manufactured_problem(
            format!("G8 Wilkinson n={n}"),
            wilkinson(n).expect("n ≤ 1024"),
        );
        for solver in ORDERINGS {
            assert_refused(&problem, solver, Some(Refusal::Singular));
        }
    }
}

/// From the second review of the quasidefinite solve: singular systems whose null vector
/// `(1, 1, −1, −1)` is orthogonal to structured vectors. The LU refuses them too.
#[test]
fn null_vectors_with_a_simple_pattern_are_refused() {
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
    let problem = manufactured_problem("positive semidefinite block, 5 x 5".to_owned(), matrix);
    for solver in ORDERINGS {
        assert_refused(&problem, solver, None);
    }
}

/// C8: in the natural order, the first column without a nonzero pivot candidate is the one that
/// `Problem::singular_pivot` predicts for the G7 problems, where it is the first column linearly
/// dependent on the columns before it.
#[test]
fn natural_order_breaks_down_at_the_predicted_column() {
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
        let assessment = assess(&Lu::Natural, &problem);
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

/// The block-diagonal matrix of 2×2 blocks `[[1, 1], [1, 1 + εᵢ]]`, `εᵢ = jᵢ · 2⁻⁵²` with
/// integer `jᵢ ≥ 1`, so that every entry is exact. Each block is symmetric positive definite,
/// with the smallest eigenvalue, and singular value,
/// `σᵢ = εᵢ / λ_largest = 2 εᵢ / (2 + εᵢ + √(4 + εᵢ²))`, by the product of the two eigenvalues,
/// the determinant `εᵢ`. Equilibration leaves the blocks unchanged (every row's largest entry is
/// in `[1, 2)`), so the smallest singular value of the matrix is the smallest `σᵢ`.
fn blocks(multiples: &[u32]) -> (SparseMatrix, f64) {
    let mut triplets = Vec::new();
    let mut smallest = f64::INFINITY;
    for (b, &j) in multiples.iter().enumerate() {
        let epsilon = f64::from(j) * f64::EPSILON;
        let (r, c) = (2 * b, 2 * b);
        triplets.extend([
            (r, c, 1.0),
            (r, c + 1, 1.0),
            (r + 1, c, 1.0),
            (r + 1, c + 1, 1.0 + epsilon),
        ]);
        let sigma = 2.0 * epsilon / (2.0 + epsilon + (4.0 + epsilon * epsilon).sqrt());
        smallest = smallest.min(sigma);
    }
    let matrix =
        SparseMatrix::from_triplets(2 * multiples.len(), triplets).expect("indices in range");
    (matrix, smallest)
}

/// The singularity test at its boundary, against matrices whose smallest singular value is
/// known in closed form ([`blocks`]). For these factors `β = γ₂ (2 + ε_max)`, about `4u`.
///
/// - Derived, for solves in exact arithmetic: σ_min ≤ β is refused once the inverse iteration
///   has converged; σ_min > 3β is never refused, because `σ̂ ≥ σ_min(LU) ≥ σ_min − β > 2β`. The
///   solves of the iteration are rounded, which this derivation does not bound; the test
///   measures the outcome.
/// - Measured: after the 8 steps, `σ̂ / σ_min` is 1 to five digits when the two smallest
///   singular values differ by a factor of 1.5 or more (1.0000118 at exactly 1.5), and 1.0079,
///   1.0146 and 1.0215 for clusters 1 %, 2 % and 10 % apart, where the iteration converges
///   slowest (its rate per step is the squared ratio of the two). `MEASURED_RATIOS` pins each
///   value; the test also bounds every ratio by 1.05. That is the evidence for the convergence
///   the derivation assumes, not a proof: a start vector with a much smaller component along
///   the smallest singular vector than these would need more steps.
#[test]
fn the_singularity_test_is_reliable_at_its_boundary() {
    let cases: [&[u32]; 12] = [
        &[2, 3, 1000],
        &[2, 4, 1000],
        &[100, 102, 5000],
        &[1],
        &[4, 1000],
        &[6, 1000],
        &[10, 1000],
        &[13, 1000],
        &[20, 1000],
        &[1, 1, 1000],
        &[100, 110, 5000],
        &[100, 101, 5000],
    ];
    // σ̂ / σ_min of each case, to nine decimals, as measured on 3 December 2026. The estimate is
    // bitwise reproducible on every target, so the tolerance only covers the printed rounding.
    const MEASURED_RATIOS: [f64; 12] = [
        1.000_011_770,
        1.000_000_004,
        1.014_642_156,
        1.0,
        1.0,
        1.0,
        1.0,
        1.0,
        1.0,
        1.0,
        1.021_511_181,
        1.007_868_292,
    ];
    for (multiples, measured) in cases.into_iter().zip(MEASURED_RATIOS) {
        let (matrix, sigma) = blocks(multiples);
        let factor =
            LuFactorization::factor(&matrix.to_assembly(), Permutation::identity(matrix.size()))
                .expect("nonsingular");
        let beta = factor.backward_error_bound();
        // Derived for these factors, in the natural order without row exchanges (the diagonal 1
        // is the largest candidate): each block has `L = [[1, 0], [1, 1]]` and
        // `U = [[1, 1], [0, ε]]`, so m = 2 and `|L||U| = [[1, 1], [1, 1 + ε]]`, whose 1- and
        // ∞-norms are `2 + ε_max`. Hence `β = γ₂ (2 + ε_max)`, `γ₂ = 2u / (1 − 2u)`.
        let u = UNIT_ROUNDOFF;
        let largest = f64::from(*multiples.iter().max().expect("a block")) * f64::EPSILON;
        let derived = (2.0 * u / (1.0 - 2.0 * u)) * (2.0 + largest);
        assert!(
            (beta - derived).abs() <= 4.0 * f64::EPSILON * derived,
            "β = {beta:e}, derived {derived:e}"
        );
        let estimate = factor.smallest_singular_value_estimate();
        let name = format!("blocks {multiples:?}: σ = {sigma:e}, β = {beta:e}, σ̂ = {estimate:e}");
        assert!(estimate >= sigma * (1.0 - 1e-9), "{name}: σ̂ below σ_min");
        assert!(
            estimate <= 1.05 * sigma,
            "{name}: σ̂ / σ_min = {}",
            estimate / sigma
        );
        assert!(
            (estimate / sigma - measured).abs() <= 5e-10,
            "{name}: σ̂ / σ_min = {:.9}, recorded {measured}",
            estimate / sigma
        );
        let problem = manufactured_problem(name.clone(), matrix);
        let verdict = assess(&Lu::Natural, &problem).verdict;
        if sigma <= beta {
            assert_eq!(verdict, Verdict::HonestRefusal, "{name}");
        }
        if sigma > 3.0 * beta {
            assert_eq!(verdict, Verdict::VerifiedAnswer, "{name}");
        }
        // Between β and 3β the test may go either way; the band is 2β.
        if sigma > beta && sigma <= 3.0 * beta {
            let refused = verdict == Verdict::HonestRefusal;
            assert_eq!(refused, estimate <= LU_SINGULARITY_BAND * beta, "{name}");
            // The decided band, written out so that a changed constant fails: with the measured
            // bound σ̂ ≤ 1.05 σ, `1.05 σ ≤ 2β` is refused, and `σ > 2β` is accepted as σ̂ ≥ σ.
            // Blocks [6, 1000] (σ ≈ 1.5β) and [10, 1000] (σ ≈ 2.5β) fall on either side.
            if 1.05 * sigma <= 2.0 * beta {
                assert_eq!(verdict, Verdict::HonestRefusal, "{name}");
            }
            if sigma > 2.0 * beta {
                assert_eq!(verdict, Verdict::VerifiedAnswer, "{name}");
            }
        }
    }
}

/// Solver-level agreement with the simplicial LDLᵀ on the symmetric positive definite
/// must-solve problems with a known `‖A⁻¹‖∞`, by the bound of `tests/ldlt.rs`.
#[test]
fn the_lu_agrees_with_the_simplicial_ldlt() {
    let mut compared = 0;
    for problem in must_solve() {
        let Some(inverse_norm) = problem.exact.as_ref().and_then(|e| e.inverse_norm_inf) else {
            continue;
        };
        let ldlt = assess(&Ldlt::ApproximateMinimumDegree, &problem);
        if ldlt.verdict != Verdict::VerifiedAnswer {
            continue;
        }
        let lu = assess(&Lu::ApproximateMinimumDegree, &problem);
        let a = &problem.matrix;
        let bound_of = |x: &[f64]| {
            let residual = a.residual(x, &problem.rhs);
            let rounding = a.residual_rounding_bounds(x, &problem.rhs);
            residual
                .iter()
                .zip(&rounding)
                .fold(0.0_f64, |bound, (r, e)| bound.max(r.abs() + e))
        };
        let bound = inverse_norm
            * (bound_of(&lu.run.x) + bound_of(&ldlt.run.x))
            * (1.0 + 4.0 * f64::EPSILON);
        let difference: Vec<f64> = lu
            .run
            .x
            .iter()
            .zip(&ldlt.run.x)
            .map(|(a, b)| a - b)
            .collect();
        let difference = vector_norm_inf(&difference);
        assert!(
            difference <= bound,
            "{}: {difference:e} > {bound:e}",
            problem.name
        );
        compared += 1;
    }
    assert!(compared >= 15, "only {compared} compared");
}

/// Golden C11 digests in the approximate minimum degree order, measured natively on the change
/// that adds this file; the WASI run must give the same. A change that moves them records the
/// new values and the reason in docs/conformance.md.
#[test]
fn run_digests_match_the_golden_values() {
    let problems = must_solve();
    for (name, golden) in [
        (
            "G6 3D k=4 s=10",
            "d7cd75fa7a3638abf81abe840e303103fac5c6453566e8dd65fb8a466dc6fc99",
        ),
        (
            "G11 pinned m=20 gamma=5",
            "cbf76440f7243abd9449affd1d6ddfe840111ddb2062a80026e5da0a61a4bf0d",
        ),
        (
            "G5 KKT k=3",
            "f6e28d79010093af87b544006d5c3b201733b1c2c6ba41fa1500607da61513aa",
        ),
    ] {
        let problem = problems
            .iter()
            .find(|problem| problem.name == name)
            .unwrap_or_else(|| panic!("{name} is a must-solve problem"));
        let first = assess(&Lu::ApproximateMinimumDegree, problem);
        let second = assess(&Lu::ApproximateMinimumDegree, problem);
        assert_eq!(first.digest, second.digest, "{name}: two runs differ");
        assert_eq!(first.digest, golden, "{name}");
    }
}
