//! G1 (Kuhn split) and G3 (alternating five-tet split): the Dirichlet Laplacian of the unit cube,
//! its structure, its reference stencil, its spectrum, the FE patch test and the must-solve runs
//! of the Jacobi-preconditioned conjugate gradient (docs/conformance.md, sections 2a and 3).
//!
//! CI tier: k ≤ 16, built once per size and shared between the tests. The tests marked
//! `#[ignore = "local tier: ..."]` repeat the checks at larger k; run them with
//! `cargo test --release -p caekit-conformance --test cube -- --ignored`.

use std::f64::consts::PI;
use std::sync::OnceLock;

use caekit_conformance::criteria::Criterion;
use caekit_conformance::digest::RunDigest;
use caekit_conformance::generate::cube::{
    CubeFamily, CubeLaplacian, EIGENVALUE_SLACK, dirichlet_laplacian,
};
use caekit_conformance::generate::mesh::{CubeSplit, laplacian_triplets, unit_cube};
use caekit_conformance::harness::{Assessment, JacobiPcg, Problem, Verdict, assess};
use caekit_conformance::matrix::SparseMatrix;
use caekit_numerics::{StopReason, norm};

const FAMILIES: [CubeFamily; 2] = [CubeFamily::Kuhn, CubeFamily::FiveAlternating];

/// The largest k of the CI tier (docs/conformance.md, section 2a).
const CI_DIVISIONS: usize = 16;

/// The CI-tier matrix of `family` at `divisions`, built once per test binary.
fn laplacian(family: CubeFamily, divisions: usize) -> &'static CubeLaplacian {
    static CACHE: [[OnceLock<CubeLaplacian>; CI_DIVISIONS + 1]; 2] =
        [const { [const { OnceLock::new() }; CI_DIVISIONS + 1] }; 2];
    let slot = match family {
        CubeFamily::Kuhn => 0,
        CubeFamily::FiveAlternating => 1,
    };
    CACHE[slot][divisions].get_or_init(|| build(family, divisions))
}

/// The sizes the CI tier builds for the structure and stencil tests: Kuhn k = 2..=12 and 16,
/// five-tet k = 2..=8 and 16. Kuhn k = 13..=15 would cost twice the k = 16 assembly, so they are
/// in the local tier; five-tet needs fewer sizes because its counts are checked against the same
/// derivation.
fn ci_sizes(family: CubeFamily) -> impl Iterator<Item = usize> {
    let last = match family {
        CubeFamily::Kuhn => 12,
        CubeFamily::FiveAlternating => 8,
    };
    (2..=last).chain([CI_DIVISIONS])
}

fn build(family: CubeFamily, divisions: usize) -> CubeLaplacian {
    dirichlet_laplacian(family, divisions).expect("test sizes lie in the accepted range")
}

fn check_structure(laplacian: &CubeLaplacian) {
    let (family, k) = (laplacian.family, laplacian.divisions);
    let name = laplacian.name();
    let a = &laplacian.matrix;
    assert_eq!(a.size(), (k - 1).pow(3), "{name}: n = (k-1)^3");
    assert_eq!(
        Some(a.structural_entries()),
        family.structural_entries(k),
        "{name}: stored entries"
    );
    assert_eq!(
        Some(a.zero_entries()),
        family.zero_entries(k),
        "{name}: stored entries that are exactly 0.0"
    );
    assert!(a.is_symmetric(), "{name}: not exactly symmetric");
}

// Test 1. The pattern sizes of `CubeFamily::structural_entries` and `zero_entries` are derived in
// their rustdoc; the matrices must store exactly that many entries, and exactly that many 0.0.
#[test]
fn pattern_sizes_match_the_derived_formulas() {
    for family in FAMILIES {
        for k in ci_sizes(family) {
            check_structure(laplacian(family, k));
        }
    }
    // The figures of docs/conformance.md, section 2a, for the sizes that the CI tier builds.
    assert_eq!(
        laplacian(CubeFamily::Kuhn, 8).matrix.structural_entries(),
        4051
    );
    assert_eq!(
        laplacian(CubeFamily::Kuhn, 16).matrix.structural_entries(),
        45403
    );
    assert_eq!(
        laplacian(CubeFamily::FiveAlternating, 8)
            .matrix
            .structural_entries(),
        3619
    );
    assert_eq!(
        laplacian(CubeFamily::FiveAlternating, 16)
            .matrix
            .structural_entries(),
        39915
    );
}

#[test]
fn the_formulas_hold_for_every_size_up_to_the_ci_tier() {
    // The closed forms of docs/conformance.md for G1 and the five-tet count, which drops the
    // 2 (m-1)^3 body-diagonal entries; checked as integers against the generator's formulas.
    for k in 2..=CI_DIVISIONS {
        let m = k - 1;
        let kuhn = m.pow(3) + 2 * (3 * m * m * (m - 1) + 3 * m * (m - 1).pow(2) + (m - 1).pow(3));
        assert_eq!(CubeFamily::Kuhn.structural_entries(k), Some(kuhn), "k={k}");
        assert_eq!(
            CubeFamily::FiveAlternating.structural_entries(k),
            Some(kuhn - 2 * (m - 1).pow(3)),
            "k={k}"
        );
        assert_eq!(
            CubeFamily::Kuhn.zero_entries(k),
            Some(2 * (3 * m * (m - 1).pow(2) + (m - 1).pow(3))),
            "k={k}"
        );
    }
    for family in FAMILIES {
        assert_eq!(family.structural_entries(1), None);
        assert_eq!(family.structural_entries(65), None);
        assert!(dirichlet_laplacian(family, 1).is_none());
        assert!(dirichlet_laplacian(family, 65).is_none());
    }
}

#[test]
fn a_non_alternating_five_tet_split_is_rejected() {
    // Neighbouring subcubes then split their shared face along different diagonals.
    let mesh = unit_cube(2, CubeSplit::FiveUniform);
    let error = laplacian_triplets(&mesh).expect_err("a non-conforming mesh must be rejected");
    assert!(!error.to_string().is_empty());
}

/// Bound on `|A_ij − S_ij|` for every position of the assembled matrix A and the rounded
/// stencil S of [`CubeLaplacian::stencil`], in the unit of the entries.
///
/// An element stiffness `V ∇φᵢ·∇φⱼ` is homogeneous of degree one in the vertex positions, and
/// the positions fl(i/k) carry an absolute rounding error of at most u = ε/2 whatever k is. To
/// first order, an entry of size about h is then off by about u (h · u/h), so the deviation
/// does not grow with k; the further roundings of the gradients, the products and the sum over
/// at most 32 elements (24 around a Kuhn vertex, 32 around an odd five-tet vertex) add a few
/// units of ε. Measured for k = 2..=16 of both families, by this test at the sizes of
/// [`ci_sizes`] and by [`local_pattern_sizes_up_to_sixteen`] at the others: at most 4ε, reached
/// at k = 2 (two units in the last place of the diagonal 3.0), and at most 3ε for k ≥ 3. 16ε
/// leaves a factor of four.
const STENCIL_DEVIATION: f64 = 16.0 * f64::EPSILON;

fn max_stencil_deviation(laplacian: &CubeLaplacian) -> f64 {
    let a = &laplacian.matrix;
    let s = laplacian.stencil();
    a.entries()
        .map(|(i, j, value)| (value - s.get(i, j)).abs())
        .chain(s.entries().map(|(i, j, value)| (value - a.get(i, j)).abs()))
        .fold(0.0, f64::max)
}

// Test 2. G1 is h times the 7-point stencil and G3 the five-tet stencil derived in the rustdoc
// of `CubeLaplacian::stencil`, up to the rounding of the assembly.
#[test]
fn the_matrices_equal_the_derived_stencils() {
    for family in FAMILIES {
        for k in ci_sizes(family) {
            let laplacian = laplacian(family, k);
            let deviation = max_stencil_deviation(laplacian);
            assert!(
                deviation <= STENCIL_DEVIATION,
                "{}: max |A - S| = {deviation:e} = {} eps",
                laplacian.name(),
                deviation / f64::EPSILON
            );
            // A row stores at most 19 positions (15 for Kuhn: the diagonal, 6 axis, 6 face and 2
            // body diagonals; 19 for an odd five-tet vertex: the diagonal, 6 axis and 12 face
            // diagonals), so the row sum bound is at most 19 entry bounds times 1 + 32ε, plus the
            // rounding of the stencil itself; 20 entry bounds cover the factor.
            let row_bound = laplacian
                .stencil_deviation_bound()
                .expect("assembled values are finite");
            assert!(
                row_bound <= 20.0 * STENCIL_DEVIATION + laplacian.stencil_rounding_bound(),
                "{}: ||A - S||_inf bound {row_bound:e}",
                laplacian.name()
            );
        }
    }
    // The 7-point values themselves, at a vertex away from the boundary.
    let kuhn = laplacian(CubeFamily::Kuhn, 8);
    let h = kuhn.spacing();
    let s = kuhn.stencil();
    let m = 7;
    let centre = (3 * m + 3) * m + 3;
    assert_eq!(s.get(centre, centre), 6.0 * h);
    for neighbour in [centre - 1, centre + 1, centre - m, centre + m] {
        assert_eq!(s.get(centre, neighbour), -h);
    }
    assert_eq!(s.row(centre).0.len(), 7);
}

/// The sine mode `Π_d sin(j_d i_d π / k)` on the interior lattice, unknowns ordered as
/// [`CubeLaplacian::interior`].
fn sine_mode(k: usize, j: [usize; 3]) -> Vec<f64> {
    let factor = |d: usize, i: usize| ((j[d] * i) as f64 * PI / k as f64).sin();
    let mut mode = Vec::with_capacity((k - 1).pow(3));
    for x in 1..k {
        for y in 1..k {
            for z in 1..k {
                mode.push(factor(0, x) * factor(1, y) * factor(2, z));
            }
        }
    }
    mode
}

/// `h Σ_d (2 − 2 cos(j_d π / k)) = 4 h Σ_d sin²(j_d π / 2k)`, the eigenvalue of the mode j of h
/// times the 7-point Laplacian.
fn mode_eigenvalue(k: usize, j: [usize; 3]) -> f64 {
    let h = 1.0 / k as f64;
    j.iter()
        .map(|&jd| {
            let s = (jd as f64 * PI / (2.0 * k as f64)).sin();
            4.0 * h * s * s
        })
        .sum()
}

/// `‖A v − λ v‖₂ / ‖v‖₂` for the mode j.
fn relative_eigen_residual(a: &SparseMatrix, k: usize, j: [usize; 3]) -> (f64, f64) {
    let v = sine_mode(k, j);
    let lambda = mode_eigenvalue(k, j);
    let av = a.multiply(&v);
    let residual: Vec<f64> = av.iter().zip(&v).map(|(av, v)| av - lambda * v).collect();
    (norm(&residual) / norm(&v), lambda)
}

/// Allowed `‖A v − λ v‖₂ / ‖v‖₂` for a computed sine mode of the Kuhn matrix A.
///
/// With S the exact stencil, `A v − λ v = (A − S) v + (S v − λ v)`, and the second term vanishes
/// for the exact mode. The first is bounded by `‖A − S‖₂ ≤ ‖A − S‖∞` (symmetric difference),
/// which [`CubeLaplacian::stencil_deviation_bound`] bounds. The computed mode and eigenvalue
/// differ from the exact ones by the precision of `sin`, at most [`EIGENVALUE_SLACK`] relative,
/// which moves `S v − λ v` by at most `2 ‖S‖₂ EIGENVALUE_SLACK ≤ 24 h EIGENVALUE_SLACK`. The
/// product and the subtraction round by at most `(2 · 7 + 2) ε` relative to `‖S‖ ≤ 12 h`.
fn eigen_residual_limit(laplacian: &CubeLaplacian) -> f64 {
    let h = laplacian.spacing();
    laplacian
        .stencil_deviation_bound()
        .expect("assembled values are finite")
        + 24.0 * h * EIGENVALUE_SLACK
        + 16.0 * f64::EPSILON * 12.0 * h
}

// Test 3. The spectrum of G1: every sine mode is an eigenvector of A up to the deviation from
// the stencil, and kappa_2 = cot^2(pi / 2k).
#[test]
fn the_kuhn_matrix_has_the_sine_spectrum() {
    // At k = 4 and 8 every one of the n mutually orthogonal modes is checked, so the whole
    // spectrum of A is accounted for; at k = 16 the extreme modes and a mixed one.
    for k in [4, 8] {
        let laplacian = laplacian(CubeFamily::Kuhn, k);
        let limit = eigen_residual_limit(laplacian);
        let mut worst = 0.0_f64;
        for j1 in 1..k {
            for j2 in 1..k {
                for j3 in 1..k {
                    let (residual, _) = relative_eigen_residual(&laplacian.matrix, k, [j1, j2, j3]);
                    worst = worst.max(residual);
                }
            }
        }
        assert!(
            worst <= limit,
            "k={k}: max ||Av - lambda v|| / ||v|| = {worst:e} > {limit:e}"
        );
    }
    let k = CI_DIVISIONS;
    let laplacian = laplacian(CubeFamily::Kuhn, k);
    let limit = eigen_residual_limit(laplacian);
    for j in [
        [1, 1, 1],
        [k - 1, k - 1, k - 1],
        [1, 2, 3],
        [k - 1, 1, k / 2],
    ] {
        let (residual, lambda) = relative_eigen_residual(&laplacian.matrix, k, j);
        assert!(
            residual <= limit,
            "k={k}, j={j:?}: ||Av - lambda v|| / ||v|| = {residual:e} > {limit:e} \
             (lambda = {lambda:e})"
        );
    }
}

#[test]
fn the_kuhn_condition_number_is_cot_squared() {
    // The modes [1; 3] and [k − 1; 3] are eigenpairs of A at every CI size, up to the residual
    // limit, so the ratio of their eigenvalues below belongs to A and not only to the closed
    // form. They are A's extreme eigenvalues: the stencil test puts ‖A − S‖∞ below 3e-15, and by
    // Weyl's inequality every eigenvalue of A lies within that of the sine spectrum of S, whose
    // extremes these two modes are.
    for k in ci_sizes(CubeFamily::Kuhn) {
        let laplacian = laplacian(CubeFamily::Kuhn, k);
        let limit = eigen_residual_limit(laplacian);
        for j in [[1; 3], [k - 1; 3]] {
            let (residual, lambda) = relative_eigen_residual(&laplacian.matrix, k, j);
            assert!(
                residual <= limit,
                "k={k}, j={j:?}: ||Av - lambda v|| / ||v|| = {residual:e} > {limit:e} \
                 (lambda = {lambda:e})"
            );
        }
    }
    // The closed form itself: lambda_max / lambda_min = (2 + 2 cos(pi/k)) / (2 - 2 cos(pi/k)) =
    // cot^2(pi / 2k), compared with the cotangent evaluated independently; the tolerance is that
    // of `sin` and `tan` (EIGENVALUE_SLACK). This loop checks the trigonometric identity only;
    // the loop above ties it to A at the CI sizes, and the local tier at k = 13..=15.
    for k in 2..=CI_DIVISIONS {
        let ratio = mode_eigenvalue(k, [k - 1; 3]) / mode_eigenvalue(k, [1; 3]);
        let cot_squared = 1.0 / (PI / (2.0 * k as f64)).tan().powi(2);
        let difference = (ratio - cot_squared).abs() / cot_squared;
        assert!(
            difference <= EIGENVALUE_SLACK,
            "k={k}: lambda ratio {ratio} against cot^2 {cot_squared}, relative {difference:e}"
        );
    }
    // The rigorous lower bound of lambda_min(A) stays below the eigenvalue of the slowest mode,
    // which the spectrum test shows is an eigenvalue of A up to its residual limit. It lies below
    // by EIGENVALUE_SLACK (1e-12 relative) plus ||A - S||_inf / lambda_min, which is below 1e-13
    // for k <= 16 (||A - S||_inf < 3e-15 by the stencil test, lambda_min > 7e-3); 1e-11 shows
    // that the bound is not loose.
    for k in [4, 8, CI_DIVISIONS] {
        let laplacian = laplacian(CubeFamily::Kuhn, k);
        let bound = laplacian
            .lambda_min_lower_bound()
            .expect("the Kuhn matrix is symmetric positive definite");
        let lambda = mode_eigenvalue(k, [1; 3]);
        assert!(
            bound <= lambda && lambda - bound <= 1.0e-11 * lambda,
            "k={k}: bound {bound:e} against lambda_min {lambda:e}"
        );
    }
}

/// A rigorous lower bound of the Rayleigh quotient `vᵀ A v / vᵀ v` of the computed vector v.
///
/// `vᵀ A v` is summed as the dot product of v with the computed `A v`. The product is off by at
/// most the bounds `rᵢ` of `SparseMatrix::residual_rounding_bounds` per row, which moves the dot
/// product by `Σ |vᵢ| rᵢ`, and the dot product of n terms rounds by at most
/// `γₙ Σ |vᵢ| |(A v)ᵢ|`, which `(n + 1) ε Σ |vᵢ| (|A| |v|)ᵢ` covers. `vᵀ v` is a sum of n positive
/// terms, so it is at most its computed value times `1 + n ε`. The final subtraction, product
/// and quotient round by at most 3u, which the factor `1 − 4ε` covers.
fn rayleigh_quotient_lower(a: &SparseMatrix, v: &[f64]) -> f64 {
    let n = v.len() as f64;
    let av = a.multiply(v);
    let rounding = a.residual_rounding_bounds(v, &vec![0.0; v.len()]);
    let magnitude = a.abs_multiply(&v.iter().map(|x| x.abs()).collect::<Vec<_>>());
    let quadratic: f64 = v.iter().zip(&av).map(|(v, av)| v * av).sum();
    let error: f64 = v
        .iter()
        .zip(rounding.iter().zip(&magnitude))
        .map(|(v, (r, m))| v.abs() * (r + (n + 1.0) * f64::EPSILON * m))
        .sum();
    let squares: f64 = v.iter().map(|x| x * x).sum();
    (quadratic - error) / (squares * (1.0 + n * f64::EPSILON)) * (1.0 - 4.0 * f64::EPSILON)
}

// The five-tet bound π²h³/5 of `CubeFamily::stencil_lambda_min_lower_bound` has no closed form
// to compare with, so it is checked against an upper bound of λ_min(A): the Rayleigh quotient of
// any nonzero v is at least λ_min(A), whatever the precision of the `sin` that forms v. The
// slowest sine mode gives the sharpest cheap one. Measured: the quotient is 13.5, 14.6 and 14.9
// times the bound at k = 4, 8 and 16 (0.418, 0.0564 and 0.00718 against π²h³/5 less the
// deviation), so a bound overstated by more than about 13.5 times fails here; a smaller
// overstatement would need a sharper estimate of λ_min.
#[test]
fn the_five_tet_lambda_min_bound_lies_below_a_rayleigh_quotient() {
    for k in [4, 8, CI_DIVISIONS] {
        let laplacian = laplacian(CubeFamily::FiveAlternating, k);
        let bound = laplacian
            .lambda_min_lower_bound()
            .expect("the five-tet matrix is symmetric positive definite");
        let quotient = rayleigh_quotient_lower(&laplacian.matrix, &sine_mode(k, [1; 3]));
        assert!(
            bound <= quotient,
            "k={k}: lower bound {bound:e} above the Rayleigh quotient {quotient:e}"
        );
    }
}

fn assert_verified(assessment: &Assessment, problem: &Problem) {
    assert_eq!(
        assessment.verdict,
        Verdict::VerifiedAnswer,
        "{}: stop reason {:?} after {} iterations, failed checks {:?}",
        problem.name,
        assessment.run.convergence.stop_reason,
        assessment.run.convergence.iterations,
        assessment.failures()
    );
}

/// Coefficients of the affine patch field `u = 1 + 2x − 3y + z/2`.
const PATCH: [f64; 4] = [1.0, 2.0, -3.0, 0.5];

/// Per interior row i, a bound of the computed consistency defect `(b − A u)ᵢ` of the patch
/// problem, which is `−Σⱼ Kᵢⱼ uⱼ` over the whole Neumann row and exactly zero for the exact
/// stiffness of the mesh (rustdoc of `CubeLaplacian::patch_problem`). Three sources remain:
///
/// - each Kᵢⱼ is off the exact element sum by at most [`STENCIL_DEVIATION`], measured on the
///   interior entries and applied to the boundary columns, which the same elements form in the
///   same way: `Σⱼ STENCIL_DEVIATION |uⱼ|`;
/// - each uⱼ = c₀ + c₁x + c₂y + c₃z is formed by three products and three sums, a relative
///   error of at most 6u = 3ε of `|c₀| + |c₁x| + |c₂y| + |c₃z|`; 4ε is used: `Σⱼ |Kᵢⱼ| 4ε (…)`;
/// - b sums the boundary columns and A u the interior ones, then they are subtracted: with r
///   the stored entries of the row, at most `(r + 1) u (Σⱼ |Kᵢⱼ uⱼ|)` to first order;
///   `(2r + 1) ε` is used, as in `SparseMatrix::residual_rounding_bounds`.
fn patch_defect_limits(laplacian: &CubeLaplacian) -> Vec<f64> {
    let vertices = &laplacian.mesh.vertices_m;
    let neumann = SparseMatrix::from_triplets(vertices.len(), laplacian.neumann.iter().copied())
        .expect("laplacian_triplets lie inside the mesh");
    let [c0, c1, c2, c3] = PATCH;
    let field = |[x, y, z]: [f64; 3]| c0 + c1 * x + c2 * y + c3 * z;
    let size = |[x, y, z]: [f64; 3]| c0.abs() + (c1 * x).abs() + (c2 * y).abs() + (c3 * z).abs();
    let epsilon = f64::EPSILON;
    laplacian
        .interior
        .iter()
        .map(|&vertex| {
            let (columns, values) = neumann.row(vertex);
            let entries = columns.len() as f64;
            columns
                .iter()
                .zip(values)
                .map(|(&column, &k)| {
                    let point = vertices[column];
                    let u = field(point);
                    STENCIL_DEVIATION * u.abs()
                        + k.abs() * 4.0 * epsilon * size(point)
                        + (2.0 * entries + 1.0) * epsilon * (k * u).abs()
                })
                .sum::<f64>()
        })
        .collect()
}

// Test 4. The FE patch test: an affine field prescribed on the boundary is reproduced in the
// interior, up to a bound derived from the residuals and the smallest eigenvalue.
#[test]
fn the_affine_patch_field_is_reproduced() {
    for family in FAMILIES {
        for k in [4, 8, CI_DIVISIONS] {
            let laplacian = laplacian(family, k);
            let problem = laplacian.patch_problem(PATCH);
            let assessment = assess(&JacobiPcg::default(), &problem);
            assert_verified(&assessment, &problem);
            let a = &problem.matrix;
            let b = &problem.rhs;
            let x = &assessment.run.x;
            let u = &problem.exact.as_ref().expect("patch field").x;
            // x − u = A⁻¹ ((b − A u) − (b − A x)), so ‖x − u‖∞ ≤ ‖x − u‖₂ ≤
            // (‖b − A x‖₂ + ‖b − A u‖₂) / λ_min(A). Each exact residual is at most its computed
            // 2-norm plus that of the rounding bounds of `residual_rounding_bounds`; the
            // factor 1 + 2nε covers the rounding of the norms, as in C12.
            let n = a.size() as f64;
            let exact_residual = |v: &[f64]| {
                (norm(&a.residual(v, b)) + norm(&a.residual_rounding_bounds(v, b)))
                    * (1.0 + 2.0 * n * f64::EPSILON)
            };
            let defect = a.residual(u, b);
            let limits = patch_defect_limits(laplacian);
            for (row, (defect, limit)) in defect.iter().zip(&limits).enumerate() {
                assert!(
                    defect.abs() <= *limit,
                    "{}: row {row}: (b - A u) = {defect:e} above the rounding limit {limit:e}",
                    problem.name
                );
            }
            let defect = norm(&defect);
            let lambda = laplacian
                .lambda_min_lower_bound()
                .expect("the cube Laplacians are symmetric positive definite");
            let bound = (exact_residual(x) + exact_residual(u)) / lambda;
            let error = x
                .iter()
                .zip(u)
                .map(|(x, u)| (x - u).abs())
                .fold(0.0, f64::max);
            assert!(
                error <= bound,
                "{}: max |x - u| = {error:e} > bound {bound:e} (||b - Au|| = {defect:e})",
                problem.name
            );
        }
    }
}

/// The measured iteration count and the golden C11 digests of one must-solve run of
/// [`manufactured_runs_are_verified`].
struct Golden {
    family: CubeFamily,
    divisions: usize,
    /// Iterations of the conjugate gradient, measured.
    iterations: usize,
    /// [`problem_digest`] of the generated matrix and right-hand side.
    problem: &'static str,
    /// [`solution_digest`] of the returned solution.
    solution: &'static str,
    /// `Assessment::digest`: the solution and the whole convergence record
    /// (`caekit_conformance::digest::run_digest`).
    run: &'static str,
}

/// Golden values of the must-solve runs, computed natively (x86_64 Linux, glibc 2.39,
/// rustc 1.97.0, debug and release alike).
///
/// The problems are generated with `+`, `−`, `×` and `÷` from the lattice coordinates i/k, and
/// for k a power of two those coordinates and the element geometry are exact, so the problem and
/// solution digests must be bitwise equal on every platform; they are confirmed under WASI
/// (wasm32-wasip1, debug, Node.js 22). The run digest also covers the residual norms of the
/// convergence record, which `caekit_numerics::norm` forms with correctly rounded operations
/// only, so it must be bitwise equal there too ([`run_digests_match_the_golden_values`]).
/// A value may change only with a stated reason, such as a deliberate change of the solver's
/// arithmetic or of the generator.
const GOLDEN: [Golden; 6] = [
    Golden {
        family: CubeFamily::Kuhn,
        divisions: 4,
        iterations: 7,
        problem: "38798a27120981cc8f132db6d48974b70212055e34a1b1ea837f668212c0ce71",
        solution: "6a061eedce635ae9abecedb59247d7edbc37f76adbe64b10bd336d35a186dee2",
        run: "f7b177a44426e3d617bbb293998ec082615c59f6868265685163a02600574cf1",
    },
    Golden {
        family: CubeFamily::Kuhn,
        divisions: 8,
        iterations: 32,
        problem: "1f3bf9cb73e0088a832d0208383b233225e954a21d5230697749df9d56afe588",
        solution: "8c323b35f91496e62acf2715cb282fc9a20e8ed5c97b1b3005d4e067754b2aae",
        run: "7bd032b0553a04d166021db2928344b2e055c74dbc137dc7cd1aa90f3c51826a",
    },
    Golden {
        family: CubeFamily::Kuhn,
        divisions: 16,
        iterations: 57,
        problem: "3c7e50ae917031b918199ea4d95d78479a6ebe906e8b9f121d1b04adad26ec3f",
        solution: "642ab141ed3dc9a7e21d724d28480fb12eb7ebc896c29c39736d85b9b6ed80fc",
        run: "4bd3afbe74cf22a9a79c9a6d3c29635d53d11b27bc445fe579ffbca8d8c67588",
    },
    Golden {
        family: CubeFamily::FiveAlternating,
        divisions: 4,
        iterations: 10,
        problem: "722fb56212d3944e1bf72789b5837f8dd791da0277e3a2adf392349824ea3f5c",
        solution: "013f1760acacbd6450ad970a235559606454067ca282de10f22b885e2cfa7e3f",
        run: "75614e526f029ed0fed9b1d95a240889ec13cd06267ae3ac0765b36fb59ab5c2",
    },
    Golden {
        family: CubeFamily::FiveAlternating,
        divisions: 8,
        iterations: 27,
        problem: "f8abffc044420cf52f418c2948d76fbf621aca9e16ce799ea09ea2cde5c9eb49",
        solution: "436e0329ac08902d6eb40d25011180ede8dc3940eb9e4065e07e68d9ac32d42d",
        run: "87b7d094437910fba3fece791812c7b4ec77341ce3d3843d6e69a670ef218104",
    },
    Golden {
        family: CubeFamily::FiveAlternating,
        divisions: 16,
        iterations: 50,
        problem: "8cbd22bcd825831b7638d0d2b0666156ad7e2a9a77b28f1099789a256518f874",
        solution: "917df36c89b7c6643193988cbc8f2a1a59110eb81b571aaa5fb1d4c9db782c85",
        run: "32c0554a1e35974bcfc3d4b4f05d3db4654bd89d7a04c310757fbacecc7d419a",
    },
];

/// SHA-256 of a problem: the size, every stored entry as row, column and value bits in row
/// order, then the right-hand side.
fn problem_digest(problem: &Problem) -> String {
    let mut digest = RunDigest::new("caekit-conformance/cube/problem/v1");
    let a = &problem.matrix;
    digest.count(a.size()).count(a.structural_entries());
    for (row, column, value) in a.entries() {
        digest.count(row).count(column).value(value);
    }
    digest.values(&problem.rhs);
    digest.finish()
}

/// SHA-256 of the bits of a solution vector.
fn solution_digest(x: &[f64]) -> String {
    let mut digest = RunDigest::new("caekit-conformance/cube/solution/v1");
    digest.values(x);
    digest.finish()
}

fn check_manufactured(laplacian: &CubeLaplacian) -> Assessment {
    let problem = laplacian.manufactured_problem();
    let exact = problem.exact.as_ref().expect("manufactured solution");
    assert!(
        exact.x.iter().all(|x| x.fract() == 0.0 && x.abs() <= 5.0),
        "x* is integer-valued"
    );
    assert!(
        exact.inverse_norm_inf.is_some(),
        "{}: no bound of ||A^-1||_inf",
        problem.name
    );
    let assessment = assess(&JacobiPcg::default(), &problem);
    assert_verified(&assessment, &problem);
    let bound = assessment
        .checks
        .iter()
        .find(|check| check.criterion == Criterion::ForwardErrorBound)
        .expect("the forward error bound applies when ||A^-1||_inf is known");
    assert!(
        bound.holds,
        "{}: ||x - x*||_inf = {:e} above {:e}",
        problem.name, bound.value, bound.limit
    );
    assessment
}

// Test 5. The must-solve set of the conjugate gradient: verified answers with the forward error
// bound, the measured iteration counts, and bitwise-reproducible problems and solutions (C11).
#[test]
fn manufactured_runs_are_verified() {
    for golden in &GOLDEN {
        let laplacian = laplacian(golden.family, golden.divisions);
        let name = laplacian.name();
        let first = check_manufactured(laplacian);
        assert_eq!(
            first.run.convergence.stop_reason,
            StopReason::Converged,
            "{name}"
        );
        // Measured iteration counts; they change only together with the digests.
        assert_eq!(
            first.run.convergence.iterations, golden.iterations,
            "{name}: iterations"
        );
        let problem = laplacian.manufactured_problem();
        let second = assess(&JacobiPcg::default(), &problem);
        assert_eq!(first.digest, second.digest, "{name}: two runs differ");
        assert_eq!(
            problem_digest(&problem),
            golden.problem,
            "{name}: golden problem digest"
        );
        assert_eq!(
            solution_digest(&first.run.x),
            golden.solution,
            "{name}: golden solution digest"
        );
    }
}

// C11 in full: the digest of the solution and the whole convergence record, bitwise equal
// natively and under WASI.
#[test]
fn run_digests_match_the_golden_values() {
    for golden in &GOLDEN {
        let laplacian = laplacian(golden.family, golden.divisions);
        let assessment = assess(&JacobiPcg::default(), &laplacian.manufactured_problem());
        assert_eq!(
            assessment.digest,
            golden.run,
            "{}: golden C11 run digest",
            laplacian.name()
        );
    }
}

// Test 6. The local tier: the same checks at larger k, built in release in a few seconds each.
fn local_tier(family: CubeFamily, k: usize, iterations: usize, entries: Option<usize>) {
    let laplacian = build(family, k);
    check_structure(&laplacian);
    if let Some(entries) = entries {
        // The figure of docs/conformance.md, section 2a.
        assert_eq!(laplacian.matrix.structural_entries(), entries);
    }
    let deviation = max_stencil_deviation(&laplacian);
    assert!(
        deviation <= STENCIL_DEVIATION,
        "{}: max |A - S| = {} eps",
        laplacian.name(),
        deviation / f64::EPSILON
    );
    let assessment = check_manufactured(&laplacian);
    assert_eq!(
        assessment.run.convergence.iterations,
        iterations,
        "{}: iterations",
        laplacian.name()
    );
}

#[test]
#[ignore = "local tier: the sizes up to k = 16 that ci_sizes leaves out"]
fn local_pattern_sizes_up_to_sixteen() {
    for family in FAMILIES {
        let ci: Vec<usize> = ci_sizes(family).collect();
        for k in (2..CI_DIVISIONS).filter(|k| !ci.contains(k)) {
            let laplacian = build(family, k);
            check_structure(&laplacian);
            let deviation = max_stencil_deviation(&laplacian);
            assert!(
                deviation <= STENCIL_DEVIATION,
                "{}: max |A - S| = {} eps",
                laplacian.name(),
                deviation / f64::EPSILON
            );
            if family == CubeFamily::Kuhn {
                // The extreme eigenpairs of `the_kuhn_condition_number_is_cot_squared`.
                let limit = eigen_residual_limit(&laplacian);
                for j in [[1; 3], [k - 1; 3]] {
                    let (residual, _) = relative_eigen_residual(&laplacian.matrix, k, j);
                    assert!(
                        residual <= limit,
                        "k={k}, j={j:?}: {residual:e} > {limit:e}"
                    );
                }
            }
        }
    }
}

#[test]
#[ignore = "local tier: G1 and G3 at k = 24"]
fn local_k24() {
    local_tier(CubeFamily::Kuhn, 24, 88, None);
    local_tier(CubeFamily::FiveAlternating, 24, 80, None);
}

#[test]
#[ignore = "local tier: G1 and G3 at k = 32"]
fn local_k32() {
    local_tier(CubeFamily::Kuhn, 32, 75, Some(424171));
    local_tier(CubeFamily::FiveAlternating, 32, 70, None);
}

#[test]
#[ignore = "local tier: G1 and G3 at k = 40, the bench size"]
fn local_k40() {
    local_tier(CubeFamily::Kuhn, 40, 79, None);
    local_tier(CubeFamily::FiveAlternating, 40, 71, Some(744003));
}
