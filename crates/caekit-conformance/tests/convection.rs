//! G6, the nonsymmetric family of docs/conformance.md: the 1D Galerkin convection–diffusion rows
//! against their exact discrete solution `a + b rⁱ`, the 3D Kuhn-cube system against its
//! skew-symmetric convection part and an affine field, and the Jacobi-preconditioned conjugate
//! gradient on both, which must refuse honestly or return an answer the harness verifies.
//!
//! The CI tests take well under a second natively in debug. The ignored test
//! [`symmetry_ratio_table`] prints the measured `‖A − Aᵀ‖_F / ‖A‖_F` table of the page; run it
//! with `cargo test -p caekit-conformance --test convection -- --ignored --nocapture`.

use caekit_conformance::criteria::Criterion;
use caekit_conformance::generate::convection::{
    CubeConvection, convection_diffusion_1d, convection_diffusion_cube, exact_ratio_solution,
    frobenius_norm, skew_norm, velocity_for_ratio,
};
use caekit_conformance::generate::cube::{CubeFamily, dirichlet_laplacian};
use caekit_conformance::harness::{ExactSolution, JacobiPcg, Problem, Verdict, assess};
use caekit_conformance::matrix::SparseMatrix;
use caekit_numerics::{StopReason, norm};

/// The ratios `r = p/q` checked in one dimension, with their signed cell Péclet numbers
/// `Pe = (p − q)/(p + q)`: 1/2 (r = 3), 1/4 (r = 5/3), 1/3 (r = 2), 2 (r = −3, oscillating),
/// 4 (r = −5/3), and −1/2 (r = 1/3, w < 0, boundary layer at x = 0).
const RATIOS: [(i64, i64); 6] = [(3, 1), (5, 3), (2, 1), (-3, 1), (-5, 3), (1, 3)];

/// Builds the 1D system whose exact discrete solution is [`exact_ratio_solution`] with
/// `α = β = 1`, and returns it with that solution rounded once to binary64 at every node.
fn ratio_system(
    cells: usize,
    diffusivity: f64,
    p: i64,
    q: i64,
) -> (SparseMatrix, Vec<f64>, Vec<f64>, f64) {
    let exact =
        exact_ratio_solution(cells, p, q, 1, 1).expect("|p|, q <= 5 and cells <= 54 fit in i128");
    let nodes: Vec<f64> = exact.iter().map(|&value| value as f64).collect();
    let velocity = velocity_for_ratio(cells, diffusivity, p, q).expect("valid ratio");
    let system = convection_diffusion_1d(cells, diffusivity, velocity, nodes[0], nodes[cells])
        .expect("valid 1D inputs");
    (system.matrix, system.rhs, nodes, velocity)
}

#[test]
fn one_dimensional_rows_hold_for_the_exact_discrete_solution() {
    for (p, q) in RATIOS {
        for cells in [2, 3, 10, 51] {
            for diffusivity in [1.0, 0.01] {
                let (matrix, rhs, nodes, velocity) = ratio_system(cells, diffusivity, p, q);
                let interior = &nodes[1..cells];
                let residual = matrix.residual(interior, &rhs);
                let rounding = matrix.residual_rounding_bounds(interior, &rhs);
                // `c` bounds every coefficient of a row, `−εN ∓ w/2` and `2εN`.
                let c = 2.0 * diffusivity * cells as f64 + velocity.abs() / 2.0;
                for i in 0..cells - 1 {
                    // The exact rows with the exact coefficients vanish on the exact integers
                    // Uⱼ (derivation in `exact_ratio_solution`). Against that, the generated row
                    // differs by: its coefficients, formed from ε, N, p and q with at most four
                    // roundings each (absolute error ≤ 3ε·c, see `velocity_for_ratio`); the
                    // nodes, each rounded once (≤ ε/2 relative, times a coefficient ≤ c); and the
                    // boundary product in b, rounded once (≤ ε/2·c·|u|). That is at most
                    // 4ε·c·Σ|uⱼ| over the three nodes of the row, on top of the rounding of the
                    // residual itself.
                    let row_nodes: f64 = nodes[i..i + 3].iter().map(|u| u.abs()).sum();
                    let limit = rounding[i] + 4.0 * f64::EPSILON * c * row_nodes;
                    assert!(
                        residual[i].abs() <= limit,
                        "p={p} q={q} N={cells} eps={diffusivity}: row {i} residual {:e} above {limit:e}",
                        residual[i]
                    );
                }
            }
        }
    }
}

#[test]
fn the_ratio_is_one_plus_pe_over_one_minus_pe() {
    for (p, q) in RATIOS {
        let cells = 10;
        let velocity = velocity_for_ratio(cells, 1.0, p, q).expect("valid ratio");
        let peclet = velocity / (2.0 * cells as f64);
        let ratio = (1.0 + peclet) / (1.0 - peclet);
        // Pe = (p − q)/(p + q) is formed with a handful of roundings, and r = (1 + Pe)/(1 − Pe)
        // amplifies them by at most 1/|1 − Pe| ≤ 2 for these ratios; 32ε covers both.
        let expected = p as f64 / q as f64;
        assert!(
            (ratio - expected).abs() <= 32.0 * f64::EPSILON * expected.abs(),
            "p={p} q={q}: r = {ratio} from Pe = {peclet}, expected {expected}"
        );
        // The page's form uses |w|: for w > 0 it is r itself, for w < 0 its reciprocal.
        let page_peclet = velocity.abs() / (2.0 * cells as f64);
        let page_ratio = (1.0 + page_peclet) / (1.0 - page_peclet);
        let oriented = if velocity > 0.0 { ratio } else { 1.0 / ratio };
        assert!(
            (page_ratio - oriented).abs() <= 32.0 * f64::EPSILON * oriented.abs(),
            "p={p} q={q}: page ratio {page_ratio} against {oriented}"
        );
    }
}

#[test]
fn the_exact_solution_overflows_where_stated() {
    // 5^54 ≈ 5.55e37 and 2·5^54 fit below i128::MAX ≈ 1.70e38; 5^55 ≈ 2.78e38 does not.
    assert!(exact_ratio_solution(54, 5, 5, 1, 1).is_some());
    assert!(exact_ratio_solution(54, -5, 3, 1, 1).is_some());
    assert!(exact_ratio_solution(55, -5, 3, 1, 1).is_none());
    assert!(exact_ratio_solution(10, 3, 0, 1, 1).is_none());
}

#[test]
fn invalid_generator_inputs_are_rejected() {
    assert!(convection_diffusion_1d(1, 1.0, 0.0, 0.0, 1.0).is_none());
    assert!(convection_diffusion_1d(10, 0.0, 1.0, 0.0, 1.0).is_none());
    assert!(convection_diffusion_1d(10, f64::NAN, 1.0, 0.0, 1.0).is_none());
    assert!(convection_diffusion_1d(10, 1.0, f64::INFINITY, 0.0, 1.0).is_none());
    assert!(convection_diffusion_1d(10, 1.0, 1.0, f64::NAN, 1.0).is_none());
    assert!(velocity_for_ratio(10, 1.0, -1, 1).is_none());
    assert!(velocity_for_ratio(10, 1.0, 0, 1).is_none());
    assert!(velocity_for_ratio(10, 1.0, 1, 0).is_none());
    // The extreme i64 inputs neither overflow nor give a value: |p| + q exceeds 2^53, where the
    // conversion of p ± q to binary64 would add a rounding the rustdoc does not count.
    assert!(velocity_for_ratio(10, 1.0, i64::MAX, 1).is_none());
    assert!(velocity_for_ratio(10, 1.0, i64::MIN, 1).is_none());
    assert!(velocity_for_ratio(10, 1.0, 1, i64::MAX).is_none());
    assert!(velocity_for_ratio(10, 1.0, (1 << 53) - 1, 1).is_some());
    assert!(velocity_for_ratio(10, 1.0, 1 << 53, 1).is_none());
    // On a 32-bit target no usize exceeds 2^53.
    if let Ok(cells) = usize::try_from((1_u64 << 53) + 1) {
        assert!(velocity_for_ratio(cells, 1.0, 3, 1).is_none());
    }
    assert!(convection_diffusion_cube(1, 1.0, [1.0; 3]).is_none());
    assert!(convection_diffusion_cube(65, 1.0, [1.0; 3]).is_none());
    assert!(convection_diffusion_cube(4, -1.0, [1.0; 3]).is_none());
    assert!(convection_diffusion_cube(4, 1.0, [f64::NAN, 0.0, 0.0]).is_none());
    // A single interior node gets both end values.
    let single = convection_diffusion_1d(2, 1.0, 2.0, 3.0, 5.0).expect("one unknown");
    assert_eq!(single.matrix.size(), 1);
    // b = (εN + w/2) u(0) + (εN − w/2) u(1) = 3·3 + 1·5.
    assert_eq!(single.rhs, vec![14.0]);
}

#[test]
fn one_dimensional_conjugate_gradient_refuses_at_the_iteration_limit() {
    // n = 50 unknowns, Pe = 1/2, u(0) = 0 and u(1) = 1.
    let cells = 51;
    let velocity = velocity_for_ratio(cells, 1.0, 3, 1).expect("valid ratio");
    let system = convection_diffusion_1d(cells, 1.0, velocity, 0.0, 1.0).expect("valid 1D inputs");
    assert!(!system.matrix.is_symmetric());
    let problem = Problem {
        singular_pivot: None,
        name: "G6 1D convection-diffusion n=50 Pe=1/2".to_owned(),
        matrix: system.matrix,
        rhs: system.rhs,
        exact: None,
    };
    let assessment = assess(&JacobiPcg::default(), &problem);
    let record = &assessment.run.convergence;
    assert_eq!(assessment.verdict, Verdict::HonestRefusal, "{record:?}");
    assert_eq!(record.stop_reason, StopReason::IterationLimit);
    // The default limit of LinearSettings; the symmetric part is positive definite, so every
    // curvature pᵀAp is positive and the iteration never breaks down before the limit.
    assert_eq!(record.iterations, 20_000);
    // Measured: the recursion diverges, the true residual ends far above ‖b‖₂.
    let final_residual = record.final_true_residual_l2.expect("finite residual");
    assert!(
        final_residual > norm(&problem.rhs),
        "final residual {final_residual:e} against ||b|| = {:e}",
        norm(&problem.rhs)
    );
}

/// The velocity direction of the 3D checks: powers of two, so `w · ∇φ` takes no rounding from w
/// itself. A scale s gives `w = s (1, 1/2, 1/4)`, `|w| = s √1.3125 ≈ 1.1456 s` m/s.
const DIRECTION: [f64; 3] = [1.0, 0.5, 0.25];

fn velocity(scale: f64) -> [f64; 3] {
    DIRECTION.map(|component| scale * component)
}

/// Per-entry magnitude of the element terms of C, `Σₑ (Vₑ/4) |w|₂ |∇φⱼ|₂`, on all vertices. Every
/// computed term `(Vₑ/4) w·∇φⱼ` is at most this in magnitude (Cauchy–Schwarz), and its rounding is
/// relative to it.
fn convection_scale(system: &CubeConvection, w: [f64; 3]) -> SparseMatrix {
    let topology = system.mesh.check("mesh").expect("valid Kuhn mesh");
    let w_norm = w.iter().map(|x| x * x).sum::<f64>().sqrt();
    let mut triplets = Vec::new();
    for (tet, nodes) in topology.elements.iter().zip(&system.mesh.cells) {
        for &row in nodes {
            for (b, &column) in nodes.iter().enumerate() {
                let g = tet.gradients[b];
                let g_norm = g.iter().map(|x| x * x).sum::<f64>().sqrt();
                triplets.push((row, column, tet.volume / 4.0 * w_norm * g_norm));
            }
        }
    }
    SparseMatrix::from_triplets(system.mesh.vertices_m.len(), triplets).expect("mesh indices")
}

/// Relative allowance on a sum of element terms.
///
/// Each term is formed from the mesh's volume and gradient, which `TetraMesh::check` computes
/// from the vertex coordinates with about ten roundings each (edge scaling by the longest edge,
/// cross products, one division), and a dot product of three terms and one or two products, so
/// it carries at most about 16ε relative to its magnitude bound. A Kuhn vertex lies in at most
/// 24 cells, and summing them adds γ₂₄ ≈ 12ε. 64ε is twice their sum.
const TERM_ALLOWANCE: f64 = 64.0 * f64::EPSILON;

#[test]
fn the_cube_convection_part_is_skew_symmetric() {
    for divisions in [2, 4, 8] {
        for scale in [1.0, 100.0] {
            let w = velocity(scale);
            let system = convection_diffusion_cube(divisions, 1.0, w).expect("valid inputs");
            let magnitude = convection_scale(&system, w);
            let c = &system.convection;
            let mut worst = 0.0_f64;
            for (i, j, value) in c.entries() {
                // Cᵢⱼ + Cⱼᵢ = ∮ (w·n) φᵢ φⱼ ds = 0 for interior i, j (module rustdoc).
                let (oi, oj) = (system.interior[i], system.interior[j]);
                let scale_ij = magnitude.get(oi, oj) + magnitude.get(oj, oi);
                let sum = (value + c.get(j, i)).abs();
                let limit = TERM_ALLOWANCE * scale_ij;
                assert!(
                    sum <= limit,
                    "k={divisions} s={scale}: C[{i},{j}] + C[{j},{i}] = {sum:e} above {limit:e}"
                );
                worst = worst.max(sum / scale_ij);
            }
            // Measured: at most 0.218ε of the magnitude bound for k = 2, 4, 8 (0.068ε at k = 2,
            // s = 1). The per-entry check above allows 64ε; this gate at ε/2 is not a rounding
            // bound but guards the measured figure, so a change of the assembly that doubles the
            // skew defect fails here although it stays inside the allowance.
            assert!(
                worst <= 0.5 * f64::EPSILON,
                "k={divisions} s={scale}: measured {worst:e}"
            );
            // With one interior vertex (k = 2) the matrix is 1 x 1 and trivially symmetric.
            assert_eq!(system.matrix.is_symmetric(), divisions == 2);
        }
    }
}

/// `‖A − Aᵀ‖_F / ‖A‖_F` measured, and `2t/√(1 + t²)` with `t = ‖C‖_F/‖εK‖_F`.
fn symmetry_ratios(system: &CubeConvection) -> (f64, f64) {
    let measured = skew_norm(&system.matrix) / frobenius_norm(&system.matrix);
    let t = frobenius_norm(&system.convection) / frobenius_norm(&system.diffusion);
    (measured, 2.0 * t / (1.0 + t * t).sqrt())
}

/// Scales of w for the symmetry ratio, from nearly symmetric to convection dominated.
const SCALES: [f64; 8] = [1.0, 10.0, 30.0, 50.0, 100.0, 160.0, 300.0, 1000.0];

#[test]
fn the_symmetry_ratio_follows_from_the_skew_convection_part() {
    for divisions in [4, 8] {
        let mut previous = 0.0;
        for scale in SCALES {
            let system =
                convection_diffusion_cube(divisions, 1.0, velocity(scale)).expect("valid inputs");
            let (measured, predicted) = symmetry_ratios(&system);
            // The prediction needs ⟨εK, C⟩_F = 0 and A = εK + C. Both hold up to the per-entry
            // rounding bounded by TERM_ALLOWANCE in the test above, which moves each Frobenius
            // norm by a relative amount of the same order; 4 · TERM_ALLOWANCE covers the four
            // norms of the two ratios.
            assert!(
                (measured - predicted).abs() <= 4.0 * TERM_ALLOWANCE * predicted,
                "k={divisions} s={scale}: measured {measured} predicted {predicted}"
            );
            // 2t/√(1+t²) increases with t, and t is proportional to |w|.
            assert!(
                measured > previous && measured < 2.0,
                "k={divisions} s={scale}: {measured}"
            );
            previous = measured;
        }
    }
}

#[test]
#[ignore = "report: prints the symmetry ratio table for docs/conformance.md; run with --ignored --nocapture"]
fn symmetry_ratio_table() {
    println!("k  s       |w| m/s   t = ||C||/||eps K||   ||A-A^T||_F/||A||_F");
    for divisions in [4, 8, 16] {
        for scale in SCALES {
            let system =
                convection_diffusion_cube(divisions, 1.0, velocity(scale)).expect("valid inputs");
            let (measured, _) = symmetry_ratios(&system);
            let t = frobenius_norm(&system.convection) / frobenius_norm(&system.diffusion);
            let w_norm = velocity(scale).iter().map(|x| x * x).sum::<f64>().sqrt();
            println!("{divisions:<2} {scale:<7} {w_norm:<9.4} {t:<21.6} {measured:.4}");
        }
    }
}

/// The affine field `u = 0.25 + x − 2y + 0.5z` m-scaled, so `−εΔu + w·∇u = w·(1, −2, 0.5)`.
const GRADIENT: [f64; 3] = [1.0, -2.0, 0.5];

fn affine(point: [f64; 3]) -> f64 {
    0.25 + GRADIENT[0] * point[0] + GRADIENT[1] * point[1] + GRADIENT[2] * point[2]
}

#[test]
fn the_affine_field_satisfies_every_interior_row() {
    for divisions in [2, 4, 8] {
        for scale in [1.0, 100.0] {
            let w = velocity(scale);
            let diffusivity = 1.0;
            let system =
                convection_diffusion_cube(divisions, diffusivity, w).expect("valid inputs");
            let topology = system.mesh.check("mesh").expect("valid Kuhn mesh");
            let source: f64 = (0..3).map(|axis| w[axis] * GRADIENT[axis]).sum();
            let u: Vec<f64> = system.mesh.vertices_m.iter().map(|&p| affine(p)).collect();
            // The Galerkin row of an interior vertex is ∫ ε∇u·∇φᵢ + (w·∇u) φᵢ = source · Mᵢ: the
            // diffusion term vanishes because ∫∇φᵢ = 0 for interior i, and w·∇u is constant.
            let b: Vec<f64> = system.lumped_mass.iter().map(|m| source * m).collect();
            let residual = system.full.residual(&u, &b);
            let rounding = system.full.residual_rounding_bounds(&u, &b);
            // Magnitude of the element terms of each row times |u|, and of the source term.
            let mut scale_rows = vec![0.0_f64; u.len()];
            let w_norm = w.iter().map(|x| x * x).sum::<f64>().sqrt();
            for (tet, nodes) in topology.elements.iter().zip(&system.mesh.cells) {
                let norms = tet
                    .gradients
                    .map(|g| g.iter().map(|x| x * x).sum::<f64>().sqrt());
                for (a, &row) in nodes.iter().enumerate() {
                    for (bb, &column) in nodes.iter().enumerate() {
                        let term = diffusivity * tet.volume * norms[a] * norms[bb]
                            + tet.volume / 4.0 * w_norm * norms[bb];
                        scale_rows[row] += term * u[column].abs();
                    }
                }
            }
            // Measured: every residual is below 0.33ε times its magnitude scale.
            for &i in &system.interior {
                let limit = rounding[i]
                    + TERM_ALLOWANCE * (scale_rows[i] + (source * system.lumped_mass[i]).abs());
                assert!(
                    residual[i].abs() <= limit,
                    "k={divisions} s={scale}: vertex {i} residual {:e} above {limit:e}",
                    residual[i]
                );
            }
        }
    }
}

/// A rigorous upper bound of `‖A⁻¹‖∞` for the 3D system with ε = 1 m²/s, whatever w is.
///
/// With `H = (A + Aᵀ)/2`, `xᵀ A x = xᵀ H x ≥ λ_min(H) ‖x‖₂²`, so `‖A x‖₂ ≥ λ_min(H) ‖x‖₂` and
/// `‖A⁻¹‖₂ ≤ 1/λ_min(H)` once `λ_min(H) > 0`; `‖A⁻¹‖∞ ≤ √n ‖A⁻¹‖₂` for every n × n matrix. In
/// exact arithmetic H is εK, because C is skew on the interior (module rustdoc of the generator),
/// and εK is the G1 Kuhn Laplacian, h times the 7-point stencil S. The assembled H differs from S
/// by the rounding of K and of the skew part of C, so `λ_min(H)` is bounded below by Weyl's
/// inequality: `λ_min(H) ≥ λ_min(S) − ‖H − S‖₂`, with `‖H − S‖₂ ≤ ‖H − S‖∞` for the symmetric
/// difference. `λ_min(S)` is `CubeFamily::stencil_lambda_min_lower_bound`, and
/// `‖S_fl − S‖∞` of the rounded stencil is `CubeLaplacian::stencil_rounding_bound`.
///
/// Each term `|fl((aᵢⱼ + aⱼᵢ)/2) − sᵢⱼ|` is computed with two roundings, an error of at most
/// `u (|aᵢⱼ| + |aⱼᵢ|)/2 + u` times the term; the sum over at most 15 positions adds `γ₁₅`.
/// `ε Σ (|aᵢⱼ| + |aⱼᵢ|)` and the factor `1 + 32ε` cover both. The square root and the quotient
/// add 4ε at most, as in `CubeLaplacian::inverse_norm_inf_bound`.
fn inverse_norm_inf_bound(system: &CubeConvection, diffusivity: f64) -> f64 {
    assert_eq!(
        diffusivity, 1.0,
        "the stencil comparison holds for ε = 1 m²/s"
    );
    let k = system.divisions;
    let kuhn = dirichlet_laplacian(CubeFamily::Kuhn, k).expect("2 <= k <= 64");
    assert_eq!(kuhn.interior, system.interior, "the same unknown numbering");
    let stencil = kuhn.stencil();
    let a = &system.matrix;
    let mut deviation = 0.0_f64;
    for row in 0..a.size() {
        let mut columns = a.row(row).0.to_vec();
        columns.extend_from_slice(stencil.row(row).0);
        columns.sort_unstable();
        columns.dedup();
        let (sum, magnitude) = columns
            .iter()
            .fold((0.0, 0.0), |(sum, magnitude), &column| {
                let (upper, lower) = (a.get(row, column), a.get(column, row));
                let term = ((upper + lower) / 2.0 - stencil.get(row, column)).abs();
                (sum + term, magnitude + upper.abs() + lower.abs())
            });
        deviation = deviation.max(sum * (1.0 + 32.0 * f64::EPSILON) + f64::EPSILON * magnitude);
    }
    let lambda = CubeFamily::Kuhn
        .stencil_lambda_min_lower_bound(k)
        .expect("2 <= k <= 64")
        - deviation
        - kuhn.stencil_rounding_bound();
    assert!(
        lambda > 0.0,
        "k={k}: no positive lower bound of lambda_min(H)"
    );
    (a.size() as f64).sqrt() / lambda * (1.0 + 4.0 * f64::EPSILON)
}

#[test]
fn cube_conjugate_gradient_verifies_or_refuses() {
    // x* with entries 0, 1, 2, so b = A x* is computed in binary64 with rounding.
    let measured = [
        // Mildly nonsymmetric (‖A − Aᵀ‖_F/‖A‖_F = 0.022 at k = 4): the conjugate gradient happens
        // to reach the threshold, and the harness verifies the answer from A, b and x.
        (1.0, StopReason::Converged, 21),
        (10.0, StopReason::IterationLimit, 20_000),
        (100.0, StopReason::IterationLimit, 20_000),
    ];
    for (scale, stop_reason, iterations) in measured {
        let system = convection_diffusion_cube(4, 1.0, velocity(scale)).expect("valid inputs");
        let x: Vec<f64> = (0..system.matrix.size()).map(|i| (i % 3) as f64).collect();
        let rhs = system.matrix.multiply(&x);
        let inverse_norm_inf = inverse_norm_inf_bound(&system, 1.0);
        let problem = Problem {
            singular_pivot: None,
            name: format!("G6 cube k=4 s={scale}"),
            matrix: system.matrix,
            rhs,
            exact: Some(ExactSolution {
                x: x.clone(),
                rhs_rounded: true,
                inverse_norm_inf: Some(inverse_norm_inf),
                rcond: None,
            }),
        };
        let assessment = assess(&JacobiPcg::default(), &problem);
        let record = &assessment.run.convergence;
        assert_ne!(
            assessment.verdict,
            Verdict::Wrong,
            "{:?}",
            assessment.failures()
        );
        assert_eq!(record.stop_reason, stop_reason, "s={scale}");
        assert_eq!(record.iterations, iterations, "s={scale}");
        let expected = if stop_reason == StopReason::Converged {
            Verdict::VerifiedAnswer
        } else {
            Verdict::HonestRefusal
        };
        assert_eq!(assessment.verdict, expected, "s={scale}");
        if stop_reason == StopReason::Converged {
            // The harness held ‖x − x*‖∞ to the forward error bound with the ‖A⁻¹‖∞ bound of
            // `inverse_norm_inf_bound` (11.83 here: √27 over λ_min ≥ 0.4393). Measured: error
            // 7.60e-11 against the limit 7.02e-10, so the check has a nonzero value to judge.
            let check = assessment
                .checks
                .iter()
                .find(|check| check.criterion == Criterion::ForwardErrorBound)
                .expect("the problem carries an inverse norm bound");
            assert!(check.holds && check.value > 0.0, "s={scale}: {check:?}");
        }
    }
}
