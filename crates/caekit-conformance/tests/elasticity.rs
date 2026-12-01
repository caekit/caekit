//! G4 and the elastic part of G7 (docs/conformance.md): linear elasticity with linear tetrahedra on
//! the Kuhn unit cube, judged by the harness with the Jacobi-preconditioned conjugate gradient.
//!
//! The material is `λ = 1.5 Pa`, `μ = 1 Pa` (Poisson's ratio `λ / (2 (λ + μ)) = 0.3`); the
//! inputs are synthetic and scale-free. Every number asserted below is derived next to the
//! assertion or measured by the test itself.
//!
//! C11 golden digests: every must-solve run is solved twice and must give the same digest both
//! times, and its digest must equal a constant computed natively (x86_64-unknown-linux-gnu,
//! rustc 1.97.0, debug). The problems are generated with `+ − × ÷`, `sqrt` and the mesh check
//! only. The constants must be bitwise equal under WASI and may change only with a stated reason
//! (a change of the generator, the mesh check, the solver or the digest encoding). Edge lengths
//! and residual norms are formed with correctly rounded operations only, so the bits do not
//! depend on the platform's libm.

use caekit_conformance::criteria::Criterion;
use caekit_conformance::generate::elasticity::{
    DirichletCube, Lame, MAX_DIVISIONS, PolynomialField, body_force_load, dof, free_stiffness,
    kuhn_cube, nodal_field, rigid_body_modes, stiffness_magnitude_triplets,
};
use caekit_conformance::generate::mesh::{
    CubeSplit, is_boundary_vertex, laplacian_triplets, restrict, unit_cube,
};
use caekit_conformance::harness::{Assessment, JacobiPcg, Problem, Verdict, assess};
use caekit_conformance::matrix::SparseMatrix;
use caekit_numerics::{StopReason, norm};

const LAMBDA_PA: f64 = 1.5;
const MU_PA: f64 = 1.0;

fn lame() -> Lame {
    Lame::new(LAMBDA_PA, MU_PA).expect("λ = 1.5 Pa and μ = 1 Pa are valid")
}

/// Rounded operations from the vertex coordinates to an assembled stiffness entry, counted to
/// first order: about 50 for a shape-function gradient (edge lengths and their square roots, the
/// scaled edges, the cross products, the determinant and two divisions), about 50 for the
/// volume, about 105 for an element entry (two gradient products, the volume and five
/// arithmetic operations) and at most 24 for the accumulation over the 24 cells around an
/// interior vertex of the Kuhn cube. 256 bounds the total. The rigid-body and patch tests measure
/// the defect relative to this scale at about 1 ε, far below it.
const ASSEMBLY_ROUNDINGS: f64 = 256.0;

fn magnitude(cube_divisions: usize) -> SparseMatrix {
    let mesh = kuhn_cube(cube_divisions).expect("the test sizes are in range");
    SparseMatrix::from_triplets(
        3 * mesh.vertices_m.len(),
        stiffness_magnitude_triplets(&mesh, lame()).expect("the Kuhn cube passes the mesh check"),
    )
    .expect("element dofs index vertices of the mesh")
}

/// Per-row bound of `|fl(K u − F)ᵢ|` for a field that satisfies `K u = F` in exact arithmetic
/// with the exact matrix: the assembly rounding `ASSEMBLY_ROUNDINGS ε (|K|ₑ |u|)ᵢ` plus the
/// rounding of the evaluated product and subtraction, `(2 nᵢ + 1) ε ((|K| |u|)ᵢ + |Fᵢ|)` with
/// `nᵢ` the stored entries of row i (Higham 2002, section 3.1;
/// [`SparseMatrix::residual_rounding_bounds`]). `|K| ≤ |K|ₑ` entrywise, so `|K|ₑ` serves for both.
fn defect_bounds(free: &SparseMatrix, magnitude: &SparseMatrix, u: &[f64], f: &[f64]) -> Vec<f64> {
    magnitude
        .abs_multiply(u)
        .into_iter()
        .zip(f)
        .enumerate()
        .map(|(row, (scale, f))| {
            let entries = free.row(row).0.len() as f64;
            (ASSEMBLY_ROUNDINGS + 2.0 * entries + 1.0) * f64::EPSILON * (scale + f.abs())
        })
        .collect()
}

#[test]
fn lame_parameters_and_sizes_are_validated() {
    // μ ≤ 0, a non-finite value and a non-positive bulk modulus 3λ + 2μ are rejected.
    for (lambda, mu) in [
        (1.0, 0.0),
        (1.0, -1.0),
        (f64::NAN, 1.0),
        (1.0, f64::INFINITY),
        (-2.0 / 3.0, 1.0),
        (-1.0, 1.0),
    ] {
        assert!(
            Lame::new(lambda, mu).is_err(),
            "λ = {lambda}, μ = {mu} must be rejected"
        );
    }
    // A negative λ above −2μ/3 is a valid material (Poisson's ratio below zero).
    assert!(Lame::new(-0.5, 1.0).is_ok());
    assert!(kuhn_cube(0).is_err());
    assert!(kuhn_cube(MAX_DIVISIONS + 1).is_err());
    assert!(
        DirichletCube::new(1, lame()).is_err(),
        "k = 1 has no interior vertex"
    );
    assert!(free_stiffness(1, lame()).is_ok());
}

/// The number of stored entries of the scalar G1 matrix with Dirichlet conditions on the whole
/// boundary, `m³ + 2 [3 m² (m−1) + 3 m (m−1)² + (m−1)³]` with `m = k − 1`: the diagonal, plus
/// twice the lower-triangle couplings of the Kuhn edges along the 3 axes, the 3 face diagonals
/// (1,1,0)-type and the body diagonal (1,1,1), each counted over the vertex pairs inside the
/// interior lattice (docs/conformance.md, G1).
fn g1_entries(divisions: usize) -> usize {
    let m = divisions - 1;
    m * m * m + 2 * (3 * m * m * (m - 1) + 3 * m * (m - 1) * (m - 1) + (m - 1) * (m - 1) * (m - 1))
}

fn g1_matrix(divisions: usize) -> (SparseMatrix, Vec<usize>) {
    let mesh = unit_cube(divisions, CubeSplit::Kuhn);
    let vertices = mesh.vertices_m.len();
    let fixed: Vec<bool> = (0..vertices)
        .map(|v| is_boundary_vertex(divisions, v))
        .collect();
    let triplets = laplacian_triplets(&mesh).expect("the Kuhn cube passes the mesh check");
    restrict(vertices, &triplets, &fixed)
}

#[test]
fn dirichlet_stiffness_is_the_g1_pattern_with_three_by_three_blocks() {
    let mut sizes = Vec::new();
    for k in [4, 8, 16] {
        let cube = DirichletCube::new(k, lame()).expect("the test sizes are in range");
        let (g1, _) = g1_matrix(k);
        assert_eq!(g1.structural_entries(), g1_entries(k), "G1 at k = {k}");
        assert_eq!(
            cube.matrix.size(),
            3 * (k - 1).pow(3),
            "unknowns at k = {k}"
        );
        // Each cell adds all nine component pairs of every vertex pair it adds once in the scalar
        // case, and positions whose value is 0.0 stay stored, so every scalar position becomes a
        // full 3 × 3 block.
        assert_eq!(
            cube.matrix.structural_entries(),
            9 * g1.structural_entries(),
            "stored entries at k = {k}"
        );
        assert!(cube.matrix.is_symmetric(), "exact symmetry at k = {k}");
        assert_eq!(cube.free.size(), 3 * (k + 1).pow(3));
        assert!(
            cube.free.is_symmetric(),
            "exact symmetry of the free matrix"
        );
        sizes.push((k, cube.matrix.size(), cube.matrix.structural_entries()));
    }
    // docs/conformance.md, G4: 10125 unknowns and 408627 stored entries at k = 16, which the
    // formulas give as 3 · 15³ and 9 · 45403.
    assert_eq!(sizes.last(), Some(&(16, 10125, 408627)));
}

#[test]
fn inverse_bound_rests_on_the_g1_spectrum() {
    for k in [4, 8] {
        // The bound of DirichletCube::inverse_norm_two_bound uses that G1 is h times the 7-point
        // stencil: 6h on the diagonal, −h between axis neighbours and 0 elsewhere.
        let (g1, kept) = g1_matrix(k);
        let h = 1.0 / k as f64;
        let side = k + 1;
        let lattice = |v: usize| [v / (side * side), v / side % side, v % side];
        let mut deviation = 0.0_f64;
        for (row, column, value) in g1.entries() {
            let (a, b) = (lattice(kept[row]), lattice(kept[column]));
            let distance: usize = (0..3).map(|i| a[i].abs_diff(b[i])).sum();
            let stencil = match (row == column, distance) {
                (true, _) => 6.0 * h,
                (false, 1) => -h,
                _ => 0.0,
            };
            deviation = deviation.max((value - stencil).abs());
        }
        // An entry sums at most 24 cell contributions of the scale h; the same first-order count
        // as ASSEMBLY_ROUNDINGS bounds its rounding. Measured: 8 h ε at k = 4 and 8.
        assert!(
            deviation <= ASSEMBLY_ROUNDINGS * h * f64::EPSILON,
            "G1 differs from h times the 7-point stencil by {deviation:e} at k = {k}"
        );

        let cube = DirichletCube::new(k, lame()).expect("the test sizes are in range");
        let lower = cube.smallest_eigenvalue_lower_bound();
        // The exact smallest eigenvalue of μ G1, evaluated with std sin only to confirm that the
        // trigonometry-free bound lies below it; no tolerance is needed because the bound is
        // 8 to 9 % lower (s − s³/6 with s = 1.5/k against sin(π/(2k))).
        let exact =
            MU_PA * (12.0 / k as f64) * (std::f64::consts::PI / (2.0 * k as f64)).sin().powi(2);
        assert!(
            lower < exact,
            "lower bound {lower} above μ λ_min(G1) = {exact}"
        );
        // The factor 2 of the inverse bound needs ‖ΔA‖₂ ≤ λ_low / 2. ‖ΔA‖₂ ≤ ‖ΔA‖∞ for the
        // symmetric ΔA, and ‖ΔA‖∞ is at most ASSEMBLY_ROUNDINGS ε ‖|K|ₑ‖∞.
        let rounding = ASSEMBLY_ROUNDINGS * f64::EPSILON * magnitude(k).norm_inf();
        assert!(
            rounding <= lower / 2.0,
            "assembly rounding {rounding:e} against λ_low = {lower:e} at k = {k}"
        );
    }
}

#[test]
fn rigid_body_modes_span_the_null_space_of_the_free_stiffness() {
    // A field with zero strain energy is rigid on each cell, and cells that share a face share
    // three non-collinear vertices, so on a face-connected mesh one rigid motion holds
    // everywhere: the null space is exactly the six modes below, linearly independent because
    // their values at the vertices of one cell already are. This is the "6 zero modes at k = 2"
    // of docs/conformance.md, here as six vectors with K r = 0 to rounding.
    for k in [2, 4] {
        let free = free_stiffness(k, lame()).expect("the test sizes are in range");
        let magnitude = magnitude(k);
        let zero = vec![0.0; free.size()];
        for (mode, r) in rigid_body_modes(k)
            .expect("the test sizes are in range")
            .iter()
            .enumerate()
        {
            let product = free.multiply(r);
            let bounds = defect_bounds(&free, &magnitude, r, &zero);
            // Measured: |K r|ᵢ ≤ 0.73 ε (|K|ₑ |r|)ᵢ at k = 2 and 4.
            for (row, (value, bound)) in product.iter().zip(&bounds).enumerate() {
                assert!(
                    value.abs() <= *bound,
                    "mode {mode}, k = {k}: |K r| = {value:e} above {bound:e} at row {row}"
                );
            }
        }

        // Not vacuous: the uniform extension u = (x, 0, 0) has the constant stress
        // σ = diag(λ + 2μ, λ, λ). K u is the vector of consistent nodal forces ∫ φₐ σ n over the
        // boundary, so the x-forces of the vertices on x = 1 add up to ∫ σₓₓ = λ + 2μ over that
        // face (the vertices on x = 1 form a partition of unity on it, their shape functions
        // vanish on x = 0 and σ n has no x-component on the other faces), those on x = 0 to
        // −(λ + 2μ), and the y-forces on y = 1 to ∫ σ_yy = λ.
        let mesh = kuhn_cube(k).expect("the test sizes are in range");
        let u = nodal_field(&mesh.vertices_m, |[x, _, _]| [x, 0.0, 0.0]);
        let forces = free.multiply(&u);
        let bounds = defect_bounds(&free, &magnitude, &u, &zero);
        let face_sum = |axis: usize, plane: f64, component: usize| {
            mesh.vertices_m
                .iter()
                .enumerate()
                .filter(|(_, p)| p[axis] == plane)
                .fold((0.0, 0.0), |(sum, bound), (v, _)| {
                    let d = dof(v, component);
                    (sum + forces[d], bound + bounds[d])
                })
        };
        for (axis, plane, component, expected) in [
            (0, 1.0, 0, LAMBDA_PA + 2.0 * MU_PA),
            (0, 0.0, 0, -(LAMBDA_PA + 2.0 * MU_PA)),
            (1, 1.0, 1, LAMBDA_PA),
        ] {
            let (sum, bound) = face_sum(axis, plane, component);
            // Each nodal force is within its row bound; the sum of at most (k+1)² of them adds
            // (k+1)² ε |sum| of its own.
            let allowance = bound + ((k + 1) * (k + 1)) as f64 * f64::EPSILON * expected.abs();
            assert!(
                (sum - expected).abs() <= allowance,
                "k = {k}: force sum {sum} on plane {plane} of axis {axis}, expected {expected}"
            );
        }
    }
}

/// Runs `problem` twice and requires a verified answer with the same C11 digest both times.
fn verified_twice(problem: &Problem) -> Assessment {
    let solver = JacobiPcg::default();
    let first = assess(&solver, problem);
    assert_eq!(
        first.verdict,
        Verdict::VerifiedAnswer,
        "{}: {:?} after {} iterations, failures {:?}",
        problem.name,
        first.run.convergence.stop_reason,
        first.run.convergence.iterations,
        first.failures()
    );
    let second = assess(&solver, problem);
    assert_eq!(
        first.digest, second.digest,
        "{}: two runs differ",
        problem.name
    );
    first
}

/// Checks a problem whose exact discrete solution is the nodal field `u` of a displacement field:
/// the defect of the discrete equations is at the rounding scale, and the solve meets the
/// rigorous nodal error bound.
///
/// With `A` and `b` the binary64 matrix and right-hand side, the solve's error is
/// `x − u = A⁻¹ ((A x − b) + (b − A u))`, so `‖x − u‖∞ ≤ ‖x − u‖₂ ≤ ‖A⁻¹‖₂ (‖r‖₂ + ‖δ‖₂)` with the
/// residual `r` and the defect `δ = b − A u`, each evaluated in binary64 and enlarged by its
/// rounding bound. The few roundings of the bound itself lie far inside its measured margin (the
/// error stays below a thirtieth of the bound).
fn check_reproduced(
    cube: &DirichletCube,
    problem: &Problem,
    u: &[f64],
    load: &[f64],
    golden: &str,
) {
    let assessment = verified_twice(problem);
    let a = &problem.matrix;
    let b = &problem.rhs;
    let u_interior = cube.interior_values(u);
    let x = &assessment.run.x;

    let magnitude = magnitude(cube.divisions);
    let defect = a.residual(&u_interior, b);
    let bounds = cube.interior_values(&defect_bounds(&cube.free, &magnitude, u, load));
    for (row, (value, bound)) in defect.iter().zip(&bounds).enumerate() {
        assert!(
            value.abs() <= *bound,
            "{}: defect {value:e} above {bound:e} at unknown {row}",
            problem.name
        );
    }

    let residual = norm(&a.residual(x, b)) + norm(&a.residual_rounding_bounds(x, b));
    let defect_norm = norm(&defect) + norm(&a.residual_rounding_bounds(&u_interior, b));
    let bound = cube.inverse_norm_two_bound() * (residual + defect_norm);
    let error = x
        .iter()
        .zip(&u_interior)
        .map(|(x, u)| (x - u).abs())
        .fold(0.0, f64::max);
    assert!(
        error <= bound,
        "{}: nodal error {error:e} above the bound {bound:e}",
        problem.name
    );
    // The figures the comments of the callers quote; shown with `-- --nocapture`.
    eprintln!(
        "{}: max |b - A u| = {:e} N, max |b| = {:e} N, nodal error {error:e} m after {} \
         iterations",
        problem.name,
        defect.iter().fold(0.0_f64, |m, d| m.max(d.abs())),
        b.iter().fold(0.0_f64, |m, v| m.max(v.abs())),
        assessment.run.convergence.iterations
    );
    assert_eq!(assessment.digest, golden, "{}: C11 digest", problem.name);
}

#[test]
fn affine_displacement_is_reproduced() {
    // Patch test: P1 elements represent an affine field exactly, its strain is constant and
    // its body force zero, so the nodal values solve the interior equations exactly in exact
    // arithmetic. The coefficients are dyadic, so the nodal values are exact for k = 4 and 8.
    let field = PolynomialField::affine(
        [0.25, -0.5, 0.125],
        [
            [0.5, 0.25, -0.125],
            [0.0625, -0.25, 0.5],
            [0.375, 0.125, 0.75],
        ],
    );
    // Golden C11 digests: see the module documentation.
    for (k, golden) in [
        (
            4,
            "dbdf4c274022b21a79c17c41f4c792718ae563c4d6b31dfa75b9efc3f077c729",
        ),
        (
            8,
            "e11e16730032d3452565d606c5cf97efddab6d7c7f09796454b568b8e6eb701b",
        ),
    ] {
        let cube = DirichletCube::new(k, lame()).expect("the test sizes are in range");
        let problem = cube.polynomial_problem("affine", &field);
        let u = nodal_field(&cube.mesh.vertices_m, |p| field.at(p));
        let load = vec![0.0; u.len()];
        check_reproduced(&cube, &problem, &u, &load, golden);
    }
}

fn quadratic_field() -> PolynomialField {
    let mut quadratic = [[[0.0; 3]; 3]; 3];
    quadratic[0][0][0] = 1.0; // x²
    quadratic[0][1][2] = 2.0; // 2 y z
    quadratic[1][0][1] = 1.0; // x y
    quadratic[1][2][2] = -1.0; // −z²
    quadratic[2][0][2] = 1.0; // x z
    quadratic[2][1][1] = 1.0; // y²
    PolynomialField {
        constant: [0.0, 0.125, -0.25],
        linear: [[0.5, 0.0, 0.0], [0.0, 0.0, 0.25], [0.0, -0.5, 0.0]],
        quadratic,
    }
}

#[test]
fn quadratic_displacement_body_force_is_derived() {
    // u = (x² + 2yz, xy − z², xz + y²) + affine part: Δu = (2, −2, 2) and
    // ∇·u = 2x + x + x = 4x, so ∇(∇·u) = (4, 0, 0) and
    // f = −(μ Δu + (λ + μ) ∇(∇·u)) = −(2μ + 4(λ + μ), −2μ, 2μ) = (−12, 2, −2) N/m³.
    assert_eq!(quadratic_field().body_force(lame()), [-12.0, 2.0, -2.0]);
}

#[test]
fn quadratic_displacement_is_reproduced_at_the_vertices() {
    // The discrete solution equals the quadratic field at every vertex. The equation of an
    // interior vertex a is a(I u, φₐ) = (f, φₐ), and a(u, φₐ) = (f, φₐ) holds for the exact u, so
    // it needs a(e, φₐ) = 0 for the interpolation error e = u − I u. On each cell e depends only
    // on the Hessian of u and on the cell's shape, and every interior vertex of the Kuhn cube has
    // the same patch of 24 cells, so a(e, φₐ) is one value c for all of them. On the Kuhn lattice
    // made periodic, with one vertex per period, the shape functions of the vertices of one period
    // sum to 1 and a(e, 1) = 0, so c = 0. The load is exact because f is constant.
    let field = quadratic_field();
    for (k, golden) in [
        (
            4,
            "72b6b96ad9104ac95cec9338dc504dae7e8861055078b3235715f1a30c7c0655",
        ),
        (
            8,
            "2f50c7a714779e7dd970dd9b18cd1efedd883e9d4ab60dacaa1f409fadee6ddc",
        ),
    ] {
        let cube = DirichletCube::new(k, lame()).expect("the test sizes are in range");
        let problem = cube.polynomial_problem("quadratic", &field);
        let u = nodal_field(&cube.mesh.vertices_m, |p| field.at(p));
        let force = field.body_force(lame());
        let load = body_force_load(&cube.mesh, |_| force).expect("the Kuhn cube passes the check");
        check_reproduced(&cube, &problem, &u, &load, golden);
    }
}

/// The cubic field `u = (x² y, y² z, z² x)` and its body force.
///
/// `Δu = (2y, 2z, 2x)` and `∇·u = 2xy + 2yz + 2zx`, so `∇(∇·u) = (2y + 2z, 2x + 2z, 2x + 2y)` and
/// `f = −(μ Δu + (λ + μ) ∇(∇·u))`, affine in the position.
fn cubic(p: [f64; 3]) -> [f64; 3] {
    let [x, y, z] = p;
    [x * x * y, y * y * z, z * z * x]
}

fn cubic_force(p: [f64; 3]) -> [f64; 3] {
    let [x, y, z] = p;
    let (mu, sum) = (MU_PA, LAMBDA_PA + MU_PA);
    [
        -(mu * 2.0 * y + sum * (2.0 * y + 2.0 * z)),
        -(mu * 2.0 * z + sum * (2.0 * x + 2.0 * z)),
        -(mu * 2.0 * x + sum * (2.0 * x + 2.0 * y)),
    ]
}

#[test]
fn cubic_displacement_is_reproduced_at_the_vertices() {
    // The discrete solution equals the cubic field at every vertex, although P1 elements do not
    // contain it. Around an interior vertex a, write u as its Taylor polynomial at a: the part up
    // to degree two gives a(e, φₐ) = 0 by the argument of the quadratic test above, and the rest
    // is the homogeneous cubic c(y) = D³u[y, y, y]/6 with y = p − a, which is odd, c(−y) = −c(y).
    // The patch of the 24 Kuhn cells around a is symmetric under y → −y, so the interpolation
    // error of c is odd too and its strain even, while φₐ is even and its strain odd: the
    // integral a(e_c, φₐ) of their product over the patch is zero. The load is exact because f is
    // affine (`body_force_load`). Unlike the quadratic case, the right-hand side is not formed
    // from the polynomial in closed form, so the field enters through `field_problem`.
    //
    // Measured (k = 4, 8): the largest defect |b − A u| is 5.6e-16 and 6.7e-16 N against
    // max |b| = 0.79 and 0.53 N, inside the per-row rounding bounds of `check_reproduced`. The
    // nodal error of the solve is 7.2e-12 and 3.7e-11 m after 21 and 52 iterations: the stopping
    // error of the relative residual tolerance 1e-10, not rounding, which the rigorous bound of
    // `check_reproduced` covers. Reproduce with
    // `cargo test -p caekit-conformance --test elasticity cubic -- --nocapture`.
    // Golden C11 digests: see the module documentation.
    for (k, golden) in [
        (
            4,
            "a147ae84a6bec7400ce9c054ded0e7f1e74c1951c8edcad2e1983bf210a7d5ed",
        ),
        (
            8,
            "af4b94e5a3e251b0e8b2aa268b9a8552bf21cd316297f08099d01a3608b1bfc1",
        ),
    ] {
        let cube = DirichletCube::new(k, lame()).expect("the test sizes are in range");
        let problem = cube.field_problem("cubic", cubic, cubic_force);
        let u = nodal_field(&cube.mesh.vertices_m, cubic);
        let load =
            body_force_load(&cube.mesh, cubic_force).expect("the Kuhn cube passes the check");
        check_reproduced(&cube, &problem, &u, &load, golden);
    }
}

/// The quartic field `u = (x² y², y² z², z² x²)` and its body force.
///
/// `Δu = (2x² + 2y², 2y² + 2z², 2z² + 2x²)` and `∇·u = 2xy² + 2yz² + 2zx²`, so
/// `∇(∇·u) = (2y² + 4zx, 4xy + 2z², 4yz + 2x²)` and `f = −(μ Δu + (λ + μ) ∇(∇·u))`.
fn quartic(p: [f64; 3]) -> [f64; 3] {
    let [x, y, z] = p;
    [x * x * y * y, y * y * z * z, z * z * x * x]
}

fn quartic_force(p: [f64; 3]) -> [f64; 3] {
    let [x, y, z] = p;
    let (mu, sum) = (MU_PA, LAMBDA_PA + MU_PA);
    [
        -(mu * (2.0 * x * x + 2.0 * y * y) + sum * (2.0 * y * y + 4.0 * z * x)),
        -(mu * (2.0 * y * y + 2.0 * z * z) + sum * (4.0 * x * y + 2.0 * z * z)),
        -(mu * (2.0 * z * z + 2.0 * x * x) + sum * (4.0 * y * z + 2.0 * x * x)),
    ]
}

/// The largest nodal error of the solved quartic problem at `k`, with its C11 digest.
fn quartic_nodal_error(k: usize) -> (f64, String) {
    let cube = DirichletCube::new(k, lame()).expect("the test sizes are in range");
    let problem = cube.field_problem("quartic", quartic, quartic_force);
    let assessment = verified_twice(&problem);
    let exact = cube.interior_values(&nodal_field(&cube.mesh.vertices_m, quartic));
    let error = assessment
        .run
        .x
        .iter()
        .zip(&exact)
        .map(|(x, u)| (x - u).abs())
        .fold(0.0, f64::max);
    (error, assessment.digest)
}

#[test]
fn quartic_displacement_converges_at_second_order_in_the_nodes() {
    // Quadratic fields are reproduced at the vertices, and so is the cubic (x² y, y² z, z² x),
    // whose defect is at the rounding level at k = 4 and 8 (both tested above), so the first
    // nodal error comes from the quartic terms and is O(h²). The
    // load of the quadratic force is integrated through its vertex values, an O(h²) error of the
    // same order. Measured: 4.40e-3 m at k = 4 and 1.10e-3 m at k = 8 (21 and 52
    // iterations), order 2.004.
    let (coarse, coarse_digest) = quartic_nodal_error(4);
    let (fine, fine_digest) = quartic_nodal_error(8);
    let order = (coarse / fine).log2();
    // The ±0.1 band of docs/conformance.md for the finest pair of an order study.
    assert!(
        (order - 2.0).abs() <= 0.1,
        "observed order {order} from nodal errors {coarse:e} and {fine:e} m"
    );
    assert_eq!(
        coarse_digest, "e3e7b25284de9b63a308b3f1a224ff28adc1d0ebb85d4689239cd3d2d9226bba",
        "C11 digest at k = 4"
    );
    assert_eq!(
        fine_digest, "ba956bc0111bf7a6b98e701b1d3f0c982a37036963007622efa6776165fca5b0",
        "C11 digest at k = 8; see the module documentation"
    );
}

#[test]
#[ignore = "local tier: k = 16 takes about 3.5 s natively in debug, over the CI budget of a file"]
fn quartic_displacement_converges_at_second_order_on_the_finer_pair() {
    // Measured: 1.10e-3 m at k = 8 and 2.74e-4 m at k = 16 (107 iterations), order 2.0007.
    let (coarse, _) = quartic_nodal_error(8);
    let (fine, _) = quartic_nodal_error(16);
    let order = (coarse / fine).log2();
    assert!(
        (order - 2.0).abs() <= 0.1,
        "observed order {order} from nodal errors {coarse:e} and {fine:e} m"
    );
}

#[test]
fn conjugate_gradient_solves_the_dirichlet_problem() {
    // Must-solve: SPD with a positive diagonal. The manufactured x* has integer entries and
    // b = A x* is formed in binary64, so the harness applies its forward error bound with
    // ‖A⁻¹‖∞ ≤ √n ‖A⁻¹‖₂. Golden C11 digests: see the module documentation. Measured
    // iterations: 28, 53 and 89, the same natively and under WASI.
    for (k, iterations, golden) in [
        (
            4,
            28,
            "faafd913dcaeb650d829fdebf6e1247346baece48ad96754d808ec91d0e385a6",
        ),
        (
            8,
            53,
            "e473c2262e7773cff361ee74008c37a657fa6e2c7303c6e0783af6ee55267be7",
        ),
        (
            12,
            89,
            "cc19fceec9c297d4f1dd21ad974ba9381ec583f44d15e4983c7b4f6a180795b7",
        ),
    ] {
        let cube = DirichletCube::new(k, lame()).expect("the test sizes are in range");
        let problem = cube.manufactured_problem();
        let assessment = verified_twice(&problem);
        assert!(
            assessment.value(Criterion::ForwardErrorBound).is_some(),
            "{}: the forward error bound was not checked",
            problem.name
        );
        assert_eq!(
            assessment.run.convergence.iterations, iterations,
            "{}: iterations",
            problem.name
        );
        assert_eq!(assessment.digest, golden, "{}: C11 digest", problem.name);
    }
}

/// The free stiffness at `k` with the right-hand side `rhs`, judged by the harness.
fn assess_free(k: usize, name: &str, rhs: impl Fn(&SparseMatrix) -> Vec<f64>) -> Assessment {
    let matrix = free_stiffness(k, lame()).expect("the test sizes are in range");
    let problem = Problem {
        singular_pivot: None,
        name: format!("G7 free elasticity k={k} {name}"),
        rhs: rhs(&matrix),
        matrix,
        exact: None,
    };
    let assessment = assess(&JacobiPcg::default(), &problem);
    assert_ne!(assessment.verdict, Verdict::Wrong, "{}", problem.name);
    assessment
}

#[test]
fn conjugate_gradient_on_free_elasticity() {
    for k in [2, 4] {
        // Consistent: b = K x* lies in the range of K, orthogonal to the rigid-body modes, and
        // the Krylov space of a symmetric K stays in that range, so CG converges to a solution
        // that is not unique. Only the residual is judged; C5 is not applied. Measured: 32
        // iterations at k = 2, 58 at k = 4.
        let consistent = assess_free(k, "consistent", |matrix| {
            let x: Vec<f64> = (0..matrix.size())
                .map(|r| ((7 * r) % 11) as f64 - 5.0)
                .collect();
            matrix.multiply(&x)
        });
        assert_eq!(
            consistent.verdict,
            Verdict::VerifiedAnswer,
            "consistent k = {k}: {:?} after {} iterations",
            consistent.run.convergence.stop_reason,
            consistent.run.convergence.iterations
        );

        // Inconsistent: a net force of 1 N along x at every vertex has a component along the
        // x-translation, which K cannot balance, so no solution exists. Measured: numerical
        // breakdown after 65 iterations at k = 2 and 44 at k = 4, with no diagnostic.
        let inconsistent = assess_free(k, "net force", |matrix| {
            (0..matrix.size())
                .map(|d| if d % 3 == 0 { 1.0 } else { 0.0 })
                .collect()
        });
        assert_eq!(
            inconsistent.verdict,
            Verdict::HonestRefusal,
            "net force k = {k}"
        );
        assert_eq!(
            inconsistent.run.convergence.stop_reason,
            StopReason::NumericalBreakdown,
            "net force k = {k}: after {} iterations",
            inconsistent.run.convergence.iterations
        );
    }
}
