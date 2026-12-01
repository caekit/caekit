//! G6, the nonsymmetric family: Galerkin convection–diffusion `−ε u'' + w u' = 0` in one
//! dimension and `−ε Δu + w · ∇u = f` with constant w on the Kuhn cube.
//!
//! # One dimension
//!
//! The domain is `[0, 1]` m, split into `N` cells of width `h = 1/N`, with Dirichlet values at
//! both ends and the `N − 1` interior nodes as unknowns. ε > 0 is the diffusivity in m²/s and w
//! the velocity in m/s; **w > 0 points from x = 0 towards x = 1**, so the outflow end is x = 1.
//! Linear elements and the Galerkin form `∫ ε u' φᵢ' + w u' φᵢ dx = 0` give, for interior node i,
//!
//! ```text
//! (−ε/h − w/2) u_{i−1} + (2ε/h) u_i + (−ε/h + w/2) u_{i+1} = 0,
//! ```
//!
//! because `∫ φᵢ φ_{i±1}' dx = ±1/2` and `∫ φᵢ φᵢ' dx = 0`. With the signed cell Péclet number
//! `Pe = w h / (2ε)` and the row scaled by `h/ε` this is
//! `−(1 + Pe) u_{i−1} + 2 u_i − (1 − Pe) u_{i+1} = 0`. Its characteristic polynomial
//! `(Pe − 1) r² + 2 r − (1 + Pe) = (r − 1) ((Pe − 1) r + (1 + Pe))` has the roots 1 and
//! `r = (1 + Pe) / (1 − Pe)`, so for `Pe ≠ ±1` every solution of the interior rows is
//! `uᵢ = a + b rⁱ`, and the two end values fix a and b. For w > 0 this is the page's
//! `r = (1 + Pe_h)/(1 − Pe_h)` with `Pe_h = |w| h/(2ε)`; for w < 0 r is its reciprocal. For
//! `0 < Pe < 1` r > 1 and the solution has a boundary layer at the outflow end; for `Pe > 1`
//! r < 0 and it oscillates from node to node, the known failure of the Galerkin form.
//!
//! [`exact_ratio_solution`] gives the discrete solution in exact integer arithmetic for a
//! rational `r = p/q`, so a test checks the generated rows against it independently of any
//! solver.
//!
//! # Three dimensions
//!
//! On [`unit_cube`] with [`CubeSplit::Kuhn`], the P1 Galerkin matrix is
//! `Aᵢⱼ = Σₑ (ε Vₑ ∇φᵢ · ∇φⱼ + (Vₑ/4) w · ∇φⱼ)`, because `∫ₑ φᵢ dx = Vₑ/4` and `∇φⱼ` is constant
//! on a cell. The convection part `C` restricted to the interior vertices is skew-symmetric in
//! exact arithmetic: `Cᵢⱼ + Cⱼᵢ = ∫ w · ∇(φᵢ φⱼ) dx = ∮ (w · n) φᵢ φⱼ ds = 0`, since w is
//! constant and `φᵢ φⱼ` vanishes on the boundary when i is interior. With the diffusion part
//! `εK` symmetric, `⟨K, C⟩_F = 0`, so `‖A − Aᵀ‖_F / ‖A‖_F = 2t / √(1 + t²)` with
//! `t = ‖C‖_F / ‖εK‖_F`, a ratio that grows from 0 towards 2 with |w|.

use caekit_mesh::TetraMesh;

use crate::generate::mesh::{CubeSplit, is_boundary_vertex, restrict, unit_cube};
use crate::matrix::SparseMatrix;

/// The 1D Galerkin system of [the module](self): the matrix of the `N − 1` interior nodes in
/// ascending order of x and the right-hand side that carries the two end values.
#[derive(Debug, Clone)]
pub struct ConvectionDiffusion1d {
    /// Interior rows `(−εN − w/2, 2εN, −εN + w/2)` in m/s, with `ε/h` formed as `ε N`.
    pub matrix: SparseMatrix,
    /// `(εN + w/2) u(0)` in the first row, `(εN − w/2) u(1)` in the last, zero elsewhere; in
    /// m/s times the unit of u. A single interior node gets both.
    pub rhs: Vec<f64>,
}

/// Assembles the 1D system for `cells` cells of width `1/cells` m, diffusivity `diffusivity`
/// (ε, m²/s), velocity `velocity` (w, m/s, positive towards x = 1) and end values `left` = u(0)
/// and `right` = u(1).
///
/// Returns `None` unless `cells ≥ 2` (at least one unknown), ε is positive and finite, and w and
/// both end values are finite. The matrix is nonsymmetric whenever `w ≠ 0`; its symmetric part is
/// `ε/h` times `tridiag(−1, 2, −1)`, which is positive definite, so the system is nonsingular for
/// every w.
pub fn convection_diffusion_1d(
    cells: usize,
    diffusivity: f64,
    velocity: f64,
    left: f64,
    right: f64,
) -> Option<ConvectionDiffusion1d> {
    if cells < 2
        || !(diffusivity.is_finite() && diffusivity > 0.0)
        || !velocity.is_finite()
        || !left.is_finite()
        || !right.is_finite()
    {
        return None;
    }
    let n = cells - 1;
    // ε/h with h = 1/N, formed as ε N so that it takes one rounding, not two.
    let diffusion = diffusivity * cells as f64;
    let half_velocity = velocity / 2.0;
    let lower = -diffusion - half_velocity;
    let diagonal = 2.0 * diffusion;
    let upper = -diffusion + half_velocity;
    let mut triplets = Vec::with_capacity(3 * n);
    for i in 0..n {
        if i > 0 {
            triplets.push((i, i - 1, lower));
        }
        triplets.push((i, i, diagonal));
        if i + 1 < n {
            triplets.push((i, i + 1, upper));
        }
    }
    let matrix = SparseMatrix::from_triplets(n, triplets)
        .expect("the tridiagonal triplets lie inside the n x n matrix");
    let mut rhs = vec![0.0; n];
    rhs[0] -= lower * left;
    rhs[n - 1] -= upper * right;
    Some(ConvectionDiffusion1d { matrix, rhs })
}

/// The velocity w, in m/s, for which the 1D ratio `r = (1 + Pe)/(1 − Pe)` equals `p/q` on a grid
/// of `cells` cells with diffusivity ε: `Pe = (p − q)/(p + q)`, so `w = 2 ε N (p − q)/(p + q)`.
///
/// Returns `None` when `q ≤ 0`, `p = 0` (r = 0, Pe = −1), `p + q = 0` (r = −1, Pe infinite),
/// `cells = 0`, or ε is not positive and finite. `p = q` gives w = 0 (r = 1, pure diffusion).
///
/// It also returns `None` when `|p| + q` or `cells` exceeds `2^53`. Below that bound the integers
/// `N`, `p − q` and `p + q` convert to binary64 exactly, so the value is formed with three
/// products and one quotient, each rounded once, and the first product `2 ε` is exact. The sums
/// are formed in `i128`, so no input overflows.
pub fn velocity_for_ratio(cells: usize, diffusivity: f64, p: i64, q: i64) -> Option<f64> {
    const EXACT_INTEGER_LIMIT: i128 = 1 << 53;
    let (p, q) = (i128::from(p), i128::from(q));
    if q <= 0 || p == 0 || p + q == 0 || cells == 0 {
        return None;
    }
    if p.abs() + q > EXACT_INTEGER_LIMIT || !u64::try_from(cells).is_ok_and(|n| n <= 1 << 53) {
        return None;
    }
    if !(diffusivity.is_finite() && diffusivity > 0.0) {
        return None;
    }
    Some(2.0 * diffusivity * cells as f64 * (p - q) as f64 / (p + q) as f64)
}

/// The exact discrete 1D solution for `r = p/q`, as integers at the `N + 1` grid nodes
/// `i = 0, …, N`: `Uᵢ = α q^N + β pⁱ q^(N−i)`, which is `q^N (α + β rⁱ)`.
///
/// Every `Uᵢ` satisfies the interior rows exactly. With `Pe = (p − q)/(p + q)`, scaling row i
/// of [the module](self) by `(p + q)/2` turns `−(1 + Pe), 2, −(1 − Pe)` into the integers
/// `−p, p + q, −q`. The constant gives `−p + (p + q) − q = 0`, and the mode `pⁱ q^(N−i)` gives
/// `−p·p^(i−1) q^(N−i+1) + (p + q) pⁱ q^(N−i) − q·p^(i+1) q^(N−i−1) = pⁱ q^(N−i) (−q + p + q − p)
/// = 0`. The end values of the matching boundary problem are `U₀` and `U_N`; dividing every value
/// by a common scale keeps them a solution.
///
/// Returns `None` when `q ≤ 0`, `cells = 0`, or any intermediate overflows `i128`; for
/// `|p|, q ≤ 5` and `α = β = 1` that allows `cells ≤ 54`, since `2 · 5^54 ≈ 1.1e38` is below
/// `i128::MAX ≈ 1.7e38` and `5^55 ≈ 2.8e38` is not.
pub fn exact_ratio_solution(
    cells: usize,
    p: i64,
    q: i64,
    alpha: i64,
    beta: i64,
) -> Option<Vec<i128>> {
    if q <= 0 || cells == 0 {
        return None;
    }
    let (p, q) = (i128::from(p), i128::from(q));
    let exponent = u32::try_from(cells).ok()?;
    let q_n = q.checked_pow(exponent)?;
    let constant = i128::from(alpha).checked_mul(q_n)?;
    (0..=exponent)
        .map(|i| {
            let mode = p
                .checked_pow(i)?
                .checked_mul(q.checked_pow(exponent - i)?)?;
            constant.checked_add(i128::from(beta).checked_mul(mode)?)
        })
        .collect()
}

/// The 3D G6 system on the Kuhn cube with Dirichlet conditions on every boundary vertex: the
/// interior vertices are the unknowns, numbered as [`restrict`] numbers them.
#[derive(Debug, Clone)]
pub struct CubeConvection {
    /// Subcubes per edge, k; the mesh width is `h = 1/k` m.
    pub divisions: usize,
    /// The mesh, [`unit_cube`] with [`CubeSplit::Kuhn`].
    pub mesh: TetraMesh,
    /// `A = εK + C` on the interior vertices, accumulated cell by cell from the combined element
    /// entries `ε Vₑ ∇φᵢ·∇φⱼ + (Vₑ/4) w·∇φⱼ`, local rows and columns ascending; in m³/s.
    pub matrix: SparseMatrix,
    /// The diffusion part `εK` alone on the interior vertices, symmetric; in m³/s.
    pub diffusion: SparseMatrix,
    /// The convection part `C` alone on the interior vertices, `Cᵢⱼ = Σₑ (Vₑ/4) w·∇φⱼ`,
    /// skew-symmetric up to rounding; in m³/s.
    pub convection: SparseMatrix,
    /// Original vertex index of each unknown, ascending.
    pub interior: Vec<usize>,
    /// The full matrix A on all vertices, before the Dirichlet restriction, indexed by vertex; its
    /// boundary columns carry the Dirichlet values into a right-hand side.
    pub full: SparseMatrix,
    /// `Mᵢ = Σₑ∋ᵢ Vₑ/4`, the integral `∫ φᵢ dx` of every vertex, in m³.
    pub lumped_mass: Vec<f64>,
}

/// Builds the 3D G6 system for `divisions` subcubes per edge, diffusivity `diffusivity` (ε,
/// m²/s) and constant velocity `velocity` (w, m/s).
///
/// Returns `None` unless `2 ≤ divisions ≤ 64` (at least one interior vertex; the upper limit
/// keeps the generator within the CI and local tiers), ε is positive and finite and every
/// component of w is finite.
pub fn convection_diffusion_cube(
    divisions: usize,
    diffusivity: f64,
    velocity: [f64; 3],
) -> Option<CubeConvection> {
    if !(2..=64).contains(&divisions)
        || !(diffusivity.is_finite() && diffusivity > 0.0)
        || !velocity.iter().all(|w| w.is_finite())
    {
        return None;
    }
    let mesh = unit_cube(divisions, CubeSplit::Kuhn);
    let size = mesh.vertices_m.len();
    let topology = mesh
        .check("mesh")
        .expect("the Kuhn split of the unit cube is a valid mesh for every k >= 1");
    let mut combined = Vec::with_capacity(16 * mesh.cells.len());
    let mut diffusion = Vec::with_capacity(16 * mesh.cells.len());
    let mut convection = Vec::with_capacity(16 * mesh.cells.len());
    let mut lumped_mass = vec![0.0; size];
    for (tet, nodes) in topology.elements.iter().zip(&mesh.cells) {
        let quarter = tet.volume / 4.0;
        for (a, &row) in nodes.iter().enumerate() {
            lumped_mass[row] += quarter;
            for (b, &column) in nodes.iter().enumerate() {
                let gradient = tet.gradients[b];
                let stiffness: f64 = (0..3)
                    .map(|axis| tet.gradients[a][axis] * gradient[axis])
                    .sum();
                let transport: f64 = (0..3).map(|axis| velocity[axis] * gradient[axis]).sum();
                let d = diffusivity * (tet.volume * stiffness);
                let c = quarter * transport;
                combined.push((row, column, d + c));
                diffusion.push((row, column, d));
                convection.push((row, column, c));
            }
        }
    }
    let fixed: Vec<bool> = (0..size)
        .map(|i| is_boundary_vertex(divisions, i))
        .collect();
    let (matrix, interior) = restrict(size, &combined, &fixed);
    let (diffusion, _) = restrict(size, &diffusion, &fixed);
    let (convection, _) = restrict(size, &convection, &fixed);
    let full = SparseMatrix::from_triplets(size, combined)
        .expect("element triplets index vertices of the mesh");
    Some(CubeConvection {
        divisions,
        mesh,
        matrix,
        diffusion,
        convection,
        interior,
        full,
        lumped_mass,
    })
}

/// The Frobenius norm `√(Σ aᵢⱼ²)` of the stored entries, summed in row order.
pub fn frobenius_norm(a: &SparseMatrix) -> f64 {
    a.entries()
        .map(|(_, _, value)| value * value)
        .sum::<f64>()
        .sqrt()
}

/// The Frobenius norm of `A − Aᵀ` over the union of the stored positions of A and Aᵀ.
pub fn skew_norm(a: &SparseMatrix) -> f64 {
    a.entries()
        .map(|(i, j, value)| {
            let difference = value - a.get(j, i);
            // A position whose transpose is not stored meets its partner only here, so both
            // halves of the pair are counted from this side.
            if a.row(j).0.binary_search(&i).is_ok() {
                difference * difference
            } else {
                2.0 * difference * difference
            }
        })
        .sum::<f64>()
        .sqrt()
}
