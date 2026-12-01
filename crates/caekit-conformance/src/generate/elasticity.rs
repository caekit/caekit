//! G4 and the elastic part of G7: isotropic linear elasticity with linear tetrahedra on the
//! Kuhn unit cube.
//!
//! Units are SI: coordinates in m, Lamé parameters in Pa, stiffness entries in N/m,
//! displacements in m, nodal forces in N and body forces in N/m³. Unknowns are numbered
//! vertex-major, `3 v + c` for component `c` (0 = x, 1 = y, 2 = z) of vertex `v` ([`dof`]).
//!
//! The element stiffness is `Vₑ Bᵀ C B`. For vertices `a`, `b` of a cell with the shape-function
//! gradients `g` of [`TetraMesh::check`], components `i` and `j`, it is
//!
//! `K(a,i)(b,j) = Vₑ (μ gₐⱼ g_bᵢ + λ gₐᵢ g_bⱼ + δᵢⱼ μ gₐ · g_b)`,
//!
//! the bilinear form `a(u, v) = ∫ λ (∇·u)(∇·v) + 2 μ ε(u) : ε(v)` of the Navier equation
//! `μ Δu + (λ + μ) ∇(∇·u) + f = 0` in the body. Each product of two gradient components is formed
//! before it is scaled by a Lamé parameter, so the entry at `(b,j)(a,i)` is computed from the
//! same rounded operands in the same order and the assembled matrix is symmetric bit for bit;
//! the order `(μ gₐⱼ) g_bᵢ` would round the two transposed entries differently.

use caekit_mesh::TetraMesh;
use caekit_types::Error;

use crate::generate::mesh::{CubeSplit, is_boundary_vertex, restrict, unit_cube};
use crate::harness::{ExactSolution, Problem};
use crate::matrix::SparseMatrix;

/// The largest number of subcubes per edge the cube generators accept.
///
/// The free triplet list holds `6 k³ · 144` entries, 28.3 million at k = 32 (about 0.7 GB); a
/// larger cube is not a conformance problem this crate needs, and the limit keeps every index
/// computation far from `usize` overflow on 32-bit targets.
pub const MAX_DIVISIONS: usize = 32;

/// Validated Lamé parameters of an isotropic linear elastic material.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Lame {
    lambda_pa: f64,
    mu_pa: f64,
}

impl Lame {
    /// Checks and stores the first Lamé parameter `λ` and the shear modulus `μ`, both in Pa.
    ///
    /// Both must be finite, `μ > 0` and the bulk modulus `λ + 2μ/3` must be positive, which is
    /// written `3λ + 2μ > 0`. Together they make the strain energy positive for every strain
    /// that is not zero, and they imply `λ + μ > μ/3 > 0`, which the bound of
    /// [`DirichletCube::inverse_norm_two_bound`] uses. A negative `λ` is allowed.
    pub fn new(lambda_pa: f64, mu_pa: f64) -> Result<Self, Error> {
        if !lambda_pa.is_finite() {
            return Err(Error::invalid("lame.lambda_pa", "must be finite"));
        }
        if !(mu_pa.is_finite() && mu_pa > 0.0) {
            return Err(Error::invalid("lame.mu_pa", "must be positive and finite"));
        }
        let bulk = 3.0 * lambda_pa + 2.0 * mu_pa;
        if !(bulk.is_finite() && bulk > 0.0) {
            return Err(Error::invalid(
                "lame.lambda_pa",
                "3 lambda + 2 mu must be positive and finite",
            ));
        }
        Ok(Self { lambda_pa, mu_pa })
    }

    /// The first Lamé parameter `λ` in Pa.
    pub fn lambda_pa(self) -> f64 {
        self.lambda_pa
    }

    /// The shear modulus `μ` in Pa; positive.
    pub fn mu_pa(self) -> f64 {
        self.mu_pa
    }
}

/// Index of component `component` (0 = x, 1 = y, 2 = z) of vertex `vertex` in the vertex-major
/// numbering: `3 vertex + component`.
pub fn dof(vertex: usize, component: usize) -> usize {
    3 * vertex + component
}

/// The triplets of the free (Neumann) stiffness matrix of `mesh`, in N/m, with no boundary
/// condition.
///
/// The triplets come cell by cell in mesh order; within a cell, local vertex `a`, then `b`, then
/// component `i`, then `j` ascending, at row [`dof`]`(a, i)` and column [`dof`]`(b, j)`. Every
/// cell adds all 144 positions of its 12 × 12 block, also those whose value is 0.0, so the
/// pattern of the assembled matrix is the vertex adjacency with each position widened to a
/// 3 × 3 block. Returns the mesh error when [`TetraMesh::check`] rejects the mesh.
pub fn stiffness_triplets(mesh: &TetraMesh, lame: Lame) -> Result<Vec<(usize, usize, f64)>, Error> {
    element_triplets(mesh, lame, false)
}

/// The triplets of the rounding scale of [`stiffness_triplets`]: in the same order and at the
/// same positions, `Vₑ (μ |gₐⱼ g_bᵢ| + |λ| |gₐᵢ g_bⱼ| + δᵢⱼ μ Σₓ |gₐₓ g_bₓ|)`, in N/m.
///
/// Each term of an element entry is replaced by its absolute value, so the assembled matrix
/// `|K|ₑ` bounds every sum, within an element or across elements, before cancellation. A
/// first-order rounding analysis of the assembly bounds `|fl(Kᵢⱼ) − Kᵢⱼ|` by a modest multiple of
/// `ε |K|ₑᵢⱼ`; the tests state and measure that multiple.
pub fn stiffness_magnitude_triplets(
    mesh: &TetraMesh,
    lame: Lame,
) -> Result<Vec<(usize, usize, f64)>, Error> {
    element_triplets(mesh, lame, true)
}

fn element_triplets(
    mesh: &TetraMesh,
    lame: Lame,
    magnitude: bool,
) -> Result<Vec<(usize, usize, f64)>, Error> {
    let topology = mesh.check("mesh")?;
    let (lambda, mu) = (lame.lambda_pa, lame.mu_pa);
    let term = |value: f64| if magnitude { value.abs() } else { value };
    let mut triplets = Vec::with_capacity(144 * mesh.cells.len());
    for (tet, nodes) in topology.elements.iter().zip(&mesh.cells) {
        let g = &tet.gradients;
        for (a, &node_a) in nodes.iter().enumerate() {
            for (b, &node_b) in nodes.iter().enumerate() {
                let gradient_dot: f64 = (0..3).map(|x| term(g[a][x] * g[b][x])).sum();
                for i in 0..3 {
                    for j in 0..3 {
                        let shear = mu * term(g[a][j] * g[b][i]);
                        let dilatation = term(lambda) * term(g[a][i] * g[b][j]);
                        let diagonal = if i == j { mu * gradient_dot } else { 0.0 };
                        triplets.push((
                            dof(node_a, i),
                            dof(node_b, j),
                            tet.volume * (shear + dilatation + diagonal),
                        ));
                    }
                }
            }
        }
    }
    Ok(triplets)
}

fn check_divisions(divisions: usize, minimum: usize) -> Result<(), Error> {
    if divisions < minimum || divisions > MAX_DIVISIONS {
        return Err(Error::invalid(
            "divisions",
            format!("must lie between {minimum} and {MAX_DIVISIONS}"),
        ));
    }
    Ok(())
}

/// The Kuhn unit cube [`unit_cube`]`(divisions, CubeSplit::Kuhn)` used by every cube of this
/// module.
///
/// `divisions` must lie in `1..=`[`MAX_DIVISIONS`].
pub fn kuhn_cube(divisions: usize) -> Result<TetraMesh, Error> {
    check_divisions(divisions, 1)?;
    Ok(unit_cube(divisions, CubeSplit::Kuhn))
}

/// The free stiffness matrix of the Kuhn cube with `divisions` subcubes per edge, of size
/// `3 (k+1)³` (G7, singular).
///
/// Its null space is spanned by the six [`rigid_body_modes`]: a field with zero strain energy has
/// zero strain in every cell, so it is an infinitesimal rigid motion on each cell, and two cells
/// that share a face share three non-collinear vertices, which fix that motion; the mesh is
/// connected through faces, so one rigid motion holds everywhere. `divisions` must lie in
/// `1..=`[`MAX_DIVISIONS`].
pub fn free_stiffness(divisions: usize, lame: Lame) -> Result<SparseMatrix, Error> {
    let mesh = kuhn_cube(divisions)?;
    let triplets = stiffness_triplets(&mesh, lame)?;
    Ok(
        SparseMatrix::from_triplets(3 * mesh.vertices_m.len(), triplets)
            .expect("element dofs index vertices of the mesh"),
    )
}

/// The six rigid-body modes of the Kuhn cube with `divisions` subcubes per edge, as nodal fields
/// in the [`dof`] numbering, in m per unit amplitude.
///
/// In order: the unit translations along x, y and z, then the infinitesimal rotations
/// `ω × (p − c)` with `ω` = eₓ, e_y, e_z about the cube centre `c = (½, ½, ½)`. The rotation about
/// x is `(0, −(z − ½), y − ½)`, about y `(z − ½, 0, −(x − ½))`, about z `(−(y − ½), x − ½, 0)`.
/// Each mode has zero strain, so its strain energy and its product with the free stiffness are
/// zero in exact arithmetic. For `divisions` a power of two every value is exact in binary64.
/// `divisions` must lie in `1..=`[`MAX_DIVISIONS`].
pub fn rigid_body_modes(divisions: usize) -> Result<[Vec<f64>; 6], Error> {
    let mesh = kuhn_cube(divisions)?;
    let vertices = &mesh.vertices_m;
    let modes = std::array::from_fn(|mode| {
        nodal_field(vertices, |p| {
            let [x, y, z] = p.map(|c| c - 0.5);
            match mode {
                0 => [1.0, 0.0, 0.0],
                1 => [0.0, 1.0, 0.0],
                2 => [0.0, 0.0, 1.0],
                3 => [0.0, -z, y],
                4 => [z, 0.0, -x],
                _ => [-y, x, 0.0],
            }
        })
    });
    Ok(modes)
}

/// The nodal values of a displacement field `field(p)`, in m, at every vertex, in the [`dof`]
/// numbering.
pub fn nodal_field(vertices_m: &[[f64; 3]], field: impl Fn([f64; 3]) -> [f64; 3]) -> Vec<f64> {
    vertices_m.iter().flat_map(|&p| field(p)).collect()
}

/// A displacement field, in m, of degree at most two:
/// `uᵢ(p) = cᵢ + Σⱼ Lᵢⱼ pⱼ + Σⱼₖ Qᵢⱼₖ pⱼ pₖ`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PolynomialField {
    /// The constant part `c`, in m.
    pub constant: [f64; 3],
    /// The linear part `L`, dimensionless: `linear[i][j]` multiplies `pⱼ` in `uᵢ`.
    pub linear: [[f64; 3]; 3],
    /// The quadratic part `Q`, in 1/m: `quadratic[i][j][k]` multiplies `pⱼ pₖ` in `uᵢ`. It need
    /// not be symmetric in `j` and `k`.
    pub quadratic: [[[f64; 3]; 3]; 3],
}

impl PolynomialField {
    /// The affine field `c + L p`, whose quadratic part is zero.
    pub fn affine(constant: [f64; 3], linear: [[f64; 3]; 3]) -> Self {
        Self {
            constant,
            linear,
            quadratic: [[[0.0; 3]; 3]; 3],
        }
    }

    /// The value at `p`, summed as `c + Σⱼ Lᵢⱼ pⱼ + Σⱼ Σₖ Qᵢⱼₖ pⱼ pₖ`, j and k ascending, with only
    /// `+` and `×`, so it is exact when every term and partial sum is representable.
    pub fn at(&self, p: [f64; 3]) -> [f64; 3] {
        std::array::from_fn(|i| {
            let mut value = self.constant[i];
            for (l, pj) in self.linear[i].iter().zip(p) {
                value += l * pj;
            }
            for (row, pj) in self.quadratic[i].iter().zip(p) {
                for (q, pk) in row.iter().zip(p) {
                    value += q * pj * pk;
                }
            }
            value
        })
    }

    /// The constant body force `f`, in N/m³, for which this field solves the Navier equation
    /// `μ Δu + (λ + μ) ∇(∇·u) + f = 0`.
    ///
    /// With `∂ⱼ∂ₖ uᵢ = Qᵢⱼₖ + Qᵢₖⱼ`: `Δuᵢ = 2 Σⱼ Qᵢⱼⱼ` and `∂ᵢ(∇·u) = Σⱼ (Qⱼⱼᵢ + Qⱼᵢⱼ)`, so
    /// `fᵢ = −(2 μ Σⱼ Qᵢⱼⱼ + (λ + μ) Σⱼ (Qⱼⱼᵢ + Qⱼᵢⱼ))`. An affine field gives zero. The force
    /// points along the positive axes when positive and acts on the body.
    pub fn body_force(&self, lame: Lame) -> [f64; 3] {
        let q = &self.quadratic;
        std::array::from_fn(|i| {
            let laplacian: f64 = (0..3).map(|j| 2.0 * q[i][j][j]).sum();
            let grad_div: f64 = (0..3).map(|j| q[j][j][i] + q[j][i][j]).sum();
            -(lame.mu_pa * laplacian + (lame.lambda_pa + lame.mu_pa) * grad_div)
        })
    }
}

/// The consistent nodal load, in N, of a body force `force(p)` in N/m³ that is affine in the
/// position `p` (m): `Fₐ = Σₑ (Vₑ / 20) (f(pₐ) + Σ_b f(p_b))` over the cells `e` that hold vertex
/// `a`, `b` running over the four vertices of the cell, accumulated in cell order.
///
/// An affine force is `Σ_b f(p_b) λ_b` on a cell, and `∫ λₐ λ_b = Vₑ (1 + δₐ_b) / 20`, so the load
/// is the exact integral `∫ φₐ f` up to the rounding of the volumes and the sums. A constant force
/// gives `(Vₑ / 4) f` per cell. A force of higher degree is integrated through its values at the
/// vertices, which is not exact. Returns the mesh error when [`TetraMesh::check`] rejects the
/// mesh.
pub fn body_force_load(
    mesh: &TetraMesh,
    force: impl Fn([f64; 3]) -> [f64; 3],
) -> Result<Vec<f64>, Error> {
    let topology = mesh.check("mesh")?;
    let at_vertices: Vec<[f64; 3]> = mesh.vertices_m.iter().map(|&p| force(p)).collect();
    let mut load = vec![0.0; 3 * mesh.vertices_m.len()];
    for (tet, nodes) in topology.elements.iter().zip(&mesh.cells) {
        let weight = tet.volume / 20.0;
        let sum: [f64; 3] = std::array::from_fn(|i| {
            nodes
                .iter()
                .map(|&node| at_vertices[node][i])
                .fold(0.0, |sum, f| sum + f)
        });
        for &node in nodes {
            for i in 0..3 {
                load[dof(node, i)] += weight * (at_vertices[node][i] + sum[i]);
            }
        }
    }
    Ok(load)
}

/// G4: the Kuhn unit cube with every displacement component prescribed on the whole boundary.
///
/// The unknowns are the three components of the `(k−1)³` interior vertices, `3 (k−1)³` in all,
/// numbered in ascending order of their [`dof`] index in the free numbering. Every stored position
/// of the scalar G1 Laplacian becomes a 3 × 3 block here, because each cell adds all nine
/// component pairs for every vertex pair it adds once in the scalar case, and positions whose
/// value is 0.0 stay stored; the stored entries are therefore exactly nine times those of G1 at
/// the same `k`.
#[derive(Debug, Clone)]
pub struct DirichletCube {
    /// Subcubes per edge, `k`, in `2..=`[`MAX_DIVISIONS`].
    pub divisions: usize,
    /// The material.
    pub lame: Lame,
    /// The mesh, [`kuhn_cube`]`(k)`.
    pub mesh: TetraMesh,
    /// The free stiffness, of size `3 (k+1)³`, in N/m.
    pub free: SparseMatrix,
    /// The stiffness of the interior unknowns, of size `3 (k−1)³`, in N/m; symmetric and positive
    /// definite.
    pub matrix: SparseMatrix,
    /// For each interior unknown, its index in the free numbering, ascending.
    pub interior: Vec<usize>,
}

impl DirichletCube {
    /// Assembles the cube with `divisions` subcubes per edge.
    ///
    /// `divisions` must lie in `2..=`[`MAX_DIVISIONS`]; k = 1 has no interior vertex.
    pub fn new(divisions: usize, lame: Lame) -> Result<Self, Error> {
        check_divisions(divisions, 2)?;
        let mesh = unit_cube(divisions, CubeSplit::Kuhn);
        let triplets = stiffness_triplets(&mesh, lame)?;
        let size = 3 * mesh.vertices_m.len();
        let free = SparseMatrix::from_triplets(size, triplets)
            .expect("element dofs index vertices of the mesh");
        let fixed: Vec<bool> = (0..size)
            .map(|d| is_boundary_vertex(divisions, d / 3))
            .collect();
        // Restricting the accumulated free entries gives the same values as restricting the
        // triplets: each position is summed over the same cells in the same order either way.
        let entries: Vec<_> = free.entries().collect();
        let (matrix, interior) = restrict(size, &entries, &fixed);
        Ok(Self {
            divisions,
            lame,
            mesh,
            free,
            matrix,
            interior,
        })
    }

    /// The right-hand side of the interior equations, in N, for the nodal values `prescribed`
    /// (m, free numbering, only the boundary entries are read) and the nodal load `load` (N, free
    /// numbering, only the interior entries are read).
    ///
    /// Row `r` of interior unknown `d` is `load[d] − Σⱼ K_dⱼ prescribed[j]` over the boundary
    /// columns `j` of row `d` of the free matrix, ascending, subtracted one by one.
    ///
    /// # Panics
    ///
    /// If `prescribed` or `load` does not have one entry per free unknown.
    pub fn rhs(&self, prescribed: &[f64], load: &[f64]) -> Vec<f64> {
        let size = self.free.size();
        assert_eq!(prescribed.len(), size, "one prescribed value per unknown");
        assert_eq!(load.len(), size, "one load per unknown");
        self.interior
            .iter()
            .map(|&d| {
                let (columns, values) = self.free.row(d);
                columns
                    .iter()
                    .zip(values)
                    .filter(|&(&j, _)| is_boundary_vertex(self.divisions, j / 3))
                    .fold(load[d], |sum, (&j, &k)| sum - k * prescribed[j])
            })
            .collect()
    }

    /// The interior entries of a field in the free numbering, in the order of the unknowns.
    ///
    /// # Panics
    ///
    /// If `field` does not have one entry per free unknown.
    pub fn interior_values(&self, field: &[f64]) -> Vec<f64> {
        assert_eq!(field.len(), self.free.size(), "one value per unknown");
        self.interior.iter().map(|&d| field[d]).collect()
    }

    /// A lower bound of the smallest eigenvalue of [`DirichletCube::matrix`] in exact arithmetic,
    /// in N/m, derived without trigonometric functions.
    ///
    /// For a field `u` that vanishes on the boundary, integration by parts gives
    /// `∫ ∇u : ∇uᵀ = ∫ (∇·u)²`, so `a(u, u) = μ ‖∇u‖² + (λ + μ) ‖∇·u‖² ≥ μ ‖∇u‖²` because
    /// `λ + μ > 0` ([`Lame::new`]). Linear tetrahedral fields that vanish on the boundary are such
    /// fields, so the matrix minus `μ` times the scalar G1 Laplacian on each component is positive
    /// semidefinite. The G1 matrix is `h` times the 7-point stencil (docs/conformance.md, G1;
    /// the elasticity test re-measures it), whose smallest eigenvalue is
    /// `(12/k) sin²(π/(2k))` with `h = 1/k`. Since `π/2 > 1.5` and `sin s ≥ s − s³/6` for
    /// `s ≥ 0`, `sin(π/(2k)) ≥ s − s³/6` with `s = 1.5/k`. The result is
    /// `μ (12/k) (s − s³/6)²`.
    pub fn smallest_eigenvalue_lower_bound(&self) -> f64 {
        let k = self.divisions as f64;
        let s = 1.5 / k;
        let sine = s - s * s * s / 6.0;
        self.lame.mu_pa * (12.0 / k) * sine * sine
    }

    /// An upper bound of `‖A⁻¹‖₂` for the assembled binary64 matrix `A`, in m/N:
    /// `2 / λ_low` with `λ_low` from [`DirichletCube::smallest_eigenvalue_lower_bound`].
    ///
    /// The factor 2 covers the rounding of the assembly: the binary64 matrix differs from the
    /// exact one by a symmetric `ΔA`, and by Weyl's inequality its smallest eigenvalue is at least
    /// `λ_low − ‖ΔA‖₂`, so the bound holds while `‖ΔA‖₂ ≤ λ_low / 2`. The tests check that
    /// condition with [`stiffness_magnitude_triplets`]; it holds with many orders of magnitude to
    /// spare.
    pub fn inverse_norm_two_bound(&self) -> f64 {
        2.0 / self.smallest_eigenvalue_lower_bound()
    }

    /// A problem `A x = b` with the manufactured integer solution `x*ᵣ = (7 r mod 11) − 5`, in m,
    /// and `b = A x*` computed in binary64.
    ///
    /// The exact solution carries `‖A⁻¹‖∞ ≤ √n ‖A⁻¹‖₂` from
    /// [`DirichletCube::inverse_norm_two_bound`], which turns on the harness's forward error
    /// check. The values are integers between −5 and 5, so `x*` is exact, and the generation uses
    /// only `+ − × ÷` and `sqrt`, as C11 requires for bitwise determinism.
    pub fn manufactured_problem(&self) -> Problem {
        let n = self.matrix.size();
        let x: Vec<f64> = (0..n).map(|r| ((7 * r) % 11) as f64 - 5.0).collect();
        let rhs = self.matrix.multiply(&x);
        Problem {
            singular_pivot: None,
            name: format!("G4 elasticity Kuhn k={} manufactured", self.divisions),
            matrix: self.matrix.clone(),
            rhs,
            exact: Some(ExactSolution {
                x,
                rhs_rounded: true,
                inverse_norm_inf: Some((n as f64).sqrt() * self.inverse_norm_two_bound()),
                rcond: None,
            }),
        }
    }

    /// The problem whose boundary values come from the displacement field `displacement(p)`, in m,
    /// and whose load is [`body_force_load`] of `force(p)`, in N/m³, which must be affine.
    ///
    /// When `force` is the body force of `displacement` under the Navier equation, the exact
    /// solution of the continuous problem is `displacement`. The problem carries no
    /// [`ExactSolution`], because the binary64 right-hand side is not `A x*` rounded and the
    /// discrete solution equals the nodal values only for the fields the tests derive it for; the
    /// tests bound the nodal error themselves.
    pub fn field_problem(
        &self,
        name: &str,
        displacement: impl Fn([f64; 3]) -> [f64; 3],
        force: impl Fn([f64; 3]) -> [f64; 3],
    ) -> Problem {
        let prescribed = nodal_field(&self.mesh.vertices_m, displacement);
        let load = body_force_load(&self.mesh, force)
            .expect("the Kuhn cube passed the mesh check in DirichletCube::new");
        Problem {
            singular_pivot: None,
            name: format!("G4 elasticity Kuhn k={} {name}", self.divisions),
            matrix: self.matrix.clone(),
            rhs: self.rhs(&prescribed, &load),
            exact: None,
        }
    }

    /// The problem of a [`PolynomialField`] of degree at most two: its values on the boundary and
    /// its constant body force ([`PolynomialField::body_force`]).
    pub fn polynomial_problem(&self, name: &str, field: &PolynomialField) -> Problem {
        let force = field.body_force(self.lame);
        self.field_problem(name, |p| field.at(p), |_| force)
    }
}
