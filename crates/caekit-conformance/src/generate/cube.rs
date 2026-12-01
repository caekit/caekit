//! G1 and G3: the linear tetrahedral Laplacian of the unit cube with homogeneous Dirichlet
//! conditions on the whole boundary, on the Kuhn split (G1) and on the alternating five-tet
//! split (G3) of docs/conformance.md.
//!
//! Both families are built by [`laplacian_triplets`], the assembly path of the
//! `heat_conduction` solver, on [`unit_cube`], and restricted to the interior vertices by
//! [`restrict`]. Every reference answer here is derived on paper and stated where it is used:
//! the stencil each family assembles to, its exact pattern size, and a rigorous lower bound of
//! the smallest eigenvalue that turns a manufactured solution into a forward error check.
//!
//! This module forms matrices and right-hand sides with only `+`, `−`, `×` and `÷` from the
//! vertex coordinates `i / k`; `sin`, π and the square root enter only the eigenvalue and
//! inverse norm bounds, which no digest covers. The mesh
//! check that computes element volumes and gradients forms edge lengths with a power-of-two
//! scaling and a correctly rounded square root (`caekit-mesh`, `tetra.rs`), so the assembled bits
//! are the same on every platform for every k.

use std::f64::consts::PI;

use caekit_mesh::TetraMesh;

use crate::generate::mesh::{
    CubeSplit, is_boundary_vertex, laplacian_triplets, restrict, unit_cube,
};
use crate::harness::{ExactSolution, Problem};
use crate::matrix::SparseMatrix;

/// Smallest number of subcubes per edge, k, accepted by the generators: k = 2 is the first
/// size with an interior vertex, n = (k − 1)³ = 1.
pub const MIN_DIVISIONS: usize = 2;

/// Largest number of subcubes per edge, k, accepted by the generators.
///
/// At k = 64 the Kuhn mesh has 6 k³ = 1 572 864 cells and 16 triplets per cell, about 600 MB of
/// triplets, which is the most a suite problem should ask of a test machine. The bench tier of
/// docs/conformance.md stops at k = 40.
pub const MAX_DIVISIONS: usize = 64;

/// Relative slack by which an analytic eigenvalue bound that is evaluated with `sin`, or with π,
/// is lowered before use.
///
/// Rust leaves the precision of `f64::sin` unspecified; common implementations are within one
/// unit in the last place. The bound is formed by fewer than ten further roundings of at most
/// u = ε/2 each. 1e-12 is about 4500 ε, so it covers an implementation that is off by thousands
/// of units in the last place, while it changes a forward error bound by a negligible amount.
pub const EIGENVALUE_SLACK: f64 = 1.0e-12;

/// One of the two families of this module, the Dirichlet Laplacian of the unit cube on a given
/// split.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CubeFamily {
    /// G1, the Kuhn split of six tetrahedra per subcube ([`CubeSplit::Kuhn`]).
    Kuhn,
    /// G3, the alternating split of five tetrahedra per subcube
    /// ([`CubeSplit::FiveAlternating`]).
    FiveAlternating,
}

impl CubeFamily {
    /// The split of every subcube.
    pub fn split(self) -> CubeSplit {
        match self {
            Self::Kuhn => CubeSplit::Kuhn,
            Self::FiveAlternating => CubeSplit::FiveAlternating,
        }
    }

    /// The family identifier of docs/conformance.md, `G1` or `G3`.
    pub fn id(self) -> &'static str {
        match self {
            Self::Kuhn => "G1",
            Self::FiveAlternating => "G3",
        }
    }

    /// The number of stored entries of the Dirichlet matrix of this family with `divisions`
    /// subcubes per edge, structural zeros included; `None` outside
    /// [`MIN_DIVISIONS`]`..=`[`MAX_DIVISIONS`].
    ///
    /// With m = k − 1 interior vertices per axis, an entry is stored for every pair of interior
    /// vertices joined by a mesh edge, in both orders, plus the m³ diagonal entries.
    ///
    /// - Axis edges, in both splits: 3 m²(m − 1) pairs.
    /// - Face diagonals: the Kuhn split puts the diagonal of direction (1, 1, 0), (1, 0, 1) or
    ///   (0, 1, 1) in every lattice square; the alternating split puts one diagonal in every
    ///   lattice square too, the one that joins its two corners of odd coordinate sum. A
    ///   diagonal joins two interior vertices exactly when its square is not on the boundary
    ///   lines of its plane, which gives (m − 1)² squares in each of the m interior planes of
    ///   each of the three orientations: 3 m (m − 1)² pairs.
    /// - Body diagonals of direction (1, 1, 1), in the Kuhn split only: (m − 1)³ pairs.
    ///
    /// So Kuhn has m³ + 2 [3 m²(m − 1) + 3 m (m − 1)² + (m − 1)³] entries, the formula of
    /// docs/conformance.md, and the alternating split m³ + 2 [3 m²(m − 1) + 3 m (m − 1)²].
    pub fn structural_entries(self, divisions: usize) -> Option<usize> {
        let m = interior_per_axis(divisions)?;
        let axis = 3 * m * m * (m - 1);
        let face = 3 * m * (m - 1) * (m - 1);
        let body = match self {
            Self::Kuhn => (m - 1) * (m - 1) * (m - 1),
            Self::FiveAlternating => 0,
        };
        Some(m * m * m + 2 * (axis + face + body))
    }

    /// The number of stored entries of the Dirichlet matrix that are exactly 0.0; `None` outside
    /// [`MIN_DIVISIONS`]`..=`[`MAX_DIVISIONS`].
    ///
    /// Kuhn: the face- and body-diagonal couplings, 2 [3 m (m − 1)² + (m − 1)³] = 2 (m − 1)²
    /// (4 m − 1) with m = k − 1. On a Kuhn tetrahedron with vertices `v`, `v + h e_a`,
    /// `v + h e_a + h e_b`, `v + h (1, 1, 1)` the shape function gradients are
    /// `−e_a / h`, `(e_a − e_b) / h`, `(e_b − e_c) / h` and `e_c / h`, so the product of the
    /// gradients of every face- or body-diagonal pair has no common nonzero component and each
    /// element contribution is a sum of products with an exact zero factor. The 7-point stencil
    /// of [`CubeLaplacian::stencil`] is what remains.
    ///
    /// Five-tet: none. Every face diagonal is an edge of the central tetrahedron on both sides of
    /// its face, each contributing −h/12, so the sum is −h/6 and never zero.
    pub fn zero_entries(self, divisions: usize) -> Option<usize> {
        let m = interior_per_axis(divisions)?;
        Some(match self {
            Self::Kuhn => 2 * (m - 1) * (m - 1) * (4 * m - 1),
            Self::FiveAlternating => 0,
        })
    }

    /// A lower bound of the smallest eigenvalue, in the unit of the matrix entries (m for a
    /// unit conductivity), of the exact stencil [`CubeLaplacian::stencil`] with h = 1/k
    /// exactly, lowered by [`EIGENVALUE_SLACK`]; `None` outside
    /// [`MIN_DIVISIONS`]`..=`[`MAX_DIVISIONS`].
    ///
    /// Kuhn: the stencil is h times the 7-point Laplacian of the m³ interior grid, whose
    /// eigenvectors are the products of sines `Π_d sin(j_d i_d π / k)`, j_d in 1..k−1, with
    /// eigenvalues `h Σ_d (2 − 2 cos(j_d π / k)) = 4 h Σ_d sin²(j_d π / 2k)`. The smallest is
    /// `12 h sin²(π / 2k)`, written with `sin` to avoid the cancellation of `2 − 2 cos`.
    ///
    /// Five-tet: no closed form is used. For the stiffness `A` and mass `M` of the exact mesh
    /// and a nodal vector u of a function u_h that vanishes on the boundary,
    /// `uᵀ A u = ∫|∇u_h|² ≥ 3π² ∫ u_h² = 3π² uᵀ M u` (Friedrichs' inequality on the unit cube,
    /// whose smallest Dirichlet eigenvalue is 3π²). Each element mass matrix
    /// `V/20 (I + 1 1ᵀ)` is at least `V/20 I`, so `uᵀ M u ≥ Σᵢ uᵢ² Σ_{e∋i} V_e / 20`. A vertex of
    /// even coordinate sum is the cut-off corner of one corner tetrahedron (V = h³/6) in each of
    /// its eight subcubes, Σ V = 4h³/3; a vertex of odd sum lies in the central tetrahedron
    /// (h³/3) and three corner ones in each, Σ V = 20h³/3. Hence λ_min ≥ 3π² (4h³/3) / 20 =
    /// π² h³ / 5. The same argument gives 3π² h³ / 5 for Kuhn, five times weaker than the
    /// closed form.
    pub fn stencil_lambda_min_lower_bound(self, divisions: usize) -> Option<f64> {
        interior_per_axis(divisions)?;
        let k = divisions as f64;
        let bound = match self {
            Self::Kuhn => {
                let s = (PI / (2.0 * k)).sin();
                12.0 / k * s * s
            }
            Self::FiveAlternating => PI * PI / 5.0 / (k * k * k),
        };
        Some(bound * (1.0 - EIGENVALUE_SLACK))
    }
}

/// The Dirichlet Laplacian of one family at one size, with the mesh and the Neumann triplets it
/// was restricted from.
#[derive(Debug, Clone)]
pub struct CubeLaplacian {
    /// The family.
    pub family: CubeFamily,
    /// The number k of subcubes per edge; the mesh spacing is h = 1/k m.
    pub divisions: usize,
    /// The mesh of [`unit_cube`].
    pub mesh: TetraMesh,
    /// The triplets of the Neumann matrix on every vertex, from [`laplacian_triplets`], in the
    /// order that function gives.
    pub neumann: Vec<(usize, usize, f64)>,
    /// The matrix on the interior vertices, n = (k − 1)³ rows; row r belongs to vertex
    /// `interior[r]`.
    pub matrix: SparseMatrix,
    /// Mesh vertex index of each unknown, ascending. For the lattice vertex `[x, y, z]`,
    /// x, y, z in 1..k−1, the unknown index is `((x−1) m + (y−1)) m + (z−1)` with m = k − 1.
    pub interior: Vec<usize>,
}

/// Builds the Dirichlet Laplacian of `family` with `divisions` subcubes per edge (G1 or G3).
///
/// Returns `None` when `divisions` lies outside [`MIN_DIVISIONS`]`..=`[`MAX_DIVISIONS`].
pub fn dirichlet_laplacian(family: CubeFamily, divisions: usize) -> Option<CubeLaplacian> {
    interior_per_axis(divisions)?;
    let mesh = unit_cube(divisions, family.split());
    let neumann = laplacian_triplets(&mesh).expect(
        "the Kuhn and alternating five-tet splits of the unit cube are conforming and positively \
         oriented for every k",
    );
    let fixed: Vec<bool> = (0..mesh.vertices_m.len())
        .map(|vertex| is_boundary_vertex(divisions, vertex))
        .collect();
    let (matrix, interior) = restrict(fixed.len(), &neumann, &fixed);
    Some(CubeLaplacian {
        family,
        divisions,
        mesh,
        neumann,
        matrix,
        interior,
    })
}

impl CubeLaplacian {
    /// The mesh spacing h = 1/k in m, rounded to binary64.
    pub fn spacing(&self) -> f64 {
        1.0 / self.divisions as f64
    }

    /// Problem name used in test messages, for example `G1 Kuhn k=8`.
    pub fn name(&self) -> String {
        let split = match self.family {
            CubeFamily::Kuhn => "Kuhn",
            CubeFamily::FiveAlternating => "five-tet",
        };
        format!("{} {split} k={}", self.family.id(), self.divisions)
    }

    /// The stencil the family assembles to in exact arithmetic, in the unknown order of
    /// [`CubeLaplacian::interior`], with entries rounded to binary64 from h = fl(1/k).
    ///
    /// Kuhn: 6h on the diagonal and −h for each of the six axis neighbours, h times the 7-point
    /// Laplacian. Each Kuhn tetrahedron contributes `V ∇φᵢ·∇φⱼ` with V = h³/6 and the gradients
    /// of [`CubeFamily::zero_entries`]; an interior vertex lies in 24 of them, and the sums are
    /// those values.
    ///
    /// Five-tet: a corner tetrahedron with its right angle at c and legs of length h gives h/2 at
    /// c, −h/6 between c and a leg end, h/6 at a leg end and 0 between leg ends; the central
    /// regular tetrahedron of edge h√2 and volume h³/3 gives h/4 on its diagonal and −h/12 off
    /// it. A vertex of even coordinate sum is the right-angle corner in all eight subcubes:
    /// diagonal 8 · h/2 = 4h. A vertex of odd sum is a central vertex and three leg ends in each:
    /// diagonal 8 (h/4 + 3 h/6) = 6h. An axis edge lies in one corner tetrahedron, at its even
    /// end, in each of its four subcubes: −4h/6 = −2h/3. A face diagonal joins two odd vertices
    /// and lies in the central tetrahedra of the two subcubes on its face: −h/6. Every row sums
    /// to zero before the boundary columns are removed, as a Neumann row must.
    pub fn stencil(&self) -> SparseMatrix {
        let k = self.divisions;
        let m = k - 1;
        let h = self.spacing();
        let unknown = |[x, y, z]: [usize; 3]| ((x - 1) * m + (y - 1)) * m + (z - 1);
        let interior = |c: usize| (1..k).contains(&c);
        let mut triplets = Vec::new();
        for x in 1..k {
            for y in 1..k {
                for z in 1..k {
                    let row = unknown([x, y, z]);
                    let odd = (x + y + z) % 2 == 1;
                    let (diagonal, axis) = match self.family {
                        CubeFamily::Kuhn => (6.0 * h, -h),
                        CubeFamily::FiveAlternating if odd => (6.0 * h, -(2.0 * h) / 3.0),
                        CubeFamily::FiveAlternating => (4.0 * h, -(2.0 * h) / 3.0),
                    };
                    triplets.push((row, row, diagonal));
                    for offset in NEIGHBOURS {
                        // x, y, z ≥ 1, so a step of −1 never wraps.
                        let target = [0, 1, 2].map(|d| [x, y, z][d].wrapping_add_signed(offset[d]));
                        if !target.iter().all(|&c| interior(c)) {
                            continue;
                        }
                        let column = unknown(target);
                        let order = offset.iter().filter(|&&d| d != 0).count();
                        let value = match (self.family, order) {
                            (_, 1) => axis,
                            (CubeFamily::FiveAlternating, 2) if odd => -h / 6.0,
                            _ => continue,
                        };
                        triplets.push((row, column, value));
                    }
                }
            }
        }
        SparseMatrix::from_triplets(self.matrix.size(), triplets)
            .expect("stencil neighbours are interior vertices of the lattice")
    }

    /// An upper bound of `‖S_fl − S‖∞`, where `S_fl` is [`CubeLaplacian::stencil`] and S the
    /// stencil with h = 1/k exactly.
    ///
    /// Each stencil entry is ±c h with c in {6, 4, 2/3, 1, 1/6}, formed from h = fl(1/k) by one
    /// more operation, so its relative error is at most 2u + u² with u = ε/2. Every row of S
    /// sums in absolute value to at most 12h (6h + 6h for Kuhn; 6h + 4h + 2h for an odd
    /// five-tet vertex), so the row error is below 12h (ε + ε²/4) < 13 ε / k.
    pub fn stencil_rounding_bound(&self) -> f64 {
        13.0 * f64::EPSILON / self.divisions as f64
    }

    /// An upper bound of `‖A − S‖∞` between the assembled matrix A and the exact stencil S,
    /// `None` when a stored value is not finite.
    ///
    /// The difference to [`CubeLaplacian::stencil`] is summed per row over every position stored
    /// in either matrix; the at most 19 roundings of the subtractions and the sum are covered by
    /// the factor 1 + 32ε, and [`CubeLaplacian::stencil_rounding_bound`] is added.
    pub fn stencil_deviation_bound(&self) -> Option<f64> {
        let stencil = self.stencil();
        let mut largest = 0.0_f64;
        for row in 0..self.matrix.size() {
            let mut columns: Vec<usize> = self.matrix.row(row).0.to_vec();
            columns.extend_from_slice(stencil.row(row).0);
            columns.sort_unstable();
            columns.dedup();
            let sum: f64 = columns
                .iter()
                .map(|&column| (self.matrix.get(row, column) - stencil.get(row, column)).abs())
                .sum();
            if !sum.is_finite() {
                return None;
            }
            largest = largest.max(sum);
        }
        Some(largest * (1.0 + 32.0 * f64::EPSILON) + self.stencil_rounding_bound())
    }

    /// A rigorous lower bound of the smallest eigenvalue of the assembled matrix, or `None` when
    /// none can be given: the matrix is not exactly symmetric, a value is not finite, or the
    /// bound is not positive.
    ///
    /// By Weyl's inequality for symmetric A and S, `λ_min(A) ≥ λ_min(S) − ‖A − S‖₂`, and
    /// `‖E‖₂ ≤ √(‖E‖₁ ‖E‖∞) = ‖E‖∞` for a symmetric E. The first term is
    /// [`CubeFamily::stencil_lambda_min_lower_bound`], the second
    /// [`CubeLaplacian::stencil_deviation_bound`]. A positive result also proves A positive
    /// definite.
    pub fn lambda_min_lower_bound(&self) -> Option<f64> {
        if !self.matrix.is_symmetric() {
            return None;
        }
        let stencil = self.family.stencil_lambda_min_lower_bound(self.divisions)?;
        let bound = stencil - self.stencil_deviation_bound()?;
        (bound > 0.0).then_some(bound)
    }

    /// A rigorous upper bound of `‖A⁻¹‖∞`, `√n / λ_min(A)` with the bound of
    /// [`CubeLaplacian::lambda_min_lower_bound`], raised by 4ε for the rounding of the square
    /// root and the division.
    ///
    /// `‖A⁻¹‖∞ ≤ √n ‖A⁻¹‖₂` holds for every n × n matrix, and `‖A⁻¹‖₂ = 1 / λ_min(A)` for a
    /// symmetric positive definite one.
    pub fn inverse_norm_inf_bound(&self) -> Option<f64> {
        let lambda = self.lambda_min_lower_bound()?;
        let n = self.matrix.size() as f64;
        Some(n.sqrt() / lambda * (1.0 + 4.0 * f64::EPSILON))
    }

    /// The manufactured problem of the CG must-solve set: `x*ᵢ = (7 i mod 11) − 5`, an integer
    /// in −5..=5, and `b = A x*` computed in binary64 by [`SparseMatrix::multiply`]
    /// (`rhs_rounded` is true).
    ///
    /// The exact solution carries [`CubeLaplacian::inverse_norm_inf_bound`], so the harness
    /// applies the forward error bound. No RCOND is given, because C5 applies only to direct
    /// solvers and needs the exact condition number. The generation uses `+`, `−`, `×` and `÷`
    /// only (the square root and π enter only the bound, which is not part of the run digest).
    pub fn manufactured_problem(&self) -> Problem {
        let x: Vec<f64> = (0..self.matrix.size())
            .map(|i| ((7 * i) % 11) as f64 - 5.0)
            .collect();
        let rhs = self.matrix.multiply(&x);
        Problem {
            singular_pivot: None,
            name: format!("{} manufactured", self.name()),
            matrix: self.matrix.clone(),
            rhs,
            exact: Some(ExactSolution {
                x,
                rhs_rounded: true,
                inverse_norm_inf: self.inverse_norm_inf_bound(),
                rcond: None,
            }),
        }
    }

    /// The FE patch test: the affine field `u = c₀ + c₁ x + c₂ y + c₃ z` (x, y, z in m)
    /// prescribed at the boundary vertices, no source.
    ///
    /// The right-hand side is `b_I = −K_IB u_B` from the Neumann matrix, summed per interior row
    /// in ascending column order. The exact solution is u at the interior vertices: for an
    /// interior vertex i, `Σⱼ Kᵢⱼ uⱼ = ∫ ∇φᵢ · ∇u = ∇u · ∫ ∇φᵢ = 0`, because ∇u is constant and
    /// φᵢ vanishes on the boundary, and this holds for the mesh at its binary64 vertex positions.
    /// The rounded assembly leaves a consistency defect `b − A u_I` of rounding size, so the
    /// exact solution carries no inverse norm bound: the harness's forward error check models
    /// only the rounding of `A x*`, not this defect, and the test bounds the error itself.
    pub fn patch_problem(&self, coefficients: [f64; 4]) -> Problem {
        let [c0, c1, c2, c3] = coefficients;
        let field: Vec<f64> = self
            .mesh
            .vertices_m
            .iter()
            .map(|[x, y, z]| c0 + c1 * x + c2 * y + c3 * z)
            .collect();
        let neumann = SparseMatrix::from_triplets(field.len(), self.neumann.iter().copied())
            .expect("laplacian_triplets lie inside the mesh");
        let rhs = self
            .interior
            .iter()
            .map(|&vertex| {
                let (columns, values) = neumann.row(vertex);
                columns
                    .iter()
                    .zip(values)
                    .filter(|&(&column, _)| is_boundary_vertex(self.divisions, column))
                    .fold(0.0, |sum, (&column, &value)| sum - value * field[column])
            })
            .collect();
        Problem {
            singular_pivot: None,
            name: format!("{} affine patch", self.name()),
            matrix: self.matrix.clone(),
            rhs,
            exact: Some(ExactSolution {
                x: self.interior.iter().map(|&vertex| field[vertex]).collect(),
                rhs_rounded: true,
                inverse_norm_inf: None,
                rcond: None,
            }),
        }
    }
}

/// The 18 lattice offsets of the axis and face-diagonal neighbours, then the two body diagonals
/// along (1, 1, 1).
const NEIGHBOURS: [[isize; 3]; 20] = [
    [-1, 0, 0],
    [1, 0, 0],
    [0, -1, 0],
    [0, 1, 0],
    [0, 0, -1],
    [0, 0, 1],
    [-1, -1, 0],
    [-1, 1, 0],
    [1, -1, 0],
    [1, 1, 0],
    [-1, 0, -1],
    [-1, 0, 1],
    [1, 0, -1],
    [1, 0, 1],
    [0, -1, -1],
    [0, -1, 1],
    [0, 1, -1],
    [0, 1, 1],
    [-1, -1, -1],
    [1, 1, 1],
];

/// m = k − 1, or `None` outside the accepted range of k.
fn interior_per_axis(divisions: usize) -> Option<usize> {
    (MIN_DIVISIONS..=MAX_DIVISIONS)
        .contains(&divisions)
        .then(|| divisions - 1)
}
