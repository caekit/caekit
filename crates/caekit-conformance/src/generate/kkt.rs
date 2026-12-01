//! G5, the symmetric indefinite saddle-point system `[K Cᵀ; C 0]` of a Dirichlet condition
//! imposed by Lagrange multipliers on the Kuhn unit cube.
//!
//! K is the Neumann Laplacian of the whole cube ([`super::singular::neumann_kuhn`]) and C selects
//! the boundary vertices, one row per constraint. The matrices are dimensionless.

use super::mesh::{is_boundary_vertex, vertex_index};
use super::singular::neumann_kuhn;
use crate::criteria::Inertia;
use crate::harness::{ExactSolution, Problem};
use crate::matrix::SparseMatrix;

/// A generated KKT system and its derived sizes.
#[derive(Debug, Clone)]
pub struct Kkt {
    /// The system. Unknowns `0..vertices` are the vertex values in
    /// [`super::mesh::vertex_index`] order; unknown `vertices + r` is the multiplier of
    /// constraint r. The right-hand side is `fl(A x*)` for the `x*` described at
    /// [`lagrange_dirichlet`].
    pub problem: Problem,
    /// Number of vertices of the cube, `(k+1)³`.
    pub vertices: usize,
    /// Number of interior vertices, `(k−1)³`.
    pub interior: usize,
    /// The vertex that each constraint row of C selects, in row order: the `6k² + 2` boundary
    /// vertices ascending, then, for [`lagrange_dirichlet_duplicated`], vertex 0 again.
    pub constrained: Vec<usize>,
}

impl Kkt {
    /// Number of distinct constrained vertices, `m = 6k² + 2`.
    pub fn distinct_constraints(&self) -> usize {
        self.vertices - self.interior
    }

    /// The inertia derived for the system: `(n_I + m, m, r − m)` for `r` constraint rows on `m`
    /// distinct boundary vertices.
    ///
    /// Derivation (Haynsworth inertia additivity and Sylvester's law of inertia): order the
    /// unknowns as interior vertices, boundary vertices, multipliers. The interior block `K_II`
    /// is the Dirichlet Laplacian, symmetric positive definite, so
    /// `In(A) = In(K_II) + In(S) = (n_I, 0, 0) + In(S)` with the Schur complement
    /// `S = [X I; I 0]`, where `X = K_BB − K_BI K_II⁻¹ K_IB` and I is the m × m identity, because
    /// C selects each boundary vertex once. `S = [I X/2; 0 I] [0 I; I 0] [I 0; X/2 I]` is
    /// congruent to `[0 I; I 0]`, whose eigenvalues are +1 and −1, m times each, so
    /// `In(S) = (m, m, 0)`. A repeated row of C adds a multiplier whose row equals that of the
    /// first copy: the vector `e_first − e_copy` over the multipliers is a null vector, and the
    /// Schur complement of the copy after the first copy's pair is exactly 0, so each repeated
    /// row adds one zero eigenvalue and the system is singular.
    pub fn expected_inertia(&self) -> Inertia {
        let m = self.distinct_constraints();
        Inertia {
            positive: self.interior + m,
            negative: m,
            zero: self.constrained.len() - m,
        }
    }
}

/// The nonsingular KKT system with `divisions` = k subcubes per edge, `(k+1)³ + 6k² + 2`
/// unknowns; `None` for k = 0. Valid for every k ≥ 1 whose matrix fits in memory.
///
/// The exact solution `x* = [u; λ]` has the affine field `u = i + 2j + 3l` at lattice vertex
/// `(i, j, l)` and `λ_r = −fl((K u)_(b_r))` at the constrained vertex `b_r`, so that in exact
/// arithmetic the right-hand side is `[K_I u; 0; u_B]`, whose interior rows vanish by the patch
/// test of linear tetrahedra: the Dirichlet problem whose boundary values are those of an affine
/// field, with the multipliers as the boundary reactions. The right-hand side is computed as
/// `fl(A x*)`, so `rhs_rounded` is true. `inverse_norm_inf` and `rcond` are `None`; no exact
/// inverse is known.
pub fn lagrange_dirichlet(divisions: usize) -> Option<Kkt> {
    build(divisions, false)
}

/// The singular variant of [`lagrange_dirichlet`]: one more constraint row that repeats the
/// constraint of vertex 0, as its last unknown; `None` for k = 0.
///
/// The system has one zero eigenvalue ([`Kkt::expected_inertia`]) and must be refused. The
/// right-hand side is `fl(A x*)` with the `x*` of [`lagrange_dirichlet`] and a zero multiplier
/// for the copy, so it is consistent, but the solution is not unique and `exact` is `None`.
pub fn lagrange_dirichlet_duplicated(divisions: usize) -> Option<Kkt> {
    build(divisions, true)
}

fn build(divisions: usize, duplicate: bool) -> Option<Kkt> {
    let (laplacian, _) = neumann_kuhn(divisions)?;
    let k = divisions;
    let vertices = laplacian.size();
    let mut constrained: Vec<usize> = (0..vertices)
        .filter(|&v| is_boundary_vertex(k, v))
        .collect();
    let distinct = constrained.len();
    if duplicate {
        constrained.push(0);
    }
    let size = vertices + constrained.len();
    let triplets = laplacian.entries().chain(
        constrained
            .iter()
            .enumerate()
            .flat_map(|(r, &v)| [(vertices + r, v, 1.0), (v, vertices + r, 1.0)]),
    );
    let matrix =
        SparseMatrix::from_triplets(size, triplets).expect("constraint rows lie inside the system");

    let side = k + 1;
    let mut u = vec![0.0; vertices];
    for i in 0..side {
        for j in 0..side {
            for l in 0..side {
                u[vertex_index(k, [i, j, l])] = (i + 2 * j + 3 * l) as f64;
            }
        }
    }
    let reactions = laplacian.multiply(&u);
    let mut x = u;
    x.extend(
        constrained
            .iter()
            .enumerate()
            .map(|(r, &v)| if r < distinct { -reactions[v] } else { 0.0 }),
    );
    let rhs = matrix.multiply(&x);
    let interior = (k - 1).pow(3);
    let name = if duplicate {
        format!("G5 KKT k={k} duplicated row")
    } else {
        format!("G5 KKT k={k}")
    };
    let exact = (!duplicate).then_some(ExactSolution {
        x,
        rhs_rounded: true,
        inverse_norm_inf: None,
        rcond: None,
    });
    Some(Kkt {
        problem: Problem {
            singular_pivot: None,
            name,
            matrix,
            rhs,
            exact,
        },
        vertices,
        interior,
        constrained,
    })
}
