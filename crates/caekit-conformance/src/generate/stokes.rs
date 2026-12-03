//! G10, a one-dimensional analogue of the Stokes saddle point system, and G11, its Oseen
//! analogue with a convection term ([`oseen_pinned`], [`oseen_enclosed`]). G10 has velocities on the m
//! interior nodes of a grid with both ends fixed, pressures on its m + 1 cells, and the system
//!
//! ```text
//! [ K  Bᵀ ] [u]   [f]
//! [ B  0  ] [p] = [g]
//! ```
//!
//! with `K = tridiag(−1, 2, −1)` of order m (the viscous term, scaled by h) and `B` the discrete
//! divergence, `(B u)_c = u_c − u_(c−1)` on cell c with `u_0 = u_(m+1) = 0`. The pressure block
//! is structurally absent, so its diagonal is not stored, as in a Taylor–Hood system. Every
//! entry is an integer.
//!
//! Derivations, shared by both variants:
//!
//! - `K` is symmetric positive definite (G2 in one dimension).
//! - Column i of `B` has 1 in row i and −1 in row i + 1, so `Bᵀ 1 = 0`: the pressure is
//!   determined only up to a constant when every cell is kept ([`enclosed`]). `B` has full
//!   column rank m (its first m rows form a unit lower bidiagonal matrix), so `B u = 0` forces
//!   `u = 0`, and the null space of the enclosed system is exactly `(0, 1)`.
//! - By Haynsworth's inertia additivity, the inertia of the system is that of `K`, `(m, 0, 0)`,
//!   plus that of `−B K⁻¹ Bᵀ`, which is negative semidefinite with null space `1`:
//!   `(m, m, 1)` enclosed. Removing the last cell's pressure ([`pinned`]) leaves the square,
//!   unit lower bidiagonal `B'`, which is invertible, and the inertia `(m, m, 0)`.

use caekit_numerics::UnknownSign;

use super::kronecker::integer_field;
use crate::harness::{ExactSolution, Problem};
use crate::matrix::SparseMatrix;

/// A G10 system with the sign of each unknown, as a quasidefinite solver needs it.
#[derive(Debug, Clone)]
pub struct Stokes1d {
    /// The system, with `b = A x*` exact for the integer field `x*`.
    pub problem: Problem,
    /// `Positive` for the m velocities, `Negative` for the pressures.
    pub signs: Vec<UnknownSign>,
    /// Number of velocity unknowns, m; they come first.
    pub velocities: usize,
    /// Number of pressure unknowns, m + 1 enclosed or m pinned.
    pub pressures: usize,
}

fn assemble(m: usize, pressures: usize) -> SparseMatrix {
    let mut triplets = Vec::new();
    for i in 0..m {
        triplets.push((i, i, 2.0));
        if i > 0 {
            triplets.push((i, i - 1, -1.0));
            triplets.push((i - 1, i, -1.0));
        }
    }
    for c in 0..pressures {
        let row = m + c;
        // (B u)_c = u_c − u_(c−1), with the velocities of the fixed end nodes left out.
        for (velocity, value) in [(c, 1.0), (c.wrapping_sub(1), -1.0)] {
            if velocity < m {
                triplets.push((row, velocity, value));
                triplets.push((velocity, row, value));
            }
        }
    }
    SparseMatrix::from_triplets(m + pressures, triplets).expect("indices below m + pressures")
}

fn system(name: String, m: usize, pressures: usize) -> Stokes1d {
    let matrix = assemble(m, pressures);
    let x = integer_field(m + pressures);
    let rhs = matrix.multiply(&x);
    let mut signs = vec![UnknownSign::Positive; m];
    signs.extend(vec![UnknownSign::Negative; pressures]);
    Stokes1d {
        problem: Problem {
            name,
            matrix,
            rhs,
            exact: Some(ExactSolution {
                x,
                // Integer entries and an integer field: every product and sum is exact.
                rhs_rounded: false,
                inverse_norm_inf: None,
                rcond: None,
            }),
            singular_pivot: None,
        },
        signs,
        velocities: m,
        pressures,
    }
}

/// The enclosed system of `m ≥ 1` velocities and `m + 1` pressures: singular, with the pressure
/// determined only up to a constant. Its right-hand side is consistent, so it has solutions,
/// but no unique one; a direct solver must refuse it rather than pick one. `None` for m = 0.
pub fn enclosed(m: usize) -> Option<Stokes1d> {
    (m > 0).then(|| system(format!("G10 enclosed m={m}"), m, m + 1))
}

/// The system with the last cell's pressure fixed to zero and removed: nonsingular, inertia
/// `(m, m, 0)`, with the unique solution `x*`. `None` for m = 0.
pub fn pinned(m: usize) -> Option<Stokes1d> {
    (m > 0).then(|| system(format!("G10 pinned m={m}"), m, m))
}

fn oseen(name: String, m: usize, pressures: usize, gamma: i32) -> Stokes1d {
    let mut system = system(name, m, pressures);
    // K + N with N = γ tridiag(−1, 0, 1): row i gets −γ at column i − 1 and +γ at i + 1. The
    // entries stay integers, so b = A x* stays exact.
    let mut triplets: Vec<(usize, usize, f64)> = system.problem.matrix.entries().collect();
    let g = f64::from(gamma);
    for i in 0..m {
        if i > 0 {
            triplets.push((i, i - 1, -g));
        }
        if i + 1 < m {
            triplets.push((i, i + 1, g));
        }
    }
    let matrix =
        SparseMatrix::from_triplets(m + pressures, triplets).expect("indices below m + pressures");
    let x = system
        .problem
        .exact
        .as_ref()
        .expect("an exact answer")
        .x
        .clone();
    system.problem.rhs = matrix.multiply(&x);
    system.problem.matrix = matrix;
    system
}

/// G11, the Oseen analogue of [`pinned`]: the velocity block `K + N` gains the convection
/// `N = γ tridiag(−1, 0, 1)`, skew-symmetric, so the matrix is nonsymmetric for `γ ≠ 0` while
/// the symmetric part of the velocity block stays `K`, positive definite. With B′ invertible the
/// system is nonsingular: `(K + N) u + B′ᵀ p = 0` and `B′ u = 0` give `u = 0`, then `p = 0`. The
/// entries and the answer are integers, so `b` is exact. `None` for m = 0.
pub fn oseen_pinned(m: usize, gamma: i32) -> Option<Stokes1d> {
    (m > 0).then(|| oseen(format!("G11 pinned m={m} gamma={gamma}"), m, m, gamma))
}

/// G11 with every cell pressure kept: singular with the null space `(0, 1)`, because
/// `Bᵀ 1 = 0` still holds and the argument of [`enclosed`] uses only the positive definite
/// symmetric part of the velocity block. `None` for m = 0.
pub fn oseen_enclosed(m: usize, gamma: i32) -> Option<Stokes1d> {
    (m > 0).then(|| oseen(format!("G11 enclosed m={m} gamma={gamma}"), m, m + 1, gamma))
}
