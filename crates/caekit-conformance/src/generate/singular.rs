//! G7, singular scalar problems: Neumann Laplacians whose null space is the constants, a matrix
//! with an empty row and column, and the zeroed columns of LAPACK's matrix types 5 to 7.
//!
//! A conforming solver refuses a singular system (C8); on a consistent right-hand side it may
//! instead converge, and then only the residual is judged, because the solution is not unique.
//! The matrices are dimensionless.

use caekit_mesh::TetraMesh;

use super::kronecker::integer_field;
use super::mesh::{CubeSplit, laplacian_triplets, unit_cube};
use crate::harness::{ExactSolution, Problem};
use crate::matrix::SparseMatrix;

/// The graph Laplacian of a path of k vertices, the Neumann Laplacian of a 1D grid: diagonal
/// `[1, 2, …, 2, 1]` and −1 between neighbours.
///
/// Its eigenvalues are `μⱼ = 2 − 2 cos(jπ/k)` for `j = 0..k−1` (the cosine vectors
/// `cos((i − 1/2) jπ/k)`), so `μ₀ = 0` with the constant null vector and the smallest positive
/// eigenvalue `μ₁` equals `λ₁` of `T` of size `k − 1`
/// ([`super::kronecker::tridiagonal_eigenvalue`]`(k − 1, 1)`). Every entry is an integer and
/// `K 1 = 0` exactly. k = 1 gives the 1 × 1 matrix `[0]`, stored; k = 0 the empty matrix.
pub fn neumann_path(k: usize) -> SparseMatrix {
    let mut triplets = Vec::with_capacity(3 * k);
    for i in 0..k {
        let neighbours = usize::from(i > 0) + usize::from(i + 1 < k);
        triplets.push((i, i, neighbours as f64));
        if i > 0 {
            triplets.push((i, i - 1, -1.0));
        }
        if i + 1 < k {
            triplets.push((i, i + 1, -1.0));
        }
    }
    SparseMatrix::from_triplets(k, triplets).expect("path neighbours lie inside the k vertices")
}

/// The Neumann Laplacian of the Kuhn unit cube with `divisions` subcubes per edge,
/// `(k+1)³` unknowns ordered as [`super::mesh::vertex_index`], and the mesh it is assembled on;
/// `None` for `divisions = 0`, which has no cell.
///
/// The matrix is [`laplacian_triplets`] accumulated with no boundary condition. In exact
/// arithmetic its null space is the constants, because the shape-function gradients of every
/// cell sum to zero and the mesh is connected; in binary64, `K 1` is a rounding residue that the
/// tests bound.
pub fn neumann_kuhn(divisions: usize) -> Option<(SparseMatrix, TetraMesh)> {
    if divisions == 0 {
        return None;
    }
    let mesh = unit_cube(divisions, CubeSplit::Kuhn);
    let triplets =
        laplacian_triplets(&mesh).expect("the Kuhn cube passes the mesh check for every k >= 1");
    let side = divisions + 1;
    let matrix = SparseMatrix::from_triplets(side * side * side, triplets)
        .expect("cell vertices lie inside the lattice");
    Some((matrix, mesh))
}

/// A consistent singular problem: `b = K x*` with `x*` = [`super::kronecker::integer_field`],
/// so b lies in the range of K and is orthogonal to its null space.
///
/// The product is formed in binary64, and `rhs_rounded` says whether it may have rounded:
/// pass `false` only when the entries of K are integers, as for [`neumann_path`], so that b is
/// exactly `K x*` and, for a null space of constants, `1ᵀ b = (K 1)ᵀ x* = 0` exactly. `x*` is
/// one solution of many; `inverse_norm_inf` and `rcond` are `None`, because K has no inverse.
pub fn consistent(name: String, matrix: SparseMatrix, rhs_rounded: bool) -> Problem {
    let x = integer_field(matrix.size());
    let rhs = matrix.multiply(&x);
    Problem {
        singular_pivot: None,
        name,
        matrix,
        rhs,
        exact: Some(ExactSolution {
            x,
            rhs_rounded,
            inverse_norm_inf: None,
            rcond: None,
        }),
    }
}

/// An inconsistent singular problem: the consistent right-hand side of [`consistent`] plus the
/// constant vector 1, which has no solution when K has the constant null vector.
///
/// Derivation: K is symmetric with `K 1 = 0`, so its range is orthogonal to 1, and
/// `1ᵀ b = 1ᵀ K x* + n = n ≠ 0` for n ≥ 1. For [`neumann_path`] every entry of b is an integer,
/// so the inconsistency is exact. The problem has no exact solution.
pub fn inconsistent(name: String, matrix: SparseMatrix) -> Problem {
    let x = integer_field(matrix.size());
    let rhs = matrix.multiply(&x).into_iter().map(|b| b + 1.0).collect();
    Problem {
        singular_pivot: None,
        name,
        matrix,
        rhs,
        exact: None,
    }
}

/// `matrix` with every stored entry of row `index` and of column `index` removed, so that both
/// are empty; `None` when `index` is not below the size.
///
/// The result stays symmetric when `matrix` is, and `e_index` is a null vector. When the leading
/// `index × index` block is nonsingular, elimination without pivoting meets its first zero pivot
/// at `index` (zero-based): the row and column are empty, so no earlier step updates them.
pub fn empty_row_and_column(matrix: &SparseMatrix, index: usize) -> Option<SparseMatrix> {
    if index >= matrix.size() {
        return None;
    }
    Some(
        SparseMatrix::from_triplets(
            matrix.size(),
            matrix
                .entries()
                .filter(|&(row, column, _)| row != index && column != index),
        )
        .expect("entries of a matrix lie inside it"),
    )
}

/// Which columns LAPACK's matrix types 5, 6 and 7 set to zero (`TESTING/LIN/dchkge.f`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ZeroedColumns {
    /// Type 5: the first column.
    First,
    /// Type 6: the last column.
    Last,
    /// Type 7: every column from the one-based `⌊n/2⌋ + 1` to the last.
    FromMiddle,
}

/// `matrix` with the values of the columns `which` names set to 0.0, and the zero-based index
/// of the first such column; `None` for an empty matrix.
///
/// The positions stay stored with value 0.0, so the structural pattern is unchanged (decision 6
/// of docs/conformance.md) and only the values make the matrix singular. When the leading block
/// before the first zeroed column is nonsingular, as for every leading block of an SPD matrix,
/// elimination without pivoting meets an exactly zero pivot at that column, the index that
/// LAPACK's DCHKGE expects in INFO (C8): the column is zero, and every update of it multiplies
/// one of its zero entries above the pivot.
pub fn zero_columns(matrix: &SparseMatrix, which: ZeroedColumns) -> Option<(SparseMatrix, usize)> {
    let n = matrix.size();
    let (first, last) = match which {
        ZeroedColumns::First => (0, 0),
        ZeroedColumns::Last => (n.checked_sub(1)?, n.checked_sub(1)?),
        ZeroedColumns::FromMiddle => (n / 2, n.checked_sub(1)?),
    };
    if n == 0 {
        return None;
    }
    let zeroed = SparseMatrix::from_triplets(
        n,
        matrix.entries().map(|(row, column, value)| {
            let zero = (first..=last).contains(&column);
            (row, column, if zero { 0.0 } else { value })
        }),
    )
    .expect("entries of a matrix lie inside it");
    Some((zeroed, first))
}
