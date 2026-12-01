//! Structured tetrahedral meshes of the unit cube and the linear tetrahedral Laplacian on them,
//! shared by the families G1, G3, G4 and G5.

use std::collections::BTreeSet;

use caekit_mesh::{FaceRegion, TetraMesh};
use caekit_types::Error;

use crate::matrix::SparseMatrix;

/// How each of the k³ subcubes of the unit cube is split into tetrahedra.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CubeSplit {
    /// Six tetrahedra around the main diagonal from (0,0,0) to (1,1,1) of every subcube (Kuhn's
    /// triangulation). It is conforming for every k.
    Kuhn,
    /// Five tetrahedra, a central one and four corner ones, mirrored between neighbouring
    /// subcubes by the parity of `x + y + z`. It is conforming for every k.
    FiveAlternating,
    /// Five tetrahedra with the same orientation in every subcube. Neighbouring subcubes then
    /// split their shared face along different diagonals, so the mesh is not conforming for
    /// k ≥ 2, and [`TetraMesh::check`] must reject it.
    FiveUniform,
}

/// Zero-based index of the lattice vertex `[x, y, z]` of a cube with `divisions` subcubes per
/// edge: `(x (k+1) + y) (k+1) + z`.
pub fn vertex_index(divisions: usize, [x, y, z]: [usize; 3]) -> usize {
    let side = divisions + 1;
    (x * side + y) * side + z
}

/// Whether a vertex of [`unit_cube`] lies on the exterior surface.
pub fn is_boundary_vertex(divisions: usize, index: usize) -> bool {
    let side = divisions + 1;
    let coordinates = [index / (side * side), index / side % side, index % side];
    coordinates.iter().any(|&c| c == 0 || c == divisions)
}

/// The unit cube `[0, 1]³` with `divisions` subcubes per edge, split by `split`, with the six
/// face regions `x0`, `x1`, `y0`, `y1`, `z0` and `z1`.
///
/// Vertex `[x, y, z]` of the lattice sits at `(x/k, y/k, z/k)` and has the index
/// [`vertex_index`]. Every cell is positively oriented. The exterior faces of the mesh are
/// assigned to a region by the plane they lie in; a face that lies in none, which happens only
/// for the non-conforming [`CubeSplit::FiveUniform`], is left unassigned.
pub fn unit_cube(divisions: usize, split: CubeSplit) -> TetraMesh {
    let k = divisions;
    let side = k + 1;
    let mut vertices_m = Vec::with_capacity(side * side * side);
    for x in 0..side {
        for y in 0..side {
            for z in 0..side {
                vertices_m.push([x, y, z].map(|i| i as f64 / k as f64));
            }
        }
    }
    let mut cells = Vec::new();
    for x in 0..k {
        for y in 0..k {
            for z in 0..k {
                // Corner c of the subcube is offset by (c / 4, c / 2 % 2, c % 2).
                let corner = |c: usize| vertex_index(k, [x + c / 4, y + c / 2 % 2, z + c % 2]);
                let local: &[[usize; 4]] = match split {
                    CubeSplit::Kuhn => &[
                        [0, 4, 6, 7],
                        [0, 5, 4, 7],
                        [0, 6, 2, 7],
                        [0, 2, 3, 7],
                        [0, 1, 5, 7],
                        [0, 3, 1, 7],
                    ],
                    CubeSplit::FiveAlternating if (x + y + z) % 2 == 1 => &ODD_FIVE,
                    CubeSplit::FiveAlternating | CubeSplit::FiveUniform => &EVEN_FIVE,
                };
                for tet in local {
                    cells.push(positively_oriented(tet.map(corner), &vertices_m));
                }
            }
        }
    }
    let boundary_regions = face_regions(&vertices_m, &cells);
    TetraMesh {
        vertices_m,
        cells,
        boundary_regions,
    }
}

// Corners with even offset sum (0, 3, 5, 6) cut off by the four corner tetrahedra; the central
// tetrahedron joins the odd corners (1, 2, 4, 7).
const EVEN_FIVE: [[usize; 4]; 5] = [
    [1, 2, 4, 7],
    [0, 1, 2, 4],
    [3, 1, 2, 7],
    [5, 1, 4, 7],
    [6, 2, 4, 7],
];
// The mirror image: the odd corners are cut off and the central tetrahedron joins the even ones.
const ODD_FIVE: [[usize; 4]; 5] = [
    [0, 3, 5, 6],
    [1, 0, 3, 5],
    [2, 0, 3, 6],
    [4, 0, 5, 6],
    [7, 3, 5, 6],
];

fn positively_oriented(mut cell: [usize; 4], vertices: &[[f64; 3]]) -> [usize; 4] {
    let [a, b, c, d] = cell.map(|i| vertices[i]);
    let e = |p: [f64; 3]| [p[0] - a[0], p[1] - a[1], p[2] - a[2]];
    let (u, v, w) = (e(b), e(c), e(d));
    let volume = u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
        + u[2] * (v[0] * w[1] - v[1] * w[0]);
    if volume < 0.0 {
        cell.swap(2, 3);
    }
    cell
}

fn face_regions(vertices: &[[f64; 3]], cells: &[[usize; 4]]) -> Vec<FaceRegion> {
    let mut exterior = BTreeSet::new();
    for &[a, b, c, d] in cells {
        for mut face in [[a, b, c], [a, b, d], [a, c, d], [b, c, d]] {
            face.sort_unstable();
            if !exterior.insert(face) {
                exterior.remove(&face);
            }
        }
    }
    ["x0", "x1", "y0", "y1", "z0", "z1"]
        .into_iter()
        .enumerate()
        .map(|(i, name)| {
            let axis = i / 2;
            let plane = if i % 2 == 0 { 0.0 } else { 1.0 };
            FaceRegion {
                name: name.to_owned(),
                faces: exterior
                    .iter()
                    .copied()
                    .filter(|face| face.iter().all(|&node| vertices[node][axis] == plane))
                    .collect(),
            }
        })
        .collect()
}

/// The triplets `(row, column, value)` of the linear tetrahedral Laplacian
/// `Kᵢⱼ = Σₑ Vₑ ∇φᵢ · ∇φⱼ` on `mesh`, with no boundary condition (the Neumann matrix).
///
/// The element volumes and gradients are those of [`TetraMesh::check`], the path the
/// `heat_conduction` solver assembles from, and the triplets come cell by cell in mesh order,
/// local rows and columns ascending, as that solver adds them. Returns the mesh error when the
/// mesh is rejected.
pub fn laplacian_triplets(mesh: &TetraMesh) -> Result<Vec<(usize, usize, f64)>, Error> {
    let topology = mesh.check("mesh")?;
    let mut triplets = Vec::with_capacity(16 * mesh.cells.len());
    for (tet, nodes) in topology.elements.iter().zip(&mesh.cells) {
        for (a, &row) in nodes.iter().enumerate() {
            for (b, &column) in nodes.iter().enumerate() {
                let gradient_product: f64 = (0..3)
                    .map(|axis| tet.gradients[a][axis] * tet.gradients[b][axis])
                    .sum();
                triplets.push((row, column, tet.volume * gradient_product));
            }
        }
    }
    Ok(triplets)
}

/// Restricts triplets of a matrix of `size` unknowns to the unknowns that are not `fixed`,
/// renumbered in ascending order: the matrix of homogeneous Dirichlet conditions on the fixed
/// unknowns.
///
/// Returns the reduced matrix and, for each kept unknown, its original index.
///
/// # Panics
///
/// If `fixed` does not have `size` entries or a triplet lies outside the matrix; both are
/// errors of the calling generator.
pub fn restrict(
    size: usize,
    triplets: &[(usize, usize, f64)],
    fixed: &[bool],
) -> (SparseMatrix, Vec<usize>) {
    assert_eq!(fixed.len(), size, "one flag per unknown");
    let kept: Vec<usize> = (0..size).filter(|&i| !fixed[i]).collect();
    let mut new_index = vec![usize::MAX; size];
    for (new, &old) in kept.iter().enumerate() {
        new_index[old] = new;
    }
    let matrix = SparseMatrix::from_triplets(
        kept.len(),
        triplets
            .iter()
            .filter(|&&(i, j, _)| !fixed[i] && !fixed[j])
            .map(|&(i, j, value)| (new_index[i], new_index[j], value)),
    )
    .expect("generator triplets lie inside the matrix");
    (matrix, kept)
}
