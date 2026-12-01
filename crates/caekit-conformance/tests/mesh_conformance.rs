//! Mesh conformance (docs/conformance.md section 4): valid structured blocks pass
//! `TetraMesh::check`, and each single fault of a valid block is rejected with the JSON path of
//! the offending field and without a panic.
//!
//! The faults start from `unit_cube(2, Kuhn)`: 27 vertices, 48 cells and the six face regions
//! `x0` to `z1`, eight triangles each. Every expected path and message is read off the checks of
//! `crates/caekit-mesh/src/tetra.rs`; the order of those checks decides which fault is reported
//! when a mutation could trip several, and each case below says why its fault comes first.

use caekit_conformance::generate::mesh::{CubeSplit, unit_cube, vertex_index};
use caekit_mesh::TetraMesh;
use caekit_mesh::tetra::TetraTopology;
use caekit_types::Error;

/// The JSON path of the mesh in every check below.
const PATH: &str = "mesh";

fn valid() -> TetraMesh {
    unit_cube(2, CubeSplit::Kuhn)
}

/// Checks the mesh and returns the path and message of its error.
///
/// # Panics
///
/// If the mesh is accepted or the error is not an input error.
fn rejection(mesh: &TetraMesh) -> (String, String) {
    match mesh.check(PATH) {
        Ok(_) => panic!("the mutated mesh was accepted"),
        Err(Error::InvalidModel { path, message }) => (path, message),
        Err(other) => panic!("not an input error: {other}"),
    }
}

/// Asserts that the mesh is rejected at `path` with a message that contains `message`.
fn assert_rejected(mesh: &TetraMesh, path: &str, message: &str) {
    let (actual_path, actual_message) = rejection(mesh);
    assert_eq!(actual_path, path, "message: {actual_message}");
    assert!(
        actual_message.contains(message),
        "{actual_path}: {actual_message:?} does not contain {message:?}"
    );
}

/// A face of `mesh` that two cells share, as sorted vertex indices: the face of cell 0 opposite
/// its first vertex lies inside the cube, because cell 0 of `unit_cube` runs from the corner
/// (0,0,0) to the centre vertex (1,1,1) of the k = 2 lattice.
fn interior_face(mesh: &TetraMesh) -> [usize; 3] {
    let [_, b, c, d] = mesh.cells[0];
    let mut face = [b, c, d];
    face.sort_unstable();
    let shared = mesh
        .cells
        .iter()
        .filter(|cell| face.iter().all(|node| cell.contains(node)))
        .count();
    assert_eq!(shared, 2, "the chosen face must be interior");
    face
}

/// The sum of the checked cell volumes in cell order, with a rigorous bound of its distance to 1.
///
/// The exact volumes of the cells at the binary64 vertex positions add up to exactly 1 m³: the
/// mesh tiles a region whose boundary vertices lie on the six faces of the unit cube (their
/// coordinates 0 and 1 are exact), so by the divergence theorem the sum is `(1/3) ∮ x · n dA`,
/// the area of the three faces at 1. What remains is rounding:
///
/// - One volume, as `TetraMesh::check` forms it: the edges `E` are rounded differences and are
///   divided by the longest edge L, 2u per entry; each term of the determinant expansion is a
///   product of three entries, so this moves the determinant by at most `6u P` with `P` the sum of
///   the absolute values of the six terms. The cross and dot products round each term by at most
///   5u more, `5u P`. Then `/6` and three products by L round 4u. L itself cancels exactly in
///   `det(E/L) L³ = det E`, so its own error does not enter. To first order, the relative error
///   of a volume is `(11 P/|det| + 4) u`. P/|det| is evaluated here per cell, so the bound does
///   not assume a cell shape; it is 1 where the expansion has no terms of opposite sign.
/// - The sum: each addition rounds by at most u times the partial sum it forms, so the
///   recursive sum is off by at most `u Σⱼ |ŝⱼ|` over the computed partial sums.
///
/// The second-order terms are smaller than these by a factor of order `n u`, below 1e-13 for the
/// at most 384 cells here; the factor `1 + 2^−20` covers them.
fn volume_sum_and_limit(mesh: &TetraMesh, topology: &TetraTopology) -> (f64, f64) {
    let u = f64::EPSILON / 2.0;
    let mut sum = 0.0_f64;
    let mut partial_sums = 0.0_f64;
    let mut volume_rounding = 0.0_f64;
    for (tet, cell) in topology.elements.iter().zip(&mesh.cells) {
        sum += tet.volume;
        partial_sums += sum.abs();
        let p = cell.map(|vertex| mesh.vertices_m[vertex]);
        let e: Vec<[f64; 3]> = (1..4)
            .map(|i| std::array::from_fn(|axis| p[i][axis] - p[0][axis]))
            .collect();
        // The six permutations of the columns with their signs.
        let terms = [
            (0, 1, 2, 1.0),
            (1, 2, 0, 1.0),
            (2, 0, 1, 1.0),
            (0, 2, 1, -1.0),
            (1, 0, 2, -1.0),
            (2, 1, 0, -1.0),
        ]
        .map(|(a, b, c, sign)| sign * e[0][a] * e[1][b] * e[2][c]);
        let determinant: f64 = terms.iter().sum();
        let magnitude: f64 = terms.iter().map(|term| term.abs()).sum();
        volume_rounding += (11.0 * magnitude / determinant.abs() + 4.0) * u * tet.volume;
    }
    let limit = (u * partial_sums + volume_rounding) * (1.0 + 2.0_f64.powi(-20));
    (sum, limit)
}

#[test]
fn structured_blocks_pass_the_mesh_check() {
    for split in [CubeSplit::Kuhn, CubeSplit::FiveAlternating] {
        for k in 1..=4 {
            let mesh = unit_cube(k, split);
            let topology = mesh
                .check(PATH)
                .unwrap_or_else(|error| panic!("{split:?} k={k}: {error}"));
            let cells_per_cube = if split == CubeSplit::Kuhn { 6 } else { 5 };
            assert_eq!(topology.elements.len(), cells_per_cube * k * k * k);
            // Each face of the unit cube is split into 2k² triangles; the volumes add up to 1.
            let triangles: usize = topology.boundaries.values().map(Vec::len).sum();
            assert_eq!(triangles, 6 * 2 * k * k, "{split:?} k={k}");
            let (volume, limit) = volume_sum_and_limit(&mesh, &topology);
            assert!(
                (volume - 1.0).abs() <= limit,
                "{split:?} k={k}: volume {volume}, error {:e} above the derived {limit:e}",
                volume - 1.0
            );
            // Measured, as (volume − 1)/ε for k = 1..=4: Kuhn 1, 3, 6, −26 (384 cells at k = 4),
            // five tetrahedra −0.5, 1, 4, −13 (320 cells at k = 4), against derived limits of
            // 9.3, 19.8, 48.3, 103.8 and 9.2, 17.9, 41.7, 87.9. The a-priori bound of a recursive
            // sum grows with the cell count, the rounding does not. This gate at 64 ε is not
            // derived: it guards the measured figures, so a change of the mesh check that
            // doubles the error at k = 4 fails here.
            assert!(
                (volume - 1.0).abs() <= 64.0 * f64::EPSILON,
                "{split:?} k={k}: volume {volume}"
            );
        }
    }
}

#[test]
fn a_non_alternating_five_tetrahedron_split_is_rejected() {
    // Neighbouring subcubes split their shared face along different diagonals, so the cells do
    // not meet face to face; the check finds the mesh disconnected before it looks at regions.
    for k in 2..=4 {
        let (path, message) = rejection(&unit_cube(k, CubeSplit::FiveUniform));
        assert!(path.starts_with("mesh.cells["), "k={k}: {path}: {message}");
        assert!(message.contains("connected"), "k={k}: {message}");
    }
    // A single subcube has no neighbour, so its split is valid.
    assert!(unit_cube(1, CubeSplit::FiveUniform).check(PATH).is_ok());
}

#[test]
fn cell_faults_name_the_cell() {
    let mut mesh = valid();
    mesh.cells[3][0] = 99;
    assert_rejected(&mesh, "mesh.cells[3]", "four distinct in-range vertices");

    let mut mesh = valid();
    mesh.cells[3][1] = mesh.cells[3][0];
    assert_rejected(&mesh, "mesh.cells[3]", "four distinct in-range vertices");

    // The same vertex set in another order is still the same tetrahedron.
    let mut mesh = valid();
    let mut copy = mesh.cells[7];
    copy.rotate_left(1);
    mesh.cells.push(copy);
    assert_rejected(&mesh, "mesh.cells[48]", "duplicate tetrahedron");

    // Swapping two vertices reverses the orientation.
    let mut mesh = valid();
    mesh.cells[5].swap(0, 1);
    assert_rejected(&mesh, "mesh.cells[5]", "inverted, degenerate");

    // Four corners of the bottom face square of the first subcube are coplanar.
    let mut mesh = valid();
    mesh.cells[5] = [
        vertex_index(2, [0, 0, 0]),
        vertex_index(2, [1, 0, 0]),
        vertex_index(2, [1, 1, 0]),
        vertex_index(2, [0, 1, 0]),
    ];
    assert_rejected(&mesh, "mesh.cells[5]", "inverted, degenerate");
}

#[test]
fn vertex_faults_name_the_vertex() {
    let mut mesh = valid();
    mesh.vertices_m[13][1] = f64::NAN;
    assert_rejected(&mesh, "mesh.vertices_m[13]", "finite");

    let mut mesh = valid();
    mesh.vertices_m[4][2] = f64::INFINITY;
    assert_rejected(&mesh, "mesh.vertices_m[4]", "finite");

    let mut mesh = valid();
    mesh.vertices_m.push([5.0, 5.0, 5.0]);
    assert_rejected(&mesh, "mesh.vertices_m[27]", "unused");
}

#[test]
fn whole_mesh_faults_name_the_mesh_or_the_first_offending_cell() {
    let mut mesh = valid();
    mesh.cells.clear();
    assert_rejected(&mesh, "mesh", "at least four vertices and one tetrahedron");

    // A separate tetrahedron away from the cube: valid on its own, but connected to nothing.
    // Connectivity is checked before the regions, so its unassigned faces are not reported.
    let mut mesh = valid();
    let first = mesh.vertices_m.len();
    mesh.vertices_m.extend([
        [3.0, 0.0, 0.0],
        [4.0, 0.0, 0.0],
        [3.0, 1.0, 0.0],
        [3.0, 0.0, 1.0],
    ]);
    mesh.cells.push([first, first + 1, first + 2, first + 3]);
    assert_rejected(&mesh, "mesh.cells[48]", "connected");

    // A third tetrahedron on an interior face, with its apex outside the cube so that it is
    // positively oriented; the face then belongs to three cells.
    let mut mesh = valid();
    let [p, q, r] = interior_face(&mesh);
    let apex = mesh.vertices_m.len();
    mesh.vertices_m.push([-3.0, -3.0, -3.0]);
    let mut cell = [p, q, r, apex];
    let volume = signed_volume(&mesh, cell);
    if volume < 0.0 {
        cell.swap(0, 1);
    }
    mesh.cells.push(cell);
    assert_rejected(&mesh, "mesh.cells[48]", "more than two tetrahedra");
}

#[test]
fn region_faults_name_the_region_field() {
    // Region 0 is checked first, so a fault in a later region is reported only if region 0 is
    // valid, which it is in every case below.
    let mut mesh = valid();
    mesh.boundary_regions[2].name = "  ".to_owned();
    assert_rejected(&mesh, "mesh.boundary_regions[2].name", "nonempty");

    let mut mesh = valid();
    mesh.boundary_regions[3].name = mesh.boundary_regions[0].name.clone();
    assert_rejected(
        &mesh,
        "mesh.boundary_regions[3].name",
        "duplicate region name",
    );

    let mut mesh = valid();
    mesh.boundary_regions[4].faces.clear();
    assert_rejected(&mesh, "mesh.boundary_regions[4].faces", "no faces");

    // A face of region 0 listed again in region 1.
    let mut mesh = valid();
    let face = mesh.boundary_regions[0].faces[0];
    mesh.boundary_regions[1].faces.push(face);
    let index = mesh.boundary_regions[1].faces.len() - 1;
    assert_rejected(
        &mesh,
        &format!("mesh.boundary_regions[1].faces[{index}]"),
        "unknown, interior, or already assigned",
    );

    let mut mesh = valid();
    let face = interior_face(&mesh);
    mesh.boundary_regions[0].faces.push(face);
    let index = mesh.boundary_regions[0].faces.len() - 1;
    assert_rejected(
        &mesh,
        &format!("mesh.boundary_regions[0].faces[{index}]"),
        "unknown, interior, or already assigned",
    );

    // Three vertices that form no face of the mesh.
    let mut mesh = valid();
    mesh.boundary_regions[0].faces[2] = [0, 13, 26];
    assert_rejected(
        &mesh,
        "mesh.boundary_regions[0].faces[2]",
        "unknown, interior, or already assigned",
    );

    // An exterior face left out of every region.
    let mut mesh = valid();
    mesh.boundary_regions[5].faces.pop();
    assert_rejected(&mesh, "mesh.boundary_regions", "has no region assignment");
}

fn signed_volume(mesh: &TetraMesh, cell: [usize; 4]) -> f64 {
    let [a, b, c, d] = cell.map(|i| mesh.vertices_m[i]);
    let e = |p: [f64; 3]| [p[0] - a[0], p[1] - a[1], p[2] - a[2]];
    let (u, v, w) = (e(b), e(c), e(d));
    u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
        + u[2] * (v[0] * w[1] - v[1] * w[0])
}
