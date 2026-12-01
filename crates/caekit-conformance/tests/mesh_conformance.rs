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
            let volume: f64 = topology.elements.iter().map(|tet| tet.volume).sum();
            // The volumes are products of quotients of lattice coordinates, each rounded;
            // 64 ε relative covers their sum over at most 320 cells with a wide margin.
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
