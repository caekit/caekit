//! C7 for the approximate minimum degree ordering and the symbolic factorization of
//! `caekit-numerics`: the ordering is a bijection, the symbolic factor equals brute-force
//! elimination in the same order, the analytic zero-fill patterns are ordered without fill, and
//! the ordering and fill of the generated matrices are bitwise reproducible (C11).

use caekit_conformance::digest::RunDigest;
use caekit_conformance::generate::cube::{CubeFamily, dirichlet_laplacian};
use caekit_conformance::generate::elasticity::{Lame, free_stiffness};
use caekit_conformance::generate::kkt::lagrange_dirichlet;
use caekit_conformance::generate::kronecker::{Dimension, laplacian};
use caekit_conformance::generate::patterns::Pattern;
use caekit_conformance::matrix::SparseMatrix;
use caekit_conformance::symbolic::{eliminate, is_permutation};
use caekit_numerics::{
    Permutation, SymbolicFactorization, SymmetricPattern, approximate_minimum_degree,
};

/// Sizes of the G9 cases, as in `tests/symbolic.rs`: the brute-force reference stays far below
/// the time budget of a debug WASI run.
const SIZES: [usize; 4] = [1, 7, 64, 200];

fn pattern(matrix: &SparseMatrix) -> SymmetricPattern {
    matrix
        .to_assembly()
        .pattern()
        .expect("a suite matrix has every index in range")
}

fn analyze(pattern: &SymmetricPattern, permutation: Permutation) -> SymbolicFactorization {
    SymbolicFactorization::analyze(pattern, permutation).expect("one entry per row")
}

/// Orders `matrix` by approximate minimum degree, checks the ordering and the symbolic factor
/// against brute-force elimination (C7), and returns the factor.
fn checked_amd(name: &str, matrix: &SparseMatrix) -> SymbolicFactorization {
    let pattern = pattern(matrix);
    let ordering = approximate_minimum_degree(&pattern);
    assert!(
        is_permutation(ordering.new_to_old(), matrix.size()),
        "{name}: the ordering is not a bijection"
    );
    let l = analyze(&pattern, ordering);
    assert_matches_elimination(name, matrix, &l);
    l
}

/// C7: column counts, elimination tree and fill equal those of brute-force elimination of the
/// symmetrized pattern in the same order. The parent of column j is the smallest row of column
/// j of L, because the elimination tree is defined that way.
fn assert_matches_elimination(name: &str, matrix: &SparseMatrix, l: &SymbolicFactorization) {
    let reference = eliminate(matrix, l.permutation().new_to_old())
        .expect("the ordering is a permutation of 0..n");
    assert_eq!(
        l.column_counts(),
        reference.column_counts(),
        "{name}: column counts"
    );
    let parents: Vec<Option<usize>> = reference
        .columns
        .iter()
        .map(|rows| rows.first().copied())
        .collect();
    assert_eq!(l.parent(), parents, "{name}: elimination tree");
    assert_eq!(l.fill(), reference.fill(), "{name}: fill");
    assert_eq!(
        l.lower_entries(),
        reference.lower_entries(),
        "{name}: entries of L"
    );
}

/// The G9 patterns whose zero-fill orders are derived in `generate::patterns`: the arrowhead
/// with its hub anywhere, the path and the complete binary tree. Every vertex of a tree or a
/// star that is not yet eliminated keeps a neighbour of degree at most one, so a minimum degree
/// ordering never creates fill on them, plain or scrambled.
fn zero_fill_patterns(n: usize) -> Vec<Pattern> {
    let mut patterns: Vec<Pattern> = [0, n / 2, n - 1]
        .into_iter()
        .map(|hub| Pattern::arrowhead(n, hub).expect("hub < n"))
        .collect();
    patterns.push(Pattern::path(n));
    patterns.push(Pattern::binary_tree(n));
    let scrambled: Vec<Pattern> = patterns.iter().map(Pattern::scrambled).collect();
    patterns.extend(scrambled);
    patterns
}

#[test]
fn trees_and_stars_are_ordered_without_fill() {
    for n in SIZES {
        for pattern in zero_fill_patterns(n) {
            let l = checked_amd(pattern.name(), pattern.matrix());
            assert_eq!(l.fill(), 0, "{}", pattern.name());
            assert_eq!(
                l.lower_entries(),
                n - 1,
                "{}: a tree has n − 1 edges",
                pattern.name()
            );
        }
    }
}

#[test]
fn the_ordering_does_not_depend_on_the_numbering_of_a_tree() {
    // A scramble renumbers the vertices; the factor of a tree stays fill-free, so its column
    // counts sum to the same number of edges whatever the numbering.
    for n in SIZES {
        let plain = checked_amd("path", Pattern::path(n).matrix());
        let scrambled = checked_amd("scrambled path", Pattern::path(n).scrambled().matrix());
        assert_eq!(plain.lower_entries(), scrambled.lower_entries(), "n={n}");
    }
}

#[test]
fn bands_match_elimination_and_a_scramble_does_not_defeat_the_ordering() {
    for n in SIZES {
        for w in [2, 3, 10] {
            let band = Pattern::band(n, w);
            let natural = analyze(&pattern(band.matrix()), Permutation::identity(n));
            let scrambled = band.scrambled();
            let ordered = checked_amd(scrambled.name(), scrambled.matrix());
            let unordered = analyze(&pattern(scrambled.matrix()), Permutation::identity(n));
            assert_matches_elimination(scrambled.name(), scrambled.matrix(), &unordered);
            // The natural order of a band has no fill, which minimum degree need not reach; it
            // must still do no worse than the scrambled numbering it was given.
            assert_eq!(natural.fill(), 0, "{}", band.name());
            assert!(
                ordered.fill() <= unordered.fill(),
                "{}: {} > {}",
                scrambled.name(),
                ordered.fill(),
                unordered.fill()
            );
        }
    }
}

/// The generated matrices whose orderings are checked against brute-force elimination: small
/// enough for the reference, whose cost is the sum of the squared column counts.
fn mesh_matrices() -> Vec<(String, SparseMatrix)> {
    let mut matrices = Vec::new();
    for family in [CubeFamily::Kuhn, CubeFamily::FiveAlternating] {
        for k in [3, 4, 8] {
            let laplacian = dirichlet_laplacian(family, k).expect("size within range");
            matrices.push((laplacian.name(), laplacian.matrix));
        }
    }
    for (dimension, k) in [(Dimension::Two, 16), (Dimension::Three, 6)] {
        let matrix = laplacian(dimension, k).expect("size within range");
        matrices.push((format!("G2 {dimension:?} k={k}"), matrix));
    }
    let lame = Lame::new(1.0, 1.0).expect("positive Lamé parameters");
    matrices.push((
        "G4 free stiffness k=3".to_owned(),
        free_stiffness(3, lame).expect("a valid cube"),
    ));
    let kkt = lagrange_dirichlet(3).expect("size within range");
    matrices.push(("G5 KKT k=3".to_owned(), kkt.problem.matrix));
    matrices
}

#[test]
fn mesh_matrices_match_elimination_and_fill_less_than_in_natural_order() {
    for (name, matrix) in mesh_matrices() {
        let ordered = checked_amd(&name, &matrix);
        let natural = analyze(&pattern(&matrix), Permutation::identity(matrix.size()));
        assert_matches_elimination(&name, &matrix, &natural);
        assert!(
            ordered.lower_entries() < natural.lower_entries(),
            "{name}: {} ≥ {}",
            ordered.lower_entries(),
            natural.lower_entries()
        );
    }
}

/// The measured size of L of one generated matrix, and the golden C11 digest of its ordering.
struct Golden {
    name: &'static str,
    matrix: fn() -> SparseMatrix,
    /// Rows of the matrix.
    size: usize,
    /// Positions strictly below the diagonal of the symmetrized pattern.
    edges: usize,
    /// Entries of L strictly below the diagonal in the natural order.
    natural: usize,
    /// Entries of L strictly below the diagonal with the approximate minimum degree ordering.
    ordered: usize,
    /// SHA-256 of the ordering and the column counts, [`ordering_digest`].
    digest: &'static str,
}

fn ordering_digest(l: &SymbolicFactorization) -> String {
    let mut digest = RunDigest::new("caekit-conformance/ordering/v1");
    digest.count(l.permutation().size());
    for &old in l.permutation().new_to_old() {
        digest.count(old);
    }
    for &count in l.column_counts() {
        digest.count(count);
    }
    digest.finish()
}

/// An irregular graph of 300 vertices with no mesh structure: vertex i is joined to
/// `(i² + 7i + 3) mod 300` and to `(37i + 11) mod 300`. The quadratic map collides often, so the
/// degrees vary from vertex to vertex, unlike on the generated meshes.
fn irregular() -> SparseMatrix {
    let n = 300;
    let mut triplets: Vec<(usize, usize, f64)> = (0..n).map(|i| (i, i, 1.0)).collect();
    for i in 0..n {
        for j in [(i * i + 7 * i + 3) % n, (37 * i + 11) % n] {
            if i != j {
                triplets.push((i, j, 1.0));
                triplets.push((j, i, 1.0));
            }
        }
    }
    SparseMatrix::from_triplets(n, triplets).expect("indices below n")
}

fn g1(k: usize) -> SparseMatrix {
    dirichlet_laplacian(CubeFamily::Kuhn, k)
        .expect("size within range")
        .matrix
}

fn g3(k: usize) -> SparseMatrix {
    dirichlet_laplacian(CubeFamily::FiveAlternating, k)
        .expect("size within range")
        .matrix
}

/// Measured with this file on the commit that adds it, natively; the WASI run must give the
/// same integers and digests, because the ordering and the analysis use integer arithmetic only.
/// They are regression values, not derived ones: a change of the ordering that changes them must
/// record the new values and the reason in docs/conformance.md.
const GOLDEN: [Golden; 5] = [
    Golden {
        name: "irregular n=300",
        matrix: irregular,
        size: 300,
        edges: 594,
        natural: 13945,
        ordered: 1852,
        digest: "88d7387c8cbc04cded6a31fa8b817c881f5e74a911aaa57ff4a67cc51e71c479",
    },
    Golden {
        name: "G1 Kuhn k=8",
        matrix: || g1(8),
        size: 343,
        edges: 1854,
        natural: 16758,
        ordered: 10980,
        digest: "b883b603da6ea3606caed2844a6f240e89e96d411c0181d205d69d7914db30dc",
    },
    Golden {
        name: "G1 Kuhn k=16",
        matrix: || g1(16),
        size: 3375,
        edges: 21014,
        natural: 759150,
        ordered: 404731,
        digest: "a0ba5fcdf821956122997a4bdbcdd9897bbd62b1b68c53a483b10e39e465ac8d",
    },
    Golden {
        name: "G3 five-tet k=16",
        matrix: || g3(16),
        size: 3375,
        edges: 18270,
        natural: 734160,
        ordered: 211246,
        digest: "280425a335af6c160243a565d451033924a7d276e822c6f4295c24b3638815fd",
    },
    Golden {
        name: "G2 3D k=16",
        matrix: || laplacian(Dimension::Three, 16).expect("size within range"),
        size: 4096,
        edges: 11520,
        natural: 986895,
        ordered: 285515,
        digest: "eebdf5ae5666e8fddc85b2436e06ab8e0538a65f6e90b00d33efd453d37ba37e",
    },
];

#[test]
fn orderings_and_fill_match_the_golden_values() {
    for golden in &GOLDEN {
        let matrix = (golden.matrix)();
        let pattern = pattern(&matrix);
        let first = analyze(&pattern, approximate_minimum_degree(&pattern));
        let second = analyze(&pattern, approximate_minimum_degree(&pattern));
        assert_eq!(first, second, "{}: two runs differ", golden.name);
        let natural = analyze(&pattern, Permutation::identity(pattern.size()));
        assert_eq!(pattern.size(), golden.size, "{}: rows", golden.name);
        assert_eq!(pattern.edges(), golden.edges, "{}: edges", golden.name);
        assert_eq!(
            natural.lower_entries(),
            golden.natural,
            "{}: natural order",
            golden.name
        );
        assert_eq!(
            first.lower_entries(),
            golden.ordered,
            "{}: ordered",
            golden.name
        );
        assert_eq!(
            ordering_digest(&first),
            golden.digest,
            "{}: digest",
            golden.name
        );
    }
}

#[test]
fn an_invalid_assembly_has_no_pattern() {
    let mut assembly = caekit_numerics::SparseAssembly::new(2);
    assembly.add(0, 2, 1.0);
    assert_eq!(
        assembly.pattern(),
        Err(caekit_numerics::InvalidStructure::InvalidAssembly)
    );
}
