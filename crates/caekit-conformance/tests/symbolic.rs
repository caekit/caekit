//! C7: the structural reference `symbolic::eliminate` on the G9 ordering patterns, against the
//! fill derived on each generator and against an independent dense elimination.

use caekit_conformance::generate::patterns::{Pattern, Scramble, binary_tree_postorder};
use caekit_conformance::matrix::SparseMatrix;
use caekit_conformance::symbolic::{SymbolicFactor, eliminate, is_permutation};

/// Sizes of the brute-force cases: small enough that the dense reference, cubic in n, stays far
/// below the time budget of a debug WASI run, large enough that the scramble is not trivial.
const SIZES: [usize; 4] = [1, 7, 64, 200];

fn natural(n: usize) -> Vec<usize> {
    (0..n).collect()
}

fn factor(pattern: &Pattern, ordering: &[usize]) -> SymbolicFactor {
    eliminate(pattern.matrix(), ordering).expect("the ordering is a permutation of 0..n")
}

/// An independent reference: elimination on a dense boolean adjacency matrix. Eliminating k
/// joins every pair of later neighbours of k; column k of L is the set of later neighbours.
fn dense_elimination(a: &SparseMatrix, ordering: &[usize]) -> Vec<Vec<usize>> {
    let n = a.size();
    let mut position = vec![0; n];
    for (new, &old) in ordering.iter().enumerate() {
        position[old] = new;
    }
    let mut adjacent = vec![vec![false; n]; n];
    for (i, j, _) in a.entries() {
        adjacent[position[i]][position[j]] = true;
        adjacent[position[j]][position[i]] = true;
    }
    let mut columns = Vec::with_capacity(n);
    for k in 0..n {
        let later: Vec<usize> = (k + 1..n).filter(|&i| adjacent[i][k]).collect();
        for &i in &later {
            for &j in &later {
                adjacent[i][j] = true;
            }
        }
        columns.push(later);
    }
    columns
}

#[test]
fn arrowhead_with_the_hub_last_has_no_fill() {
    for n in SIZES {
        let pattern = Pattern::arrowhead(n, n - 1).expect("hub < n");
        let l = factor(&pattern, &natural(n));
        assert_eq!(l.fill(), 0, "{}", pattern.name());
        // Derived on `Pattern::arrowhead`: one entry, the hub, in each of the first n - 1
        // columns.
        let mut expected = vec![vec![n - 1]; n - 1];
        expected.push(Vec::new());
        assert_eq!(l.columns, expected, "{}", pattern.name());
        assert_eq!(l.original_lower_entries, n - 1, "{}", pattern.name());
    }
}

#[test]
fn arrowhead_with_the_hub_first_fills_every_pair_of_leaves() {
    for n in SIZES {
        let pattern = Pattern::arrowhead(n, 0).expect("hub < n");
        let l = factor(&pattern, &natural(n));
        // Derived on `Pattern::arrowhead`: the n - 1 leaves are joined pairwise.
        assert_eq!(l.fill(), (n - 1) * (n.max(2) - 2) / 2, "{}", pattern.name());
        // L is then dense: column k holds every later row.
        let expected: Vec<Vec<usize>> = (0..n).map(|k| (k + 1..n).collect()).collect();
        assert_eq!(l.columns, expected, "{}", pattern.name());
        assert_eq!(l.lower_entries(), n * (n - 1) / 2, "{}", pattern.name());
    }
}

#[test]
fn trees_eliminated_leaves_first_have_no_fill() {
    for n in SIZES {
        for (pattern, postorder) in [
            (Pattern::path(n), natural(n)),
            (Pattern::binary_tree(n), binary_tree_postorder(n)),
        ] {
            assert!(is_permutation(&postorder, n), "{}", pattern.name());
            let l = factor(&pattern, &postorder);
            assert_eq!(l.fill(), 0, "{}", pattern.name());
            // A tree of n vertices has n - 1 edges, and in a postorder each vertex but the root
            // has exactly its parent as later neighbour.
            let mut counts = vec![1; n.saturating_sub(1)];
            counts.extend((n > 0).then_some(0));
            assert_eq!(l.column_counts(), counts, "{}", pattern.name());
        }
    }
}

#[test]
fn the_binary_tree_in_heap_order_fills_as_the_dense_reference_does() {
    // Heap order eliminates the root first, joining its two children: fill is certain from
    // n = 3 on. The amount is not derived; the dense reference checks it.
    for n in SIZES.into_iter().filter(|&n| n >= 3) {
        let pattern = Pattern::binary_tree(n);
        let l = factor(&pattern, &natural(n));
        assert!(l.fill() >= 1, "{}: fill {}", pattern.name(), l.fill());
        assert!(l.contains(2, 0) && l.contains(2, 1), "{}", pattern.name());
        assert_eq!(
            l.columns,
            dense_elimination(pattern.matrix(), &natural(n)),
            "{}",
            pattern.name()
        );
    }
}

#[test]
fn a_band_in_natural_order_factors_into_the_band() {
    for n in SIZES {
        for w in [0, 1, 3, 10] {
            let pattern = Pattern::band(n, w);
            let l = factor(&pattern, &natural(n));
            // Derived on `Pattern::band`: column k holds k + 1 ..= min(k + w, n - 1).
            let expected: Vec<Vec<usize>> = (0..n)
                .map(|k| (k + 1..=(k + w).min(n - 1)).collect())
                .collect();
            assert_eq!(l.columns, expected, "{}", pattern.name());
            assert_eq!(l.fill(), 0, "{}", pattern.name());
            // Stored entries derived on `Pattern::band`, for w < n.
            if w < n {
                assert_eq!(
                    pattern.matrix().structural_entries(),
                    n * (2 * w + 1) - w * (w + 1),
                    "{}",
                    pattern.name()
                );
            }
        }
    }
}

/// The zero-fill orders of the unscrambled patterns.
fn zero_fill_cases(n: usize) -> Vec<(Pattern, Vec<usize>)> {
    vec![
        (Pattern::arrowhead(n, n - 1).expect("hub < n"), natural(n)),
        (Pattern::arrowhead(n, n / 2).expect("hub < n"), {
            // Any order with the hub last has zero fill.
            let mut order: Vec<usize> = (0..n).filter(|&i| i != n / 2).collect();
            order.push(n / 2);
            order
        }),
        (Pattern::path(n), natural(n)),
        (Pattern::binary_tree(n), binary_tree_postorder(n)),
        (Pattern::band(n, 3), natural(n)),
    ]
}

#[test]
fn the_scramble_is_a_bijection_with_a_unit_multiplier() {
    for n in [1, 2, 3, 7, 8, 64, 200, 255, 1000, 1024] {
        let scramble = Scramble::for_size(n);
        assert!(
            is_permutation(&scramble.images(), n),
            "n={n}: σ is not a bijection"
        );
        let (mut a, mut b) = (scramble.multiplier(), n);
        while b != 0 {
            (a, b) = (b, a % b);
        }
        assert_eq!(a, 1, "n={n}: gcd(a, n)");
        assert!(scramble.multiplier() > 5 * n / 8, "n={n}: a");
    }
    // For n ≤ 2 the documented scramble is the identity.
    assert_eq!(Scramble::for_size(2).images(), vec![0, 1]);
    // A concrete value, derived by hand: n = 8 gives a = ⌊40/8⌋ + 1 = 6, gcd(6, 8) = 2, so a = 7;
    // c = ⌊8/3⌋ = 2, and σ(i) = (7 i + 2) mod 8.
    assert_eq!(Scramble::for_size(8).images(), vec![2, 1, 0, 7, 6, 5, 4, 3]);
}

#[test]
fn unscrambling_recovers_the_zero_fill_factor() {
    for n in SIZES {
        let scramble = Scramble::for_size(n);
        for (pattern, ordering) in zero_fill_cases(n) {
            let scrambled = pattern.scrambled();
            assert!(scrambled.matrix().is_symmetric(), "{}", scrambled.name());
            let unscrambling = scramble.relabel(&ordering);
            assert!(is_permutation(&unscrambling, n), "{}", scrambled.name());
            let original = factor(&pattern, &ordering);
            let recovered = factor(&scrambled, &unscrambling);
            assert_eq!(recovered.fill(), 0, "{}", scrambled.name());
            // The permuted matrices are equal, so the factors are equal entry by entry.
            assert_eq!(recovered, original, "{}", scrambled.name());
        }
    }
}

#[test]
fn a_scrambled_band_in_natural_order_fills_as_the_dense_reference_does() {
    // The scramble must make the natural order a bad one, or the unscrambling test above would
    // prove nothing. The amount of fill is not derived; the dense reference checks it.
    for n in [64, 200] {
        let scrambled = Pattern::band(n, 3).scrambled();
        let l = factor(&scrambled, &natural(n));
        assert!(l.fill() > 0, "{}: fill {}", scrambled.name(), l.fill());
        assert_eq!(
            l.columns,
            dense_elimination(scrambled.matrix(), &natural(n)),
            "{}",
            scrambled.name()
        );
    }
}

#[test]
fn eliminate_rejects_orders_that_are_not_permutations() {
    let a = Pattern::band(5, 1);
    let a = a.matrix();
    for ordering in [
        vec![0, 1, 2, 3],       // too short
        vec![0, 1, 2, 3, 4, 0], // too long
        vec![0, 1, 2, 3, 3],    // repeated
        vec![0, 1, 2, 3, 5],    // out of range
    ] {
        assert!(eliminate(a, &ordering).is_none(), "{ordering:?}");
        assert!(!is_permutation(&ordering, 5), "{ordering:?}");
    }
    assert!(eliminate(a, &[4, 3, 2, 1, 0]).is_some());
    assert!(is_permutation(&[], 0));
    assert!(eliminate(&SparseMatrix::from_triplets(0, []).expect("empty"), &[]).is_some());
}

#[test]
fn eliminate_keeps_positions_whose_value_is_exactly_zero() {
    // Decision 6: the pattern is structural. Position (0, 1) accumulates 1 − 1 = 0.0 exactly and
    // position (0, 2) is stored as 0.0; both still couple their vertices.
    let a = SparseMatrix::from_triplets(
        3,
        [
            (0, 0, 4.0),
            (1, 1, 4.0),
            (2, 2, 4.0),
            (0, 1, 1.0),
            (0, 1, -1.0),
            (1, 0, 0.0),
            (0, 2, 0.0),
            (2, 0, 0.0),
        ],
    )
    .expect("indices in range");
    assert_eq!(a.zero_entries(), 4);
    let l = eliminate(&a, &[0, 1, 2]).expect("identity order");
    // Vertex 0 has later neighbours 1 and 2, so eliminating it joins them: one fill entry.
    assert_eq!(l.columns, vec![vec![1, 2], vec![2], vec![]]);
    assert_eq!(l.original_lower_entries, 2);
    assert_eq!(l.fill(), 1);
    // A position stored on one side only is symmetrized.
    let one_sided =
        SparseMatrix::from_triplets(2, [(0, 0, 1.0), (1, 1, 1.0), (1, 0, 0.0)]).expect("in range");
    let l = eliminate(&one_sided, &[0, 1]).expect("identity order");
    assert_eq!(l.columns, vec![vec![1], vec![]]);
}

#[test]
fn entries_outside_counts_only_nonzero_values_off_the_pattern() {
    let pattern = Pattern::band(4, 1);
    let l = factor(&pattern, &natural(4));
    // In the pattern: (1, 0). Outside: (2, 0) with 0.0, which does not count, and (3, 0) with a
    // nonzero value, which does.
    let lower = SparseMatrix::from_triplets(4, [(1, 0, -0.5), (2, 0, 0.0), (3, 0, 1e-300)])
        .expect("in range");
    assert_eq!(l.entries_outside(&lower), 1);
}
