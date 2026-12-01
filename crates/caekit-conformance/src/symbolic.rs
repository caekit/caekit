//! C7, the structural reference of orderings and symbolic factorizations, by brute-force
//! elimination.

use std::collections::BTreeSet;

use crate::matrix::SparseMatrix;

/// Whether `permutation` holds every index of `0..n` exactly once.
pub fn is_permutation(permutation: &[usize], n: usize) -> bool {
    if permutation.len() != n {
        return false;
    }
    let mut seen = vec![false; n];
    permutation
        .iter()
        .all(|&i| i < n && !std::mem::replace(&mut seen[i], true))
}

/// The pattern of the strictly lower triangular factor L of `P A Pᵀ`, derived by eliminating
/// the graph of A vertex by vertex.
///
/// Eliminating vertex k connects all its later neighbours pairwise; column k of L holds those
/// neighbours. The pattern is structural: it follows the stored positions of A, symmetrized,
/// whatever their values, so exact cancellation never removes an entry (decision 6). The cost
/// is the sum of the squared column counts, so it is meant for matrices of up to a few thousand
/// rows.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SymbolicFactor {
    /// Row indices, in the permuted numbering, of the entries below the diagonal of each column
    /// of L, ascending.
    pub columns: Vec<Vec<usize>>,
    /// Number of positions strictly below the diagonal of the symmetrized pattern of
    /// `P A Pᵀ`.
    pub original_lower_entries: usize,
}

impl SymbolicFactor {
    /// Number of entries strictly below the diagonal of each column of L.
    pub fn column_counts(&self) -> Vec<usize> {
        self.columns.iter().map(Vec::len).collect()
    }

    /// Number of entries strictly below the diagonal of L.
    pub fn lower_entries(&self) -> usize {
        self.columns.iter().map(Vec::len).sum()
    }

    /// Number of entries of L that are not in the symmetrized pattern of `P A Pᵀ`.
    pub fn fill(&self) -> usize {
        self.lower_entries() - self.original_lower_entries
    }

    /// Whether row `row` of column `column` of L is in the pattern.
    pub fn contains(&self, row: usize, column: usize) -> bool {
        self.columns
            .get(column)
            .is_some_and(|rows| rows.binary_search(&row).is_ok())
    }

    /// Number of stored entries of `lower`, in the permuted numbering, that lie outside the
    /// pattern and are not exactly 0.0. A symbolic analysis that predicts this pattern must give
    /// zero (C7, and the pattern part of C4).
    pub fn entries_outside(&self, lower: &SparseMatrix) -> usize {
        lower
            .entries()
            .filter(|&(i, j, value)| value != 0.0 && !self.contains(i, j))
            .count()
    }
}

/// Eliminates the symmetrized pattern of `a` in the order `permutation`, where row `i` of
/// `P A Pᵀ` is row `permutation[i]` of A.
///
/// Returns `None` when `permutation` is not a permutation of `0..n`.
pub fn eliminate(a: &SparseMatrix, permutation: &[usize]) -> Option<SymbolicFactor> {
    let n = a.size();
    if !is_permutation(permutation, n) {
        return None;
    }
    let mut position = vec![0; n];
    for (new, &old) in permutation.iter().enumerate() {
        position[old] = new;
    }
    let mut graph = vec![BTreeSet::new(); n];
    for (i, j, _) in a.entries() {
        let (i, j) = (position[i], position[j]);
        if i != j {
            graph[i].insert(j);
            graph[j].insert(i);
        }
    }
    let original_lower_entries = graph.iter().map(BTreeSet::len).sum::<usize>() / 2;
    let mut columns = Vec::with_capacity(n);
    for k in 0..n {
        let later: Vec<usize> = graph[k].range(k + 1..).copied().collect();
        for (index, &i) in later.iter().enumerate() {
            for &j in &later[index + 1..] {
                graph[i].insert(j);
                graph[j].insert(i);
            }
        }
        columns.push(later);
    }
    Some(SymbolicFactor {
        columns,
        original_lower_entries,
    })
}
