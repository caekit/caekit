//! Symbolic analysis: the elimination tree and the column counts of a Cholesky-type factor.

use crate::ordering::{InvalidStructure, Permutation, SymmetricPattern};

/// The structure of the factor `L` of `P A Pᵀ = L D Lᵀ` (or `L Lᵀ`), computed from the pattern of
/// `A` and a permutation before any value is factored.
///
/// It is structural: it assumes that no entry of `L` cancels to zero, so it holds for every
/// matrix with the given pattern and gives an upper bound of the entries any one of them needs.
/// `L` is unit lower triangular; every count and index below refers to its entries strictly
/// below the diagonal, in the permuted numbering.
///
/// Column `j` of `L` holds row `i > j` exactly when `i` is adjacent to `j` in the graph of
/// `P A Pᵀ` after the vertices before `j` are eliminated. The parent of `j` in the elimination
/// tree is the smallest such row (Liu 1990, cited in docs/provenance.md). The analysis uses
/// integer arithmetic only, takes time proportional to the entries of `A` and `L` plus the
/// path-compressed walks of the tree construction, and is bitwise identical on every platform.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SymbolicFactorization {
    permutation: Permutation,
    parent: Vec<Option<usize>>,
    column_counts: Vec<usize>,
    pattern_edges: usize,
}

impl SymbolicFactorization {
    /// Analyzes the factor of `pattern` permuted by `permutation`.
    ///
    /// # Errors
    ///
    /// [`InvalidStructure::SizeMismatch`] when the permutation does not have one entry per row of
    /// the pattern.
    pub fn analyze(
        pattern: &SymmetricPattern,
        permutation: Permutation,
    ) -> Result<Self, InvalidStructure> {
        let size = pattern.size();
        if permutation.size() != size {
            return Err(InvalidStructure::SizeMismatch {
                pattern: size,
                permutation: permutation.size(),
            });
        }
        let parent = elimination_tree(pattern, &permutation);
        let column_counts = column_counts(pattern, &permutation, &parent);
        Ok(Self {
            permutation,
            parent,
            column_counts,
            pattern_edges: pattern.edges(),
        })
    }

    /// The permutation the factor belongs to.
    pub fn permutation(&self) -> &Permutation {
        &self.permutation
    }

    /// The parent of each column in the elimination tree, in the permuted numbering; `None` for
    /// a root. A parent is always greater than its child. Columns whose subtrees share no
    /// entry of `L` can be factored independently.
    pub fn parent(&self) -> &[Option<usize>] {
        &self.parent
    }

    /// The number of entries strictly below the diagonal in each column of `L`, in the permuted
    /// numbering.
    pub fn column_counts(&self) -> &[usize] {
        &self.column_counts
    }

    /// The number of entries of `L` strictly below the diagonal.
    pub fn lower_entries(&self) -> usize {
        self.column_counts.iter().sum()
    }

    /// The fill: entries of `L` strictly below the diagonal that are not positions of the
    /// symmetrized pattern of `A`. A permutation does not change the number of those positions,
    /// and every one of them is an entry of `L`.
    pub fn fill(&self) -> usize {
        self.lower_entries() - self.pattern_edges
    }
}

const NONE: usize = usize::MAX;

/// Liu's algorithm with path compression: for each column `k`, every earlier neighbour `i`
/// lies in a subtree that `k` joins, so the root of that subtree, found through compressed
/// ancestor links, becomes a child of `k`.
fn elimination_tree(pattern: &SymmetricPattern, permutation: &Permutation) -> Vec<Option<usize>> {
    let size = pattern.size();
    let mut parent = vec![NONE; size];
    let mut ancestor = vec![NONE; size];
    for k in 0..size {
        for &old in pattern.adjacent(permutation.new_to_old()[k]) {
            let mut i = permutation.old_to_new()[old];
            while i < k {
                let next = ancestor[i];
                ancestor[i] = k;
                if next == NONE {
                    parent[i] = k;
                    break;
                }
                i = next;
            }
        }
    }
    parent
        .into_iter()
        .map(|p| (p != NONE).then_some(p))
        .collect()
}

/// The row subtrees: row `k` of `L` holds column `j < k` exactly when `j` lies on a tree path
/// from an earlier neighbour of `k` up to `k`. Walking each path until a vertex already counted
/// for row `k` visits every entry of `L` once.
fn column_counts(
    pattern: &SymmetricPattern,
    permutation: &Permutation,
    parent: &[Option<usize>],
) -> Vec<usize> {
    let size = pattern.size();
    let mut counts = vec![0; size];
    let mut visited = vec![NONE; size];
    for k in 0..size {
        visited[k] = k;
        for &old in pattern.adjacent(permutation.new_to_old()[k]) {
            let mut j = permutation.old_to_new()[old];
            if j > k {
                continue;
            }
            while visited[j] != k {
                visited[j] = k;
                counts[j] += 1;
                j = parent[j].expect("k is an ancestor of every earlier neighbour of k");
            }
        }
    }
    counts
}

#[cfg(test)]
mod tests {
    use super::*;

    fn analyze(size: usize, edges: &[(usize, usize)], order: Vec<usize>) -> SymbolicFactorization {
        let pattern =
            SymmetricPattern::from_positions(size, edges.iter().copied()).expect("in range");
        let permutation = Permutation::from_new_to_old(order).expect("bijection");
        SymbolicFactorization::analyze(&pattern, permutation).expect("same size")
    }

    #[test]
    fn an_arrowhead_with_its_hub_first_fills_completely() {
        // Eliminating the hub first joins every pair of the other three vertices.
        let l = analyze(4, &[(0, 1), (0, 2), (0, 3)], vec![0, 1, 2, 3]);
        assert_eq!(l.column_counts(), &[3, 2, 1, 0]);
        assert_eq!(l.parent(), &[Some(1), Some(2), Some(3), None]);
        assert_eq!(l.fill(), 3);
        // With the hub last there is no fill, and every leaf hangs from the hub.
        let l = analyze(4, &[(0, 1), (0, 2), (0, 3)], vec![1, 2, 3, 0]);
        assert_eq!(l.column_counts(), &[1, 1, 1, 0]);
        assert_eq!(l.parent(), &[Some(3), Some(3), Some(3), None]);
        assert_eq!(l.fill(), 0);
    }

    #[test]
    fn disconnected_vertices_are_roots() {
        let l = analyze(3, &[], vec![2, 0, 1]);
        assert_eq!(l.parent(), &[None, None, None]);
        assert_eq!(l.lower_entries(), 0);
    }

    #[test]
    fn a_permutation_of_another_size_is_rejected() {
        let pattern = SymmetricPattern::from_positions(3, [(0, 1)]).expect("in range");
        assert_eq!(
            SymbolicFactorization::analyze(&pattern, Permutation::identity(2)),
            Err(InvalidStructure::SizeMismatch {
                pattern: 3,
                permutation: 2
            })
        );
    }
}
