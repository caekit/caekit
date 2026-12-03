//! Sparsity patterns, permutations and the approximate minimum degree ordering.
//!
//! These are the structural steps of a sparse direct solve, before any value is factored: the
//! symmetric pattern of a matrix, a fill-reducing permutation of it, and (in
//! [`crate::SymbolicFactorization`]) the pattern of its factor. They use integer arithmetic only,
//! so their results are bitwise identical on every platform.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

/// Why a pattern, a permutation or a symbolic factorization could not be built.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum InvalidStructure {
    /// A position names a row or a column at or beyond the size of the matrix.
    IndexOutOfRange {
        /// Zero-based row of the position.
        row: usize,
        /// Zero-based column of the position.
        column: usize,
        /// Number of rows and columns of the matrix.
        size: usize,
    },
    /// The assembly was marked invalid by an earlier [`crate::SparseAssembly::add`] with an index
    /// out of range, so its pattern is not known.
    InvalidAssembly,
    /// A permutation does not hold every index of `0..size` exactly once.
    NotAPermutation {
        /// Number of indices the permutation must hold.
        size: usize,
    },
    /// A permutation and a pattern differ in size.
    SizeMismatch {
        /// Size of the pattern.
        pattern: usize,
        /// Size of the permutation.
        permutation: usize,
    },
}

impl fmt::Display for InvalidStructure {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::IndexOutOfRange { row, column, size } => write!(
                f,
                "position ({row}, {column}) is outside a matrix of {size} rows and columns"
            ),
            Self::InvalidAssembly => f.write_str(
                "the assembly received an index out of range, so its pattern is unknown",
            ),
            Self::NotAPermutation { size } => {
                write!(
                    f,
                    "the permutation does not hold every index of 0..{size} exactly once"
                )
            }
            Self::SizeMismatch {
                pattern,
                permutation,
            } => write!(
                f,
                "the pattern has {pattern} rows but the permutation has {permutation} entries"
            ),
        }
    }
}

impl std::error::Error for InvalidStructure {}

/// The structurally symmetric off-diagonal pattern of a square sparse matrix: its adjacency graph.
///
/// Vertex `i` is row and column `i`. Vertices `i ≠ j` are adjacent when position `(i, j)` or
/// `(j, i)` is stored, whatever its value, so exact cancellation never removes an edge and the
/// pattern depends only on which positions were stored. The diagonal is not part of the graph.
/// The neighbours of each vertex are held in ascending order without repetition.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SymmetricPattern {
    offsets: Vec<usize>,
    neighbours: Vec<usize>,
}

impl SymmetricPattern {
    /// Builds the pattern of a `size × size` matrix from its stored `(row, column)` positions,
    /// zero-based. Repeated positions, diagonal positions and the order of the positions do not
    /// matter; the pattern is symmetrized.
    ///
    /// # Errors
    ///
    /// [`InvalidStructure::IndexOutOfRange`] for the first position whose row or column is at
    /// or beyond `size`.
    pub fn from_positions(
        size: usize,
        positions: impl IntoIterator<Item = (usize, usize)>,
    ) -> Result<Self, InvalidStructure> {
        let mut edges = Vec::new();
        for (row, column) in positions {
            if row >= size || column >= size {
                return Err(InvalidStructure::IndexOutOfRange { row, column, size });
            }
            if row != column {
                edges.push((row, column));
                edges.push((column, row));
            }
        }
        // Equal pairs are indistinguishable, so an unstable sort gives the same result everywhere.
        edges.sort_unstable();
        edges.dedup();
        let mut offsets = Vec::with_capacity(size + 1);
        offsets.push(0);
        let mut next = 0;
        for vertex in 0..size {
            while next < edges.len() && edges[next].0 == vertex {
                next += 1;
            }
            offsets.push(next);
        }
        let neighbours = edges.into_iter().map(|(_, column)| column).collect();
        Ok(Self {
            offsets,
            neighbours,
        })
    }

    /// Number of rows and columns of the matrix, the number of vertices.
    pub fn size(&self) -> usize {
        self.offsets.len() - 1
    }

    /// The neighbours of `vertex` in ascending order, or `None` when `vertex` is at or beyond
    /// [`SymmetricPattern::size`].
    pub fn neighbours(&self, vertex: usize) -> Option<&[usize]> {
        let start = *self.offsets.get(vertex)?;
        let end = *self.offsets.get(vertex + 1)?;
        Some(&self.neighbours[start..end])
    }

    /// Number of edges: the number of positions strictly below the diagonal of the symmetrized
    /// pattern.
    pub fn edges(&self) -> usize {
        self.neighbours.len() / 2
    }

    /// Builds a pattern from the neighbour list of each vertex, which must be ascending, free of
    /// repetitions and of the vertex itself, and symmetric; the caller guarantees it.
    pub(crate) fn from_adjacency(lists: Vec<Vec<usize>>) -> Self {
        let mut offsets = Vec::with_capacity(lists.len() + 1);
        offsets.push(0);
        let mut neighbours = Vec::with_capacity(lists.iter().map(Vec::len).sum());
        for list in lists {
            neighbours.extend(list);
            offsets.push(neighbours.len());
        }
        Self {
            offsets,
            neighbours,
        }
    }

    /// The neighbours of a vertex that is known to be in range.
    pub(crate) fn adjacent(&self, vertex: usize) -> &[usize] {
        &self.neighbours[self.offsets[vertex]..self.offsets[vertex + 1]]
    }
}

/// A symmetric permutation `P A Pᵀ` of a square matrix.
///
/// Row and column `k` of the permuted matrix are row and column `new_to_old()[k]` of the original
/// one, and `old_to_new()` is the inverse map. Both are bijections of `0..size`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Permutation {
    new_to_old: Vec<usize>,
    old_to_new: Vec<usize>,
}

impl Permutation {
    /// The permutation that leaves every index in place.
    pub fn identity(size: usize) -> Self {
        Self {
            new_to_old: (0..size).collect(),
            old_to_new: (0..size).collect(),
        }
    }

    /// Builds a permutation from the original index of each new position.
    ///
    /// # Errors
    ///
    /// [`InvalidStructure::NotAPermutation`] when an index is repeated or is at or beyond
    /// `new_to_old.len()`.
    pub fn from_new_to_old(new_to_old: Vec<usize>) -> Result<Self, InvalidStructure> {
        let size = new_to_old.len();
        let mut old_to_new = vec![usize::MAX; size];
        for (new, &old) in new_to_old.iter().enumerate() {
            match old_to_new.get_mut(old) {
                Some(slot) if *slot == usize::MAX => *slot = new,
                _ => return Err(InvalidStructure::NotAPermutation { size }),
            }
        }
        Ok(Self {
            new_to_old,
            old_to_new,
        })
    }

    /// Number of indices permuted.
    pub fn size(&self) -> usize {
        self.new_to_old.len()
    }

    /// The original index of each new position.
    pub fn new_to_old(&self) -> &[usize] {
        &self.new_to_old
    }

    /// The new position of each original index.
    pub fn old_to_new(&self) -> &[usize] {
        &self.old_to_new
    }
}

/// Role of a vertex of the quotient graph during the minimum degree elimination.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Role {
    /// A principal variable: not yet eliminated and not merged into another variable.
    Variable,
    /// An eliminated pivot that stands for the clique of its uneliminated neighbours.
    Element,
    /// An element whose variables all belong to a later element, so it carries no information.
    Absorbed,
    /// A variable merged into an indistinguishable principal variable, or eliminated together
    /// with a pivot; it is ordered with that variable or pivot.
    Merged,
}

/// Computes a fill-reducing ordering of `pattern` by approximate minimum degree.
///
/// The method is the approximate minimum degree algorithm of Amestoy, Davis and Duff (1996),
/// cited in docs/provenance.md: elimination on the quotient graph, with element absorption,
/// aggressive absorption, mass elimination, indistinguishable variables merged into
/// supervariables, and the approximate external degree of that paper in place of the exact one.
/// It differs from the authors' AMD package in three stated ways: it does not set dense rows
/// aside, it does not postorder the assembly tree, and among variables of equal approximate
/// degree it eliminates the one of smallest index. A dense row is therefore ordered by its
/// degree like any other.
///
/// The result depends only on the pattern. It uses integer arithmetic and ordered collections
/// only, so it is bitwise identical on every platform. The fill it gives is not minimal in
/// general; minimizing fill is NP-hard. On a tree, which has a vertex of degree at most one at
/// every step, it eliminates without fill.
pub fn approximate_minimum_degree(pattern: &SymmetricPattern) -> Permutation {
    let mut graph = QuotientGraph::new(pattern);
    while let Some((_, pivot)) = graph.queue.pop_first() {
        graph.eliminate(pivot);
    }
    let mut new_to_old = Vec::with_capacity(graph.size);
    for &pivot in &graph.order {
        new_to_old.push(pivot);
        new_to_old.extend_from_slice(&graph.members[pivot]);
    }
    Permutation::from_new_to_old(new_to_old)
        .expect("every vertex is eliminated once, as a pivot or as a member of one")
}

/// The quotient graph of Amestoy, Davis and Duff (1996), section 2.
///
/// For a principal variable `i`, `variables[i]` is its set `A_i` of adjacent variables and
/// `elements[i]` its set `E_i` of adjacent elements. For an element `e`, `variables[e]` is its
/// set `L_e`. Lists may hold ids that are no longer principal variables or live elements; they
/// are skipped where read and pruned when their owner is next updated.
struct QuotientGraph {
    size: usize,
    role: Vec<Role>,
    /// Number of original vertices a principal variable stands for; 1 at the start.
    weight: Vec<usize>,
    /// For a variable, the upper bound of its weighted external degree that orders the queue.
    /// For an element, the weighted size of `L_e`, which merges and eliminations keep exact: a
    /// variable merges only into one with the same elements, and eliminating a member of `L_e`
    /// absorbs `e`.
    degree: Vec<usize>,
    variables: Vec<Vec<usize>>,
    elements: Vec<Vec<usize>>,
    /// The original vertices ordered right after a pivot or a principal variable, in order.
    members: Vec<Vec<usize>>,
    /// Principal variables by (approximate degree, index); the first one is the next pivot.
    queue: BTreeSet<(usize, usize)>,
    /// Pivots in the order of elimination.
    order: Vec<usize>,
    /// Number of original vertices eliminated so far.
    eliminated: usize,
    /// Whether a variable is in the set `L_p` of the current pivot.
    in_pivot_set: Vec<bool>,
    /// For an element touched by the current pivot, the weighted size of `L_e \ L_p`.
    external: Vec<Option<usize>>,
    /// For a variable of `L_p`, the weighted size of its neighbourhood outside `L_p` (the bound
    /// of the paper), and the bound in use once the old degree is taken into account.
    outside: Vec<usize>,
    bound: Vec<usize>,
    /// Marks of the supervariable comparison, valid where equal to `mark_generation`.
    mark: Vec<usize>,
    mark_generation: usize,
}

impl QuotientGraph {
    fn new(pattern: &SymmetricPattern) -> Self {
        let size = pattern.size();
        let variables: Vec<Vec<usize>> = (0..size).map(|i| pattern.adjacent(i).to_vec()).collect();
        let degree: Vec<usize> = variables.iter().map(Vec::len).collect();
        let queue = degree.iter().copied().zip(0..size).collect();
        Self {
            size,
            role: vec![Role::Variable; size],
            weight: vec![1; size],
            degree,
            variables,
            elements: vec![Vec::new(); size],
            members: vec![Vec::new(); size],
            queue,
            order: Vec::with_capacity(size),
            eliminated: 0,
            in_pivot_set: vec![false; size],
            external: vec![None; size],
            outside: vec![0; size],
            bound: vec![0; size],
            mark: vec![0; size],
            mark_generation: 0,
        }
    }

    /// Eliminates the principal variable `pivot`, already removed from the queue, and updates
    /// the variables of its new element (Amestoy, Davis and Duff 1996, algorithm 2).
    fn eliminate(&mut self, pivot: usize) {
        self.order.push(pivot);
        self.eliminated += self.weight[pivot];

        let pivot_set = self.form_element(pivot);
        for &i in &pivot_set {
            self.queue.remove(&(self.degree[i], i));
        }
        let touched = self.measure_elements(&pivot_set);
        self.update_neighbourhoods(pivot, &pivot_set);
        let pivot_set = self.mass_eliminate(pivot, pivot_set);
        self.merge_indistinguishable(&pivot_set);
        let pivot_set: Vec<usize> = pivot_set
            .into_iter()
            .filter(|&i| self.role[i] == Role::Variable)
            .collect();

        // The weighted size of L_p, after mass elimination; merges move weight within it.
        let pivot_weight: usize = pivot_set.iter().map(|&i| self.weight[i]).sum();
        let remaining = self.size - self.eliminated;
        for &i in &pivot_set {
            let degree =
                (self.bound[i] + pivot_weight - self.weight[i]).min(remaining - self.weight[i]);
            self.degree[i] = degree;
            self.queue.insert((degree, i));
            self.in_pivot_set[i] = false;
        }
        for e in touched {
            self.external[e] = None;
        }
        self.degree[pivot] = pivot_weight;
        self.variables[pivot] = pivot_set;
    }

    /// Forms `L_p`, the principal variables adjacent to `pivot` directly or through one of its
    /// elements, marks them, and absorbs those elements into the new one.
    fn form_element(&mut self, pivot: usize) -> Vec<usize> {
        // The pivot is an element from here on, so no list counts it as a variable.
        self.role[pivot] = Role::Element;
        let mut pivot_set = Vec::new();
        let direct = std::mem::take(&mut self.variables[pivot]);
        let elements = std::mem::take(&mut self.elements[pivot]);
        let through_elements = elements
            .iter()
            .filter(|&&e| self.role[e] == Role::Element)
            .map(|&e| std::mem::take(&mut self.variables[e]))
            .collect::<Vec<_>>();
        for i in direct
            .into_iter()
            .chain(through_elements.into_iter().flatten())
        {
            if self.role[i] == Role::Variable && !self.in_pivot_set[i] {
                self.in_pivot_set[i] = true;
                pivot_set.push(i);
            }
        }
        for e in elements {
            if self.role[e] == Role::Element {
                self.role[e] = Role::Absorbed;
            }
        }
        pivot_set
    }

    /// Computes `|L_e \ L_p|`, weighted, for every live element adjacent to a variable of `L_p`,
    /// and returns the elements touched.
    fn measure_elements(&mut self, pivot_set: &[usize]) -> Vec<usize> {
        let mut touched = Vec::new();
        for &i in pivot_set {
            for &e in &self.elements[i] {
                if self.role[e] != Role::Element {
                    continue;
                }
                let outside = self.external[e].get_or_insert_with(|| {
                    touched.push(e);
                    self.degree[e]
                });
                // `i` is in `L_e` with its full weight, which `degree[e]` counts exactly.
                *outside -= self.weight[i];
            }
        }
        touched
    }

    /// Prunes `E_i` and `A_i` of every variable of `L_p`, absorbs the elements that lie inside
    /// `L_p`, adds the new element, and bounds the weighted neighbourhood outside `L_p`.
    fn update_neighbourhoods(&mut self, pivot: usize, pivot_set: &[usize]) {
        for &i in pivot_set {
            let mut outside = 0;
            let mut elements = std::mem::take(&mut self.elements[i]);
            elements.retain(|&e| {
                if self.role[e] != Role::Element {
                    return false;
                }
                let external = self.external[e]
                    .expect("every live element adjacent to a variable of L_p was measured");
                if external == 0 {
                    // Aggressive absorption: L_e lies inside L_p, so the new element covers e.
                    self.role[e] = Role::Absorbed;
                    self.variables[e] = Vec::new();
                    return false;
                }
                outside += external;
                true
            });
            elements.push(pivot);
            self.elements[i] = elements;

            let mut variables = std::mem::take(&mut self.variables[i]);
            // A variable of L_p is now reached through the new element, so the edge is redundant.
            variables.retain(|&j| self.role[j] == Role::Variable && !self.in_pivot_set[j]);
            outside += variables.iter().map(|&j| self.weight[j]).sum::<usize>();
            self.variables[i] = variables;

            self.outside[i] = outside;
            // The neighbours of i outside L_p were neighbours before this step too, so the old
            // degree also bounds their weight; the paper's bound uses the smaller of the two.
            self.bound[i] = self.degree[i].min(outside);
        }
    }

    /// Eliminates with the pivot every variable whose only neighbour is the new element, and
    /// returns the rest of `L_p`.
    fn mass_eliminate(&mut self, pivot: usize, pivot_set: Vec<usize>) -> Vec<usize> {
        let mut rest = Vec::with_capacity(pivot_set.len());
        for i in pivot_set {
            if self.outside[i] == 0 {
                self.role[i] = Role::Merged;
                self.in_pivot_set[i] = false;
                self.eliminated += self.weight[i];
                let members = std::mem::take(&mut self.members[i]);
                self.members[pivot].push(i);
                self.members[pivot].extend(members);
                self.elements[i] = Vec::new();
                self.variables[i] = Vec::new();
            } else {
                rest.push(i);
            }
        }
        rest
    }

    /// Merges every variable of `L_p` into an earlier one with the same adjacent elements and
    /// variables. Such variables are indistinguishable: they stay so until both are eliminated,
    /// and eliminating them consecutively gives the same fill as any other order.
    fn merge_indistinguishable(&mut self, pivot_set: &[usize]) {
        let mut buckets: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for &i in pivot_set {
            let hash = self.elements[i]
                .iter()
                .chain(&self.variables[i])
                .fold(0_usize, |sum, &j| sum.wrapping_add(j));
            buckets.entry(hash).or_default().push(i);
        }
        for bucket in buckets.into_values().filter(|bucket| bucket.len() > 1) {
            for (index, &i) in bucket.iter().enumerate() {
                if self.role[i] != Role::Variable {
                    continue;
                }
                self.mark_generation += 1;
                for &j in self.elements[i].iter().chain(&self.variables[i]) {
                    self.mark[j] = self.mark_generation;
                }
                for &j in &bucket[index + 1..] {
                    if self.role[j] != Role::Variable || !self.same_neighbourhood(i, j) {
                        continue;
                    }
                    self.role[j] = Role::Merged;
                    self.in_pivot_set[j] = false;
                    self.weight[i] += self.weight[j];
                    // The two have the same neighbourhood outside L_p, so either bound holds.
                    self.bound[i] = self.bound[i].min(self.bound[j]);
                    let members = std::mem::take(&mut self.members[j]);
                    self.members[i].push(j);
                    self.members[i].extend(members);
                    self.elements[j] = Vec::new();
                    self.variables[j] = Vec::new();
                }
            }
        }
    }

    /// Whether `E_j` and `A_j` equal `E_i` and `A_i`, whose union is marked. The lists hold no
    /// repetitions, and elements and variables are distinct vertices, so equal lengths and every
    /// entry of `j` marked mean equal sets.
    fn same_neighbourhood(&self, i: usize, j: usize) -> bool {
        self.elements[j].len() == self.elements[i].len()
            && self.variables[j].len() == self.variables[i].len()
            && self.elements[j]
                .iter()
                .chain(&self.variables[j])
                .all(|&k| self.mark[k] == self.mark_generation)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pattern(size: usize, edges: &[(usize, usize)]) -> SymmetricPattern {
        SymmetricPattern::from_positions(size, edges.iter().copied()).expect("indices in range")
    }

    #[test]
    fn the_pattern_is_symmetrized_without_the_diagonal_or_repetitions() {
        let p = pattern(4, &[(0, 1), (1, 0), (2, 2), (3, 0), (0, 1)]);
        assert_eq!(p.size(), 4);
        assert_eq!(p.neighbours(0), Some(&[1, 3][..]));
        assert_eq!(p.neighbours(1), Some(&[0][..]));
        assert_eq!(p.neighbours(2), Some(&[][..]));
        assert_eq!(p.neighbours(3), Some(&[0][..]));
        assert_eq!(p.neighbours(4), None);
        assert_eq!(p.edges(), 2);
    }

    #[test]
    fn a_position_out_of_range_is_rejected() {
        assert_eq!(
            SymmetricPattern::from_positions(3, [(0, 1), (1, 3)]),
            Err(InvalidStructure::IndexOutOfRange {
                row: 1,
                column: 3,
                size: 3
            })
        );
    }

    #[test]
    fn a_permutation_must_be_a_bijection() {
        assert!(Permutation::from_new_to_old(vec![2, 0, 1]).is_ok());
        for bad in [vec![0, 0, 1], vec![0, 1, 3]] {
            assert_eq!(
                Permutation::from_new_to_old(bad),
                Err(InvalidStructure::NotAPermutation { size: 3 })
            );
        }
        let p = Permutation::from_new_to_old(vec![2, 0, 1]).expect("bijection");
        assert_eq!(p.old_to_new(), &[1, 2, 0]);
    }

    #[test]
    fn an_empty_pattern_gives_an_empty_ordering() {
        assert_eq!(approximate_minimum_degree(&pattern(0, &[])).size(), 0);
    }

    #[test]
    fn a_star_is_ordered_without_fill() {
        // Every leaf has degree 1 and the hub degree 4, so leaves go first. Once one leaf is
        // left, it and the hub both have degree 1, and either order leaves no fill.
        let p = pattern(5, &[(2, 0), (2, 1), (2, 3), (2, 4)]);
        let order = approximate_minimum_degree(&p);
        assert_eq!(order.new_to_old(), &[0, 1, 3, 2, 4]);
        let l = crate::SymbolicFactorization::analyze(&p, order).expect("same size");
        assert_eq!(l.fill(), 0);
    }
}
