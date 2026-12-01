//! G9, ordering patterns: the arrowhead, two trees (a path and a complete binary tree) and band
//! matrices, each also under a fixed deterministic scramble of its numbering.
//!
//! Every matrix of this module is `I + L(G)`, the identity plus the graph Laplacian of an
//! undirected graph G: entry `(i, i)` is `1 + deg(i)` and entry `(i, j)` is −1 for every edge
//! `{i, j}` of G. The matrices are dimensionless and every entry is a small integer. Two facts
//! follow, and the problems of [`Pattern::problem`] rely on them:
//!
//! - `I + L(G)` is symmetric positive definite: `L(G)` is positive semidefinite
//!   (`xᵀ L x = Σ_{i,j} (xᵢ − xⱼ)²` over the edges), so every eigenvalue is at least 1.
//! - Every row is strictly diagonally dominant by exactly 1: `aᵢᵢ − Σ_{j≠i} |aᵢⱼ| = 1`. Varah's
//!   bound (Linear Algebra Appl. 11, 1975) then gives `‖A⁻¹‖∞ ≤ 1 / minᵢ (aᵢᵢ − Σ_{j≠i} |aᵢⱼ|)
//!   = 1`.
//!
//! The structural reference answers (C7) depend only on G, not on the values, and are derived on
//! the constructors: the fill of an elimination order is the number of edges that eliminating the
//! vertices in that order adds to G.

use crate::harness::{ExactSolution, Problem};
use crate::matrix::SparseMatrix;

/// A G9 matrix `I + L(G)` with a name for test messages.
///
/// The fields are private so that every value of this type is `I + L(G)` for some graph G, which
/// is what [`Pattern::problem`] needs for its bound of `‖A⁻¹‖∞`.
#[derive(Debug, Clone, PartialEq)]
pub struct Pattern {
    name: String,
    matrix: SparseMatrix,
}

impl Pattern {
    /// The arrowhead (star) of `n` vertices: the hub vertex `hub` is joined to every other
    /// vertex, and there is no other edge. `None` when `hub` is not less than `n`, which also
    /// excludes `n = 0`.
    ///
    /// Reference fill (C7): eliminating the hub last adds no edge, because every other vertex
    /// has the hub as its only neighbour, so L has one entry, in the hub's row, in each of the
    /// first `n − 1` columns. Eliminating the hub first joins its `n − 1` neighbours pairwise,
    /// `(n − 1)(n − 2) / 2` new edges; the remaining graph is then complete and no later step adds
    /// another, so L is dense. The hub row has `n` entries (`aₕₕ = n`); every other row has two
    /// (`aᵢᵢ = 2`, `aᵢₕ = −1`).
    pub fn arrowhead(n: usize, hub: usize) -> Option<Self> {
        if hub >= n {
            return None;
        }
        let edges = (0..n).filter(|&i| i != hub).map(|i| (hub, i));
        Some(Self::from_edges(
            format!("G9 arrowhead n={n} hub={hub}"),
            n,
            edges,
        ))
    }

    /// The path of `n` vertices, edges `{i, i + 1}` for `i < n − 1`: a tree rooted at vertex
    /// `n − 1` in which the parent of `i` is `i + 1`. Any `n`; `n = 0` gives the empty matrix.
    ///
    /// The matrix is tridiagonal. Reference fill (C7): the natural order `0, 1, …, n − 1` lists
    /// every vertex before its parent (a postorder, leaves first), so it adds no edge: when
    /// vertex i is eliminated, its only later neighbour is `i + 1`.
    pub fn path(n: usize) -> Self {
        let edges = (1..n).map(|i| (i - 1, i));
        Self::from_edges(format!("G9 path n={n}"), n, edges)
    }

    /// The complete binary tree of `n` vertices in heap numbering: vertex 0 is the root and the
    /// parent of vertex `i ≥ 1` is `(i − 1) / 2`. Any `n`; `n = 0` gives the empty matrix.
    ///
    /// Reference fill (C7): an order that lists every vertex after all its descendants, such as
    /// [`binary_tree_postorder`], adds no edge. When a vertex is eliminated its children are
    /// already gone, so its only later neighbour is its parent, and joining a single neighbour
    /// to nothing adds nothing. The natural heap order eliminates the root first and does fill.
    pub fn binary_tree(n: usize) -> Self {
        let edges = (1..n).map(|i| ((i - 1) / 2, i));
        Self::from_edges(format!("G9 binary tree n={n}"), n, edges)
    }

    /// The band of half-bandwidth `w` on `n` vertices: an edge `{i, j}` for every
    /// `0 < |i − j| ≤ w`. Any `n` and `w`; `w = 0` gives the identity and `w ≥ n − 1` the complete
    /// graph. The matrix stores `n (2w + 1) − w (w + 1)` entries for `w < n`.
    ///
    /// Reference fill (C7): in the natural order, column k of L holds exactly the rows
    /// `k + 1 ..= min(k + w, n − 1)`, the band itself, so the fill is zero. Induction on k: when
    /// vertex k is eliminated, its later neighbours are `k + 1 ..= min(k + w, n − 1)`, which lie
    /// within w of each other and are therefore already joined, so elimination adds no edge and
    /// the band pattern holds for the next step.
    pub fn band(n: usize, w: usize) -> Self {
        let edges = (0..n).flat_map(move |i| {
            let last = i.saturating_add(w).min(n.saturating_sub(1));
            (i + 1..=last).map(move |j| (i, j))
        });
        Self::from_edges(format!("G9 band n={n} w={w}"), n, edges)
    }

    /// The same graph with vertex i renamed `σ(i)` by [`Scramble::for_size`]: entry
    /// `(σ(i), σ(j))` of the result is entry `(i, j)` of this matrix.
    ///
    /// The result is again `I + L(G′)`, with G′ isomorphic to G. An elimination order that has
    /// some fill on this matrix has the same fill on the scrambled one when every vertex is
    /// renamed, which [`Scramble::relabel`] does.
    pub fn scrambled(&self) -> Self {
        let n = self.matrix.size();
        let scramble = Scramble::for_size(n);
        let matrix = SparseMatrix::from_triplets(
            n,
            self.matrix
                .entries()
                .map(|(i, j, value)| (scramble.image(i), scramble.image(j), value)),
        )
        .expect("a scramble maps 0..n onto 0..n");
        Self {
            name: format!("{} scrambled", self.name),
            matrix,
        }
    }

    /// Identifier for test messages, for example `G9 band n=200 w=3 scrambled`.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// The matrix `I + L(G)`.
    pub fn matrix(&self) -> &SparseMatrix {
        &self.matrix
    }

    /// The suite problem `A x* = b` with `x*` = [`integer_field`] and `b = A x*`.
    ///
    /// Every entry of A and x* is an integer of magnitude at most `n` and 5, so every product
    /// and partial sum of `A x*` is an integer of magnitude below `10 n`, exact in binary64 for
    /// `n < 2⁴⁹`; `rhs_rounded` is therefore false. `inverse_norm_inf` is 1, Varah's bound for a
    /// matrix that is diagonally dominant by 1 in every row (module documentation). `rcond` is
    /// `None`, because the exact condition number is not derived here.
    pub fn problem(&self) -> Problem {
        let x = integer_field(self.matrix.size());
        let rhs = self.matrix.multiply(&x);
        Problem {
            singular_pivot: None,
            name: self.name.clone(),
            matrix: self.matrix.clone(),
            rhs,
            exact: Some(ExactSolution {
                x,
                rhs_rounded: false,
                inverse_norm_inf: Some(1.0),
                rcond: None,
            }),
        }
    }

    fn from_edges(name: String, n: usize, edges: impl Iterator<Item = (usize, usize)>) -> Self {
        let mut degree = vec![0_usize; n];
        let mut triplets = Vec::new();
        for (i, j) in edges {
            degree[i] += 1;
            degree[j] += 1;
            triplets.push((i, j, -1.0));
            triplets.push((j, i, -1.0));
        }
        triplets.extend(
            degree
                .iter()
                .enumerate()
                .map(|(i, &d)| (i, i, (d + 1) as f64)),
        );
        let matrix = SparseMatrix::from_triplets(n, triplets)
            .expect("the edges of a G9 graph join vertices of 0..n");
        Self { name, matrix }
    }
}

/// The exact solution of the G9 problems: `x*ᵢ = (7 i mod 11) − 5`, integers in `[−5, 5]`.
///
/// It uses integer arithmetic only, so it is bitwise identical on every platform, and it is not
/// zero for n ≥ 1 (`x*₀ = −5`).
pub fn integer_field(n: usize) -> Vec<f64> {
    (0..n).map(|i| (7 * (i % 11) % 11) as f64 - 5.0).collect()
}

/// A postorder of [`Pattern::binary_tree`]: the left subtree, the right subtree, then the
/// vertex, starting at the root. Every vertex comes after all its descendants, so the order
/// eliminates leaves first and has zero fill.
///
/// As an elimination order, entry k is the vertex eliminated k-th, the convention of
/// [`crate::symbolic::eliminate`]. Empty for `n = 0`.
pub fn binary_tree_postorder(n: usize) -> Vec<usize> {
    let mut order = Vec::with_capacity(n);
    // Each stack entry is a vertex and whether its children have been pushed already.
    let mut stack = Vec::new();
    if n > 0 {
        stack.push((0, false));
    }
    while let Some((vertex, expanded)) = stack.pop() {
        if expanded {
            order.push(vertex);
            continue;
        }
        stack.push((vertex, true));
        for child in [2 * vertex + 2, 2 * vertex + 1] {
            if child < n {
                stack.push((child, false));
            }
        }
    }
    order
}

/// The fixed scramble `σ(i) = (a i + c) mod n` of the vertex numbering of an n-vertex G9 graph.
///
/// The multiplier `a` is the smallest integer not less than `⌊5n / 8⌋ + 1` with
/// `gcd(a, n) = 1`, and the offset is `c = ⌊n / 3⌋`. Because a is coprime to n it has an inverse
/// modulo n, so `j = a i + c` is solved by `i = a⁻¹ (j − c)` and σ is a bijection of `0..n`. The
/// search ends at `a = n + 1` at the latest, which is coprime to n. No random number is used: the
/// scramble depends only on n, so it is the same on every platform and in every run. For n ≤ 2
/// it is the identity.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Scramble {
    size: usize,
    multiplier: usize,
    offset: usize,
}

impl Scramble {
    /// The scramble of `n` vertices; any n.
    pub fn for_size(n: usize) -> Self {
        let mut multiplier = n / 8 * 5 + n % 8 * 5 / 8 + 1;
        while gcd(multiplier, n) != 1 {
            multiplier += 1;
        }
        Self {
            size: n,
            multiplier,
            offset: n / 3,
        }
    }

    /// The multiplier a, coprime to n.
    pub fn multiplier(&self) -> usize {
        self.multiplier
    }

    /// The offset c.
    pub fn offset(&self) -> usize {
        self.offset
    }

    /// `σ(i) = (a i + c) mod n`, the new number of vertex i.
    ///
    /// The product is formed in 128 bits, so it cannot overflow for any `usize`.
    ///
    /// # Panics
    ///
    /// If `i` is not less than n, which is an error of the caller.
    pub fn image(&self, i: usize) -> usize {
        assert!(i < self.size, "a scrambled vertex lies in 0..n");
        let value = (self.multiplier as u128 * i as u128 + self.offset as u128) % self.size as u128;
        usize::try_from(value).expect("a residue modulo n fits in usize")
    }

    /// σ as an array, entry i holding `σ(i)`.
    pub fn images(&self) -> Vec<usize> {
        (0..self.size).map(|i| self.image(i)).collect()
    }

    /// The elimination order of the scrambled matrix that is equivalent to `ordering` of the
    /// original: entry k is `σ(ordering[k])`.
    ///
    /// With the convention of [`crate::symbolic::eliminate`] (row k of `P A Pᵀ` is row
    /// `ordering[k]` of A), the scrambled matrix B satisfies `B[σ(i), σ(j)] = A[i, j]`, so its row
    /// `σ(ordering[k])` is row `ordering[k]` of A renamed, and both orders produce the same
    /// permuted matrix and the same L. Relabelling the natural order `0..n` gives
    /// [`Scramble::images`], the order that undoes the scramble.
    ///
    /// # Panics
    ///
    /// If an entry of `ordering` is not less than n.
    pub fn relabel(&self, ordering: &[usize]) -> Vec<usize> {
        ordering.iter().map(|&i| self.image(i)).collect()
    }
}

fn gcd(mut a: usize, mut b: usize) -> usize {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}
