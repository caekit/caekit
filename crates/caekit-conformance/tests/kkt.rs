//! G5: the KKT system `[K Cᵀ; C 0]` of a Dirichlet condition by Lagrange multipliers on the
//! Kuhn cube (docs/conformance.md, sections 2a and 3).
//!
//! Run with `cargo test -p caekit-conformance --test kkt`.

use caekit_conformance::criteria::{
    DiagonalBlock, Inertia, LdltFactors, THRESH, inertia, reconstruction_ratio,
};
use caekit_conformance::generate::kkt::{Kkt, lagrange_dirichlet, lagrange_dirichlet_duplicated};
use caekit_conformance::generate::mesh::{is_boundary_vertex, vertex_index};
use caekit_conformance::harness::{JacobiPcg, Verdict, assess};
use caekit_conformance::matrix::{SparseMatrix, vector_norm_inf};
use caekit_numerics::StopReason;

/// Stored entries of the Neumann Kuhn Laplacian with k subcubes per edge.
///
/// Derivation: one diagonal entry per vertex, `(k+1)³`, and two per edge of the Kuhn
/// triangulation. The lattice has `3k(k+1)²` axis edges; each of its `3k²(k+1)` square faces is
/// cut by one diagonal, and each of its k³ cubes by one body diagonal. Every edge is stored
/// whatever its value, because the assembly keeps the structural pattern.
fn kuhn_entries(k: usize) -> usize {
    let side = k + 1;
    side.pow(3) + 2 * (3 * k * side * side + 3 * k * k * side + k.pow(3))
}

// The sizes: (k+1)³ vertices, (k−1)³ interior ones, m = 6k² + 2 constraints, n = (k+1)³ + m
// unknowns, and the pattern of K plus two entries per constraint. The derived inertia is
// (n_I + m, m, 0), which is (343, 218, 0) at k = 6, the figure of docs/conformance.md.
#[test]
fn sizes_and_inertia_follow_the_formulas() {
    for k in 1..=6 {
        let kkt = lagrange_dirichlet(k).expect("k >= 1");
        let a = &kkt.problem.matrix;
        let m = 6 * k * k + 2;
        assert_eq!(kkt.vertices, (k + 1).pow(3), "k={k}: vertices");
        assert_eq!(kkt.interior, (k - 1).pow(3), "k={k}: interior vertices");
        assert_eq!(kkt.distinct_constraints(), m, "k={k}: constraints");
        assert_eq!(kkt.constrained.len(), m, "k={k}: constraint rows");
        assert_eq!(a.size(), kkt.vertices + m, "k={k}: unknowns");
        assert_eq!(
            a.structural_entries(),
            kuhn_entries(k) + 2 * m,
            "k={k}: stored entries"
        );
        assert!(a.is_symmetric(), "k={k}: symmetric");
        assert!(
            kkt.constrained.windows(2).all(|pair| pair[0] < pair[1])
                && kkt.constrained.iter().all(|&v| is_boundary_vertex(k, v)),
            "k={k}: C selects each boundary vertex once, ascending"
        );
        // The multiplier block is empty: no stored diagonal in the last m rows.
        assert!(
            (kkt.vertices..a.size()).all(|row| a.row(row).0.len() == 1),
            "k={k}: each multiplier row holds its one constraint coefficient"
        );
        assert_eq!(
            kkt.expected_inertia(),
            Inertia {
                positive: (k - 1).pow(3) + m,
                negative: m,
                zero: 0,
            }
        );
    }
    assert_eq!(
        lagrange_dirichlet(6).expect("k >= 1").expected_inertia(),
        Inertia {
            positive: 343,
            negative: 218,
            zero: 0,
        }
    );
    assert!(lagrange_dirichlet(0).is_none());

    let duplicated = lagrange_dirichlet_duplicated(3).expect("k >= 1");
    assert_eq!(duplicated.constrained.len(), 6 * 9 + 3);
    assert_eq!(
        duplicated.constrained.last(),
        Some(&vertex_index(3, [0, 0, 0]))
    );
    assert_eq!(
        duplicated.expected_inertia(),
        Inertia {
            positive: 8 + 56,
            negative: 56,
            zero: 1,
        }
    );
}

/// The elimination order of the Haynsworth derivation: interior vertices, then each constrained
/// boundary vertex followed by its first multiplier as a 2 × 2 pivot, then the repeated
/// multipliers. Returns the permutation and the block widths.
fn haynsworth_order(kkt: &Kkt) -> (Vec<usize>, Vec<usize>) {
    let interior = (0..kkt.vertices).filter(|&v| !kkt.constrained.contains(&v));
    let mut permutation: Vec<usize> = interior.collect();
    let mut widths = vec![1; permutation.len()];
    let distinct = kkt.distinct_constraints();
    for (r, &v) in kkt.constrained.iter().enumerate().take(distinct) {
        permutation.extend([v, kkt.vertices + r]);
        widths.push(2);
    }
    for r in distinct..kkt.constrained.len() {
        permutation.push(kkt.vertices + r);
        widths.push(1);
    }
    (permutation, widths)
}

/// Dense `P A Pᵀ = L D Lᵀ` without pivoting, with the block widths given (1 or 2).
///
/// The reference factorization of this test: it uses the symmetric Schur update
/// `A₂₂ ← A₂₂ − A₂₁ D₁⁻¹ A₁₂` with no choice of pivot, so its D is determined by the order and
/// its inertia is that of A by Sylvester's law. Returns `None` at a singular pivot block that is
/// not the last block.
fn dense_block_ldlt(
    a: &SparseMatrix,
    permutation: &[usize],
    widths: &[usize],
) -> Option<LdltFactors> {
    let n = a.size();
    let mut work = vec![vec![0.0_f64; n]; n];
    let mut position = vec![0; n];
    for (new, &old) in permutation.iter().enumerate() {
        position[old] = new;
    }
    // A is symmetric, so the lower triangle of P A Pᵀ holds it all.
    for (i, j, value) in a.entries() {
        let (row, column) = (position[i], position[j]);
        if row >= column {
            work[row][column] = value;
        }
    }
    let mut lower = Vec::new();
    let mut blocks = Vec::with_capacity(widths.len());
    let mut k = 0;
    for (index, &width) in widths.iter().enumerate() {
        let last = index + 1 == widths.len();
        if width == 1 {
            let d = work[k][k];
            blocks.push(DiagonalBlock::One(d));
            if d == 0.0 && !last {
                return None;
            }
            // Only the lower triangle is read and updated; column k is not changed by its own
            // step, so a copy of it serves every row.
            let column: Vec<f64> = work.iter().map(|row| row[k]).collect();
            for (i, row) in work.iter_mut().enumerate().skip(k + 1) {
                let coupling = column[i];
                if coupling == 0.0 {
                    continue;
                }
                let l = coupling / d;
                lower.push((i, k, l));
                for (entry, &other) in row[k + 1..=i].iter_mut().zip(&column[k + 1..=i]) {
                    if other != 0.0 {
                        *entry -= l * other;
                    }
                }
            }
        } else {
            let (p, q, s) = (work[k][k], work[k + 1][k], work[k + 1][k + 1]);
            blocks.push(DiagonalBlock::Two([p, q, s]));
            let determinant = p * s - q * q;
            if determinant == 0.0 && !last {
                return None;
            }
            // D⁻¹ = [s −q; −q p] / det.
            let inverse = [s / determinant, -q / determinant, p / determinant];
            let first: Vec<f64> = work.iter().map(|row| row[k]).collect();
            let second: Vec<f64> = work.iter().map(|row| row[k + 1]).collect();
            for (i, row) in work.iter_mut().enumerate().skip(k + 2) {
                let (c0, c1) = (first[i], second[i]);
                if c0 == 0.0 && c1 == 0.0 {
                    continue;
                }
                let l0 = c0 * inverse[0] + c1 * inverse[1];
                let l1 = c0 * inverse[1] + c1 * inverse[2];
                lower.push((i, k, l0));
                lower.push((i, k + 1, l1));
                // The Schur update l D lⱼᵀ, where D lⱼᵀ is row j's coupling (o0, o1) to the pair.
                let couplings = first[k + 2..=i].iter().zip(&second[k + 2..=i]);
                for (entry, (&o0, &o1)) in row[k + 2..=i].iter_mut().zip(couplings) {
                    if o0 != 0.0 || o1 != 0.0 {
                        *entry -= l0 * o0 + l1 * o1;
                    }
                }
            }
        }
        k += width;
    }
    Some(LdltFactors {
        permutation: permutation.to_vec(),
        lower: SparseMatrix::from_triplets(n, lower).expect("factor entries lie inside"),
        blocks,
    })
}

// C6 and C4 on the KKT system: the reference LDLᵀ in the Haynsworth order gives the derived
// inertia, including the page's (343, 218, 0) at k = 6, and reconstructs A below THRESH. Its
// 2 × 2 pivots [[x, 1], [1, 0]] have determinant −1, so each counts one positive and one
// negative eigenvalue.
fn check_reference_factorization(k: usize, with_c4: bool) {
    let kkt = lagrange_dirichlet(k).expect("k >= 1");
    let (permutation, widths) = haynsworth_order(&kkt);
    let factors = dense_block_ldlt(&kkt.problem.matrix, &permutation, &widths)
        .expect("no singular pivot in the Haynsworth order");
    assert_eq!(
        inertia(&factors.blocks).expect("finite pivots"),
        kkt.expected_inertia(),
        "k={k}: inertia of D"
    );
    if with_c4 {
        let ratio = reconstruction_ratio(&kkt.problem.matrix, &factors).expect("well formed");
        assert!(ratio < THRESH, "k={k}: C4 reconstruction ratio {ratio}");
    }
}

// C4 runs in CI up to k = 3. At k = 6 its outer-product reference took 2.5 s in debug, over the
// time budget of a CI test file, so it runs in the local tier below.
#[test]
fn reference_factorization_gives_the_derived_inertia() {
    for k in [1, 2, 3] {
        check_reference_factorization(k, true);
    }
    check_reference_factorization(6, false);
}

#[test]
#[ignore = "local tier: C4 at k = 6, run with --release -- --ignored"]
fn local_tier_reconstruction_at_k6() {
    check_reference_factorization(6, true);
}

// A repeated row of C: the last pivot, the Schur complement of the copied multiplier, is exactly
// 0.0, so the reference factorization finds one zero eigenvalue, as derived, and still
// reconstructs A.
#[test]
fn duplicated_constraint_is_singular() {
    for k in [1, 2, 3] {
        let kkt = lagrange_dirichlet_duplicated(k).expect("k >= 1");
        let (permutation, widths) = haynsworth_order(&kkt);
        let factors = dense_block_ldlt(&kkt.problem.matrix, &permutation, &widths)
            .expect("the only singular pivot is the last");
        assert_eq!(
            factors.blocks.last(),
            Some(&DiagonalBlock::One(0.0)),
            "k={k}"
        );
        assert_eq!(
            inertia(&factors.blocks).expect("finite pivots"),
            kkt.expected_inertia(),
            "k={k}: inertia of D"
        );
        let ratio = reconstruction_ratio(&kkt.problem.matrix, &factors).expect("well formed");
        assert!(ratio < THRESH, "k={k}: C4 reconstruction ratio {ratio}");
        // The null vector e_first − e_copy over the multipliers.
        let n = kkt.problem.matrix.size();
        let mut null = vec![0.0; n];
        null[kkt.vertices] = 1.0;
        null[n - 1] = -1.0;
        assert!(
            kkt.problem.matrix.multiply(&null).iter().all(|&v| v == 0.0),
            "k={k}: A (e_first - e_copy) = 0"
        );
    }
}

// The manufactured x* = [u; λ] gives b = [K_I u; 0; u_B]: the boundary-vertex rows are exactly
// 0.0 and the constraint rows exactly u_B. Derivation: λ_r = −fl((K u)_b), and row b of A x*
// sums the same K entries in the same ascending column order before the multiplier column,
// which comes last, so it computes fl(fl((K u)_b) − fl((K u)_b)) = 0; a constraint row is
// 1.0 × u_b. The interior rows are rounding residues of the patch test and are not gated.
#[test]
fn manufactured_right_hand_side_is_exact_on_the_boundary() {
    for k in [1, 2, 3, 6] {
        let kkt = lagrange_dirichlet(k).expect("k >= 1");
        let problem = &kkt.problem;
        let exact = problem.exact.as_ref().expect("nonsingular KKT has x*");
        assert!(exact.rhs_rounded);
        for (r, &v) in kkt.constrained.iter().enumerate() {
            assert_eq!(problem.rhs[v], 0.0, "k={k}: boundary row {v}");
            assert_eq!(problem.rhs[kkt.vertices + r], exact.x[v], "k={k}: u_B");
        }
    }
}

// Section 3: Jacobi-PCG refuses both KKT systems at iteration 0, because the multiplier rows
// have a zero diagonal; the threshold, history and true residual are absent.
#[test]
fn cg_refuses_the_kkt_systems() {
    for kkt in [
        lagrange_dirichlet(3).expect("k >= 1"),
        lagrange_dirichlet(6).expect("k >= 1"),
        lagrange_dirichlet_duplicated(3).expect("k >= 1"),
    ] {
        let problem = &kkt.problem;
        let assessment = assess(&JacobiPcg::default(), problem);
        let record = &assessment.run.convergence;
        assert_eq!(
            assessment.verdict,
            Verdict::HonestRefusal,
            "{}",
            problem.name
        );
        assert_eq!(
            record.stop_reason,
            StopReason::NumericalBreakdown,
            "{}",
            problem.name
        );
        assert_eq!(record.iterations, 0, "{}", problem.name);
        assert_eq!(record.residual_threshold, None, "{}", problem.name);
        assert!(record.residual_l2_history.is_empty(), "{}", problem.name);
        assert_eq!(record.final_true_residual_l2, None, "{}", problem.name);
        assert_eq!(vector_norm_inf(&assessment.run.x), 0.0, "{}", problem.name);
    }
}
