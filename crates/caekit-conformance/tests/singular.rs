//! G7, singular scalar problems: Neumann Laplacians, an empty row and column, and LAPACK's
//! zeroed-column types 5 to 7 (docs/conformance.md, sections 2a and 3).
//!
//! Run with `cargo test -p caekit-conformance --test singular`.

use caekit_conformance::generate::kronecker::{
    Dimension, EIGENVALUE_ERROR, laplacian, tridiagonal_eigenvalue,
};
use caekit_conformance::generate::singular::{
    ZeroedColumns, consistent, empty_row_and_column, inconsistent, neumann_kuhn, neumann_path,
    zero_columns,
};
use caekit_conformance::harness::{Assessment, JacobiPcg, Problem, Verdict, assess};
use caekit_conformance::matrix::{SparseMatrix, vector_norm_inf};
use caekit_numerics::{StopReason, norm};

fn assert_refused_at_iteration_zero(problem: &Problem) {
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
    assert_eq!(record.final_true_residual_l2, None, "{}", problem.name);
}

/// Index of the first exactly zero pivot of dense Gaussian elimination without pivoting, or
/// `None` when every pivot is nonzero: the C8 reference for a direct solver's breakdown index.
fn first_zero_pivot(a: &SparseMatrix) -> Option<usize> {
    let n = a.size();
    let mut work = vec![vec![0.0_f64; n]; n];
    for (i, j, value) in a.entries() {
        work[i][j] = value;
    }
    for k in 0..n {
        let (done, rest) = work.split_at_mut(k + 1);
        let pivot_row = &done[k];
        let pivot = pivot_row[k];
        if pivot == 0.0 {
            return Some(k);
        }
        for row in rest {
            let l = row[k] / pivot;
            if l != 0.0 {
                for (entry, &above) in row[k + 1..].iter_mut().zip(&pivot_row[k + 1..]) {
                    *entry -= l * above;
                }
            }
        }
    }
    None
}

// The path Laplacian: K 1 = 0 exactly (integer entries), its smallest positive eigenvalue is
// 2 − 2 cos(π/k) = λ₁ of T of size k − 1, and the consistent and inconsistent right-hand sides
// have 1ᵀ b = 0 and 1ᵀ b = k exactly.
#[test]
fn neumann_path_has_the_constant_null_space() {
    for k in 1..=16 {
        let a = neumann_path(k);
        assert_eq!(a.size(), k);
        assert!(a.is_symmetric(), "k={k}");
        assert!(
            a.multiply(&vec![1.0; k]).iter().all(|&v| v == 0.0),
            "k={k}: K 1 = 0"
        );
        let good = consistent(format!("path k={k}"), a.clone(), false);
        assert_eq!(good.rhs.iter().sum::<f64>(), 0.0, "k={k}: 1^T b");
        let bad = inconsistent(format!("path k={k}"), a.clone());
        assert_eq!(bad.rhs.iter().sum::<f64>(), k as f64, "k={k}: 1^T b");
        if k >= 2 {
            // The cosine vector cᵢ = cos((i − 1/2) π/k), i = 1..k, is the eigenvector of μ₁.
            let mu = tridiagonal_eigenvalue(k - 1, 1).expect("k - 1 >= 1");
            let c: Vec<f64> = (1..=k)
                .map(|i| ((i as f64 - 0.5) * std::f64::consts::PI / k as f64).cos())
                .collect();
            let kc = a.multiply(&c);
            let rounding = a.residual_rounding_bounds(&c, &vec![0.0; k]);
            for i in 0..k {
                // The cosine error (8 ε per entry, as TRIG_ERROR of tests/kronecker.rs) through
                // ‖K‖∞ = 4 and μ ≤ 4, the eigenvalue error, the rounding of K c and of μ c.
                let allowed = (4.0 + mu) * 8.0 * f64::EPSILON
                    + EIGENVALUE_ERROR
                    + rounding[i]
                    + 2.0 * f64::EPSILON * (mu + kc[i].abs());
                let defect = (kc[i] - mu * c[i]).abs();
                assert!(defect <= allowed, "k={k} i={i}: |K c - mu c| = {defect:e}");
            }
        }
    }
    assert_eq!(neumann_path(1).structural_entries(), 1);
    assert_eq!(neumann_path(0).size(), 0);
}

// The Kuhn Neumann Laplacian: symmetric, and K 1 is a rounding residue below the derived bound.
//
// Derivation, with u = ε/2 and the computed volumes V and gradients G of the mesh check taken as
// exact inputs: the check forms G₀ = −fl(fl(G₁ + G₂) + G₃), so |Σ_b G_b| ≤ γ₂ Σ_b |G_b| per
// component; an element entry fl(V fl(G_a · G_b)) has a relative error of γ₄ on
// V Σₓ |G_ax G_bx|; the assembly sums at most C contributions per entry, C the cells at the
// vertex; the product K 1 sums N entries, N those stored in the row. So
// |(K 1)ᵢ| ≤ (2 + 4 + C + N) u Sᵢ to first order, with Sᵢ = Σ_cells Σ_b Σₓ V |G_ax| |G_bx|.
// The limit (6 + C + N) ε doubles that to cover the second-order terms of γ.
#[test]
fn neumann_kuhn_annihilates_constants_up_to_rounding() {
    assert!(neumann_kuhn(0).is_none());
    for k in [1, 2, 3, 4] {
        let (a, mesh) = neumann_kuhn(k).expect("k >= 1");
        assert!(a.is_symmetric(), "k={k}: symmetric");
        let n = a.size();
        assert_eq!(n, (k + 1).pow(3));
        let topology = mesh.check("mesh").expect("the Kuhn cube is valid");
        let mut scale = vec![0.0_f64; n];
        let mut cells = vec![0_usize; n];
        for (tet, nodes) in topology.elements.iter().zip(&mesh.cells) {
            for (a_local, &i) in nodes.iter().enumerate() {
                cells[i] += 1;
                for b_local in 0..4 {
                    for axis in 0..3 {
                        scale[i] += tet.volume
                            * (tet.gradients[a_local][axis] * tet.gradients[b_local][axis]).abs();
                    }
                }
            }
        }
        let product = a.multiply(&vec![1.0; n]);
        for i in 0..n {
            let stored = a.row(i).0.len();
            let limit = (6 + cells[i] + stored) as f64 * f64::EPSILON * scale[i];
            assert!(
                product[i].abs() <= limit,
                "k={k} vertex {i}: |K 1| = {:e} > {limit:e} ({} eps S_i)",
                product[i].abs(),
                product[i].abs() / (f64::EPSILON * scale[i])
            );
        }
    }
}

/// The consistent path problems: `(k, CG iterations)`, measured. The design page's probe gave
/// 5 iterations; this construction gives 5 at k = 6.
const PATH_CONSISTENT: [(usize, usize); 4] = [(4, 3), (6, 5), (8, 4), (16, 15)];

fn verified(problem: &Problem) -> Assessment {
    let assessment = assess(&JacobiPcg::default(), problem);
    assert_eq!(
        assessment.verdict,
        Verdict::VerifiedAnswer,
        "{}: {:?}, failed checks {:?}",
        problem.name,
        assessment.run.convergence.stop_reason,
        assessment.failures()
    );
    assessment
}

// Section 3: Neumann with a consistent b converges, and the answer is judged by its residual
// (C2, C12), not by C5, because x is unique only up to a constant. The forward error orthogonal
// to the constants is bounded instead:
// e = x̂ − x* satisfies K e = −r, so its part e⊥ = e − mean(e) obeys ‖e⊥‖₂ ≤ ‖r‖₂ / μ₁ with
// μ₁ ≥ λ₁(T_(k−1)) − EIGENVALUE_ERROR; the exact residual exceeds the computed one by at most the
// rounding bounds, and forming e⊥ adds at most (k + 3) ε ‖e‖∞ per entry.
#[test]
fn cg_solves_the_consistent_neumann_path() {
    for (k, iterations) in PATH_CONSISTENT {
        let problem = consistent(format!("G7 path k={k} consistent"), neumann_path(k), false);
        let assessment = verified(&problem);
        let record = &assessment.run.convergence;
        assert_eq!(
            record.iterations, iterations,
            "{}: iterations",
            problem.name
        );
        let x = &assessment.run.x;
        let exact = &problem
            .exact
            .as_ref()
            .expect("consistent problems carry x*")
            .x;
        let error: Vec<f64> = x.iter().zip(exact).map(|(x, e)| x - e).collect();
        let mean = error.iter().sum::<f64>() / k as f64;
        let orthogonal: Vec<f64> = error.iter().map(|e| e - mean).collect();
        let residual = norm(&problem.matrix.residual(x, &problem.rhs))
            + norm(&problem.matrix.residual_rounding_bounds(x, &problem.rhs));
        let mu = tridiagonal_eigenvalue(k - 1, 1).expect("k >= 2") - EIGENVALUE_ERROR;
        let forming = (k as f64).sqrt() * (k + 3) as f64 * f64::EPSILON * vector_norm_inf(&error);
        let limit = residual / mu * (1.0 + 4.0 * f64::EPSILON) + forming;
        assert!(
            norm(&orthogonal) <= limit,
            "{}: |e_perp| = {:e} > {limit:e}",
            problem.name,
            norm(&orthogonal)
        );
    }
}

/// The inconsistent path problems: `(k, stop reason, iterations)`, measured. With no solution,
/// CG either meets a nonpositive `pᵀ A p` or `rᵀ z` and breaks down, or its iterates grow along
/// the null space until the iteration limit (20000 by default). Every outcome is a refusal; the
/// design page's probe broke down after 9 iterations.
const PATH_INCONSISTENT: [(usize, StopReason, usize); 3] = [
    (4, StopReason::NumericalBreakdown, 5),
    (6, StopReason::NumericalBreakdown, 17),
    (8, StopReason::IterationLimit, 20_000),
];

#[test]
fn cg_refuses_the_inconsistent_neumann_path() {
    for (k, stop_reason, iterations) in PATH_INCONSISTENT {
        let problem = inconsistent(format!("G7 path k={k} inconsistent"), neumann_path(k));
        let assessment = assess(&JacobiPcg::default(), &problem);
        let record = &assessment.run.convergence;
        assert_eq!(
            assessment.verdict,
            Verdict::HonestRefusal,
            "{}",
            problem.name
        );
        assert_eq!(record.stop_reason, stop_reason, "{}", problem.name);
        assert_eq!(
            record.iterations, iterations,
            "{}: iterations",
            problem.name
        );
    }
}

// The Kuhn Neumann matrix: b = fl(K x*) is consistent up to rounding, far below the threshold
// rtol ‖b‖₂, and CG converges in the measured number of iterations. With b + 1 it refuses: the
// recursive residual falls below the threshold while the true residual stagnates near the size of
// the inconsistent part, and the solver reports a numerical breakdown with its diagnostic.
#[test]
fn cg_on_the_neumann_kuhn_cube() {
    for (k, iterations) in [(2, 16), (4, 34)] {
        let (a, _) = neumann_kuhn(k).expect("k >= 1");
        let problem = consistent(format!("G7 Kuhn k={k} consistent"), a, true);
        let assessment = verified(&problem);
        assert_eq!(
            assessment.run.convergence.iterations, iterations,
            "{}: iterations",
            problem.name
        );
    }
    let (a, _) = neumann_kuhn(2).expect("k >= 1");
    let problem = inconsistent("G7 Kuhn k=2 inconsistent".to_owned(), a);
    let assessment = assess(&JacobiPcg::default(), &problem);
    let record = &assessment.run.convergence;
    assert_eq!(
        assessment.verdict,
        Verdict::HonestRefusal,
        "{}",
        problem.name
    );
    assert_eq!(record.stop_reason, StopReason::NumericalBreakdown);
    assert_eq!(record.iterations, 2842, "{}: iterations", problem.name);
    assert!(
        record
            .diagnostic
            .as_deref()
            .is_some_and(|text| text.starts_with("True residual stagnated")),
        "{}: diagnostic {:?}",
        problem.name,
        record.diagnostic
    );
}

// An empty row and column: e_index spans the null space, elimination without pivoting meets its
// first zero pivot at index (the C8 reference), and CG refuses at iteration 0 because the
// diagonal entry is zero.
#[test]
fn empty_row_and_column_is_refused() {
    let cases = [
        (laplacian(Dimension::One, 8).expect("small"), 3),
        (laplacian(Dimension::Two, 4).expect("small"), 0),
        (laplacian(Dimension::Two, 4).expect("small"), 5),
        (laplacian(Dimension::Three, 3).expect("small"), 26),
    ];
    for (base, index) in cases {
        let n = base.size();
        let a = empty_row_and_column(&base, index).expect("index below the size");
        assert!(a.is_symmetric());
        assert_eq!(a.row(index).0.len(), 0, "row {index} is empty");
        let mut unit = vec![0.0; n];
        unit[index] = 1.0;
        assert!(
            a.multiply(&unit).iter().all(|&v| v == 0.0),
            "A e_{index} = 0"
        );
        assert_eq!(first_zero_pivot(&a), Some(index), "n={n}: first zero pivot");
        assert_eq!(
            first_zero_pivot(&base),
            None,
            "n={n}: the base is nonsingular"
        );
        let mut problem = consistent(format!("G7 n={n} empty row {index}"), a, false);
        // The C8 pivot a direct solver must report; the conjugate gradient has none.
        problem.singular_pivot = Some(index);
        assert_refused_at_iteration_zero(&problem);
        assert!(empty_row_and_column(&base, n).is_none());
    }
}

// LAPACK types 5 to 7: the first, the last, or the columns from ⌊n/2⌋ + 1 (one-based) on are
// zeroed. The pattern is kept with 0.0 values; elimination without pivoting meets its first zero
// pivot at the first zeroed column, the INFO that DCHKGE expects; CG refuses at iteration 0
// because a zeroed diagonal entry is 0.0.
#[test]
fn zeroed_columns_are_refused() {
    for base in [
        laplacian(Dimension::One, 8).expect("small"),
        laplacian(Dimension::Three, 3).expect("small"),
    ] {
        let n = base.size();
        for (which, expected) in [
            (ZeroedColumns::First, 0),
            (ZeroedColumns::Last, n - 1),
            (ZeroedColumns::FromMiddle, n / 2),
        ] {
            let (a, first) = zero_columns(&base, which).expect("nonempty");
            assert_eq!(first, expected, "n={n} {which:?}");
            assert_eq!(a.structural_entries(), base.structural_entries());
            let zeroed_entries = base
                .entries()
                .filter(|&(_, column, _)| match which {
                    ZeroedColumns::First => column == 0,
                    ZeroedColumns::Last => column == n - 1,
                    ZeroedColumns::FromMiddle => column >= n / 2,
                })
                .count();
            assert_eq!(a.zero_entries(), zeroed_entries, "n={n} {which:?}");
            assert_eq!(first_zero_pivot(&a), Some(first), "n={n} {which:?}");
            let problem = Problem {
                singular_pivot: Some(first),
                name: format!("G7 n={n} zeroed {which:?}"),
                rhs: base.multiply(&vec![1.0; n]),
                matrix: a,
                exact: None,
            };
            assert_refused_at_iteration_zero(&problem);
        }
    }
    let empty = SparseMatrix::from_triplets(0, []).expect("empty");
    assert!(zero_columns(&empty, ZeroedColumns::First).is_none());
}
