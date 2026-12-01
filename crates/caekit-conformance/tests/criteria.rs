//! Unit tests of the acceptance criteria and of the C11 digest, each against a value derived by
//! hand in the comment next to it.

use caekit_conformance::criteria::{
    Criterion, DiagonalBlock, Inertia, LdltFactors, RefinementViolation, THRESH,
    componentwise_backward_error, componentwise_ratio, forward_error_bound,
    forward_error_estimate_ratio, forward_error_ratio, inertia, iterative_residual_gate,
    normwise_backward_error, reconstruction_ratio, refinement_rule, residual_agreement,
    residual_ratio, residual_threshold,
};
use caekit_conformance::digest::{RunDigest, run_digest};
use caekit_conformance::matrix::SparseMatrix;
use caekit_numerics::{Convergence, StopReason, norm};

const EPS: f64 = f64::EPSILON;

fn dense(rows: &[&[f64]]) -> SparseMatrix {
    SparseMatrix::from_dense(&rows.iter().map(|row| row.to_vec()).collect::<Vec<_>>())
        .expect("square rows")
}

/// `A = diag(2, 4)`, `x = [1, 1]`: `A x = [2, 4]` exactly.
fn diagonal() -> SparseMatrix {
    dense(&[&[2.0, 0.0], &[0.0, 4.0]])
}

fn empty(n: usize) -> SparseMatrix {
    SparseMatrix::from_triplets(n, []).expect("no triplets")
}

// C1 ------------------------------------------------------------------------------------------

#[test]
fn c1_residual_ratio() {
    let a = diagonal();
    assert_eq!(residual_ratio(&a, &[1.0, 1.0], &[2.0, 4.0]), 0.0);
    // b = [2, 5]: r = [0, 1], ‖r‖₁ = 1, ‖A‖₁ = 4, ‖x‖₁ = 2, so the ratio is
    // ((1/4)/2)/ε = 2⁻³/2⁻⁵² = 2⁴⁹, exact in binary64.
    assert_eq!(residual_ratio(&a, &[1.0, 1.0], &[2.0, 5.0]), 2f64.powi(49));
    // DGET02 returns 1/ε when ‖A‖₁ or ‖x‖₁ is zero, whatever the residual.
    assert_eq!(
        residual_ratio(&empty(2), &[1.0, 1.0], &[0.0, 0.0]),
        1.0 / EPS
    );
    assert_eq!(residual_ratio(&a, &[0.0, 0.0], &[0.0, 0.0]), 1.0 / EPS);
    assert_eq!(residual_ratio(&a, &[0.0, 0.0], &[2.0, 5.0]), 1.0 / EPS);
    // A stored 0.0 still has norm 0.
    let zero = SparseMatrix::from_triplets(1, [(0, 0, 0.0)]).expect("in range");
    assert_eq!(residual_ratio(&zero, &[1.0], &[1.0]), 1.0 / EPS);
    // A NaN norm takes the same branch.
    assert_eq!(residual_ratio(&a, &[f64::NAN, 1.0], &[2.0, 4.0]), 1.0 / EPS);
}

// C2 ------------------------------------------------------------------------------------------

#[test]
fn c2_normwise_backward_error() {
    let a = diagonal();
    assert_eq!(normwise_backward_error(&a, &[1.0, 1.0], &[2.0, 4.0]), 0.0);
    // b = [2, 5]: ‖r‖∞ = 1, ‖A‖∞ ‖x‖∞ + ‖b‖∞ = 4 + 5 = 9, so η = 1/9.
    assert_eq!(
        normwise_backward_error(&a, &[1.0, 1.0], &[2.0, 5.0]),
        1.0 / 9.0
    );
    // x = 0, b = [1, 0]: η = 1 / (0 + 1) = 1, the largest value with b ≠ 0.
    assert_eq!(normwise_backward_error(&a, &[0.0, 0.0], &[1.0, 0.0]), 1.0);
    // The zero system is solved exactly by any x: η = 0, not 0/0.
    assert_eq!(
        normwise_backward_error(&empty(2), &[1.0, 1.0], &[0.0, 0.0]),
        0.0
    );
}

#[test]
fn c2_normwise_backward_error_is_infinite_for_a_nan_residual() {
    // With finite data a zero denominator forces a zero residual: b = 0 and ‖A‖∞ ‖x‖∞ = 0, and
    // rounding is monotone, so every product aᵢⱼ xⱼ rounds to 0 too. The +∞ branch is reached
    // through non-finite data: A = [∞], x = [0] gives A x = ∞·0 = NaN, a NaN residual, and a
    // NaN denominator ∞·0 + 0, which is not positive. The value is the failing one.
    let a = SparseMatrix::from_triplets(1, [(0, 0, f64::INFINITY)]).expect("in range");
    assert_eq!(normwise_backward_error(&a, &[0.0], &[0.0]), f64::INFINITY);
}

// C3 ------------------------------------------------------------------------------------------

#[test]
fn c3_componentwise_backward_error() {
    let a = diagonal();
    assert_eq!(
        componentwise_backward_error(&a, &[1.0, 1.0], &[2.0, 4.0]),
        0.0
    );
    // b = [2, 5]: |A||x| + |b| = [4, 9] lies far above SAFE2 ≈ 2⁻⁹⁶⁹, r = [0, 1], ω = 1/9.
    assert_eq!(
        componentwise_backward_error(&a, &[1.0, 1.0], &[2.0, 5.0]),
        1.0 / 9.0
    );
    // ω is a maximum over rows: b = [3, 5] gives r = [1, 1] over [2 + 3, 4 + 5], so
    // [1/5, 1/9] and ω = 1/5.
    assert_eq!(
        componentwise_backward_error(&a, &[1.0, 1.0], &[3.0, 5.0]),
        1.0 / 5.0
    );
    assert!(componentwise_backward_error(&a, &[f64::NAN, 1.0], &[2.0, 4.0]).is_nan());
}

#[test]
fn c3_componentwise_backward_error_takes_the_safe1_branch_near_underflow() {
    // A = [1], x = [10⁻³⁰⁰], b = [10⁻³⁰⁰]: r = 0 and the denominator |A||x| + |b| = 2·10⁻³⁰⁰
    // (doubling is exact). The row has one entry, so nz = 2, SAFE1 = 2·f64::MIN_POSITIVE and
    // SAFE2 = SAFE1/ε = 2⁻⁹⁶⁹ ≈ 2.0·10⁻²⁹², above the denominator. DGERFS then forms
    // (0 + SAFE1) / (2·10⁻³⁰⁰ + SAFE1), not the plain ratio 0.
    let a = dense(&[&[1.0]]);
    let safe1 = 2.0 * f64::MIN_POSITIVE;
    assert!(2.0e-300 < safe1 / EPS);
    let omega = componentwise_backward_error(&a, &[1.0e-300], &[1.0e-300]);
    assert_eq!(omega, safe1 / (2.0e-300 + safe1));
    assert!(omega > 0.0);
    // A zero row with a zero residual gives (0 + SAFE1) / (0 + SAFE1) = 1, as in DGERFS.
    let zero_row = SparseMatrix::from_triplets(1, [(0, 0, 0.0)]).expect("in range");
    assert_eq!(componentwise_backward_error(&zero_row, &[0.0], &[0.0]), 1.0);
}

#[test]
fn c3_componentwise_ratio() {
    let a = diagonal();
    // One entry per row, so nz + 1 = 2; AXBI = min([4, 9]) = 4, above 2·UNFL. The denominator is
    // 2ε + 2·UNFL/4, and UNFL/2 ≈ 1.1·10⁻³⁰⁸ is far below half an ulp of 2ε, so it rounds to
    // 2ε = 2⁻⁵¹. With ω = 1/9 the ratio is fl(1/9)·2⁵¹, exact because the divisor is a power of
    // two.
    let ratio = componentwise_ratio(&a, &[1.0, 1.0], &[2.0, 5.0], 1.0 / 9.0);
    assert_eq!(ratio, (1.0 / 9.0) * 2f64.powi(51));
    // AXBI = 0 (zero system): max(AXBI, 2·UNFL) = 2·UNFL, so the second term is 1 and the
    // denominator is 1 + 2ε.
    let ratio = componentwise_ratio(&a, &[0.0, 0.0], &[0.0, 0.0], 0.5);
    assert_eq!(ratio, 0.5 / (1.0 + 2.0 * EPS));
    // nz is the longest row: a 2 × 2 full matrix has nz + 1 = 3.
    let full = dense(&[&[2.0, 1.0], &[1.0, 2.0]]);
    let ratio = componentwise_ratio(&full, &[1.0, 1.0], &[3.0, 3.0], 3.0 * EPS);
    assert_eq!(ratio, 1.0);
}

// C4 ------------------------------------------------------------------------------------------

/// `T = tridiag(−1, 2, −1)` of size n and its analytic factors `T = L D Lᵀ`: with one-based i,
/// `dᵢ = (i + 1)/i` and `l_(i+1,i) = −i/(i + 1)`. Check: `d₁ = 2`, and
/// `dᵢ₊₁ = 2 − l²_(i+1,i) dᵢ = 2 − i/(i + 1) = (i + 2)/(i + 1)`; `l_(i+1,i) dᵢ = −1`.
fn laplacian_factors(n: usize, perturbation: f64) -> (SparseMatrix, LdltFactors) {
    let t = SparseMatrix::from_triplets(
        n,
        (0..n).flat_map(|i| {
            let mut row = vec![(i, i, 2.0)];
            if i > 0 {
                row.push((i, i - 1, -1.0));
                row.push((i - 1, i, -1.0));
            }
            row
        }),
    )
    .expect("in range");
    // Zero-based k: d[k] = (k + 2)/(k + 1), l[k + 1][k] = −(k + 1)/(k + 2).
    let lower = SparseMatrix::from_triplets(
        n,
        (0..n - 1).map(|k| {
            let l = -((k + 1) as f64) / ((k + 2) as f64);
            (k + 1, k, if k == 0 { l + perturbation } else { l })
        }),
    )
    .expect("in range");
    let blocks = (0..n)
        .map(|k| DiagonalBlock::One((k + 2) as f64 / (k + 1) as f64))
        .collect();
    let factors = LdltFactors {
        permutation: (0..n).collect(),
        lower,
        blocks,
    };
    (t, factors)
}

#[test]
fn c4_reconstruction_ratio_of_the_analytic_laplacian_factors() {
    let n = 50;
    let (t, factors) = laplacian_factors(n, 0.0);
    let ratio = reconstruction_ratio(&t, &factors).expect("well-formed factors");
    // Bound: every stored d and l is one rounded quotient (relative error ≤ u = ε/2). The
    // off-diagonal entry l_(k+1,k) d_k = −1 carries two stored values and one product: ≤ 3u. The
    // diagonal entry d_k + l²_(k,k−1) d_(k−1) = 2 adds d_k ≤ 2 (error ≤ 2u) to a term below 1
    // with three stored values and two products (≤ 5u), and the sum near 2 rounds by ≤ 2u: ≤ 9u.
    // Subtracting the exact integer of T is exact (Sterbenz). A column of the difference holds
    // one diagonal and two off-diagonal entries, so ‖Δ‖₁ ≤ 15u < 8ε, and with ‖T‖₁ = 4 the ratio
    // is below 8/(4n) = 2/n = 0.04. Measured: 0.015 (‖Δ‖₁ = 3ε).
    assert!(
        ratio <= 2.0 / n as f64,
        "C4 ratio of the analytic factors: {ratio:e}"
    );
    assert!(ratio < THRESH);
}

#[test]
fn c4_reconstruction_ratio_detects_a_perturbed_factor() {
    let n = 50;
    let delta = 1.0e-3;
    let (t, factors) = laplacian_factors(n, delta);
    let ratio = reconstruction_ratio(&t, &factors).expect("well-formed factors");
    // l₂₁ = −1/2 + δ and d₁ = 2, so entry (2, 1) of L D Lᵀ is −1 + 2δ: column 1 of the
    // difference has at least 2δ, and the ratio is at least 2δ/(4nε) = δ/(2nε) ≈ 4.5·10¹⁰. The
    // factor 0.999 absorbs the relative rounding of order 10⁻¹³ in forming 2δ.
    let lower_bound = delta / (2.0 * n as f64 * EPS);
    assert!(
        ratio >= 0.999 * lower_bound,
        "C4 ratio {ratio:e} below {lower_bound:e}"
    );
    assert!(ratio >= THRESH);
}

#[test]
fn c4_reconstruction_ratio_rejects_malformed_factors() {
    let (t, good) = laplacian_factors(4, 0.0);
    assert!(reconstruction_ratio(&t, &good).is_some());
    let mut bad = good.clone();
    bad.permutation = vec![0, 1, 2, 2];
    assert!(reconstruction_ratio(&t, &bad).is_none(), "not a bijection");
    let mut bad = good.clone();
    bad.permutation = vec![0, 1, 2];
    assert!(
        reconstruction_ratio(&t, &bad).is_none(),
        "short permutation"
    );
    let mut bad = good.clone();
    bad.lower = SparseMatrix::from_triplets(4, [(1, 1, 0.5)]).expect("in range");
    assert!(
        reconstruction_ratio(&t, &bad).is_none(),
        "entry on the diagonal"
    );
    let mut bad = good.clone();
    bad.lower = SparseMatrix::from_triplets(4, [(0, 1, 0.5)]).expect("in range");
    assert!(
        reconstruction_ratio(&t, &bad).is_none(),
        "entry above the diagonal"
    );
    let mut bad = good.clone();
    bad.lower = empty(3);
    assert!(reconstruction_ratio(&t, &bad).is_none(), "size of L");
    let mut bad = good.clone();
    bad.blocks.pop();
    assert!(
        reconstruction_ratio(&t, &bad).is_none(),
        "blocks too narrow"
    );
    let mut bad = good;
    bad.blocks.push(DiagonalBlock::Two([1.0, 0.0, 1.0]));
    assert!(reconstruction_ratio(&t, &bad).is_none(), "blocks too wide");
}

/// `A = L D Lᵀ` with a 2 × 2 block: L has rows e₁, e₂ and (a, b, 1) with a = 1, b = 2, and
/// `D = diag([[0, 1], [1, 0]], −1)`. Then `A₃,₁₋₂ = (a, b)·[[0, 1], [1, 0]] = (b, a) = (2, 1)` and
/// `A₃₃ = 2ab + d = 4 − 1 = 3`, so `A = [[0, 1, 2], [1, 0, 1], [2, 1, 3]]`.
fn block_factors() -> (SparseMatrix, LdltFactors) {
    let a = dense(&[&[0.0, 1.0, 2.0], &[1.0, 0.0, 1.0], &[2.0, 1.0, 3.0]]);
    let factors = LdltFactors {
        permutation: vec![0, 1, 2],
        lower: SparseMatrix::from_triplets(3, [(2, 0, 1.0), (2, 1, 2.0)]).expect("in range"),
        blocks: vec![
            DiagonalBlock::Two([0.0, 1.0, 0.0]),
            DiagonalBlock::One(-1.0),
        ],
    };
    (a, factors)
}

#[test]
fn c4_reconstruction_ratio_with_a_two_by_two_block_and_a_permutation() {
    let (a, factors) = block_factors();
    // Every value is a small integer, so the reconstruction is exact.
    assert_eq!(reconstruction_ratio(&a, &factors), Some(0.0));
    // The same factors under a permutation p = [2, 0, 1]: A′ with A′[p[i], p[j]] = A[i, j]
    // satisfies P A′ Pᵀ = A, so the reconstruction is still exact.
    let p = [2, 0, 1];
    let permuted =
        SparseMatrix::from_triplets(3, a.entries().map(|(i, j, value)| (p[i], p[j], value)))
            .expect("in range");
    let mut permuted_factors = factors.clone();
    permuted_factors.permutation = p.to_vec();
    assert_eq!(
        reconstruction_ratio(&permuted, &permuted_factors),
        Some(0.0)
    );
    // Ignoring the permutation leaves a difference of integers: the ratio is far above THRESH.
    let ratio = reconstruction_ratio(&permuted, &factors).expect("well-formed factors");
    assert!(
        ratio > THRESH,
        "C4 ratio without the permutation: {ratio:e}"
    );
    // A zero matrix: an exact reconstruction gives 0 and any other 1/ε, as in DSYT01.
    let zero = LdltFactors {
        permutation: vec![0, 1],
        lower: empty(2),
        blocks: vec![DiagonalBlock::One(0.0), DiagonalBlock::One(0.0)],
    };
    assert_eq!(reconstruction_ratio(&empty(2), &zero), Some(0.0));
    let mut nonzero = zero;
    nonzero.blocks[1] = DiagonalBlock::One(1.0);
    assert_eq!(reconstruction_ratio(&empty(2), &nonzero), Some(1.0 / EPS));
}

// C5 ------------------------------------------------------------------------------------------

#[test]
fn c5_forward_error_ratio() {
    // x* = [1, 2], x = [1, 2 + 2⁻²⁰]: ‖x − x*‖∞ = 2⁻²⁰, ‖x*‖∞ = 2; with RCOND = 1/2 the ratio
    // is (2⁻²⁰/2)·(1/2) = 2⁻²², below 1/ε, so DGET04 divides by ε: 2⁻²²/2⁻⁵² = 2³⁰.
    let x_exact = [1.0, 2.0];
    let x = [1.0, 2.0 + 2f64.powi(-20)];
    assert_eq!(forward_error_ratio(&x, &x_exact, 0.5), 2f64.powi(30));
    assert_eq!(forward_error_ratio(&x_exact, &x_exact, 0.5), 0.0);
    // A negative RCOND is invalid: 1/ε.
    assert_eq!(forward_error_ratio(&x, &x_exact, -1.0), 1.0 / EPS);
    // RCOND = 0 gives 0, as in DGET04.
    assert_eq!(forward_error_ratio(&x, &x_exact, 0.0), 0.0);
    // A zero x*: 0 when x is zero too, 1/ε otherwise.
    assert_eq!(forward_error_ratio(&[0.0, 0.0], &[0.0, 0.0], 0.5), 0.0);
    assert_eq!(
        forward_error_ratio(&[0.0, 1e-300], &[0.0, 0.0], 0.5),
        1.0 / EPS
    );
    // x* = [1], x = [2⁶⁰]: ‖x − x*‖∞ = fl(2⁶⁰ − 1) = 2⁶⁰ and, with RCOND = 1, the ratio 2⁶⁰
    // times ε is 2⁸ ≥ 1, so DGET04 does not divide by ε and returns 2⁶⁰.
    assert_eq!(
        forward_error_ratio(&[2f64.powi(60)], &[1.0], 1.0),
        2f64.powi(60)
    );
}

#[test]
fn c5_forward_error_bound_of_iterative_solvers() {
    // A = diag(2, 4), x* = [1, 1], b = A x* exactly, ‖A⁻¹‖∞ = 1/2. x = [1.5, 1] has the error
    // 0.5 and the residual [−1, 0], so the bound ‖A⁻¹‖∞ (‖r‖∞ + rounding) is 0.5 plus rounding:
    // the check holds, tightly.
    let a = diagonal();
    let b = [2.0, 4.0];
    let check = forward_error_bound(&a, &[1.5, 1.0], &b, &[1.0, 1.0], 0.5, false);
    assert!(check.holds, "{check:?}");
    assert_eq!(check.criterion, Criterion::ForwardErrorBound);
    assert_eq!(check.value, 0.5);
    // An understated ‖A⁻¹‖∞ = 0.4 gives a bound of about 0.4 < 0.5: the check fails.
    let check = forward_error_bound(&a, &[1.5, 1.0], &b, &[1.0, 1.0], 0.4, false);
    assert!(!check.holds, "{check:?}");
}

// C6 ------------------------------------------------------------------------------------------

fn counts(positive: usize, negative: usize, zero: usize) -> Inertia {
    Inertia {
        positive,
        negative,
        zero,
    }
}

#[test]
fn c6_inertia_of_one_by_one_blocks() {
    use DiagonalBlock::One;
    assert_eq!(inertia(&[]), counts(0, 0, 0));
    assert_eq!(
        inertia(&[One(3.0), One(-1.0), One(0.0), One(-0.0), One(1e-300)]),
        counts(2, 1, 2)
    );
}

#[test]
fn c6_inertia_of_two_by_two_blocks_in_every_determinant_case() {
    use DiagonalBlock::Two;
    // det = ac − b²; the eigenvalues have product det and sum a + c.
    let cases = [
        // det = −1 < 0: one eigenvalue of each sign (a Bunch–Kaufman pivot).
        ([0.0, 1.0, 0.0], counts(1, 1, 0)),
        // det = 3 > 0, trace 4 > 0: both positive (eigenvalues 1 and 3).
        ([2.0, 1.0, 2.0], counts(2, 0, 0)),
        // det = 3 > 0, trace −4 < 0: both negative.
        ([-2.0, 1.0, -2.0], counts(0, 2, 0)),
        // det = 0, trace 2 > 0: eigenvalues 0 and 2.
        ([1.0, 1.0, 1.0], counts(1, 0, 1)),
        // det = 0, trace −2 < 0: eigenvalues 0 and −2.
        ([-1.0, 1.0, -1.0], counts(0, 1, 1)),
        // det = 0, trace 0: a symmetric block with ac = b² and a = −c is zero; two zeros.
        ([0.0, 0.0, 0.0], counts(0, 0, 2)),
    ];
    for (block, expected) in cases {
        assert_eq!(inertia(&[Two(block)]), expected, "{block:?}");
    }
    // Blocks add up: the factors of `block_factors` give (1, 2, 0), consistent with
    // det A = 1 > 0 (an even number of negative eigenvalues).
    let (_, factors) = block_factors();
    assert_eq!(inertia(&factors.blocks), counts(1, 2, 0));
}

// C9 ------------------------------------------------------------------------------------------

#[test]
fn c9_forward_error_estimate_ratio() {
    // x = [2], x* = [2 + 2⁻²⁰]: ‖x − x*‖∞/‖x‖∞ = 2⁻²¹. FERR = 2⁻²⁰ gives the ratio 1/2.
    let x = [2.0];
    let x_exact = [2.0 + 2f64.powi(-20)];
    assert_eq!(
        forward_error_estimate_ratio(&x, &x_exact, 2f64.powi(-20)),
        0.5
    );
    // A bound equal to the error gives exactly 1, which fails the strict rule < 1.
    assert_eq!(
        forward_error_estimate_ratio(&x, &x_exact, 2f64.powi(-21)),
        1.0
    );
    // A bound below the error gives 1/ε.
    assert_eq!(
        forward_error_estimate_ratio(&x, &x_exact, 2f64.powi(-22)),
        1.0 / EPS
    );
    // x = 0: ‖x‖∞ is raised to UNFL, and the error 2 exceeds UNFL/UNFL = 1: 1/ε.
    assert_eq!(forward_error_estimate_ratio(&[0.0], &[2.0], 1.0), 1.0 / EPS);
    // An exact x gives 0 for any positive FERR.
    assert_eq!(forward_error_estimate_ratio(&x, &x, 1e-300), 0.0);
}

// C10 -----------------------------------------------------------------------------------------

#[test]
fn c10_refinement_rule_accepts_the_dgerfs_stops() {
    // ω₀ = 2: 2ω₀ = 4 > ω_prev = 3, so DGERFS takes no step.
    assert_eq!(refinement_rule(&[2.0], 0), Ok(()));
    // ω₁ = 10⁻¹⁷ ≤ ε stops after one step.
    assert_eq!(refinement_rule(&[1e-3, 1e-17], 1), Ok(()));
    // Five halving steps, the most allowed: 1, 0.4, 0.16, 0.064, 0.0256, 0.01024.
    let five: Vec<f64> = (0..6).map(|s| 0.4f64.powi(s)).collect();
    assert_eq!(refinement_rule(&five, 5), Ok(()));
    // ω₂ = 5·10⁻⁴ fails to halve 4·10⁻⁴ and stops; the best iterate is step 1, not the last.
    assert_eq!(refinement_rule(&[1e-3, 4e-4, 5e-4], 1), Ok(()));
    // A tie: the first smallest is returned.
    assert_eq!(refinement_rule(&[0.1, 0.04, 0.04], 1), Ok(()));
}

#[test]
fn c10_refinement_rule_reports_each_violation() {
    use RefinementViolation::*;
    assert_eq!(refinement_rule(&[], 0), Err(Malformed));
    assert_eq!(refinement_rule(&[0.1, f64::NAN], 0), Err(Malformed));
    let six: Vec<f64> = (0..7).map(|s| 0.4f64.powi(s)).collect();
    assert_eq!(refinement_rule(&six, 6), Err(TooManySteps));
    // ω₀ ≤ ε: step 1 should not have been taken.
    assert_eq!(refinement_rule(&[1e-20, 1e-21], 1), Err(StepAfterStop(1)));
    // 2ω₁ = 0.12 > ω₀ = 0.1: step 2 should not have been taken.
    assert_eq!(
        refinement_rule(&[0.1, 0.06, 0.01], 2),
        Err(StepAfterStop(2))
    );
    // ω₀ = 0.1: 0.1 > ε and 0.2 ≤ 3, so a first step was due.
    assert_eq!(refinement_rule(&[0.1], 0), Err(StoppedEarly));
    // ω₁ = 0.01: 0.02 ≤ 0.1, so a second step was due.
    assert_eq!(refinement_rule(&[0.1, 0.01], 1), Err(StoppedEarly));
    // The last iterate of a valid history is not the best one.
    assert_eq!(refinement_rule(&[1e-3, 4e-4, 5e-4], 2), Err(NotTheBest));
    assert_eq!(refinement_rule(&[0.1, 0.04, 0.04], 2), Err(NotTheBest));
    assert_eq!(refinement_rule(&[1e-3, 1e-17], 0), Err(NotTheBest));
}

// C12 and the iterative gate ------------------------------------------------------------------

#[test]
fn c12_residual_agreement() {
    let a = diagonal();
    let b = [2.0, 4.0];
    let x = [1.0, 1.0];
    // Rounding bounds of b − A x per row, (2k + 1) ε (|b| + |a x|) with k = 1:
    // [3ε·4, 3ε·8] = [12ε, 24ε]. With a recomputed residual of 0 and a reported value ρ the
    // allowance is 2‖[12ε, 24ε]‖₂ + 2·2·ε·ρ.
    let rounding = norm(&[12.0 * EPS, 24.0 * EPS]);
    let check = residual_agreement(&a, &x, &b, 0.0);
    assert!(check.holds, "{check:?}");
    assert_eq!(check.criterion, Criterion::ResidualAgreement);
    assert_eq!(check.value, 0.0);
    assert_eq!(check.limit, 2.0 * rounding);
    // 2‖[12ε, 24ε]‖₂ = 2·√720 ε ≈ 53.7ε: a reported 10ε agrees, 100ε does not.
    assert!(residual_agreement(&a, &x, &b, 10.0 * EPS).holds);
    assert!(!residual_agreement(&a, &x, &b, 100.0 * EPS).holds);
    // A reported value that is not finite never agrees.
    for reported in [f64::NAN, f64::INFINITY, -f64::INFINITY] {
        assert!(
            !residual_agreement(&a, &x, &b, reported).holds,
            "{reported}"
        );
    }
    // A wrong x with an honest report agrees: C12 checks the report, not the answer.
    let wrong = [2.0, 1.0];
    let honest = norm(&a.residual(&wrong, &b));
    assert_eq!(honest, 2.0);
    assert!(residual_agreement(&a, &wrong, &b, honest).holds);
}

#[test]
fn iterative_residual_threshold_and_gate() {
    // ‖[3, 4]‖₂ = 5: max(0, 0.1·5) = 0.5 and max(1, 0.5) = 1.
    assert_eq!(residual_threshold(&[3.0, 4.0], 0.1, 0.0), 0.5);
    assert_eq!(residual_threshold(&[3.0, 4.0], 0.1, 1.0), 1.0);
    let a = diagonal();
    let b = [2.0, 4.0];
    assert!(iterative_residual_gate(&a, &[1.0, 1.0], &b, 0.0).holds);
    // x = [1.5, 1] has ‖r‖₂ = 1: it passes a threshold of 1 and fails one of 0.5.
    let check = iterative_residual_gate(&a, &[1.5, 1.0], &b, 1.0);
    assert!(check.holds, "{check:?}");
    assert_eq!(check.value, 1.0);
    assert!(!iterative_residual_gate(&a, &[1.5, 1.0], &b, 0.5).holds);
}

// C11 -----------------------------------------------------------------------------------------

fn record() -> Convergence {
    Convergence {
        stage: "conformance".to_owned(),
        algorithm: "jacobi_preconditioned_conjugate_gradient".to_owned(),
        stop_reason: StopReason::Converged,
        iterations: 2,
        residual_unit: "1".to_owned(),
        residual_threshold: Some(1e-10),
        residual_l2_history: vec![1.0, 0.5, 1e-12],
        final_true_residual_l2: Some(1e-12),
        diagnostic: None,
    }
}

#[test]
fn c11_digest_is_a_function_of_the_bits_and_the_order() {
    let digest = |values: &[f64]| {
        let mut digest = RunDigest::new("test");
        for &value in values {
            digest.value(value);
        }
        digest.finish()
    };
    assert_eq!(digest(&[1.0, 2.0]), digest(&[1.0, 2.0]));
    assert_eq!(digest(&[1.0]).len(), 64);
    assert!(
        digest(&[1.0])
            .bytes()
            .all(|c| c.is_ascii_hexdigit() && !c.is_ascii_uppercase())
    );
    // 0.0 and −0.0 compare equal but differ in their bits.
    assert_ne!(digest(&[0.0]), digest(&[-0.0]));
    // The order of the fields matters.
    assert_ne!(digest(&[1.0, 2.0]), digest(&[2.0, 1.0]));
    // The tag separates domains.
    assert_ne!(RunDigest::new("a").finish(), RunDigest::new("b").finish());
    // Lengths come first, so splitting the same values differently changes the digest.
    let mut split = RunDigest::new("test");
    split.values(&[1.0]).values(&[2.0]);
    let mut joined = RunDigest::new("test");
    joined.values(&[1.0, 2.0]);
    assert_ne!(split.finish(), joined.finish());
    let mut none = RunDigest::new("test");
    none.optional(None);
    let mut zero = RunDigest::new("test");
    zero.optional(Some(0.0));
    assert_ne!(none.finish(), zero.finish());
}

#[test]
fn c11_run_digest_covers_the_solution_and_every_field_of_the_record() {
    let x = [1.0, 2.0];
    let reference = run_digest(&x, &record());
    assert_eq!(reference, run_digest(&x, &record()));
    assert_ne!(reference, run_digest(&[1.0, -2.0], &record()));
    let changes: [fn(&mut Convergence); 9] = [
        |r| r.stage.push('x'),
        |r| r.algorithm.push('x'),
        |r| r.stop_reason = StopReason::IterationLimit,
        |r| r.iterations += 1,
        |r| r.residual_unit = "W".to_owned(),
        |r| r.residual_threshold = None,
        |r| r.residual_l2_history.push(0.0),
        |r| r.final_true_residual_l2 = Some(-1e-12),
        |r| r.diagnostic = Some(String::new()),
    ];
    for (index, change) in changes.into_iter().enumerate() {
        let mut changed = record();
        change(&mut changed);
        assert_ne!(reference, run_digest(&x, &changed), "change {index}");
    }
}
