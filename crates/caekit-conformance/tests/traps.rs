//! G8, the accuracy traps of docs/conformance.md: the Wilkinson growth of partial pivoting, the
//! scaled integer Hilbert matrix with its exact inverse, power-of-two diagonal scaling, and the
//! 2 × 2 matrices of section 3, with the Jacobi-preconditioned conjugate gradient judged by the
//! harness on each.
//!
//! No solver of the crate pivots yet, so the Wilkinson tests run a small dense Gaussian
//! elimination with partial pivoting written here ([`partial_pivoting_solve`]), which documents
//! the trap that the coming direct solver must not fall into silently.

use std::cmp::Ordering;

use caekit_conformance::criteria::{Criterion, forward_error_bound, normwise_backward_error};
use caekit_conformance::digest::RunDigest;
use caekit_conformance::generate::mesh::{
    CubeSplit, is_boundary_vertex, laplacian_triplets, restrict, unit_cube,
};
use caekit_conformance::generate::traps::{
    ScaledHilbert, TwoByTwo, power_of_two, power_of_two_scaling, wilkinson,
};
use caekit_conformance::harness::{Assessment, ExactSolution, JacobiPcg, Problem, Verdict, assess};
use caekit_conformance::matrix::{SparseMatrix, vector_norm_inf};
use caekit_numerics::{LinearSettings, StopReason, norm};

/// The result of [`partial_pivoting_solve`].
struct Elimination {
    x: Vec<f64>,
    /// `max |uᵢⱼ|` over every intermediate matrix divided by `max |aᵢⱼ|`.
    growth: f64,
    /// Whether any step swapped rows.
    swapped: bool,
    /// The pivots `u_kk`, in order.
    pivots: Vec<f64>,
}

/// Dense Gaussian elimination with partial pivoting and back substitution, as LAPACK DGETF2 and
/// DGETRS do it: the pivot of column k is the first row of largest magnitude (IDAMAX returns
/// the first index of the maximum), multipliers are `l = a_ik / a_kk`, and rows are updated as
/// `a_ij − l a_kj`. It warns of nothing; a zero pivot would show as a non-finite x.
fn partial_pivoting_solve(a: &SparseMatrix, b: &[f64]) -> Elimination {
    let n = a.size();
    let mut m: Vec<Vec<f64>> = (0..n)
        .map(|i| (0..n).map(|j| a.get(i, j)).collect())
        .collect();
    let mut b = b.to_vec();
    let a_max = m.iter().flatten().fold(0.0_f64, |s, v| s.max(v.abs()));
    let mut u_max = a_max;
    let mut swapped = false;
    let mut pivots = Vec::with_capacity(n);
    for k in 0..n {
        let mut p = k;
        for i in k + 1..n {
            if m[i][k].abs() > m[p][k].abs() {
                p = i;
            }
        }
        if p != k {
            m.swap(p, k);
            b.swap(p, k);
            swapped = true;
        }
        pivots.push(m[k][k]);
        for i in k + 1..n {
            let (above, below) = m.split_at_mut(i);
            let (pivot_row, row) = (&above[k], &mut below[0]);
            let l = row[k] / pivot_row[k];
            row[k] = 0.0;
            for (target, &source) in row[k + 1..].iter_mut().zip(&pivot_row[k + 1..]) {
                *target -= l * source;
                u_max = u_max.max(target.abs());
            }
            b[i] -= l * b[k];
        }
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let sum = m[i][i + 1..]
            .iter()
            .zip(&x[i + 1..])
            .fold(b[i], |sum, (u, x)| sum - u * x);
        x[i] = sum / m[i][i];
    }
    Elimination {
        x,
        growth: u_max / a_max,
        swapped,
        pivots,
    }
}

#[test]
fn wilkinson_growth_is_two_to_the_n_minus_one() {
    for n in 1..=60 {
        let w = wilkinson(n).expect("1 <= n <= 1024");
        let elimination = partial_pivoting_solve(&w, &vec![0.0; n]);
        // Derived in the rustdoc of `wilkinson`: no swap, unit pivots, last pivot 2^(n−1).
        assert!(!elimination.swapped, "n={n}: a row swap");
        let growth = power_of_two(n as i32 - 1).expect("normal");
        assert_eq!(elimination.growth, growth, "n={n}");
        assert!(
            elimination.pivots[..n - 1].iter().all(|&p| p == 1.0),
            "n={n}"
        );
        assert_eq!(elimination.pivots[n - 1], growth, "n={n}");
    }
    assert!(wilkinson(0).is_none());
    assert!(wilkinson(1025).is_none());
    assert!(wilkinson(1024).is_some());
}

/// `2^(n−1) W_n⁻¹` as exact integers, from the elimination of the rustdoc of `wilkinson`:
/// forward elimination gives `b'_k = b_k + Σ_{m<k} b'_m`, and back substitution with
/// `U = I + Σ_k 2^k e_k e_(n−1)ᵀ` (k < n − 1) and `u_(n−1,n−1) = 2^(n−1)` gives
/// `2^(n−1) x_(n−1) = b'_(n−1)` and `2^(n−1) x_k = 2^(n−1) b'_k − 2^k b'_(n−1)`. The caller
/// checks `W X = 2^(n−1) I` exactly, so the derivation is verified, not assumed. Magnitudes stay
/// below `2^(2n)`, inside i128 for n ≤ 63.
fn wilkinson_scaled_inverse(n: usize) -> Vec<Vec<i128>> {
    let top: i128 = 1 << (n - 1);
    let mut columns = Vec::with_capacity(n);
    for j in 0..n {
        let mut forward = vec![0_i128; n];
        for k in 0..n {
            let unit = i128::from(k == j);
            forward[k] = unit + forward[..k].iter().sum::<i128>();
        }
        let last = forward[n - 1];
        let column: Vec<i128> = (0..n)
            .map(|k| {
                if k == n - 1 {
                    last
                } else {
                    top * forward[k] - (1_i128 << k) * last
                }
            })
            .collect();
        columns.push(column);
    }
    (0..n)
        .map(|i| (0..n).map(|j| columns[j][i]).collect())
        .collect()
}

#[test]
fn partial_pivoting_loses_the_wilkinson_solution_without_a_warning() {
    // x* = (1, …, 1). The exact transformed right-hand side is b'_k = x_k + 2^k x_(n−1) = 1 + 2^k
    // for k < n − 1, which is not representable for k ≥ 53 and rounds to 2^k (ties to even at
    // k = 53). Back substitution then gives x_k = 2^k − 2^k = 0 for 53 ≤ k ≤ n − 2, an error of
    // exactly 1, while every other component is exact. The first n with such a k is 55.
    for n in 1..=60 {
        let w = wilkinson(n).expect("1 <= n <= 1024");
        let x_exact = vec![1.0; n];
        let b = w.multiply(&x_exact);
        let elimination = partial_pivoting_solve(&w, &b);
        // No warning: every pivot is finite and nonzero, and the solution is finite.
        assert!(
            elimination
                .pivots
                .iter()
                .all(|p| p.is_finite() && *p != 0.0)
        );
        assert!(elimination.x.iter().all(|x| x.is_finite()));
        let expected: Vec<f64> = (0..n)
            .map(|k| if (53..n - 1).contains(&k) { 0.0 } else { 1.0 })
            .collect();
        assert_eq!(elimination.x, expected, "n={n}");
        let error: Vec<f64> = elimination
            .x
            .iter()
            .zip(&x_exact)
            .map(|(x, y)| x - y)
            .collect();
        let relative = vector_norm_inf(&error) / vector_norm_inf(&x_exact);
        assert_eq!(relative, if n >= 55 { 1.0 } else { 0.0 }, "n={n}");
    }

    // The error does not come from conditioning: W_n is well conditioned for every n checked.
    for n in 1..=60 {
        let w = wilkinson(n).expect("1 <= n <= 1024");
        let inverse = wilkinson_scaled_inverse(n);
        let top: i128 = 1 << (n - 1);
        for i in 0..n {
            for j in 0..n {
                let product: i128 = inverse
                    .iter()
                    .enumerate()
                    .map(|(k, row)| w.get(i, k) as i128 * row[j])
                    .sum();
                assert_eq!(
                    product,
                    if i == j { top } else { 0 },
                    "n={n}: W X at ({i}, {j})"
                );
            }
        }
        let inverse_row_sum = inverse
            .iter()
            .map(|row| row.iter().map(|v| v.abs()).sum::<i128>())
            .max()
            .expect("n >= 1");
        // ‖W_n‖∞ = n, the last row: n − 1 entries −1 and the diagonal 1.
        assert_eq!(w.norm_inf(), n as f64);
        // Measured, exactly: the largest absolute row sum of 2^(n−1) W⁻¹ is 2^(n−1), so
        // ‖W_n⁻¹‖∞ = 1 and κ∞(W_n) = n. At n = 60 a backward-stable solve would give a relative
        // error of order κ∞ ε ≈ 1.3e−14, not 1.
        assert_eq!(inverse_row_sum, top, "n={n}: max row sum of 2^(n-1) W^-1");
    }

    // The backward error of the partial-pivoting solution at n = 60. Derived: x − x* is −1 at
    // k = 53, …, 58, so r = W (x* − x) has rᵢ = 1 − (i − 53) for those rows and r₅₉ = −6, and
    // ‖r‖∞ = 6; ‖W‖∞ = 60, ‖x‖∞ = 1 and ‖b‖∞ = |b₅₉| = 58, so η = 6/118 ≈ 0.051.
    let n = 60;
    let w = wilkinson(n).expect("1 <= n <= 1024");
    let b = w.multiply(&vec![1.0; n]);
    let elimination = partial_pivoting_solve(&w, &b);
    let eta = normwise_backward_error(&w, &elimination.x, &b);
    assert_eq!(eta, 6.0 / 118.0, "eta = {eta:e}");
}

#[test]
fn the_scaled_hilbert_matrix_is_exact_for_n_up_to_20() {
    // lcm(1, …, 39) = 5342931457063200 < 2^53 and lcm(1, …, 41) = 219060189739591200 > 2^53.
    assert!(ScaledHilbert::new(0).is_none());
    assert!(ScaledHilbert::new(21).is_none());
    assert_eq!(
        ScaledHilbert::new(20).expect("n = 20").scale,
        5_342_931_457_063_200
    );
    for n in 1..=20 {
        let hilbert = ScaledHilbert::new(n).expect("1 <= n <= 20");
        let scale = hilbert.scale;
        for (i, j, value) in hilbert.matrix.entries() {
            let denominator = (i + j + 1) as i128;
            assert_eq!(
                scale % denominator,
                0,
                "n={n}: L not divisible by {denominator}"
            );
            assert_eq!(value, (scale / denominator) as f64, "n={n} ({i}, {j})");
            assert_eq!(value as i128, scale / denominator, "n={n}: entry not exact");
        }
        assert_eq!(hilbert.matrix.structural_entries(), n * n);
    }
}

/// `Σₖ H'ᵢₖ (H⁻¹)ₖⱼ`, which equals `L δᵢⱼ` when the closed-form inverse is right; `None` when it
/// overflows i128.
fn scaled_product(hilbert: &ScaledHilbert, i: usize, j: usize) -> Option<i128> {
    (0..hilbert.order).try_fold(0_i128, |sum, k| {
        let entry = hilbert.scale / (i + k + 1) as i128;
        sum.checked_add(entry.checked_mul(hilbert.inverse[k][j])?)
    })
}

#[test]
fn the_closed_form_hilbert_inverse_is_exact() {
    let mut verified = 0;
    for n in 1..=20 {
        let hilbert = ScaledHilbert::new(n).expect("1 <= n <= 20");
        let products: Option<Vec<i128>> = (0..n)
            .flat_map(|i| (0..n).map(move |j| (i, j)))
            .map(|(i, j)| scaled_product(&hilbert, i, j))
            .collect();
        let Some(products) = products else {
            break;
        };
        for (index, product) in products.into_iter().enumerate() {
            let (i, j) = (index / n, index % n);
            let expected = if i == j { hilbert.scale } else { 0 };
            assert_eq!(product, expected, "n={n}: (H' H^-1)[{i}][{j}]");
        }
        verified = n;
    }
    // Measured: the exact check fits i128 up to n = 18; above, a product L/(i+k−1) · (H⁻¹)ₖⱼ
    // overflows, so n = 19 and 20 rely on the closed form alone.
    assert_eq!(verified, 18, "largest n verified exactly");
}

#[test]
fn the_hilbert_inverse_norm_bound_is_an_upper_bound() {
    // Exact values of maxᵢ Σⱼ |(H⁻¹)ᵢⱼ|, computed by the generator in i128, and L.
    let exact = [
        (6, 27_720, 11_865_420_i128),
        (10, 232_792_560, 12_071_636_216_640),
        (12, 5_354_228_880, 13_261_894_950_241_080),
    ];
    for (n, scale, row_sum) in exact {
        let hilbert = ScaledHilbert::new(n).expect("1 <= n <= 20");
        assert_eq!(hilbert.scale, scale);
        assert_eq!(hilbert.inverse_row_sum_max(), row_sum);
        let upper = hilbert.inverse_norm_inf_upper();
        // upper = m 2^e exactly; m 2^e ≥ S/L  ⇔  m L ≥ S 2^(−e) for e < 0.
        let bits = upper.to_bits();
        let exponent = ((bits >> 52) & 0x7ff) as i32 - 1075;
        let mantissa = i128::from((bits & ((1 << 52) - 1)) | (1 << 52));
        assert!(exponent < 0 && exponent > -100);
        let left = mantissa.checked_mul(scale).expect("fits");
        let right = row_sum.checked_mul(1_i128 << (-exponent)).expect("fits");
        assert!(left >= right, "n={n}: bound below the exact norm");
        // And at most 8ε above it, the margin derived in the rustdoc of the bound. The relative
        // excess of two exact integers is formed here with three roundings, far below that.
        let excess = (left - right) as f64 / right as f64;
        assert!(excess <= 8.0 * f64::EPSILON, "n={n}: excess {excess:e}");
    }
}

/// A nonnegative integer below `2^320`, five 64-bit limbs with the least significant first: wide
/// enough to compare a binary64 value exactly with a quotient of the integers of this file.
#[derive(Clone, Copy)]
struct Wide([u64; 5]);

impl Wide {
    fn new(value: u128) -> Self {
        Self([value as u64, (value >> 64) as u64, 0, 0, 0])
    }

    /// `self · factor`, exact.
    ///
    /// # Panics
    ///
    /// If the product reaches `2^320`.
    fn times(self, factor: u128) -> Self {
        let parts = [factor as u64, (factor >> 64) as u64];
        let mut limbs = [0_u64; 7];
        for (i, &a) in self.0.iter().enumerate() {
            let mut carry = 0_u128;
            for (j, &b) in parts.iter().enumerate() {
                let sum = u128::from(a) * u128::from(b) + u128::from(limbs[i + j]) + carry;
                limbs[i + j] = sum as u64;
                carry = sum >> 64;
            }
            let mut k = i + 2;
            while carry != 0 {
                let sum = u128::from(limbs[k]) + carry;
                limbs[k] = sum as u64;
                carry = sum >> 64;
                k += 1;
            }
        }
        assert!(limbs[5] == 0 && limbs[6] == 0, "Wide overflow");
        Self([limbs[0], limbs[1], limbs[2], limbs[3], limbs[4]])
    }

    /// `self · 2^bits`, exact.
    fn shifted(self, bits: u32) -> Self {
        (0..bits).fold(self, |value, _| value.times(2))
    }

    fn compare(self, other: Self) -> Ordering {
        self.0.iter().rev().cmp(other.0.iter().rev())
    }
}

/// Whether the positive normal `value` lies in `[(P/Q)(1 − below ε), (P/Q)(1 + above ε)]`, with
/// `P` and `Q` the products of `numerator` and `denominator`, decided exactly in integers.
///
/// With `value = m 2^e`, `m` the 53-bit significand, the condition `value ≥ (P/Q)(1 − b 2^−52)`
/// is `m Q 2^(52 + e) ≥ P (2^52 − b)`; multiplying both sides by `2^max(−e, 0)` leaves only
/// integers, and likewise for the upper end.
fn within(value: f64, numerator: &[u128], denominator: &[u128], below: u64, above: u64) -> bool {
    assert!(
        value.is_normal() && value > 0.0,
        "{value} is not positive and normal"
    );
    let bits = value.to_bits();
    let exponent = ((bits >> 52) & 0x7ff) as i32 - 1075;
    let mantissa = u128::from((bits & ((1 << 52) - 1)) | (1 << 52));
    let product = |factors: &[u128]| factors.iter().fold(Wide::new(1), |w, &f| w.times(f));
    let (p, q) = (product(numerator), product(denominator));
    let left = q
        .times(mantissa)
        .shifted(52 + exponent.max(0).unsigned_abs());
    let right = |offset: u128| p.times(offset).shifted(exponent.min(0).unsigned_abs());
    let one = 1_u128 << 52;
    left.compare(right(one - u128::from(below))) != Ordering::Less
        && left.compare(right(one + u128::from(above))) != Ordering::Greater
}

#[test]
fn the_exact_comparison_is_exact() {
    // 1/3 rounds to the nearest binary64, within u = ε/2 of 1/3 but not equal to it.
    let third = 1.0 / 3.0;
    assert!(within(third, &[1], &[3], 1, 1));
    assert!(!within(third, &[1], &[3], 0, 0));
    assert!(within(0.75, &[3], &[4], 0, 0));
    assert!(within(3.0 * 2.0_f64.powi(100), &[3 << 100], &[1], 0, 0));
    // The neighbours of 0.75 = 3/4 are 0.75 ± 2^−53 = (3/4)(1 ± (2/3) ε).
    let ulp = power_of_two(-53).expect("normal");
    let (up, down) = (0.75 + ulp, 0.75 - ulp);
    assert!(!within(up, &[3], &[4], 0, 0));
    assert!(within(up, &[3], &[4], 0, 1));
    assert!(!within(down, &[3], &[4], 0, 1));
    assert!(within(down, &[3], &[4], 1, 0));
}

// C5 needs RCOND, and the forward error bound ‖A⁻¹‖∞; both come from the generators. Each is
// compared here exactly with the rationals: RCOND with the rustdoc's claim of a relative error
// below 2ε, and the bound of ‖A⁻¹‖∞ with the interval [exact, exact (1 + 8ε)] derived in the
// rustdoc of `ScaledHilbert::inverse_norm_inf_upper`.
#[test]
fn the_hilbert_rcond_and_inverse_bound_match_the_exact_rationals() {
    for n in 1..=20 {
        let hilbert = ScaledHilbert::new(n).expect("1 <= n <= 20");
        let scale = hilbert.scale.unsigned_abs();
        let norm = hilbert.row_sum_max().unsigned_abs();
        let inverse = hilbert.inverse_row_sum_max().unsigned_abs();
        // ‖H'‖∞ is the absolute sum of the first row of the matrix as stored; its partial sums
        // are integers below 2^53, so the binary64 norm is exact.
        assert_eq!(hilbert.matrix.norm_inf(), norm as f64, "n={n}");
        assert!(
            within(hilbert.rcond(), &[scale], &[norm, inverse], 2, 2),
            "n={n}: RCOND {:e} not within 2 eps of L / (||H'|| S)",
            hilbert.rcond()
        );
        assert!(
            within(hilbert.inverse_norm_inf_upper(), &[inverse], &[scale], 0, 8),
            "n={n}: ||H'^-1|| bound not in [S/L, S/L (1 + 8 eps)]"
        );
    }
}

#[test]
fn the_badly_scaled_inverse_and_rcond_are_exact() {
    let a = TwoByTwo::BadlyScaled.rows();
    let (big, small) = (
        power_of_two(40).expect("normal"),
        power_of_two(-30).expect("normal"),
    );
    // M = 1023 A⁻¹ = [[2^−30, −1], [−1, 2^40]] (rustdoc of `TwoByTwo::BadlyScaled`). Every
    // product of an entry of A with one of M is ±2^m, and each sum is 2^10 − 1 = 1023 or 0, so
    // A M is exact in binary64 and must be 1023 I bitwise.
    let m = [[small, -1.0], [-1.0, big]];
    for (i, row) in a.iter().enumerate() {
        for (j, (top, bottom)) in m[0].iter().zip(&m[1]).enumerate() {
            let product = row[0] * top + row[1] * bottom;
            assert_eq!(
                product,
                if i == j { 1023.0 } else { 0.0 },
                "(A M)[{i}][{j}]"
            );
        }
    }
    // ‖A⁻¹‖∞ is the larger absolute row sum of M over 1023: row 1, (1 + 2^40)/1023, against
    // 2^−30 + 1 for row 0. ‖A‖∞ = 2^40 + 1, row 0.
    let top = (1_u128 << 40) + 1;
    assert_eq!(TwoByTwo::BadlyScaled.matrix().norm_inf(), top as f64);
    let problem = TwoByTwo::BadlyScaled
        .exact_problem()
        .expect("badly scaled has an exact problem");
    let exact = problem.exact.as_ref().expect("x*");
    let upper = exact.inverse_norm_inf.expect("the inverse is known");
    assert!(
        within(upper, &[top], &[1023], 0, 8),
        "||A^-1|| bound {upper:e} not in [(2^40 + 1)/1023, (1 + 8 eps) (2^40 + 1)/1023]"
    );
    let rcond = exact.rcond.expect("RCOND is known");
    assert!(
        within(rcond, &[1023], &[top, top], 2, 2),
        "RCOND {rcond:e} not within 2 eps of 1023 / (2^40 + 1)^2"
    );

    // The verified run returns x* bitwise, so its forward error check is 0 ≤ bound and would
    // hold for any bound. Here the same criterion judges a vector that attains the bound:
    // x̂ = x* + A⁻¹ s with s = (−1, 1), whose error in the second component is
    // (1 + 2^40)/1023 = ‖A⁻¹‖∞ ‖s‖∞. The criterion must accept x̂ with the generator's bound and
    // reject it with that bound lowered by 1%. Measured: error 1.0748e9 against the limit
    // 1.0774e9, a ratio of 0.9976; the rest of the limit is the residual rounding allowance of
    // the criterion, about 5ε (2^40 + 1) on a residual of 1.
    let x_hat = [1.0 + (-small - 1.0) / 1023.0, 1.0 + (1.0 + big) / 1023.0];
    let judge = |bound: f64| {
        forward_error_bound(
            &problem.matrix,
            &x_hat,
            &problem.rhs,
            &exact.x,
            bound,
            false,
        )
    };
    let check = judge(upper);
    assert!(
        check.holds && check.value >= 0.99 * check.limit,
        "{check:?}"
    );
    let lowered = judge(upper * 0.99);
    assert!(!lowered.holds, "{lowered:?}");
}

/// The measured outcome and golden C11 digests of a must-solve run.
struct Golden {
    name: &'static str,
    /// Iterations of the conjugate gradient, measured.
    iterations: usize,
    /// `‖x − x*‖∞`, measured.
    forward_error: f64,
    /// [`problem_digest`] of the matrix and right-hand side.
    problem: &'static str,
    /// [`solution_digest`] of the returned x.
    solution: &'static str,
    /// `Assessment::digest`, x and the whole convergence record.
    run: &'static str,
}

/// SHA-256 of a problem: the size, every stored entry as row, column and value bits in row
/// order, then the right-hand side.
fn problem_digest(problem: &Problem) -> String {
    let mut digest = RunDigest::new("caekit-conformance/traps/problem/v1");
    let a = &problem.matrix;
    digest.count(a.size()).count(a.structural_entries());
    for (row, column, value) in a.entries() {
        digest.count(row).count(column).value(value);
    }
    digest.values(&problem.rhs);
    digest.finish()
}

/// SHA-256 of the bits of a solution vector.
fn solution_digest(x: &[f64]) -> String {
    let mut digest = RunDigest::new("caekit-conformance/traps/solution/v1");
    digest.values(x);
    digest.finish()
}

fn forward_error(x: &[f64], exact: &[f64]) -> f64 {
    let difference: Vec<f64> = x.iter().zip(exact).map(|(x, y)| x - y).collect();
    vector_norm_inf(&difference)
}

/// Runs the conjugate gradient twice, requires a verified answer with the forward error bound
/// applied, identical digests for both runs, and the golden values.
fn check_must_solve(problem: &Problem, golden: &Golden) -> Assessment {
    assert_eq!(problem.name, golden.name);
    let assessment = assess(&JacobiPcg::default(), problem);
    assert_eq!(
        assessment.verdict,
        Verdict::VerifiedAnswer,
        "{}: {:?} {:?}",
        problem.name,
        assessment.run.convergence,
        assessment.failures()
    );
    let exact = problem.exact.as_ref().expect("manufactured solution");
    assert_eq!(
        assessment.value(Criterion::ForwardErrorBound).is_some(),
        exact.inverse_norm_inf.is_some(),
        "{}: forward error bound applied exactly when ||A^-1|| is known",
        problem.name
    );
    let again = assess(&JacobiPcg::default(), problem);
    assert_eq!(
        assessment.digest, again.digest,
        "{}: two runs differ",
        problem.name
    );
    let record = &assessment.run.convergence;
    let error = forward_error(&assessment.run.x, &exact.x);
    assert_eq!(record.iterations, golden.iterations, "{}", problem.name);
    assert_eq!(
        error, golden.forward_error,
        "{}: forward error {error:e}",
        problem.name
    );
    assert_eq!(problem_digest(problem), golden.problem, "{}", problem.name);
    assert_eq!(
        solution_digest(&assessment.run.x),
        golden.solution,
        "{}",
        problem.name
    );
    // The run digest also covers the residual norms of the convergence record, which
    // `caekit_numerics::norm` forms with correctly rounded operations only, so it is bitwise equal
    // on every platform.
    assert_eq!(assessment.digest, golden.run, "{}", problem.name);
    assessment
}

/// Golden values of the must-solve runs, computed natively (x86_64 Linux, glibc, rustc 1.97.0,
/// debug and release alike).
///
/// Every problem is generated with exact `+`, `−`, `×` and `÷` and correctly rounded `sqrt`:
/// the Hilbert matrix and its right-hand side are exact integers, the 2 × 2 entries powers of
/// two, and the Kuhn mesh with k = 4 has exact coordinates. The problem and solution digests and
/// the iteration counts and forward errors must therefore be bitwise equal on every platform;
/// they are confirmed under WASI (wasm32-wasip1, debug, Node.js 22). The run digest also covers
/// the residual norms of the convergence record, which `caekit_numerics::norm` forms with
/// correctly rounded operations only, so it must be bitwise equal there too
/// ([`check_must_solve`]). A value may change only with a stated reason, such as a deliberate
/// change of the solver's arithmetic or of a generator.
const GOLDEN: [Golden; 6] = [
    Golden {
        name: "G8 scaled Hilbert n=6",
        iterations: 7,
        forward_error: 0.0006414498370285182,
        problem: "a4089e8c7b1636a3f8e3af9e9b92989851579fd727ad2cd7365e5b08b8c2a44f",
        solution: "67ae0c47fcab28100aa09d6cc29bb4984a35dbc7d12d6d06fd226dfc789a5322",
        run: "65853193832edbae2e108b5e24dcf2ce3a975787cb0f6f17d5b8e6b3954a0ac5",
    },
    Golden {
        name: "G8 scaled Hilbert n=10",
        iterations: 8,
        forward_error: 0.0006014501615920764,
        problem: "871a7ecfb59663ba3614ad2e6468e02427b01a00e589c23e72c244608a254c51",
        solution: "d1d8a6831a88a57380d06eef946a71eab93fc0724507d0d9b1140ba87a440456",
        run: "49c19ea45e5c7e22a1167e733abdf7ac444e322424af06a2db6df3136abab0b8",
    },
    Golden {
        name: "G8 scaled Hilbert n=12",
        iterations: 11,
        forward_error: 0.0001592249653161737,
        problem: "d2820991a31dfa247f2487cff700d9640939b045511378efecb7f6fad14f10d7",
        solution: "7197543848f1e11225663e94bbd8a8c0c51809478a1efe764ec504665f65be57",
        run: "97c36dd44a46d0f392077ca8fa6b176f49cadc43ed54cc0a23242af4a94d978c",
    },
    Golden {
        name: "G8 2x2 BadlyScaled",
        iterations: 2,
        forward_error: 0.0,
        problem: "74e5620b16a9d0ae9841ea2a9bc87b0bbd2c2600499f495214717950d6f4088c",
        solution: "6ce40a0a3cf5c296167a0c7729ecb310acff3b35a5110f8c0162f4d290150f42",
        run: "7256578e79868bae23d576fd3265c2ba0c5e74a3b0586d053ab8d22f15d08b5e",
    },
    Golden {
        name: "G8 SAS base, G1 Kuhn k=4",
        iterations: 7,
        forward_error: 6.661338147750939e-16,
        problem: "65089e4acd7ad835a8d88988f7ca10eb1736b3b4eb450ad9a50439f05ee890fd",
        solution: "701cf510800739b5b6e0ee74941c08d1d04368c730df5aa34fea3689dd022760",
        run: "01e9c0286544ff583a77de744f22fd9068352b5e4da548099c0aecf44d30fa1c",
    },
    Golden {
        name: "G8 SAS scaled, G1 Kuhn k=4",
        iterations: 7,
        forward_error: 1.4210854715202004e-14,
        problem: "15ed5dc4cd080cdd625bde8d852b62068ff50641b189a0d90cb38e0d4208447d",
        solution: "cd2810914704cb5eb28d33f1694640a8ea456f488e0cb0b881e0854202ef8bc9",
        run: "9215739751d395c11c86b896c2e7951777b2c84b22bf871f9d1fe87b1fddee11",
    },
];

#[test]
fn hilbert_and_badly_scaled_runs_are_verified() {
    for (n, golden) in [6, 10, 12].into_iter().zip(&GOLDEN) {
        let hilbert = ScaledHilbert::new(n).expect("1 <= n <= 20");
        let problem = hilbert.problem(&vec![1; n]).expect("b below 2^53");
        let exact = problem.exact.as_ref().expect("x*");
        assert!(!exact.rhs_rounded, "b = H' x* is exact");
        check_must_solve(&problem, golden);
    }
    let problem = TwoByTwo::BadlyScaled
        .exact_problem()
        .expect("badly scaled has an exact problem");
    let assessment = check_must_solve(&problem, &GOLDEN[3]);
    // Measured: two iterations reach x* bitwise. The forward error check of this run is therefore
    // 0 ≤ bound and holds for any bound; `the_badly_scaled_inverse_and_rcond_are_exact` verifies
    // the bound itself and shows that the criterion rejects an error it does not cover.
    assert_eq!(assessment.run.x, vec![1.0, 1.0]);
}

/// One refusal of section 3 of the page: the problem, the stop reason and the iteration count,
/// and whether the threshold and the final residual were formed.
struct Refusal {
    matrix: TwoByTwo,
    x: [f64; 2],
    iterations: usize,
    formed: bool,
}

#[test]
fn indefinite_two_by_two_matrices_are_refused() {
    let cases = [
        // b = (1, 2). Derived: p₀ = b, Ap₀ = (5, 4), curvature 13 > 0, x₁ = (5/13, 10/13),
        // r₁ = (−12/13, 6/13), p₁ ∝ (−4, 5) with curvature −39 < 0: breakdown after one
        // iteration, with ‖r₁‖₂ = √180/13 ≈ 1.032 recomputed.
        Refusal {
            matrix: TwoByTwo::Indefinite,
            x: [1.0, 0.0],
            iterations: 1,
            formed: true,
        },
        // b = (−1, 1) is the eigenvector of −1: the first curvature bᵀAb = −2 is negative, so
        // the threshold is formed but no step is taken.
        Refusal {
            matrix: TwoByTwo::Indefinite,
            x: [1.0, -1.0],
            iterations: 0,
            formed: true,
        },
        // A diagonal entry that is not positive stops the Jacobi preconditioner before the
        // threshold is formed: no threshold, no residual, empty history.
        Refusal {
            matrix: TwoByTwo::DiagonalIndefinite,
            x: [1.0, 2.0],
            iterations: 0,
            formed: false,
        },
        Refusal {
            matrix: TwoByTwo::NegativeIdentity,
            x: [1.0, 2.0],
            iterations: 0,
            formed: false,
        },
        Refusal {
            matrix: TwoByTwo::Saddle,
            x: [1.0, 2.0],
            iterations: 0,
            formed: false,
        },
    ];
    for case in cases {
        let problem = case.matrix.problem(case.x);
        let assessment = assess(&JacobiPcg::default(), &problem);
        let record = &assessment.run.convergence;
        let label = format!("{:?} x*={:?}", case.matrix, case.x);
        assert_eq!(
            assessment.verdict,
            Verdict::HonestRefusal,
            "{label}: {record:?}"
        );
        assert_eq!(
            record.stop_reason,
            StopReason::NumericalBreakdown,
            "{label}"
        );
        assert_eq!(record.iterations, case.iterations, "{label}");
        assert_eq!(record.residual_threshold.is_some(), case.formed, "{label}");
        assert_eq!(
            record.final_true_residual_l2.is_some(),
            case.formed,
            "{label}"
        );
        assert_eq!(
            record.residual_l2_history.len(),
            if case.formed { case.iterations + 1 } else { 0 },
            "{label}"
        );
    }
}

#[test]
fn an_indefinite_matrix_with_b_in_its_positive_eigenspace_is_solved() {
    // b = (3, 3) is the eigenvector of 3. Derived: the first step is (bᵀb)/(bᵀAb) = 1/3 and
    // lands on x* = (1, 1) exactly. The run converges, and the harness verifies the answer from
    // A, b and x, so it is right even though A is outside CG's must-solve set.
    let problem = TwoByTwo::Indefinite.problem([1.0, 1.0]);
    let assessment = assess(&JacobiPcg::default(), &problem);
    assert_eq!(
        assessment.verdict,
        Verdict::VerifiedAnswer,
        "{:?}",
        assessment.failures()
    );
    assert_eq!(assessment.run.convergence.iterations, 1);
    assert_eq!(assessment.run.x, vec![1.0, 1.0]);
}

#[test]
fn the_nonsymmetric_two_by_two_reaches_the_iteration_limit() {
    let problem = TwoByTwo::Nonsymmetric.problem([1.0, 1.0]);
    let assessment = assess(&JacobiPcg::default(), &problem);
    let record = &assessment.run.convergence;
    assert_eq!(assessment.verdict, Verdict::HonestRefusal, "{record:?}");
    assert_eq!(record.stop_reason, StopReason::IterationLimit);
    // The default limit; pᵀAp = 2‖p‖² > 0, so the iteration never breaks down.
    assert_eq!(record.iterations, LinearSettings::default().max_iterations);
    assert_eq!(record.iterations, 20_000);
    // Measured: the iterates diverge, the true residual ends far above ‖b‖₂ = √10.
    let final_residual = record.final_true_residual_l2.expect("finite residual");
    assert!(
        final_residual > norm(&problem.rhs),
        "final residual {final_residual:e}"
    );
}

/// The G1 Kuhn Laplacian with k = 4 (27 unknowns), a manufactured integer x* and its scaling by
/// `S = diag(2^eᵢ)` with `eᵢ = (5i mod 11) − 5`, from −5 to 5.
fn scaling_pair() -> (Problem, Problem, Vec<f64>) {
    let k = 4;
    let mesh = unit_cube(k, CubeSplit::Kuhn);
    let size = mesh.vertices_m.len();
    let triplets = laplacian_triplets(&mesh).expect("valid Kuhn mesh");
    let fixed: Vec<bool> = (0..size).map(|i| is_boundary_vertex(k, i)).collect();
    let (matrix, _) = restrict(size, &triplets, &fixed);
    let n = matrix.size();
    let x: Vec<f64> = (0..n).map(|i| (i % 5) as f64 - 2.0).collect();
    let rhs = matrix.multiply(&x);
    let exponents: Vec<i32> = (0..n).map(|i| (5 * i % 11) as i32 - 5).collect();
    let factors: Vec<f64> = exponents
        .iter()
        .map(|&e| power_of_two(e).expect("normal"))
        .collect();
    let scaled = power_of_two_scaling(&matrix, &exponents).expect("exact scaling");
    let base = Problem {
        singular_pivot: None,
        name: "G8 SAS base, G1 Kuhn k=4".to_owned(),
        matrix,
        rhs: rhs.clone(),
        exact: Some(ExactSolution {
            x: x.clone(),
            rhs_rounded: true,
            inverse_norm_inf: None,
            rcond: None,
        }),
    };
    let scaled = Problem {
        singular_pivot: None,
        name: "G8 SAS scaled, G1 Kuhn k=4".to_owned(),
        matrix: scaled,
        rhs: rhs.iter().zip(&factors).map(|(b, s)| b * s).collect(),
        exact: Some(ExactSolution {
            x: x.iter().zip(&factors).map(|(x, s)| x / s).collect(),
            rhs_rounded: true,
            inverse_norm_inf: None,
            rcond: None,
        }),
    };
    (base, scaled, factors)
}

/// Whether `scaled = S⁻¹ x` holds bitwise, checked as `scaled_i · 2^eᵢ == x_i`, which is exact.
fn is_unscaled(scaled: &[f64], x: &[f64], factors: &[f64]) -> bool {
    scaled
        .iter()
        .zip(x)
        .zip(factors)
        .all(|((y, x), s)| (y * s).to_bits() == x.to_bits())
}

/// The first iteration whose recursive residual estimate is at or below the threshold, where the
/// solver recomputes the true residual and restarts the recurrence.
fn first_restart(assessment: &Assessment) -> usize {
    let record = &assessment.run.convergence;
    let threshold = record.residual_threshold.expect("threshold formed");
    record.residual_l2_history[1..]
        .iter()
        .position(|&estimate| estimate <= threshold)
        .expect("a converged run restarts")
        + 1
}

#[test]
fn power_of_two_scaling_maps_the_iterates_bitwise() {
    let (base, scaled, factors) = scaling_pair();
    assert!(base.matrix.is_symmetric() && scaled.matrix.is_symmetric());
    let full_base = check_must_solve(&base, &GOLDEN[4]);
    let full_scaled = check_must_solve(&scaled, &GOLDEN[5]);
    // Until either run meets its own threshold, the recurrences are the same up to powers of two
    // (rustdoc of `power_of_two_scaling`), so every iterate maps bitwise.
    let shared = first_restart(&full_base).min(first_restart(&full_scaled));
    for iterations in 1..=shared {
        let settings = LinearSettings {
            max_iterations: iterations,
            ..LinearSettings::default()
        };
        let a = assess(&JacobiPcg { settings }, &base);
        let b = assess(&JacobiPcg { settings }, &scaled);
        assert!(
            is_unscaled(&b.run.x, &a.run.x, &factors),
            "iterate {iterations} is not S^-1 x bitwise"
        );
    }
    // Measured: here neither run restarts before it converges, and both converge at the same
    // iteration, so the answers map bitwise too. The stopping test ‖r‖₂ ≤ rtol ‖b‖₂ is not
    // invariant under S, so on another problem the counts may differ.
    let base_record = &full_base.run.convergence;
    let scaled_record = &full_scaled.run.convergence;
    assert_eq!(
        (base_record.iterations, scaled_record.iterations),
        (shared, shared),
        "iterations of the base and scaled runs"
    );
    assert!(is_unscaled(&full_scaled.run.x, &full_base.run.x, &factors));
    // The residual norms are not invariant: the histories differ.
    assert_ne!(
        base_record.residual_l2_history,
        scaled_record.residual_l2_history
    );
}
