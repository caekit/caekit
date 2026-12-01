//! G2: the Kronecker Laplacians of `T = tridiag(−1, 2, −1)` and the shifted indefinite `T − σ I`
//! (docs/conformance.md, sections 2a and 3).
//!
//! Run with `cargo test -p caekit-conformance --test kronecker`; the local tier with
//! `cargo test --release -p caekit-conformance --test kronecker -- --ignored`.

use caekit_conformance::criteria::{
    Criterion, DiagonalBlock, Inertia, LdltFactors, THRESH, inertia, reconstruction_ratio,
};
use caekit_conformance::digest::RunDigest;
use caekit_conformance::generate::kronecker::{
    Dimension, EIGENVALUE_ERROR, eigenvalues, integer_field, inverse_norm_inf, laplacian,
    manufactured, scaled_inverse_entry, shifted, structural_entries, tridiagonal_eigenvalue,
    unknowns,
};
use caekit_conformance::harness::{Assessment, JacobiPcg, Problem, Verdict, assess};
use caekit_conformance::matrix::SparseMatrix;
use caekit_numerics::StopReason;

const DIMENSIONS: [Dimension; 3] = [Dimension::One, Dimension::Two, Dimension::Three];

/// Error allowed for `std` `cos` and `sin` in the trigonometric references of this file: 8 ε
/// absolute on a value of magnitude at most 1.
///
/// `std` documents their precision as unspecified. glibc and wasi-libc stay within one unit in
/// the last place on these arguments, so 8 ε leaves margin; a platform whose sine is worse than
/// that fails these tests loudly instead of passing silently. These references never enter a
/// golden digest.
const TRIG_ERROR: f64 = 8.0 * f64::EPSILON;

fn exact_cos_eigenvalue(k: usize, j: usize) -> f64 {
    2.0 - 2.0 * (j as f64 * std::f64::consts::PI / (k + 1) as f64).cos()
}

// The pattern: the stored entries equal the derived counts 3k − 2, 5k² − 4k and 7k³ − 6k², the
// matrix is symmetric with 2d on the diagonal and −1 off it, and only boundary rows have a
// nonzero row sum.
#[test]
fn pattern_matches_the_derived_counts() {
    for dimension in DIMENSIONS {
        let d = dimension.axes() as usize;
        for k in 0..=7 {
            let a = laplacian(dimension, k).expect("small k does not overflow");
            let n = unknowns(dimension, k).expect("small k does not overflow");
            // The closed forms of docs/conformance.md section 2a, written independently of the
            // generator's k^d + 2d k^(d−1) (k − 1).
            let closed_form = match (dimension, k) {
                (_, 0) => 0,
                (Dimension::One, k) => 3 * k - 2,
                (Dimension::Two, k) => 5 * k * k - 4 * k,
                (Dimension::Three, k) => 7 * k * k * k - 6 * k * k,
            };
            assert_eq!(a.size(), n, "{d}D k={k}: size");
            assert_eq!(
                a.structural_entries(),
                closed_form,
                "{d}D k={k}: stored entries"
            );
            assert_eq!(structural_entries(dimension, k), Some(closed_form));
            assert_eq!(a.zero_entries(), 0, "{d}D k={k}: no stored zero");
            assert!(a.is_symmetric(), "{d}D k={k}: symmetric");
            for (row, column, value) in a.entries() {
                let expected = if row == column { 2.0 * d as f64 } else { -1.0 };
                assert_eq!(value, expected, "{d}D k={k}: entry ({row}, {column})");
            }
            // A row sum is the number of missing grid neighbours, zero for interior unknowns.
            let sums = a.multiply(&vec![1.0; n]);
            let interior = sums.iter().filter(|&&sum| sum == 0.0).count();
            assert_eq!(
                interior,
                k.saturating_sub(2).pow(d as u32),
                "{d}D k={k}: rows with zero sum are the interior ones"
            );
        }
    }
}

// The explicit inverse (k+1) T⁻¹ = [min(i,j) (k+1−max(i,j))] is checked by an exact integer
// product, and its largest row sum gives ‖T⁻¹‖∞ exactly.
#[test]
fn explicit_inverse_of_t_is_exact() {
    for k in 1..=24 {
        let t = laplacian(Dimension::One, k).expect("small k");
        let mut largest_row_sum = 0.0_f64;
        for j in 1..=k {
            let column: Vec<f64> = (1..=k)
                .map(|i| scaled_inverse_entry(k, i, j).expect("i, j in 1..=k") as f64)
                .collect();
            // Integer entries below (k+1)²/4 and integer products: every operation is exact.
            let product = t.multiply(&column);
            for (i, value) in product.iter().enumerate() {
                let expected = if i + 1 == j { (k + 1) as f64 } else { 0.0 };
                assert_eq!(*value, expected, "k={k}: (T (k+1) T^-1)[{i}][{}]", j - 1);
            }
        }
        for i in 1..=k {
            let sum: usize = (1..=k)
                .map(|j| scaled_inverse_entry(k, i, j).expect("i, j in 1..=k"))
                .sum();
            largest_row_sum = largest_row_sum.max(sum as f64 / (k + 1) as f64);
        }
        assert_eq!(
            largest_row_sum,
            inverse_norm_inf(k),
            "k={k}: ||T^-1||_inf from the explicit inverse"
        );
    }
    assert_eq!(scaled_inverse_entry(4, 0, 1), None);
    assert_eq!(scaled_inverse_entry(4, 1, 5), None);
}

// The M-matrix bound ‖A⁻¹‖∞ ≤ ‖T⁻¹‖∞ in two and three dimensions rests on A w ≥ 1 for
// w = v ⊗ 1 (⊗ 1), vᵢ = i (k+1−i) / 2 (rustdoc of `inverse_norm_inf`). Check that inequality
// exactly: every value is an integer or half an integer.
#[test]
fn m_matrix_bound_of_the_inverse_holds() {
    for dimension in [Dimension::Two, Dimension::Three] {
        let d = dimension.axes();
        for k in 1..=8 {
            let a = laplacian(dimension, k).expect("small k");
            let stride = k.pow(d - 1);
            let w: Vec<f64> = (0..a.size())
                .map(|index| {
                    let i = index / stride + 1;
                    (i * (k + 1 - i)) as f64 / 2.0
                })
                .collect();
            let product = a.multiply(&w);
            let smallest = product.iter().copied().fold(f64::INFINITY, f64::min);
            assert!(smallest >= 1.0, "{d}D k={k}: min (A w) = {smallest}");
            let largest = w.iter().copied().fold(0.0, f64::max);
            assert_eq!(largest, inverse_norm_inf(k), "{d}D k={k}: ||w||_inf");
        }
    }
}

// The pure-arithmetic eigenvalues agree with 2 − 2 cos(jπ/(k+1)) within EIGENVALUE_ERROR plus
// the cosine's own error, which is 2 TRIG_ERROR after the factor 2.
#[test]
fn eigenvalues_agree_with_the_cosine_formula() {
    for k in 1..=64 {
        for j in 1..=k {
            let value = tridiagonal_eigenvalue(k, j).expect("j in 1..=k");
            let difference = (value - exact_cos_eigenvalue(k, j)).abs();
            assert!(
                difference <= EIGENVALUE_ERROR + 2.0 * TRIG_ERROR,
                "k={k} j={j}: |lambda - (2 - 2cos)| = {difference:e}"
            );
        }
        assert_eq!(tridiagonal_eigenvalue(k, 0), None);
        assert_eq!(tridiagonal_eigenvalue(k, k + 1), None);
    }
}

// Reports the largest |λ̂ − (2 − 2 cos)| over k ≤ 64 in units of ε, the figure that
// docs/conformance.md quotes. It depends on the platform's `cos`, so it is printed, not gated.
#[test]
#[ignore = "report: run with -- --ignored --nocapture"]
fn report_eigenvalue_error() {
    let largest = (1..=64)
        .flat_map(|k| (1..=k).map(move |j| (k, j)))
        .map(|(k, j)| {
            let value = tridiagonal_eigenvalue(k, j).expect("j in 1..=k");
            (value - exact_cos_eigenvalue(k, j)).abs()
        })
        .fold(0.0, f64::max);
    println!(
        "largest |lambda - (2 - 2cos)| over k <= 64: {} eps",
        largest / f64::EPSILON
    );
}

// The eigenvalue list is the whole spectrum: each tensor sine vector is an eigenvector of A
// with the listed eigenvalue, and the list reproduces trace(A) = Σλ and ‖A‖_F² = Σλ².
#[test]
fn eigenvalues_are_the_whole_spectrum() {
    for dimension in DIMENSIONS {
        let d = dimension.axes();
        for k in [1, 2, 3, 5, 8] {
            let a = laplacian(dimension, k).expect("small k");
            let n = a.size();
            let a_norm = a.norm_inf();
            let values = eigenvalues(dimension, k).expect("small k");
            assert_eq!(values.len(), n);
            assert!(
                values.windows(2).all(|pair| pair[0] <= pair[1]),
                "ascending"
            );

            // Eigenpairs (j_1, .., j_d): v = ⊗ sin(i j π/(k+1)), λ = Σ λ_j.
            let stride = |axis: u32| k.pow(d - 1 - axis);
            let mut listed = Vec::with_capacity(n);
            for label in 0..n {
                let js: Vec<usize> = (0..d).map(|axis| label / stride(axis) % k + 1).collect();
                let lambda: f64 = js
                    .iter()
                    .map(|&j| tridiagonal_eigenvalue(k, j).expect("j in 1..=k"))
                    .sum();
                listed.push(lambda);
                let v: Vec<f64> = (0..n)
                    .map(|index| {
                        (0..d)
                            .map(|axis| {
                                let i = index / stride(axis) % k + 1;
                                let angle = (i * js[axis as usize]) as f64 * std::f64::consts::PI
                                    / (k + 1) as f64;
                                angle.sin()
                            })
                            .product::<f64>()
                    })
                    .collect();
                let av = a.multiply(&v);
                let rounding = a.residual_rounding_bounds(&v, &vec![0.0; n]);
                for i in 0..n {
                    let defect = (av[i] - lambda * v[i]).abs();
                    // |A(v̂ − v)| + λ|v̂ − v| with |v̂ − v| ≤ d TRIG_ERROR (a product of d sines),
                    // the eigenvalue error d EIGENVALUE_ERROR, the rounding of A v̂, and the two
                    // roundings of λ v̂ and of the difference.
                    let allowed = (a_norm + lambda) * f64::from(d) * TRIG_ERROR
                        + f64::from(d) * EIGENVALUE_ERROR
                        + rounding[i]
                        + 2.0 * f64::EPSILON * (lambda + av[i].abs());
                    assert!(
                        defect <= allowed,
                        "{d}D k={k} label {label}: |A v - lambda v|_{i} = {defect:e} > {allowed:e}"
                    );
                }
            }
            listed.sort_by(f64::total_cmp);
            assert_eq!(
                listed, values,
                "{d}D k={k}: the list is the eigenpair values"
            );

            // trace(A) = 2d n and ‖A‖_F² are exact integers. Each listed value is within
            // d EIGENVALUE_ERROR + 2 rounding steps of the truth, and the sums add n roundings.
            let trace: f64 = values.iter().sum();
            let frobenius: f64 = a.entries().map(|(_, _, value)| value * value).sum();
            let squares: f64 = values.iter().map(|value| value * value).sum();
            let largest = 4.0 * f64::from(d);
            let per_value = f64::from(d) * EIGENVALUE_ERROR + 2.0 * f64::EPSILON * largest;
            let n_f = n as f64;
            let trace_allowance = n_f * per_value + n_f * f64::EPSILON * trace;
            let squares_allowance = n_f * 2.0 * largest * per_value + n_f * f64::EPSILON * squares;
            assert!(
                (trace - 2.0 * f64::from(d) * n_f).abs() <= trace_allowance,
                "{d}D k={k}: sum of eigenvalues {trace} vs trace {}",
                2.0 * f64::from(d) * n_f
            );
            assert!(
                (squares - frobenius).abs() <= squares_allowance,
                "{d}D k={k}: sum of squared eigenvalues {squares} vs ||A||_F^2 {frobenius}"
            );
        }
    }
}

/// `L D Lᵀ` of a symmetric tridiagonal matrix without pivoting: the Sturm sequence of pivots
/// `d₁ = a₁`, `dᵢ = aᵢ − bᵢ₋₁² / dᵢ₋₁`, with `L(i+1, i) = bᵢ / dᵢ`.
///
/// By Sylvester's law of inertia the number of negative pivots is the number of negative
/// eigenvalues (the Sturm count). Returns `None` at an exactly zero pivot before the last.
fn tridiagonal_ldlt(a: &SparseMatrix) -> Option<LdltFactors> {
    let n = a.size();
    let mut pivots = Vec::with_capacity(n);
    let mut lower = Vec::new();
    for i in 0..n {
        let mut pivot = a.get(i, i);
        if i > 0 {
            let coupling = a.get(i, i - 1);
            let previous: f64 = pivots[i - 1];
            let multiplier = coupling / previous;
            lower.push((i, i - 1, multiplier));
            pivot -= multiplier * coupling;
        }
        if pivot == 0.0 && i + 1 < n {
            return None;
        }
        pivots.push(pivot);
    }
    Some(LdltFactors {
        permutation: (0..n).collect(),
        lower: SparseMatrix::from_triplets(n, lower).expect("subdiagonal lies inside"),
        blocks: pivots.into_iter().map(DiagonalBlock::One).collect(),
    })
}

/// The cases of the shifted indefinite problem: `(k, below, CG iterations at the breakdown)`.
///
/// The iteration counts are measured: Jacobi-PCG meets a direction of nonpositive curvature
/// `pᵀ A p ≤ 0` and stops with `NumericalBreakdown`. CG on a symmetric indefinite matrix may
/// break down or converge depending on b; here it always breaks down, and it may change only with
/// a stated reason.
const SHIFTED: [(usize, usize, usize); 5] =
    [(8, 1, 4), (16, 1, 13), (16, 4, 3), (16, 7, 1), (32, 5, 9)];

// C6 on T − σI: the analytic count #{λⱼ < σ} from the cosine formula, and the Sturm count of an
// LDLᵀ without pivoting, both equal `below`; C4 holds for that factorization; σ lies midway.
#[test]
fn shifted_inertia_matches_the_sturm_count() {
    for (k, below, _) in SHIFTED {
        let case = shifted(k, below).expect("1 <= below < k");
        let a = &case.problem.matrix;
        let sigma = case.shift;

        let cosine: Vec<f64> = (1..=k).map(|j| exact_cos_eigenvalue(k, j)).collect();
        let midpoint = 0.5 * (cosine[below - 1] + cosine[below]);
        assert!(
            (sigma - midpoint).abs() <= EIGENVALUE_ERROR + 2.0 * TRIG_ERROR,
            "k={k} below={below}: sigma {sigma} vs cosine midpoint {midpoint}"
        );
        let analytic = cosine.iter().filter(|&&lambda| lambda < sigma).count();
        assert_eq!(analytic, below, "k={k}: #{{lambda_j < sigma}}");
        // The count is robust: σ is at least the half gap, less the reference errors, from
        // every eigenvalue.
        let distance = cosine
            .iter()
            .map(|lambda| (lambda - sigma).abs())
            .fold(f64::INFINITY, f64::min);
        assert!(
            distance >= case.half_gap - (EIGENVALUE_ERROR + 2.0 * TRIG_ERROR),
            "k={k} below={below}: distance {distance} vs half gap {}",
            case.half_gap
        );

        let factors = tridiagonal_ldlt(a).expect("no zero pivot before the last");
        assert_eq!(
            inertia(&factors.blocks).expect("finite pivots"),
            Inertia {
                positive: k - below,
                negative: below,
                zero: 0,
            },
            "k={k} below={below}: inertia of D"
        );
        let ratio = reconstruction_ratio(a, &factors).expect("well-formed factors");
        assert!(
            ratio < THRESH,
            "k={k} below={below}: C4 reconstruction ratio {ratio}"
        );
    }
    assert!(shifted(8, 0).is_none());
    assert!(shifted(8, 8).is_none());
}

/// The solution of `a y = rhs` for a tridiagonal `a` by Gaussian elimination without pivoting.
/// Its accuracy is not assumed: the caller checks the residual.
fn tridiagonal_solve(a: &SparseMatrix, rhs: &[f64]) -> Vec<f64> {
    let n = a.size();
    let mut pivots = Vec::with_capacity(n);
    let mut y = Vec::with_capacity(n);
    for i in 0..n {
        let (mut pivot, mut value) = (a.get(i, i), rhs[i]);
        if i > 0 {
            let multiplier = a.get(i, i - 1) / pivots[i - 1];
            pivot -= multiplier * a.get(i - 1, i);
            value -= multiplier * y[i - 1];
        }
        pivots.push(pivot);
        y.push(value);
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let coupled = if i + 1 < n {
            a.get(i, i + 1) * x[i + 1]
        } else {
            0.0
        };
        x[i] = (y[i] - coupled) / pivots[i];
    }
    x
}

// `Shifted::inverse_norm_bound` turns the manufactured solution into a forward error check, so it
// must bound ‖(T − σI)⁻¹‖∞ from above. Y, solved column by column, has the residual R = A Y − I,
// so Y = A⁻¹ (I + R) and ‖A⁻¹‖∞ ≥ ‖Y‖∞ / (1 + ‖R‖∞), a rigorous lower bound once ‖R‖∞ includes
// the rounding of each residual (`residual_rounding_bounds`) and the sums of the row norms their
// own rounding (k ε relative). Measured: the bound exceeds this lower bound by a factor between
// 1.94 (k = 8) and 3.16 (k = 32) over the cases of SHIFTED (‖R‖∞ ≤ 2.4e-13), so an
// understatement by more than about two times fails here.
#[test]
fn the_shifted_inverse_norm_bound_lies_above_the_inverse() {
    for (k, below, _) in SHIFTED {
        let case = shifted(k, below).expect("1 <= below < k");
        let a = &case.problem.matrix;
        let mut inverse_rows = vec![0.0_f64; k];
        let mut residual_rows = vec![0.0_f64; k];
        for j in 0..k {
            let mut unit = vec![0.0; k];
            unit[j] = 1.0;
            let column = tridiagonal_solve(a, &unit);
            let residual = a.residual(&column, &unit);
            let rounding = a.residual_rounding_bounds(&column, &unit);
            for i in 0..k {
                inverse_rows[i] += column[i].abs();
                residual_rows[i] += residual[i].abs() + rounding[i];
            }
        }
        let sums = 1.0 + k as f64 * f64::EPSILON;
        let y_norm = inverse_rows.iter().copied().fold(0.0, f64::max) / sums;
        let r_norm = residual_rows.iter().copied().fold(0.0, f64::max) * sums;
        let lower = y_norm / (1.0 + r_norm) / sums;
        let bound = case.inverse_norm_bound();
        assert!(
            bound >= lower,
            "k={k} below={below}: bound {bound:e} below ||A^-1||_inf >= {lower:e}"
        );
        assert_eq!(
            case.problem.exact.as_ref().and_then(|e| e.inverse_norm_inf),
            Some(bound),
            "the problem carries the bound"
        );
    }
}

// C5 for a direct solver uses the RCOND of the 1D problem, `1 / (‖T‖∞ ‖T⁻¹‖∞)`, which the
// rustdoc of `manufactured` says is a quotient of exact values rounded once. ‖T‖∞ is 2, 3 and 4
// for k = 1, 2 and k ≥ 3 (one row of 2 − 1 − 1 inside, fewer at the ends), and
// ‖T⁻¹‖∞ = ⌊(k+1)/2⌋ ⌈(k+1)/2⌉ / 2 is verified above by the explicit inverse for k ≤ 24. With
// RCOND = m 2^e, `|RCOND − 2/D| ≤ u · 2/D` for D = ‖T‖∞ ⌊(k+1)/2⌋ ⌈(k+1)/2⌉ is
// `|m D − 2^(1−e)| ≤ 2^(−52−e)`, decided here in integers.
#[test]
fn the_one_dimensional_rcond_is_the_exact_quotient_rounded_once() {
    for k in 1..=24_usize {
        let problem = manufactured(Dimension::One, k).expect("small k");
        let exact = problem.exact.as_ref().expect("x*");
        assert_eq!(exact.inverse_norm_inf, Some(inverse_norm_inf(k)), "k={k}");
        let norm: i128 = match k {
            1 => 2,
            2 => 3,
            _ => 4,
        };
        assert_eq!(problem.matrix.norm_inf(), norm as f64, "k={k}: ||T||_inf");
        let half = (k as i128 + 1) / 2;
        let denominator = norm * half * (k as i128 + 1 - half);
        let rcond = exact.rcond.expect("1D gives RCOND");
        let bits = rcond.to_bits();
        let exponent = ((bits >> 52) & 0x7ff) as i32 - 1075;
        let mantissa = i128::from((bits & ((1 << 52) - 1)) | (1 << 52));
        // RCOND ≤ 1, so e ≤ −52 and every power below is a nonnegative integer.
        assert!(
            rcond > 0.0 && rcond <= 1.0 && exponent <= -52,
            "k={k}: {rcond}"
        );
        let target = 1_i128 << (1 - exponent);
        let allowance = 1_i128 << (-52 - exponent);
        assert!(
            (mantissa * denominator - target).abs() <= allowance,
            "k={k}: RCOND {rcond:e} is not 2/{denominator} rounded once"
        );
    }
    for dimension in [Dimension::Two, Dimension::Three] {
        let problem = manufactured(dimension, 4).expect("small k");
        assert_eq!(problem.exact.as_ref().and_then(|e| e.rcond), None);
    }
}

// Section 3: CG on the shifted indefinite matrix. It refuses honestly with a numerical breakdown
// at the measured iteration, with a finite threshold, and the refusal is deterministic.
#[test]
fn cg_refuses_the_shifted_indefinite_problem() {
    for (k, below, iterations) in SHIFTED {
        let case = shifted(k, below).expect("1 <= below < k");
        let first = assess(&JacobiPcg::default(), &case.problem);
        let record = &first.run.convergence;
        assert_ne!(first.verdict, Verdict::Wrong, "{}", case.problem.name);
        assert_eq!(
            first.verdict,
            Verdict::HonestRefusal,
            "{}: stop reason {:?}",
            case.problem.name,
            record.stop_reason
        );
        assert_eq!(record.stop_reason, StopReason::NumericalBreakdown);
        assert_eq!(
            record.iterations, iterations,
            "{}: breakdown iteration",
            case.problem.name
        );
        assert!(record.residual_threshold.is_some_and(f64::is_finite));
        let second = assess(&JacobiPcg::default(), &case.problem);
        assert_eq!(
            first.digest, second.digest,
            "{}: two runs differ",
            case.problem.name
        );
    }
}

/// The measured iteration count and the golden C11 digests of one must-solve run.
struct Golden {
    dimension: Dimension,
    k: usize,
    /// Iterations of the conjugate gradient, measured.
    iterations: usize,
    /// [`problem_digest`] of the generated matrix and right-hand side.
    problem: &'static str,
    /// [`solution_digest`] of the returned solution.
    solution: &'static str,
    /// `Assessment::digest`: the solution and the whole convergence record.
    run: &'static str,
}

/// Golden values of the must-solve runs, computed natively (x86_64 Linux, glibc 2.39,
/// rustc 1.97.0, debug and release alike).
///
/// The problems are generated from integers with `+`, `−` and `×` only and are exact, so the
/// problem and solution digests must be bitwise equal on every platform; they are confirmed under
/// WASI (wasm32-wasip1, debug, Node.js 22). The run digest also covers the residual norms of the
/// convergence record, which `caekit_numerics::norm` forms with correctly rounded operations
/// only, so it must be bitwise equal there too ([`run_digests_match_the_golden_values`]). A value
/// may change only with
/// a stated reason, such as a deliberate change of the solver's arithmetic or of the generator;
/// the iteration count changes with it.
const GOLDEN: [Golden; 4] = [
    Golden {
        dimension: Dimension::One,
        k: 8,
        iterations: 8,
        problem: "e6eae3a69510c744efeb389ee9f87370031a97623595a5362759dec43d31a5b2",
        solution: "2b4c27473e36faa3994b29832415b15fb79119d5a3c6bff1a1ae3fbccd5c4f90",
        run: "bedbfe85cd4f917649daf0db8ec92ece899042f2aad757e3820e3172f9b2d886",
    },
    Golden {
        dimension: Dimension::One,
        k: 32,
        iterations: 21,
        problem: "31780aaeababe78b074dabb3d6f73b61cbd93974a6526a9058548d01f1b3cb32",
        solution: "6efe2609f95da190298495314085050496f4da16b1ff2a26526d750a631e1c9f",
        run: "bf7dc7007fcd78ff9b27928560b501825935aad5f1a6476abe153abd22d9f677",
    },
    Golden {
        dimension: Dimension::Two,
        k: 16,
        iterations: 55,
        problem: "7e5df837abe8139eb24fc0d6b057d783efe95c1b8a5e545e2a96118964371871",
        solution: "2d977a3bf33f01b8e23704bd2e4b6b1198d8cd7f964ee73ace1accb76844efa9",
        run: "639a803f1d2976075e76b7ade82d2620e59c6175ef0ebe586412b9145eba2f3f",
    },
    Golden {
        dimension: Dimension::Three,
        k: 8,
        iterations: 37,
        problem: "bcb2e32d2192c80c3b58fab5c8191065c271c39668afac2870b1efb467a89e3b",
        solution: "0a8d942259c54eb874df649055f1a8c3cd11a65d8d0814593aa811b60e702741",
        run: "5f37d656fa56e38a1ead971f3ec89b0938c830cec321de8707879481f9532131",
    },
];

/// SHA-256 of the size, the pattern and the value bits of the matrix and of the right-hand side.
fn problem_digest(problem: &Problem) -> String {
    let mut digest = RunDigest::new("caekit-conformance/spectral/problem/v1");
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
    let mut digest = RunDigest::new("caekit-conformance/spectral/solution/v1");
    digest.values(x);
    digest.finish()
}

fn assert_verified(assessment: &Assessment, problem: &Problem) {
    assert_eq!(
        assessment.verdict,
        Verdict::VerifiedAnswer,
        "{}: stop reason {:?}, failed checks {:?}",
        problem.name,
        assessment.run.convergence.stop_reason,
        assessment.failures()
    );
    assert!(
        assessment
            .checks
            .iter()
            .any(|check| check.criterion == Criterion::ForwardErrorBound && check.holds),
        "{}: the forward error bound was checked",
        problem.name
    );
}

// Section 3: the SPD Kronecker Laplacians must solve. The harness recomputes C2, C12 and the
// forward error bound with the exact ‖T⁻¹‖∞ (1D) or the M-matrix bound (2D, 3D); the iteration
// counts are measured; two runs give the same digest; the golden problem and solution digests
// hold on every platform (C11).
#[test]
fn spd_problems_are_verified_and_reproducible() {
    for golden in &GOLDEN {
        let problem = manufactured(golden.dimension, golden.k).expect("small k");
        let first = assess(&JacobiPcg::default(), &problem);
        assert_verified(&first, &problem);
        assert_eq!(
            first.run.convergence.iterations, golden.iterations,
            "{}: iterations",
            problem.name
        );
        let second = assess(&JacobiPcg::default(), &problem);
        assert_eq!(
            first.digest, second.digest,
            "{}: two runs differ",
            problem.name
        );
        assert_eq!(
            problem_digest(&problem),
            golden.problem,
            "{}: golden problem digest",
            problem.name
        );
        assert_eq!(
            solution_digest(&first.run.x),
            golden.solution,
            "{}: golden solution digest",
            problem.name
        );
    }
}

// C11 in full: the digest of the solution and the whole convergence record, bitwise equal
// natively and under WASI.
#[test]
fn run_digests_match_the_golden_values() {
    for golden in &GOLDEN {
        let problem = manufactured(golden.dimension, golden.k).expect("small k");
        let assessment = assess(&JacobiPcg::default(), &problem);
        assert_eq!(
            assessment.digest, golden.run,
            "{}: golden C11 run digest",
            problem.name
        );
    }
}

/// The sine coefficients of [`integer_field`] on the `d`-dimensional grid of size k, one per mode
/// `(j_1, …, j_d)`, and for each the largest rounding error a coefficient that is exactly zero
/// can show: `c_j = Σᵢ x*ᵢ Π_axis sin(i_axis j_axis π / (k+1))`, one-based i and j, unknowns
/// ordered with the last axis fastest as in [`laplacian`].
///
/// Each factor `sin(θ)` is off by at most [`TRIG_ERROR`] plus the rounding of its argument,
/// which is formed with three roundings of a value below `π k`, so below `2 π k ε` absolute; a
/// product of d factors of magnitude at most 1 adds `d ε`, and the sum over n terms `n ε`, each
/// times `Σ |x*ᵢ|`.
fn sine_coefficients(dimension: Dimension, k: usize) -> (Vec<f64>, f64) {
    let d = dimension.axes();
    let n = k.pow(d);
    let x = integer_field(n);
    let table: Vec<Vec<f64>> = (1..=k)
        .map(|i| {
            (1..=k)
                .map(|j| ((i * j) as f64 * std::f64::consts::PI / (k + 1) as f64).sin())
                .collect()
        })
        .collect();
    let digit = |index: usize, axis: u32| index / k.pow(d - 1 - axis) % k;
    let coefficients = (0..n)
        .map(|mode| {
            (0..n)
                .map(|node| {
                    (0..d)
                        .map(|axis| table[digit(node, axis)][digit(mode, axis)])
                        .product::<f64>()
                        * x[node]
                })
                .sum::<f64>()
        })
        .collect();
    let per_factor = TRIG_ERROR + 2.0 * std::f64::consts::PI * k as f64 * f64::EPSILON;
    let magnitude: f64 = x.iter().map(|value| value.abs()).sum();
    let zero_limit =
        (f64::from(d) * (per_factor + f64::EPSILON) + n as f64 * f64::EPSILON) * magnitude;
    (coefficients, zero_limit)
}

/// The number of sine modes along which [`integer_field`] has no component.
///
/// A coefficient counts as zero when it is within the rounding limit of [`sine_coefficients`];
/// the function also requires every other coefficient to exceed that limit by a factor of 10⁶,
/// so that the count does not depend on where the line is drawn. Measured for 1D k ≤ 100, 2D
/// k = 16 and 3D k = 8: the nonzero coefficients exceed the limit by at least 5.6e7 (3D k = 8),
/// and the coefficients counted as zero stay below 0.021 times it.
fn missing_sine_modes(dimension: Dimension, k: usize) -> usize {
    let (coefficients, zero_limit) = sine_coefficients(dimension, k);
    let missing = coefficients
        .iter()
        .filter(|c| c.abs() <= zero_limit)
        .count();
    let smallest_nonzero = coefficients
        .iter()
        .map(|c| c.abs())
        .filter(|&c| c > zero_limit)
        .fold(f64::INFINITY, f64::min);
    assert!(
        smallest_nonzero > 1.0e6 * zero_limit,
        "{}D k={k}: coefficient {smallest_nonzero:e} too close to the zero limit {zero_limit:e}",
        dimension.axes()
    );
    missing
}

// The rustdoc of `integer_field` states which modes the manufactured solution leaves out. In one
// dimension x* is antisymmetric about the centre of the grid when 11 divides k (x*ᵢ = −x*ₖ₋₁₋ᵢ),
// so it misses every mode symmetric about the centre, j odd; for k ≡ 10 (mod 11) a scan finds
// another missing set. T has k distinct eigenvalues and its Jacobi preconditioner is the scalar
// I/2, so in exact arithmetic CG from x = 0 needs one iteration per mode that b = T x* holds:
// the golden counts 8 at k = 8 and 21 = 32 − 11 at k = 32 are exactly that.
#[test]
fn the_integer_field_misses_the_stated_sine_modes() {
    for k in 1..=100 {
        let missing = missing_sine_modes(Dimension::One, k);
        let stated = (k >= 11 && k % 11 == 0) || (k >= 21 && k % 11 == 10);
        assert_eq!(missing > 0, stated, "1D k={k}: {missing} modes missing");
        if k % 11 == 0 && k > 0 {
            // Antisymmetry removes the ⌈k/2⌉ modes of odd j, and no other mode is missing.
            assert_eq!(missing, k.div_ceil(2), "1D k={k}");
        }
    }
    assert_eq!(missing_sine_modes(Dimension::One, 21), 5);
    assert_eq!(missing_sine_modes(Dimension::One, 32), 11);
    // The golden must-solve sizes: 1D k = 8, 2D k = 16 and 3D k = 8 excite every mode.
    for golden in &GOLDEN {
        let missing = missing_sine_modes(golden.dimension, golden.k);
        if golden.dimension == Dimension::One {
            assert_eq!(
                golden.iterations,
                golden.k - missing,
                "1D k={}: CG iterations against the excited modes",
                golden.k
            );
        } else {
            assert_eq!(missing, 0, "{}D k={}", golden.dimension.axes(), golden.k);
        }
    }
}

// The local tier: larger grids, built and solved in release in well under a second each; the
// iteration counts are measured.
fn local_tier(dimension: Dimension, k: usize, iterations: usize) {
    let problem = manufactured(dimension, k).expect("k^d fits in usize");
    let assessment = assess(&JacobiPcg::default(), &problem);
    assert_verified(&assessment, &problem);
    assert_eq!(
        assessment.run.convergence.iterations, iterations,
        "{}: iterations",
        problem.name
    );
}

#[test]
#[ignore = "local tier: 16384 unknowns, run with --release -- --ignored"]
fn local_tier_two_dimensions_k128() {
    local_tier(Dimension::Two, 128, 190);
}

#[test]
#[ignore = "local tier: 32768 unknowns, run with --release -- --ignored"]
fn local_tier_three_dimensions_k32() {
    local_tier(Dimension::Three, 32, 83);
}
