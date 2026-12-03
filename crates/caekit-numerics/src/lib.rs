//! Sparse linear methods and convergence reporting.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

#[cfg(feature = "system-capture")]
pub mod capture;
mod direct;
mod lu;
mod ordering;
mod quasidefinite;
mod symbolic;

pub use direct::{
    ACCEPTANCE_THRESHOLD, FactorizationError, LdltFactorization, MAX_REFINEMENT_STEPS,
    RefinedSolution, SPARSE_BACKWARD_ERROR_FACTOR, UNIT_ROUNDOFF,
};
pub use lu::{LU_SINGULARITY_BAND, LU_SINGULARITY_ITERATIONS, LuFactorization, PIVOT_THRESHOLD};
pub use ordering::{InvalidStructure, Permutation, SymmetricPattern, approximate_minimum_degree};
pub use quasidefinite::{
    MAX_REGULARIZED_REFINEMENT_STEPS, SINGULARITY_GROWTH_LIMIT, SINGULARITY_ITERATIONS,
    STATIC_REGULARIZATION, UnknownSign,
};
pub use symbolic::SymbolicFactorization;

/// Stopping settings of the iterative linear solver, read from a model's `linear_solver` object.
///
/// A solve converges when the 2-norm of its residual is at most
/// `max(absolute_residual_tolerance, relative_residual_tolerance * ‖b‖₂)`, where `b` is the
/// right-hand side of the solved system. In JSON all three keys are required when the object is
/// given and unknown keys are rejected. The [`Default`] values are `1e-10`, `0` and `20000`.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LinearSettings {
    /// Dimensionless factor that multiplies the 2-norm of the right-hand side to form the residual
    /// threshold. Must be greater than zero and less than one.
    pub relative_residual_tolerance: f64,
    /// Lower bound of the residual threshold, in the residual unit of the solved equations (for
    /// example W for heat conduction, N for elasticity). Must be nonnegative and finite; zero
    /// leaves the relative tolerance in control.
    pub absolute_residual_tolerance: f64,
    /// Maximum number of solver iterations. Must be positive.
    pub max_iterations: usize,
}

impl Default for LinearSettings {
    fn default() -> Self {
        Self {
            relative_residual_tolerance: 1.0e-10,
            absolute_residual_tolerance: 0.0,
            max_iterations: 20_000,
        }
    }
}

/// The first [`LinearSettings`] field rejected by [`LinearSettings::validate`].
///
/// Displayed as `field: message`.
#[derive(Debug)]
pub struct InvalidLinearSetting {
    /// Name of the rejected field, identical to its JSON key.
    pub field: &'static str,
    /// The requirement the value violates, for example `must be positive`.
    pub message: &'static str,
}

impl std::fmt::Display for InvalidLinearSetting {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}: {}", self.field, self.message)
    }
}

impl std::error::Error for InvalidLinearSetting {}

impl LinearSettings {
    /// Checks the three settings and returns the first violation.
    ///
    /// In order: `relative_residual_tolerance` must lie strictly between zero and one,
    /// `absolute_residual_tolerance` must be nonnegative and finite, and `max_iterations` must be
    /// positive. NaN is rejected for both tolerances.
    pub fn validate(self) -> Result<(), InvalidLinearSetting> {
        if !(0.0 < self.relative_residual_tolerance && self.relative_residual_tolerance < 1.0) {
            return Err(InvalidLinearSetting {
                field: "relative_residual_tolerance",
                message: "must be greater than zero and less than one",
            });
        }
        if !self.absolute_residual_tolerance.is_finite() || self.absolute_residual_tolerance < 0.0 {
            return Err(InvalidLinearSetting {
                field: "absolute_residual_tolerance",
                message: "must be nonnegative and finite",
            });
        }
        if self.max_iterations == 0 {
            return Err(InvalidLinearSetting {
                field: "max_iterations",
                message: "must be positive",
            });
        }
        Ok(())
    }
}

/// Stop reasons for a numerical stage. A failed stage retains its convergence evidence.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum StopReason {
    /// The residual norm evaluated from the returned iterate is at or below the threshold. Written
    /// `converged` in JSON.
    Converged,
    /// The iteration limit was reached with the residual still above the threshold. Written
    /// `iteration_limit` in JSON.
    IterationLimit,
    /// The stage could not proceed or its result could not be accepted: invalid input to the solve,
    /// a non-finite or nonpositive scalar inside the iteration, or a true residual that stagnates
    /// above the threshold at the binary64 rounding scale. Written `numerical_breakdown` in JSON.
    NumericalBreakdown,
}

/// Convergence record of one numerical stage, an entry of the `convergence` list of a run report.
///
/// All residual norms are 2-norms in `residual_unit`.
#[derive(Debug, Serialize, Deserialize)]
pub struct Convergence {
    /// Name of the stage, chosen by the calling solver, for example `solid_heat_conduction`.
    pub stage: String,
    /// Identifier of the method, for example `jacobi_preconditioned_conjugate_gradient` or
    /// `simplicial_ldlt`.
    pub algorithm: String,
    /// Why the stage stopped.
    pub stop_reason: StopReason,
    /// Number of iterations carried out; zero when the initial residual already met the threshold
    /// or the stage broke down before iterating. For a direct solve, the number of refinement
    /// steps after the initial solve.
    pub iterations: usize,
    /// Unit of the residual norms and of the threshold, as text, for example `W`, `N` or `Pa`.
    pub residual_unit: String,
    /// Residual norm that the residual must not exceed for the stage to converge. For an
    /// iterative stage it is the whole test: the larger of the absolute tolerance and the
    /// relative tolerance times the initial residual norm. A direct solve also requires its
    /// pivots, condition estimate and backward errors to pass ([`SparseAssembly::solve_direct`]).
    /// `None` (JSON `null`) when the stage broke down before the threshold was formed.
    pub residual_threshold: Option<f64>,
    /// Residual norm before the first iteration, followed by the norm after each iteration that
    /// produced a finite one. In the conjugate gradient solve the later entries are norms of the
    /// recursively updated residual, which can drift from `b − A x`. For a direct solve, the
    /// norm of `b − A x` after the initial solve and after each refinement step.
    pub residual_l2_history: Vec<f64>,
    /// Residual norm evaluated directly from the returned iterate, `‖b − A x‖₂` for a linear solve.
    /// `None` (JSON `null`) when it was not evaluated or is not finite.
    pub final_true_residual_l2: Option<f64>,
    /// Explanation of a failure when the solver has one to give. The key is omitted from JSON when
    /// absent.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub diagnostic: Option<String>,
    /// For a direct solve that stopped at a pivot of `D` that was not of the sign it requires
    /// (positive for the simplicial solve, the declared sign for the quasidefinite one) or not
    /// finite:
    /// the zero-based row of the solved system that the pivot belongs to, in the numbering of
    /// the system, not of the elimination order. The key is omitted from JSON when absent.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pivot_breakdown_row: Option<usize>,
    /// For a direct solve whose factorization completed: the estimate of the reciprocal
    /// condition number in the 1-norm of the symmetrically equilibrated matrix `S A S`,
    /// dimensionless, with `S = diag(1/√aᵢᵢ)` for the simplicial solve and
    /// `S = diag(1/√maxⱼ|aᵢⱼ|)` for the quasidefinite one. In exact arithmetic the estimate of the norm of the
    /// inverse is a lower bound, so this would be an upper bound of the true value; computed from
    /// rounded factors it can fall on either side near 2⁻⁵³ (docs/conformance.md, section 3c). A
    /// value below 2⁻⁵³ refuses the solve. The key is omitted from JSON when absent.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reciprocal_condition_estimate: Option<f64>,
    /// For a direct solve that produced an answer: the sparse backward error `ω = max(ω₁, ω₂)`
    /// of Arioli, Demmel and Duff (1989) of the returned iterate (the first with the smallest
    /// ω, not always the last of `residual_l2_history`), dimensionless, recomputed from
    /// every stored entry of the matrix. `ω₁ = maxᵢ |b − A x|ᵢ / (|A| |x| + |b|)ᵢ` over the rows
    /// whose denominator exceeds `τᵢ = 1000 n u (‖Aᵢ‖∞ ‖x‖∞ + |bᵢ|)`, the componentwise error of
    /// Oettli and Prager; `ω₂ = maxᵢ |b − A x|ᵢ / ((|A| |x|)ᵢ + ‖Aᵢ‖∞ ‖x‖∞)` over the others. A
    /// denominator that overflows is replaced by `f64::MAX`, so ω is then an upper bound.
    /// A row with a zero residual counts 0. The key is omitted from JSON when absent or not
    /// finite.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub componentwise_backward_error: Option<f64>,
    /// For a regularized quasidefinite direct solve whose factorization completed: the static
    /// regularization δ added to the diagonal of the equilibrated matrix with the sign of each
    /// unknown, dimensionless ([`SparseAssembly::solve_quasidefinite`]). The answer is refined
    /// against the unregularized matrix. The key is omitted from JSON when absent.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub static_regularization: Option<f64>,
    /// For a direct solve that produced an answer: `ω₂` alone, the part of
    /// `componentwise_backward_error` from the rows whose componentwise denominator is below
    /// `τᵢ`, 0 when there is none. A positive value means that the backward perturbation of
    /// those rows also changes entries that are zero in `A`. The key is omitted from JSON when
    /// absent or not finite.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub backward_error_omega2: Option<f64>,
    /// For an LU solve that stopped at a column without a nonzero pivot candidate: the
    /// zero-based column of the solved system, in its numbering. In the natural column order it
    /// is the first column that is linearly dependent on the columns before it. The key is
    /// omitted from JSON when absent.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pivot_breakdown_column: Option<usize>,
    /// For an LU solve whose factorization completed: the reciprocal pivot growth of LAPACK
    /// DGESVX, `minⱼ maxᵢ|(P Â Q)ᵢⱼ| / maxᵢ|Uᵢⱼ|` on the equilibrated matrix, dimensionless; below
    /// 1 when elimination grew the entries. Report-only: it explains an inaccurate factor and
    /// does not decide convergence. The key is omitted from JSON when absent.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reciprocal_pivot_growth: Option<f64>,
}

impl Convergence {
    /// A record of a stage that has not yet run: [`StopReason::NumericalBreakdown`], zero
    /// iterations, no threshold, no residuals and no optional field. A solver fills it in as it
    /// proceeds, so a stage that stops early keeps the evidence gathered up to that point.
    pub fn new(stage: &str, algorithm: &str, residual_unit: &str) -> Self {
        Self {
            stage: stage.to_owned(),
            algorithm: algorithm.to_owned(),
            stop_reason: StopReason::NumericalBreakdown,
            iterations: 0,
            residual_unit: residual_unit.to_owned(),
            residual_threshold: None,
            residual_l2_history: Vec::new(),
            final_true_residual_l2: None,
            diagnostic: None,
            pivot_breakdown_row: None,
            reciprocal_condition_estimate: None,
            componentwise_backward_error: None,
            static_regularization: None,
            backward_error_omega2: None,
            pivot_breakdown_column: None,
            reciprocal_pivot_growth: None,
        }
    }
}

/// Sparse triplet accumulation with deterministic row and column ordering.
///
/// The assembly stores the structural pattern: every position passed to
/// [`SparseAssembly::add`] stays stored, even when its accumulated value is exactly 0.0 (for
/// example the face- and body-diagonal couplings of a linear tetrahedral Laplacian on a Kuhn
/// mesh). The pattern therefore depends only on the sequence of `add` calls, not on values or
/// cancellation. The conjugate gradient solve skips stored entries equal to 0.0 when it multiplies,
/// which leaves the product with any finite vector unchanged, because `0.0 * x` is a zero for
/// every finite `x`.
pub struct SparseAssembly {
    pub(crate) rows: Vec<BTreeMap<usize, f64>>,
    invalid: bool,
}

impl SparseAssembly {
    /// Creates a square matrix of `size` rows and columns with no entries.
    pub fn new(size: usize) -> Self {
        Self {
            rows: vec![BTreeMap::new(); size],
            invalid: false,
        }
    }

    /// Adds `entry` to the coefficient at zero-based `row` and `column`; repeated calls for the
    /// same position accumulate.
    ///
    /// An index outside the matrix does not panic. It marks the assembly invalid, and
    /// [`SparseAssembly::solve`] then reports a numerical breakdown.
    pub fn add(&mut self, row: usize, column: usize, entry: f64) {
        if row >= self.rows.len() || column >= self.rows.len() {
            self.invalid = true;
            return;
        }
        *self.rows[row].entry(column).or_default() += entry;
    }

    /// The symmetrized structural pattern of the assembled positions: every position passed to
    /// [`SparseAssembly::add`] with an index in range, including those whose value accumulated
    /// to exactly 0.0.
    ///
    /// # Errors
    ///
    /// [`InvalidStructure::InvalidAssembly`] when an earlier `add` named an index out of range.
    pub fn pattern(&self) -> Result<SymmetricPattern, InvalidStructure> {
        if self.invalid {
            return Err(InvalidStructure::InvalidAssembly);
        }
        SymmetricPattern::from_positions(
            self.rows.len(),
            self.rows
                .iter()
                .enumerate()
                .flat_map(|(row, entries)| entries.keys().map(move |&column| (row, column))),
        )
    }

    /// Invalid indices, dimensions or settings produce a numerical breakdown at iteration zero.
    pub fn solve(
        self,
        rhs: &[f64],
        settings: LinearSettings,
        stage: &str,
        residual_unit: &str,
    ) -> (Vec<f64>, Convergence) {
        let stats = Convergence::new(
            stage,
            "jacobi_preconditioned_conjugate_gradient",
            residual_unit,
        );
        if self.invalid || rhs.len() != self.rows.len() || settings.validate().is_err() {
            return (vec![0.0; self.rows.len()], stats);
        }
        // Cloned before `from_rows` consumes the rows, only while a capture is active.
        #[cfg(feature = "system-capture")]
        let captured = capture::is_active().then(|| self.rows.clone());
        let (x, stats) = pcg(&CsrMatrix::from_rows(self.rows), rhs, settings, stats);
        #[cfg(feature = "system-capture")]
        if let Some(rows) = captured {
            capture::record(&rows, rhs, &x, &stats);
        }
        (x, stats)
    }
}

struct CsrMatrix {
    offsets: Vec<usize>,
    columns: Vec<usize>,
    entries: Vec<f64>,
    diagonal: Vec<f64>,
}

impl CsrMatrix {
    fn from_rows(rows: Vec<BTreeMap<usize, f64>>) -> Self {
        let mut matrix = Self {
            offsets: Vec::with_capacity(rows.len() + 1),
            columns: Vec::new(),
            entries: Vec::new(),
            diagonal: vec![0.0; rows.len()],
        };
        matrix.offsets.push(0);
        for (i, row) in rows.into_iter().enumerate() {
            for (j, entry) in row {
                if i == j {
                    matrix.diagonal[i] = entry;
                }
                // An exact zero adds nothing to a product with finite operands; skipping it keeps
                // the multiplication cost and the rounding-operation count of the nonzeros only.
                if entry != 0.0 {
                    matrix.columns.push(j);
                    matrix.entries.push(entry);
                }
            }
            matrix.offsets.push(matrix.entries.len());
        }
        matrix
    }

    fn multiply(&self, x: &[f64], output: &mut [f64]) {
        for (row, value) in output.iter_mut().enumerate() {
            *value = (self.offsets[row]..self.offsets[row + 1])
                .map(|i| self.entries[i] * x[self.columns[i]])
                .sum();
        }
    }

    /// Conservative binary64 rounding scale for computing b - A*x row by row.
    fn residual_roundoff_l2(&self, x: &[f64], rhs: &[f64]) -> f64 {
        let bounds: Vec<f64> = rhs
            .iter()
            .enumerate()
            .map(|(row, b)| {
                let indices = self.offsets[row]..self.offsets[row + 1];
                let operations = 2.0 * indices.len() as f64 + 1.0;
                let scale = indices.fold(b.abs(), |sum, i| {
                    sum + (self.entries[i] * x[self.columns[i]]).abs()
                });
                operations * f64::EPSILON * scale
            })
            .collect();
        norm(&bounds)
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

/// Returns the Euclidean norm of `values`, which is zero for an empty slice.
///
/// The result is `+∞` when an entry is infinite, otherwise NaN when an entry is NaN. Finite
/// entries are divided by the power of two `s` at or below their largest magnitude, their squares
/// are summed in index order starting from 0.0, and the norm is `s · √sum`. Division by a power of
/// two is exact, and the sum and the square root are correctly rounded IEEE 754 operations, so
/// the result is bitwise identical on every platform; `f64::hypot` is not, and differs in the
/// last bit between the native libm and wasi-libc. The scaling keeps the squares in range, so the
/// norm overflows only when it exceeds `f64::MAX`. Each square and each addition rounds once and
/// the square root halves the relative error of the sum, so the relative error is at most about
/// `(n/4 + 1/2) ε` for n entries.
pub fn norm(values: &[f64]) -> f64 {
    let mut largest = 0.0_f64;
    let mut nan = false;
    for value in values {
        if value.is_infinite() {
            return f64::INFINITY;
        }
        nan |= value.is_nan();
        largest = largest.max(value.abs());
    }
    if nan {
        return f64::NAN;
    }
    if largest == 0.0 {
        return 0.0;
    }
    // The largest power of two at or below `largest`; for a subnormal `largest`, 2^-1022, which
    // still scales it exactly into the normal range.
    let scale = f64::from_bits(largest.to_bits() & 0x7ff0_0000_0000_0000).max(f64::MIN_POSITIVE);
    let sum = values.iter().fold(0.0_f64, |sum, value| {
        let scaled = value / scale;
        sum + scaled * scaled
    });
    scale * sum.sqrt()
}

fn pcg(
    matrix: &CsrMatrix,
    rhs: &[f64],
    settings: LinearSettings,
    mut stats: Convergence,
) -> (Vec<f64>, Convergence) {
    let mut x = vec![0.0; rhs.len()];
    if !rhs.iter().all(|x| x.is_finite())
        || !matrix.entries.iter().all(|x| x.is_finite())
        || !matrix.diagonal.iter().all(|&d| d > 0.0)
    {
        return (x, stats);
    }

    let initial_norm = norm(rhs);
    if !initial_norm.is_finite() {
        return (x, stats);
    }
    let threshold = settings
        .absolute_residual_tolerance
        .max(settings.relative_residual_tolerance * initial_norm);
    stats.residual_threshold = Some(threshold);
    stats.residual_l2_history.push(initial_norm);
    if initial_norm <= threshold {
        stats.stop_reason = StopReason::Converged;
        stats.final_true_residual_l2 = Some(initial_norm);
        return (x, stats);
    }

    let mut residual = rhs.to_vec();
    let inverse_diagonal: Vec<_> = matrix.diagonal.iter().map(|d| d.recip()).collect();
    let mut preconditioned: Vec<_> = residual
        .iter()
        .zip(&inverse_diagonal)
        .map(|(r, d)| r * d)
        .collect();
    let mut direction = preconditioned.clone();
    let mut residual_dot = dot(&residual, &preconditioned);
    let mut product = vec![0.0; rhs.len()];
    let mut restart_baseline = f64::INFINITY;
    let mut unproductive_restarts = 0;

    for iteration in 1..=settings.max_iterations {
        matrix.multiply(&direction, &mut product);
        let denominator = dot(&direction, &product);
        if !residual_dot.is_finite()
            || residual_dot <= 0.0
            || !denominator.is_finite()
            || denominator <= 0.0
        {
            break;
        }
        let step = residual_dot / denominator;
        if !step.is_finite() {
            break;
        }
        for i in 0..x.len() {
            x[i] += step * direction[i];
            residual[i] -= step * product[i];
        }
        stats.iterations = iteration;
        let estimate = norm(&residual);
        if !estimate.is_finite() {
            break;
        }
        stats.residual_l2_history.push(estimate);

        // Recursive residuals drift from b - A*x. Verify convergence against the latter.
        let restart = estimate <= threshold;
        if restart {
            matrix.multiply(&x, &mut product);
            for i in 0..rhs.len() {
                residual[i] = rhs[i] - product[i];
            }
            let actual = norm(&residual);
            if actual.is_finite() && actual <= threshold {
                stats.stop_reason = StopReason::Converged;
                stats.final_true_residual_l2 = Some(actual);
                return (x, stats);
            }
            if !actual.is_finite() {
                break;
            }
            // Count complete correction attempts only after verifying the true residual.
            if actual < 0.75 * restart_baseline {
                restart_baseline = actual;
                unproductive_restarts = 0;
            } else {
                unproductive_restarts += 1;
                if unproductive_restarts >= 8 {
                    let roundoff = matrix.residual_roundoff_l2(&x, rhs);
                    if roundoff.is_finite() && actual <= roundoff {
                        stats.final_true_residual_l2 = Some(actual);
                        stats.diagnostic = Some(format!(
                            "True residual stagnated at {actual:.6e} {} above the requested threshold {threshold:.6e} {} after repeated corrections at binary64 precision.",
                            stats.residual_unit, stats.residual_unit
                        ));
                        return (x, stats);
                    }
                }
            }
        }
        for i in 0..rhs.len() {
            preconditioned[i] = residual[i] * inverse_diagonal[i];
        }
        let next_dot = dot(&residual, &preconditioned);
        let beta = if restart {
            0.0
        } else {
            next_dot / residual_dot
        };
        for i in 0..rhs.len() {
            direction[i] = preconditioned[i] + beta * direction[i];
        }
        residual_dot = next_dot;
    }

    matrix.multiply(&x, &mut product);
    for i in 0..rhs.len() {
        residual[i] = rhs[i] - product[i];
    }
    let actual = norm(&residual);
    if actual.is_finite() {
        stats.final_true_residual_l2 = Some(actual);
        if actual <= threshold {
            stats.stop_reason = StopReason::Converged;
        } else if stats.iterations == settings.max_iterations {
            stats.stop_reason = StopReason::IterationLimit;
        }
    }
    (x, stats)
}

/// Symmetric elimination of prescribed degrees of freedom.
pub struct ConstrainedSystem {
    reduced: SparseAssembly,
    rhs: Vec<f64>,
    prescribed: Vec<Option<f64>>,
    reduced_index: Vec<Option<usize>>,
}

impl ConstrainedSystem {
    /// Starts a system with one degree of freedom per entry of `prescribed`.
    ///
    /// `Some(value)` fixes that degree of freedom to `value` and `None` leaves it free. `loads` is
    /// the right-hand side for all degrees of freedom in the same zero-based order; its entries at
    /// prescribed degrees of freedom do not enter the reduced equations. If `loads` and
    /// `prescribed` differ in length, or any load or prescribed value is not finite, the system is
    /// marked invalid and [`ConstrainedSystem::solve`] reports a numerical breakdown.
    pub fn new(prescribed: Vec<Option<f64>>, loads: &[f64]) -> Self {
        let mut rhs = Vec::new();
        let reduced_index = prescribed
            .iter()
            .enumerate()
            .map(|(i, value)| {
                if value.is_some() {
                    None
                } else {
                    let index = rhs.len();
                    rhs.push(loads.get(i).copied().unwrap_or(0.0));
                    Some(index)
                }
            })
            .collect();
        let mut reduced = SparseAssembly::new(rhs.len());
        reduced.invalid = loads.len() != prescribed.len()
            || !prescribed
                .iter()
                .flatten()
                .chain(loads)
                .all(|v| v.is_finite());
        Self {
            reduced,
            rhs,
            prescribed,
            reduced_index,
        }
    }

    /// Adds `entry` to the coefficient of the full system at zero-based `row` and `column`;
    /// repeated calls accumulate.
    ///
    /// An entry with a free row and a free column goes to the reduced matrix. With a free row and a
    /// prescribed column, `entry` times the prescribed value is subtracted from the right-hand
    /// side. Entries in a prescribed row are dropped because that equation is eliminated. An
    /// out-of-range index or a non-finite `entry` does not panic; it marks the system invalid.
    pub fn add(&mut self, row: usize, column: usize, entry: f64) {
        if row >= self.reduced_index.len()
            || column >= self.reduced_index.len()
            || !entry.is_finite()
        {
            self.reduced.invalid = true;
            return;
        }
        if let Some(i) = self.reduced_index[row] {
            match self.reduced_index[column] {
                Some(j) => self.reduced.add(i, j, entry),
                None => self.rhs[i] -= entry * self.prescribed[column].unwrap(),
            }
        }
    }

    /// Solves the reduced equations and returns the values of all degrees of freedom.
    ///
    /// The free equations are passed to [`SparseAssembly::solve`] with `settings`; `stage` and
    /// `residual_unit` label the returned [`Convergence`], whose residuals refer to the free
    /// equations only. The returned vector follows the original ordering: prescribed entries hold
    /// their prescribed values and free entries hold the solver's iterate, which is a solution only
    /// if the stop reason is [`StopReason::Converged`]. An invalid system or invalid settings give
    /// a numerical breakdown at iteration zero with the free entries left at zero. A valid system
    /// without free degrees of freedom converges in zero iterations.
    pub fn solve(
        self,
        settings: LinearSettings,
        stage: &str,
        residual_unit: &str,
    ) -> (Vec<f64>, Convergence) {
        let (free, convergence) = self
            .reduced
            .solve(&self.rhs, settings, stage, residual_unit);
        let full = self
            .prescribed
            .into_iter()
            .zip(self.reduced_index)
            .map(|(value, index)| value.unwrap_or_else(|| free[index.unwrap()]))
            .collect();
        (full, convergence)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn norm_is_exact_where_it_can_be_and_never_overflows_early() {
        assert_eq!(norm(&[]), 0.0);
        assert_eq!(norm(&[0.0, -0.0]), 0.0);
        // 3-4-5 and its scaled copies are exact: the scaling by a power of two is exact.
        assert_eq!(norm(&[3.0, -4.0]), 5.0);
        assert_eq!(norm(&[3.0e300, 4.0e300]), 5.0e300);
        assert_eq!(
            norm(&[3.0 * f64::MIN_POSITIVE, 4.0 * f64::MIN_POSITIVE]),
            5.0 * f64::MIN_POSITIVE
        );
        // Subnormal entries: 3 and 4 times the smallest subnormal give 5 times it.
        let tiny = f64::from_bits(1);
        assert_eq!(norm(&[3.0 * tiny, 4.0 * tiny]), 5.0 * tiny);
        // The squares of these entries overflow, the norm does not.
        assert_eq!(
            norm(&[f64::MAX / 2.0, f64::MAX / 2.0]),
            (f64::MAX / 2.0) * 2f64.sqrt()
        );
        assert_eq!(norm(&[f64::MAX, f64::MAX]), f64::INFINITY);
        assert_eq!(norm(&[f64::NAN, f64::INFINITY]), f64::INFINITY);
        assert!(norm(&[1.0, f64::NAN]).is_nan());
    }

    #[test]
    fn assembly_keeps_positions_that_accumulate_to_zero() {
        let mut assembly = SparseAssembly::new(2);
        assembly.add(0, 0, 2.0);
        assembly.add(0, 1, 1.5);
        assembly.add(0, 1, -1.5);
        assembly.add(1, 1, 2.0);
        assert_eq!(assembly.rows[0].get(&1), Some(&0.0));
        assert_eq!(assembly.rows[1].len(), 1);

        let matrix = CsrMatrix::from_rows(assembly.rows);
        assert_eq!(matrix.columns, [0, 1]);
        assert_eq!(matrix.diagonal, [2.0, 2.0]);
    }
}
