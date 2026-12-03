//! C11, the SHA-256 identity of a run, for bitwise determinism across runs, platforms and
//! committed golden values.

use caekit_numerics::{Convergence, StopReason};
use sha2::{Digest, Sha256};

/// Incremental SHA-256 over typed values, in a fixed little-endian encoding.
///
/// Text and slices are preceded by their length and optional values by a presence byte; counts
/// and values are written as 8 bytes with no tag. The encoding is therefore unambiguous only for
/// a fixed order of field kinds, which each digest fixes and names with its versioned domain tag,
/// as [`run_digest`] does: calls of different kinds can write the same bytes, for example
/// `count(0x3ff0_0000_0000_0000)` and `value(1.0)`, or `text("")` and `values(&[])`.
/// Floating-point values enter as their IEEE 754 bit patterns, so 0.0 and −0.0 differ and every
/// NaN payload counts.
pub struct RunDigest {
    hasher: Sha256,
}

impl RunDigest {
    /// Starts a digest under a domain tag, such as `caekit-conformance/run/v1`.
    pub fn new(tag: &str) -> Self {
        let mut digest = Self {
            hasher: Sha256::new(),
        };
        digest.text(tag);
        digest
    }

    /// Adds an unsigned integer as 8 little-endian bytes.
    pub fn count(&mut self, value: usize) -> &mut Self {
        self.hasher.update((value as u64).to_le_bytes());
        self
    }

    /// Adds UTF-8 text, preceded by its length in bytes.
    pub fn text(&mut self, value: &str) -> &mut Self {
        self.count(value.len());
        self.hasher.update(value.as_bytes());
        self
    }

    /// Adds the bit pattern of a binary64 value.
    pub fn value(&mut self, value: f64) -> &mut Self {
        self.hasher.update(value.to_bits().to_le_bytes());
        self
    }

    /// Adds a slice of binary64 values, preceded by its length.
    pub fn values(&mut self, values: &[f64]) -> &mut Self {
        self.count(values.len());
        for &value in values {
            self.value(value);
        }
        self
    }

    /// Adds an optional binary64 value as a presence byte and, when present, its bits.
    pub fn optional(&mut self, value: Option<f64>) -> &mut Self {
        match value {
            Some(value) => {
                self.hasher.update([1]);
                self.value(value)
            }
            None => {
                self.hasher.update([0]);
                self
            }
        }
    }

    /// Adds every field of a convergence record.
    ///
    /// The fields of a direct solve (`pivot_breakdown_row`, `reciprocal_condition_estimate` and
    /// `componentwise_backward_error`) follow a marker byte 2 and their presence bytes, and are
    /// added only when one of them is present, as they are serialized only then. A record
    /// without them, such as one of the conjugate gradient, keeps the digest it had before they
    /// existed. `static_regularization`, `backward_error_omega2`, `pivot_breakdown_column` and
    /// `reciprocal_pivot_growth` follow, behind the marker bytes 3 to 6, each only when present.
    pub fn convergence(&mut self, record: &Convergence) -> &mut Self {
        let stop_reason = match record.stop_reason {
            StopReason::Converged => "converged",
            StopReason::IterationLimit => "iteration_limit",
            StopReason::NumericalBreakdown => "numerical_breakdown",
        };
        self.text(&record.stage)
            .text(&record.algorithm)
            .text(stop_reason)
            .count(record.iterations)
            .text(&record.residual_unit)
            .optional(record.residual_threshold)
            .values(&record.residual_l2_history)
            .optional(record.final_true_residual_l2);
        match &record.diagnostic {
            Some(text) => {
                self.hasher.update([1]);
                self.text(text);
            }
            None => self.hasher.update([0]),
        }
        if record.pivot_breakdown_row.is_some()
            || record.reciprocal_condition_estimate.is_some()
            || record.componentwise_backward_error.is_some()
        {
            self.hasher.update([2]);
            match record.pivot_breakdown_row {
                Some(row) => {
                    self.hasher.update([1]);
                    self.count(row);
                }
                None => self.hasher.update([0]),
            }
            self.optional(record.reciprocal_condition_estimate)
                .optional(record.componentwise_backward_error);
        }
        // Added after the fields above, behind its own marker, so that the records of the
        // simplicial LDLᵀ keep their digests.
        if let Some(regularization) = record.static_regularization {
            self.hasher.update([3]);
            self.value(regularization);
        }
        if let Some(omega2) = record.backward_error_omega2 {
            self.hasher.update([4]);
            self.value(omega2);
        }
        if let Some(column) = record.pivot_breakdown_column {
            self.hasher.update([5]);
            self.count(column);
        }
        if let Some(growth) = record.reciprocal_pivot_growth {
            self.hasher.update([6]);
            self.value(growth);
        }
        self
    }

    /// The digest as 64 lowercase hexadecimal digits.
    pub fn finish(self) -> String {
        self.hasher
            .finalize()
            .iter()
            .map(|byte| format!("{byte:02x}"))
            .collect()
    }
}

/// The C11 identity of a solve: the solution and its convergence record, under the tag
/// `caekit-conformance/run/v1`.
pub fn run_digest(x: &[f64], convergence: &Convergence) -> String {
    let mut digest = RunDigest::new("caekit-conformance/run/v1");
    digest.values(x).convergence(convergence);
    digest.finish()
}
