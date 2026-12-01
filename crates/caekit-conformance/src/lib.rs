//! The conformance suite of the CAEKit core layer (docs/conformance.md).
//!
//! Every run of a solver on a suite problem has one of three outcomes: a verified answer, an
//! honest refusal, or a wrong answer, which always fails. The harness ([`harness::assess`])
//! recomputes every criterion from the original, unpermuted matrix, right-hand side and
//! solution, and gates iterative answers at its own required tolerance, so a solver cannot pass
//! on its own residuals or tolerances. Only its kind, direct or iterative, is declared by the
//! solver; it decides which gates apply.
//!
//! - [`matrix`]: the harness's own copy of a suite matrix.
//! - [`criteria`]: the acceptance criteria C1 to C10 and C12.
//! - [`symbolic`]: C7, brute-force elimination as the structural reference.
//! - [`digest`]: C11, the SHA-256 identity of a run.
//! - [`harness`]: the solver trait, the problem and the verdict.
//! - [`generate`]: the generated problem families G1 to G9.
//!
//! Like the library crates, this crate does no I/O and uses no threads, clock, environment or
//! random numbers, so its tests run natively and under WASI with bitwise-identical results.

pub mod criteria;
pub mod digest;
pub mod generate;
pub mod harness;
pub mod matrix;
pub mod symbolic;
