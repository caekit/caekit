//! `caekit-bench --ordering`: the structural steps of the sparse direct solver on generated
//! matrices of the conformance suite. For each matrix it times building the symmetric pattern
//! from the assembly, the approximate minimum degree ordering and the symbolic factorization,
//! and records the size of the factor they predict.

use std::hint::black_box;
use std::time::{Duration, Instant};

use caekit_conformance::generate::cube::{CubeFamily, dirichlet_laplacian};
use caekit_conformance::generate::elasticity::{Lame, free_stiffness};
use caekit_conformance::generate::kronecker::{Dimension, laplacian};
use caekit_conformance::matrix::SparseMatrix;
use caekit_numerics::{SymbolicFactorization, approximate_minimum_degree};
use serde::{Deserialize, Serialize};

use crate::{Environment, Result, Timing, peak_resident_bytes, statistics};

/// Schema version of the JSON document written with `--ordering --json`.
pub const ORDERING_SCHEMA_VERSION: u32 = 1;

/// One generated matrix, by its identifier on the command line.
pub struct Case {
    /// Identifier, for example `g1-k16`.
    pub id: &'static str,
    /// What the matrix is, for the table.
    pub description: &'static str,
    build: fn() -> SparseMatrix,
}

fn cube(family: CubeFamily, k: usize) -> SparseMatrix {
    dirichlet_laplacian(family, k)
        .expect("the case sizes lie within the generator's range")
        .matrix
}

fn kronecker(dimension: Dimension, k: usize) -> SparseMatrix {
    laplacian(dimension, k).expect("the case sizes lie within the generator's range")
}

fn stiffness(k: usize) -> SparseMatrix {
    let lame = Lame::new(1.0, 1.0).expect("positive Lamé parameters");
    free_stiffness(k, lame).expect("the Kuhn cube is a valid mesh")
}

/// The measured matrices: the linear tetrahedral Laplacians G1 and G3 and the 7-point
/// Laplacian G2 at two sizes each, and the free elastic stiffness G4 with three unknowns per
/// vertex. They are the generated families of docs/conformance.md whose patterns are those of
/// the scalar and vector problems of the release capabilities.
pub const CASES: [Case; 7] = [
    Case {
        id: "g1-k16",
        description: "G1 Kuhn Laplacian, k = 16",
        build: || cube(CubeFamily::Kuhn, 16),
    },
    Case {
        id: "g1-k32",
        description: "G1 Kuhn Laplacian, k = 32",
        build: || cube(CubeFamily::Kuhn, 32),
    },
    Case {
        id: "g3-k16",
        description: "G3 five-tet Laplacian, k = 16",
        build: || cube(CubeFamily::FiveAlternating, 16),
    },
    Case {
        id: "g3-k32",
        description: "G3 five-tet Laplacian, k = 32",
        build: || cube(CubeFamily::FiveAlternating, 32),
    },
    Case {
        id: "g2-3d-k16",
        description: "G2 7-point Laplacian, k = 16",
        build: || kronecker(Dimension::Three, 16),
    },
    Case {
        id: "g2-3d-k32",
        description: "G2 7-point Laplacian, k = 32",
        build: || kronecker(Dimension::Three, 32),
    },
    Case {
        id: "g4-k16",
        description: "G4 free elastic stiffness, k = 16",
        build: || stiffness(16),
    },
];

/// Finds a case by its identifier.
pub fn case(id: &str) -> Option<&'static Case> {
    CASES.iter().find(|case| case.id == id)
}

/// The JSON result document of `--ordering`.
#[derive(Debug, Serialize, Deserialize)]
pub struct OrderingReport {
    /// [`ORDERING_SCHEMA_VERSION`].
    pub schema_version: u32,
    /// What the times depend on.
    pub environment: Environment,
    /// Timed repetitions per case.
    pub repeat: usize,
    /// Untimed repetitions before them.
    pub warmup: usize,
    /// One entry per case, in the order measured.
    pub cases: Vec<CaseResult>,
}

/// Measurements of one case.
#[derive(Debug, Serialize, Deserialize)]
pub struct CaseResult {
    /// The case identifier.
    pub case: String,
    /// Rows of the matrix.
    pub size: usize,
    /// Positions strictly below the diagonal of the symmetrized pattern.
    pub pattern_edges: usize,
    /// Entries of L strictly below the diagonal with the ordering. Deterministic, so it shows a
    /// change of the ordering independently of the clock.
    pub factor_lower_entries: usize,
    /// Wall time of `pattern`, `order` and `analyze`.
    pub timings: Vec<Timing>,
    /// As for a model: `VmHWM` of the child process after the last repetition, in bytes.
    pub peak_rss_bytes: Option<u64>,
}

/// Measures one case in this process. Called in the child process only.
pub fn measure(case: &Case, repeat: usize, warmup: usize) -> Result<CaseResult> {
    let matrix = (case.build)();
    let mut first: Option<SymbolicFactorization> = None;
    let mut samples: [Vec<Duration>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut edges = 0;
    for run in 0..warmup + repeat {
        // The assembly is built outside the timed steps; it is the input of the pattern.
        let assembly = matrix.to_assembly();
        let start = Instant::now();
        let pattern = black_box(&assembly)
            .pattern()
            .map_err(|error| format!("{}: {error}", case.id))?;
        let patterned = Instant::now();
        let ordering = approximate_minimum_degree(black_box(&pattern));
        let ordered = Instant::now();
        let factor = SymbolicFactorization::analyze(black_box(&pattern), ordering)
            .map_err(|error| format!("{}: {error}", case.id))?;
        let analyzed = Instant::now();
        edges = pattern.edges();
        match &first {
            None => first = Some(factor),
            Some(expected) if *expected != factor => {
                return Err(format!(
                    "{}: repetition {run} produced a different ordering or factor",
                    case.id
                )
                .into());
            }
            Some(_) => {}
        }
        if run >= warmup {
            samples[0].push(patterned - start);
            samples[1].push(ordered - patterned);
            samples[2].push(analyzed - ordered);
        }
    }
    let factor = first.expect("parse_args requires repeat >= 1, so the loop ran");
    Ok(CaseResult {
        case: case.id.to_owned(),
        size: matrix.size(),
        pattern_edges: edges,
        factor_lower_entries: factor.lower_entries(),
        timings: ["pattern", "order", "analyze"]
            .into_iter()
            .zip(samples)
            .map(|(step, durations)| statistics(step, durations))
            .collect(),
        peak_rss_bytes: peak_resident_bytes(),
    })
}

/// The Markdown table of an ordering report.
pub fn markdown(report: &OrderingReport) -> String {
    let mut out = crate::environment_line(&report.environment);
    out.push_str(&format!(
        "\n{} timed repetitions after {} warm-up runs per case, each case in its own process. Times are medians; the minimum follows in brackets.\n\n",
        report.repeat, report.warmup
    ));
    out.push_str("| Case | Rows | Edges of A | Entries of L below the diagonal | Pattern | Order | Analyze | Peak resident memory of the process |\n");
    out.push_str("| --- | --- | --- | --- | --- | --- | --- | --- |\n");
    for result in &report.cases {
        let description = case(&result.case).map_or("", |case| case.description);
        let times: Vec<String> = result.timings.iter().map(crate::format_timing).collect();
        out.push_str(&format!(
            "| {description} (`{}`) | {} | {} | {} | {} | {} | {} | {} |\n",
            result.case,
            result.size,
            result.pattern_edges,
            result.factor_lower_entries,
            times[0],
            times[1],
            times[2],
            crate::format_memory(result.peak_rss_bytes),
        ));
    }
    out
}
