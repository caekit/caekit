//! `caekit-bench --direct`: the stages of the sparse direct solver on generated matrices of the
//! conformance suite. For each matrix it times building the symmetric pattern from the
//! assembly, the approximate minimum degree ordering, the symbolic factorization, the numeric
//! LDLᵀ factorization, the refined solve, and the whole `SparseAssembly::solve_direct`, and
//! records the size of the factor and the work of the refinement.

use std::hint::black_box;
use std::time::{Duration, Instant};

use caekit_conformance::generate::convection::convection_diffusion_cube;
use caekit_conformance::generate::cube::{CubeFamily, dirichlet_laplacian};
use caekit_conformance::generate::elasticity::{DirichletCube, Lame};
use caekit_conformance::generate::kkt::lagrange_dirichlet;
use caekit_conformance::generate::kronecker::{Dimension, laplacian};
use caekit_conformance::generate::stokes::{oseen_pinned, pinned};
use caekit_conformance::matrix::SparseMatrix;
use caekit_numerics::{
    LdltFactorization, LuFactorization, StopReason, SymbolicFactorization, UnknownSign,
    approximate_minimum_degree,
};
use serde::{Deserialize, Serialize};

use crate::{Environment, Result, Timing, peak_resident_bytes, statistics};

/// Schema version of the JSON document written with `--direct --json`.
pub const DIRECT_SCHEMA_VERSION: u32 = 1;

/// One generated matrix, by its identifier on the command line.
pub struct Case {
    /// Identifier, for example `g1-k16`.
    pub id: &'static str,
    /// What the matrix is, for the table.
    pub description: &'static str,
    build: fn() -> Built,
}

/// A generated matrix, with the signs of its unknowns for a quasidefinite case.
pub struct Built {
    matrix: SparseMatrix,
    /// `None` for a symmetric positive definite case, solved by `solve_direct`; the signs for a
    /// saddle point case, solved by `solve_quasidefinite`.
    signs: Option<Vec<UnknownSign>>,
    /// Solved by `solve_lu` instead, whatever the matrix.
    lu: bool,
}

fn spd(matrix: SparseMatrix) -> Built {
    Built {
        matrix,
        signs: None,
        lu: false,
    }
}

fn lu(matrix: SparseMatrix) -> Built {
    Built {
        matrix,
        signs: None,
        lu: true,
    }
}

fn convection_cube(k: usize, s: f64) -> SparseMatrix {
    convection_diffusion_cube(k, 1.0, [s, 0.5 * s, 0.25 * s])
        .expect("the case sizes lie within the generator's range")
        .matrix
}

fn kkt(k: usize) -> Built {
    let kkt = lagrange_dirichlet(k).expect("the case sizes lie within the generator's range");
    let n = kkt.problem.matrix.size();
    let signs = (0..n)
        .map(|i| {
            if i < kkt.vertices {
                UnknownSign::Positive
            } else {
                UnknownSign::Negative
            }
        })
        .collect();
    Built {
        matrix: kkt.problem.matrix,
        signs: Some(signs),
        lu: false,
    }
}

fn stokes(m: usize) -> Built {
    let stokes = pinned(m).expect("m > 0");
    Built {
        matrix: stokes.problem.matrix,
        signs: Some(stokes.signs),
        lu: false,
    }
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
    DirichletCube::new(k, lame)
        .expect("the Kuhn cube is a valid mesh")
        .matrix
}

/// The measured matrices: the linear tetrahedral Laplacians G1 and G3 and the 7-point
/// Laplacian G2 at two sizes each, and the elastic stiffness G4 with three unknowns per vertex
/// at two sizes, all with every boundary vertex fixed, so symmetric positive definite. They
/// are the generated families of docs/conformance.md whose patterns are those of the scalar and
/// vector problems of the release capabilities.
pub const CASES: [Case; 15] = [
    Case {
        id: "g1-k16",
        description: "G1 Kuhn Laplacian, k = 16",
        build: || spd(cube(CubeFamily::Kuhn, 16)),
    },
    Case {
        id: "g1-k24",
        description: "G1 Kuhn Laplacian, k = 24",
        build: || spd(cube(CubeFamily::Kuhn, 24)),
    },
    Case {
        id: "g3-k16",
        description: "G3 five-tet Laplacian, k = 16",
        build: || spd(cube(CubeFamily::FiveAlternating, 16)),
    },
    Case {
        id: "g3-k24",
        description: "G3 five-tet Laplacian, k = 24",
        build: || spd(cube(CubeFamily::FiveAlternating, 24)),
    },
    Case {
        id: "g2-3d-k16",
        description: "G2 7-point Laplacian, k = 16",
        build: || spd(kronecker(Dimension::Three, 16)),
    },
    Case {
        id: "g2-3d-k24",
        description: "G2 7-point Laplacian, k = 24",
        build: || spd(kronecker(Dimension::Three, 24)),
    },
    Case {
        id: "g4-k8",
        description: "G4 elastic stiffness, k = 8",
        build: || spd(stiffness(8)),
    },
    Case {
        id: "g4-k12",
        description: "G4 elastic stiffness, k = 12",
        build: || spd(stiffness(12)),
    },
    Case {
        id: "g5-k8",
        description: "G5 KKT, k = 8, quasidefinite",
        build: || kkt(8),
    },
    Case {
        id: "g5-k12",
        description: "G5 KKT, k = 12, quasidefinite",
        build: || kkt(12),
    },
    Case {
        id: "g10-m10000",
        description: "G10 pinned Stokes analogue, m = 10000, quasidefinite",
        build: || stokes(10_000),
    },
    Case {
        id: "g1-k16-lu",
        description: "G1 Kuhn Laplacian, k = 16, LU",
        build: || lu(cube(CubeFamily::Kuhn, 16)),
    },
    Case {
        id: "g5-k12-lu",
        description: "G5 KKT, k = 12, LU",
        build: || lu(kkt(12).matrix),
    },
    Case {
        id: "g6-3d-k16",
        description: "G6 convection-diffusion, k = 16, s = 10, LU",
        build: || lu(convection_cube(16, 10.0)),
    },
    Case {
        id: "g11-m10000",
        description: "G11 pinned Oseen analogue, m = 10000, γ = 5, LU",
        build: || lu(oseen_pinned(10_000, 5).expect("m > 0").problem.matrix),
    },
];

/// Finds a case by its identifier.
pub fn case(id: &str) -> Option<&'static Case> {
    CASES.iter().find(|case| case.id == id)
}

/// The JSON result document of `--direct`.
#[derive(Debug, Serialize, Deserialize)]
pub struct DirectReport {
    /// [`DIRECT_SCHEMA_VERSION`].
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
    /// Refinement steps of the solve with the right-hand side `A 1`; deterministic.
    pub refinement_steps: usize,
    /// Wall time of `pattern`, `order`, `analyze`, `factor`, `refine` and `solve_direct`.
    pub timings: Vec<Timing>,
    /// As for a model: `VmHWM` of the child process after the last repetition, in bytes.
    pub peak_rss_bytes: Option<u64>,
}

/// Measures one case in this process. Called in the child process only.
///
/// The right-hand side is `A 1`, so the solve has a known answer; every repetition must give the
/// same ordering, factor and answer, and `solve_direct` must converge.
pub fn measure(case: &Case, repeat: usize, warmup: usize) -> Result<CaseResult> {
    let Built { matrix, signs, lu } = (case.build)();
    if lu {
        return measure_lu(case, &matrix, repeat, warmup);
    }
    if let Some(signs) = signs {
        return measure_quasidefinite(case, &matrix, &signs, repeat, warmup);
    }
    let rhs = matrix.multiply(&vec![1.0; matrix.size()]);
    let mut first: Option<(LdltFactorization, Vec<f64>)> = None;
    let mut samples: [Vec<Duration>; 6] = Default::default();
    let mut edges = 0;
    let mut steps = 0;
    for run in 0..warmup + repeat {
        // The assemblies are built outside the timed steps; they are the input of the solver.
        let assembly = matrix.to_assembly();
        let consumed = matrix.to_assembly();
        let start = Instant::now();
        let pattern = black_box(&assembly)
            .pattern()
            .map_err(|error| format!("{}: {error}", case.id))?;
        let patterned = Instant::now();
        let ordering = approximate_minimum_degree(black_box(&pattern));
        let ordered = Instant::now();
        let symbolic = SymbolicFactorization::analyze(black_box(&pattern), ordering.clone())
            .map_err(|error| format!("{}: {error}", case.id))?;
        let analyzed = Instant::now();
        let factor = LdltFactorization::factor(black_box(&assembly), ordering)
            .map_err(|error| format!("{}: {error}", case.id))?;
        let factored = Instant::now();
        let refined = factor
            .solve_refined(black_box(&assembly), black_box(&rhs))
            .ok_or_else(|| format!("{}: the right-hand side does not fit", case.id))?;
        let solved = Instant::now();
        let (x, record) = consumed.solve_direct(black_box(&rhs), "benchmark", "1");
        let end = Instant::now();
        if record.stop_reason != StopReason::Converged {
            return Err(
                format!("{}: the direct solve did not converge: {record:?}", case.id).into(),
            );
        }
        if *factor.symbolic() != symbolic || refined.x != x {
            return Err(format!("{}: the stages disagree with solve_direct", case.id).into());
        }
        edges = pattern.edges();
        steps = record.iterations;
        match &first {
            None => first = Some((factor, x)),
            Some((expected, answer)) if *expected != factor || *answer != x => {
                return Err(format!(
                    "{}: repetition {run} produced a different factor or answer",
                    case.id
                )
                .into());
            }
            Some(_) => {}
        }
        if run >= warmup {
            let marks = [start, patterned, ordered, analyzed, factored, solved, end];
            for (sample, pair) in samples.iter_mut().zip(marks.windows(2)) {
                sample.push(pair[1] - pair[0]);
            }
        }
    }
    let (factor, _) = first.expect("parse_args requires repeat >= 1, so the loop ran");
    Ok(CaseResult {
        case: case.id.to_owned(),
        size: matrix.size(),
        pattern_edges: edges,
        factor_lower_entries: factor.symbolic().lower_entries(),
        refinement_steps: steps,
        timings: STEPS
            .into_iter()
            .zip(samples)
            .map(|(step, durations)| statistics(step, durations))
            .collect(),
        peak_rss_bytes: peak_resident_bytes(),
    })
}

/// The timed steps, in order.
const STEPS: [&str; 6] = [
    "pattern",
    "order",
    "analyze",
    "factor",
    "refine",
    "solve_direct",
];

/// The timed steps of an LU case: the column order (the pattern of `AᵀA` and its approximate
/// minimum degree order), the factorization, the refined solve and the whole `solve_lu`.
const LU_STEPS: [&str; 4] = ["order", "factor", "refine", "solve_lu"];

/// Measures one LU case: the right-hand side is `A 1`, every repetition must give the same
/// factors and answer, and the solve must converge. The entries reported are those of L below
/// and of U above their diagonals.
fn measure_lu(
    case: &Case,
    matrix: &SparseMatrix,
    repeat: usize,
    warmup: usize,
) -> Result<CaseResult> {
    let rhs = matrix.multiply(&vec![1.0; matrix.size()]);
    let mut first: Option<(LuFactorization, Vec<f64>)> = None;
    let mut samples: [Vec<Duration>; 4] = Default::default();
    let mut steps = 0;
    let edges = matrix
        .to_assembly()
        .pattern()
        .map_err(|error| format!("{}: {error}", case.id))?
        .edges();
    for run in 0..warmup + repeat {
        let assembly = matrix.to_assembly();
        let consumed = matrix.to_assembly();
        let start = Instant::now();
        let order = black_box(&assembly)
            .lu_column_order()
            .map_err(|error| format!("{}: {error}", case.id))?;
        let ordered = Instant::now();
        let factor = LuFactorization::factor(black_box(&assembly), order)
            .map_err(|error| format!("{}: {error}", case.id))?;
        let factored = Instant::now();
        let refined = factor
            .solve_refined(black_box(&assembly), black_box(&rhs))
            .ok_or_else(|| format!("{}: the right-hand side does not fit", case.id))?;
        let solved = Instant::now();
        let (x, record) = consumed.solve_lu(black_box(&rhs), "benchmark", "1");
        let end = Instant::now();
        if record.stop_reason != StopReason::Converged {
            return Err(format!("{}: the LU solve did not converge: {record:?}", case.id).into());
        }
        if refined.x != x {
            return Err(format!("{}: the stages disagree with solve_lu", case.id).into());
        }
        steps = record.iterations;
        match &first {
            None => first = Some((factor, x)),
            Some((expected, answer)) if *expected != factor || *answer != x => {
                return Err(format!(
                    "{}: repetition {run} produced a different factor or answer",
                    case.id
                )
                .into());
            }
            Some(_) => {}
        }
        if run >= warmup {
            let marks = [start, ordered, factored, solved, end];
            for (sample, pair) in samples.iter_mut().zip(marks.windows(2)) {
                sample.push(pair[1] - pair[0]);
            }
        }
    }
    let (factor, _) = first.expect("parse_args requires repeat >= 1, so the loop ran");
    let entries: usize = (0..matrix.size())
        .map(|k| {
            factor.lower_column(k).expect("k < n").0.len()
                + factor.upper_column(k).expect("k < n").0.len()
        })
        .sum();
    Ok(CaseResult {
        case: case.id.to_owned(),
        size: matrix.size(),
        pattern_edges: edges,
        factor_lower_entries: entries,
        refinement_steps: steps,
        timings: LU_STEPS
            .into_iter()
            .zip(samples)
            .map(|(step, durations)| statistics(step, durations))
            .collect(),
        peak_rss_bytes: peak_resident_bytes(),
    })
}

/// The timed steps of a quasidefinite case: the structural steps, as for a positive definite
/// case, and the whole `solve_quasidefinite`, whose factorization and refinement are internal.
const QUASIDEFINITE_STEPS: [&str; 4] = ["pattern", "order", "analyze", "solve_quasidefinite"];

/// Measures one quasidefinite case: the right-hand side is `A 1`, every repetition must give
/// the same answer, and the solve must converge.
fn measure_quasidefinite(
    case: &Case,
    matrix: &SparseMatrix,
    signs: &[UnknownSign],
    repeat: usize,
    warmup: usize,
) -> Result<CaseResult> {
    let rhs = matrix.multiply(&vec![1.0; matrix.size()]);
    let mut first: Option<(SymbolicFactorization, Vec<f64>)> = None;
    let mut samples: [Vec<Duration>; 4] = Default::default();
    let mut edges = 0;
    let mut steps = 0;
    for run in 0..warmup + repeat {
        let assembly = matrix.to_assembly();
        let consumed = matrix.to_assembly();
        let start = Instant::now();
        let pattern = black_box(&assembly)
            .pattern()
            .map_err(|error| format!("{}: {error}", case.id))?;
        let patterned = Instant::now();
        let ordering = approximate_minimum_degree(black_box(&pattern));
        let ordered = Instant::now();
        let symbolic = SymbolicFactorization::analyze(black_box(&pattern), ordering)
            .map_err(|error| format!("{}: {error}", case.id))?;
        let analyzed = Instant::now();
        let (x, record) =
            consumed.solve_quasidefinite(black_box(&rhs), black_box(signs), "benchmark", "1");
        let end = Instant::now();
        if record.stop_reason != StopReason::Converged {
            return Err(format!(
                "{}: the quasidefinite solve did not converge: {record:?}",
                case.id
            )
            .into());
        }
        edges = pattern.edges();
        steps = record.iterations;
        match &first {
            None => first = Some((symbolic, x)),
            Some((expected, answer)) if *expected != symbolic || *answer != x => {
                return Err(format!(
                    "{}: repetition {run} produced a different factor structure or answer",
                    case.id
                )
                .into());
            }
            Some(_) => {}
        }
        if run >= warmup {
            let marks = [start, patterned, ordered, analyzed, end];
            for (sample, pair) in samples.iter_mut().zip(marks.windows(2)) {
                sample.push(pair[1] - pair[0]);
            }
        }
    }
    let (symbolic, _) = first.expect("parse_args requires repeat >= 1, so the loop ran");
    Ok(CaseResult {
        case: case.id.to_owned(),
        size: matrix.size(),
        pattern_edges: edges,
        factor_lower_entries: symbolic.lower_entries(),
        refinement_steps: steps,
        timings: QUASIDEFINITE_STEPS
            .into_iter()
            .zip(samples)
            .map(|(step, durations)| statistics(step, durations))
            .collect(),
        peak_rss_bytes: peak_resident_bytes(),
    })
}

/// The Markdown table of a direct-solver report.
pub fn markdown(report: &DirectReport) -> String {
    let mut out = crate::environment_line(&report.environment);
    out.push_str(&format!(
        "\n{} timed repetitions after {} warm-up runs per case, each case in its own process. Times are medians; the minimum follows in brackets.\n\n",
        report.repeat, report.warmup
    ));
    out.push_str("| Case | Rows | Edges of A | Entries of L below the diagonal | Refinement steps | Pattern | Order | Analyze | Factor | Refine | Whole solve | Peak resident memory of the process |\n");
    out.push_str("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |\n");
    for result in &report.cases {
        let description = case(&result.case).map_or("", |case| case.description);
        let mut times: Vec<String> = result.timings.iter().map(crate::format_timing).collect();
        let first_step = result.timings.first().map(|timing| timing.step.as_str());
        if first_step == Some(LU_STEPS[0]) {
            // An LU has no separate pattern or symbolic step: its order includes the pattern of
            // AᵀA, and its structure is found during the factorization.
            times.insert(0, "—".to_owned());
            times.insert(2, "—".to_owned());
        } else if times.len() == QUASIDEFINITE_STEPS.len() {
            // Factor and refinement are internal to `solve_quasidefinite`.
            times.insert(3, "—".to_owned());
            times.insert(3, "—".to_owned());
        }
        out.push_str(&format!(
            "| {description} (`{}`) | {} | {} | {} | {} | {} | {} |\n",
            result.case,
            result.size,
            result.pattern_edges,
            result.factor_lower_entries,
            result.refinement_steps,
            times.join(" | "),
            crate::format_memory(result.peak_rss_bytes),
        ));
    }
    out
}
