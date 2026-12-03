//! `caekit-bench` measures the CAEKit reference path on model files: the wall time of reading
//! and validating the model, of solving it and of writing the run report, and the peak
//! resident memory of the process.
//!
//! Each model runs in a fresh child process, so the peak memory of one model never includes
//! another. The peak is the resident set of the whole process, including the pages of the
//! executable and the runtime. A figure for the memory of the model alone would need a counting
//! allocator, and implementing `GlobalAlloc` needs `unsafe`, which AGENTS.md forbids here. Every repetition must produce the same report byte for byte; a difference is an
//! error, because a benchmark of a non-deterministic solve would measure nothing stable.
//!
//! Exit code 0 means every model converged, 2 that at least one model stopped without
//! convergence (its row is still written), and 1 an argument, model or I/O error.
//!
//! With `--direct` it measures the stages of the sparse direct solver on generated matrices
//! instead ([`direct`]).

mod direct;

use std::error::Error;
use std::ffi::OsString;
use std::hint::black_box;
use std::path::{Path, PathBuf};
use std::process::{Command, ExitCode};
use std::time::{Duration, Instant};

use caekit::{Model, StopReason, solve};
use serde::de::DeserializeOwned;
use serde::{Deserialize, Serialize};

const USAGE: &str = "Measures the CAEKit reference path on model files

Usage:
  caekit-bench [--repeat N] [--warmup N] [--json] [model.json ...]
  caekit-bench --direct [--repeat N] [--warmup N] [--json] [case ...]

Without model files, every .json file in ./examples is measured, in name order.
  --repeat N   timed repetitions per model or case (default 20, at least 1)
  --warmup N   untimed repetitions before them (default 3)
  --json       write the result document as JSON instead of a Markdown table
  --direct     measure the stages of the sparse direct solver on generated matrices;
               without case names, every case: g1-k16 g1-k24 g3-k16 g3-k24 g2-3d-k16
               g2-3d-k24 g4-k8 g4-k12 g5-k8 g5-k12 g10-m10000 g1-k16-lu g5-k12-lu
               g6-3d-k16 g11-m10000

Build with --release: a debug build measures the debug profile, and the output says so.";

/// Schema version of the JSON result document written with `--json`.
const BENCH_SCHEMA_VERSION: u32 = 1;
const DEFAULT_REPEAT: usize = 20;
const DEFAULT_WARMUP: usize = 3;
/// Hidden argument that makes the process measure one model and print one JSON line.
const CHILD_FLAG: &str = "--child";

type Result<T> = std::result::Result<T, Box<dyn Error>>;

/// The JSON result document of one invocation.
#[derive(Debug, Serialize, Deserialize)]
struct BenchReport {
    schema_version: u32,
    environment: Environment,
    repeat: usize,
    warmup: usize,
    models: Vec<ModelResult>,
}

/// What a measured time depends on, recorded with every result as AGENTS.md section 4 asks.
#[derive(Debug, Serialize, Deserialize)]
struct Environment {
    caekit_version: String,
    /// `release` or `debug`, from whether debug assertions were compiled in.
    profile: String,
    rustc: String,
    operating_system: String,
    architecture: String,
    /// `PRETTY_NAME` of `/etc/os-release`, where that file exists.
    os_release: Option<String>,
    /// The first `model name` of `/proc/cpuinfo`, where that file exists.
    cpu: Option<String>,
    /// Logical CPUs available to the process. The solve uses one thread.
    available_cpus: Option<usize>,
}

/// Measurements of one model file.
#[derive(Debug, Serialize, Deserialize)]
struct ModelResult {
    /// The path as given on the command line.
    model: String,
    model_sha256: String,
    stop_reason: StopReason,
    /// Iterations of each numerical stage, from the run report. They are deterministic, so
    /// they show a change of work independently of the noise of the clock.
    stages: Vec<StageWork>,
    /// Wall time of each step over the timed repetitions.
    timings: Vec<Timing>,
    /// Peak resident set size of the child process in bytes (`VmHWM` of `/proc/self/status`),
    /// read after the last repetition. It includes the pages of the executable and the
    /// runtime. Absent where the operating system has no `/proc/self/status` (not Linux).
    peak_rss_bytes: Option<u64>,
}

#[derive(Debug, Serialize, Deserialize)]
struct StageWork {
    stage: String,
    algorithm: String,
    iterations: usize,
}

/// Wall-clock statistics of one step, in seconds.
#[derive(Debug, Serialize, Deserialize)]
struct Timing {
    /// `parse_and_validate`, `solve` or `write_report`.
    step: String,
    min_s: f64,
    median_s: f64,
    max_s: f64,
}

struct Options {
    repeat: usize,
    warmup: usize,
    json: bool,
    child: bool,
    direct: bool,
    models: Vec<PathBuf>,
}

/// Parses the arguments without requiring UTF-8, so that any file name the operating system
/// accepts can be measured. Only option names and counts must be UTF-8.
fn parse_args(args: &[OsString]) -> Result<Option<Options>> {
    let mut options = Options {
        repeat: DEFAULT_REPEAT,
        warmup: DEFAULT_WARMUP,
        json: false,
        child: false,
        direct: false,
        models: Vec::new(),
    };
    let mut args = args.iter();
    while let Some(raw) = args.next() {
        let Some(arg) = raw.to_str() else {
            options.models.push(PathBuf::from(raw));
            continue;
        };
        match arg {
            "--help" | "-h" => return Ok(None),
            "--json" => options.json = true,
            "--direct" => options.direct = true,
            CHILD_FLAG => options.child = true,
            "--repeat" | "--warmup" => {
                let value = args.next().ok_or_else(|| format!("{arg} needs a value"))?;
                let count: usize = value
                    .to_str()
                    .and_then(|text| text.parse().ok())
                    .ok_or_else(|| format!("{arg} needs a whole number, got {value:?}"))?;
                if arg == "--repeat" {
                    if count == 0 {
                        return Err("--repeat must be at least 1".into());
                    }
                    options.repeat = count;
                } else {
                    options.warmup = count;
                }
            }
            flag if flag.starts_with('-') => return Err(format!("unknown option {flag}").into()),
            path => options.models.push(PathBuf::from(path)),
        }
    }
    if options.warmup.checked_add(options.repeat).is_none() {
        return Err(
            "--warmup and --repeat together exceed the largest count this platform holds".into(),
        );
    }
    if options.child && options.models.len() != 1 {
        return Err(format!("{CHILD_FLAG} takes exactly one model file or case").into());
    }
    if options.direct {
        for name in &options.models {
            if name.to_str().and_then(direct::case).is_none() {
                return Err(format!("unknown direct-solver case {}", name.display()).into());
            }
        }
    }
    Ok(Some(options))
}

/// Every `.json` file of `./examples`, in name order.
fn reference_models() -> Result<Vec<PathBuf>> {
    let dir = Path::new("examples");
    let entries = std::fs::read_dir(dir).map_err(|error| {
        format!("no model files given and ./examples cannot be read ({error}); run from the repository root or name the files")
    })?;
    let mut models = Vec::new();
    for entry in entries {
        let path = entry?.path();
        if path.extension().is_some_and(|ext| ext == "json") {
            models.push(path);
        }
    }
    models.sort();
    if models.is_empty() {
        return Err("./examples contains no .json model files".into());
    }
    Ok(models)
}

/// Measures one model in this process. Called in the child process only.
fn measure(path: &Path, repeat: usize, warmup: usize) -> Result<ModelResult> {
    let bytes = std::fs::read(path).map_err(|error| format!("{}: {error}", path.display()))?;
    let label = path.display().to_string();
    let mut first: Option<Vec<u8>> = None;
    let mut samples: [Vec<Duration>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut last = None;
    for run in 0..warmup + repeat {
        // Release the previous report first, so the peak holds one repetition at a time.
        drop(last.take());
        let start = Instant::now();
        let model =
            Model::from_json(black_box(&bytes)).map_err(|error| format!("{label}: {error}"))?;
        let parsed = Instant::now();
        let report = solve(black_box(&model)).map_err(|error| format!("{label}: {error}"))?;
        let solved = Instant::now();
        let written = serde_json::to_vec(black_box(&report))?;
        let end = Instant::now();
        match &first {
            None => first = Some(written),
            Some(expected) if *expected != written => {
                return Err(
                    format!("{label}: repetition {run} produced a different run report").into(),
                );
            }
            Some(_) => {}
        }
        if run >= warmup {
            samples[0].push(parsed - start);
            samples[1].push(solved - parsed);
            samples[2].push(end - solved);
        }
        last = Some(report);
    }
    let report = last.expect("parse_args requires repeat >= 1, so the loop ran");
    let timings = ["parse_and_validate", "solve", "write_report"]
        .into_iter()
        .zip(samples)
        .map(|(step, durations)| statistics(step, durations))
        .collect();
    Ok(ModelResult {
        model: label,
        model_sha256: report.model_sha256.clone(),
        stop_reason: report.stop_reason,
        stages: report
            .convergence
            .iter()
            .map(|stage| StageWork {
                stage: stage.stage.clone(),
                algorithm: stage.algorithm.clone(),
                iterations: stage.iterations,
            })
            .collect(),
        timings,
        peak_rss_bytes: peak_resident_bytes(),
    })
}

fn statistics(step: &str, mut durations: Vec<Duration>) -> Timing {
    durations.sort();
    let n = durations.len();
    // The mean of the two middle samples for an even count, so the median is not biased up.
    let median = if n % 2 == 1 {
        durations[n / 2].as_secs_f64()
    } else {
        (durations[n / 2 - 1].as_secs_f64() + durations[n / 2].as_secs_f64()) / 2.0
    };
    Timing {
        step: step.to_owned(),
        min_s: durations[0].as_secs_f64(),
        median_s: median,
        max_s: durations[n - 1].as_secs_f64(),
    }
}

/// `VmHWM` of `/proc/self/status` in bytes; `None` where the file does not exist (not Linux).
fn peak_resident_bytes() -> Option<u64> {
    let status = std::fs::read_to_string("/proc/self/status").ok()?;
    let line = status.lines().find(|line| line.starts_with("VmHWM:"))?;
    let kib: u64 = line
        .trim_start_matches("VmHWM:")
        .trim()
        .strip_suffix("kB")?
        .trim()
        .parse()
        .ok()?;
    Some(kib * 1024)
}

fn environment() -> Environment {
    let os_release = std::fs::read_to_string("/etc/os-release")
        .ok()
        .and_then(|text| {
            text.lines()
                .find_map(|line| line.strip_prefix("PRETTY_NAME="))
                .map(|name| name.trim_matches('"').to_owned())
        });
    let cpu = std::fs::read_to_string("/proc/cpuinfo")
        .ok()
        .and_then(|text| {
            text.lines()
                .find(|line| line.starts_with("model name"))
                .and_then(|line| line.split_once(':'))
                .map(|(_, name)| name.trim().to_owned())
        });
    Environment {
        caekit_version: env!("CARGO_PKG_VERSION").to_owned(),
        profile: if cfg!(debug_assertions) {
            "debug"
        } else {
            "release"
        }
        .to_owned(),
        rustc: env!("CAEKIT_BENCH_RUSTC").to_owned(),
        operating_system: std::env::consts::OS.to_owned(),
        architecture: std::env::consts::ARCH.to_owned(),
        os_release,
        cpu,
        available_cpus: std::thread::available_parallelism().ok().map(usize::from),
    }
}

/// Runs one model or case in a fresh copy of this executable and reads its result line.
fn measure_in_child<T: DeserializeOwned>(
    path: &Path,
    direct: bool,
    repeat: usize,
    warmup: usize,
) -> Result<T> {
    let mut command = Command::new(std::env::current_exe()?);
    command.arg(CHILD_FLAG);
    if direct {
        command.arg("--direct");
    }
    let output = command
        .args([
            "--repeat",
            &repeat.to_string(),
            "--warmup",
            &warmup.to_string(),
        ])
        .arg(path)
        .output()?;
    if !output.status.success() {
        let stderr = String::from_utf8_lossy(&output.stderr);
        let stderr = stderr.trim().trim_start_matches("caekit-bench: ");
        // A child that a signal stopped writes nothing, so the path and the exit status are
        // always added to whatever the child said.
        let detail = if stderr.is_empty() {
            String::new()
        } else {
            format!(": {stderr}")
        };
        return Err(format!(
            "{}: measuring process failed ({}){detail}",
            path.display(),
            output.status
        )
        .into());
    }
    serde_json::from_slice(&output.stdout).map_err(|error| {
        format!(
            "{}: unreadable result from the measuring process: {error}",
            path.display()
        )
        .into()
    })
}

fn format_seconds(seconds: f64) -> String {
    let (value, unit) = if seconds >= 1.0 {
        (seconds, "s")
    } else if seconds >= 1e-3 {
        (seconds * 1e3, "ms")
    } else {
        (seconds * 1e6, "µs")
    };
    let digits = if value >= 100.0 {
        0
    } else if value >= 10.0 {
        1
    } else {
        2
    };
    format!("{value:.digits$} {unit}")
}

fn format_mib(bytes: u64) -> String {
    format!("{:.1} MiB", bytes as f64 / (1024.0 * 1024.0))
}

fn format_memory(bytes: Option<u64>) -> String {
    bytes.map_or_else(|| "not measured on this OS".to_owned(), format_mib)
}

/// The median and, in brackets, the minimum of a timing.
fn format_timing(timing: &Timing) -> String {
    format!(
        "{} ({})",
        format_seconds(timing.median_s),
        format_seconds(timing.min_s)
    )
}

/// The first line of a Markdown result: the version, the profile and the environment.
fn environment_line(env: &Environment) -> String {
    let mut out = String::new();
    out.push_str(&format!(
        "caekit-bench {} · {} profile · {} · {} {}",
        env.caekit_version, env.profile, env.rustc, env.operating_system, env.architecture
    ));
    if let Some(os) = &env.os_release {
        out.push_str(&format!(" · {os}"));
    }
    if let Some(cpu) = &env.cpu {
        out.push_str(&format!(" · {cpu}"));
    }
    if let Some(cpus) = env.available_cpus {
        out.push_str(&format!(" · {cpus} logical CPUs available, 1 used"));
    }
    out
}

fn markdown(report: &BenchReport) -> String {
    let mut out = environment_line(&report.environment);
    out.push_str(&format!(
        "\n{} timed repetitions after {} warm-up runs per model, each model in its own process. Times are medians; the minimum follows in brackets.\n\n",
        report.repeat, report.warmup
    ));
    out.push_str("| Model | Parse and validate | Solve | Write report | Iterations per stage | Peak resident memory of the process |\n");
    out.push_str("| --- | --- | --- | --- | --- | --- |\n");
    for model in &report.models {
        let times: Vec<String> = model.timings.iter().map(format_timing).collect();
        let stages: Vec<String> = model
            .stages
            .iter()
            .map(|stage| format!("{} {}", stage.stage, stage.iterations))
            .collect();
        let memory = format_memory(model.peak_rss_bytes);
        let name = Path::new(&model.model).file_name().map_or_else(
            || model.model.clone(),
            |name| name.to_string_lossy().into_owned(),
        );
        let flag = if model.stop_reason == StopReason::Converged {
            ""
        } else {
            " (not converged)"
        };
        out.push_str(&format!(
            "| `{name}`{flag} | {} | {} | {} | {} | {memory} |\n",
            times[0],
            times[1],
            times[2],
            stages.join(", ")
        ));
    }
    out
}

fn run() -> Result<ExitCode> {
    let args: Vec<OsString> = std::env::args_os().skip(1).collect();
    let Some(options) = parse_args(&args)? else {
        println!("{USAGE}");
        return Ok(ExitCode::SUCCESS);
    };
    if options.direct {
        return run_direct(options);
    }
    if options.child {
        let result = measure(&options.models[0], options.repeat, options.warmup)?;
        println!("{}", serde_json::to_string(&result)?);
        return Ok(ExitCode::SUCCESS);
    }
    let models = if options.models.is_empty() {
        reference_models()?
    } else {
        options.models
    };
    let mut results: Vec<ModelResult> = Vec::with_capacity(models.len());
    for path in &models {
        results.push(measure_in_child(
            path,
            false,
            options.repeat,
            options.warmup,
        )?);
    }
    let converged = results
        .iter()
        .all(|model| model.stop_reason == StopReason::Converged);
    let report = BenchReport {
        schema_version: BENCH_SCHEMA_VERSION,
        environment: environment(),
        repeat: options.repeat,
        warmup: options.warmup,
        models: results,
    };
    if options.json {
        println!("{}", serde_json::to_string_pretty(&report)?);
    } else {
        print!("{}", markdown(&report));
    }
    if !converged {
        eprintln!("caekit-bench: at least one model stopped without convergence");
        return Ok(ExitCode::from(2));
    }
    Ok(ExitCode::SUCCESS)
}

fn run_direct(options: Options) -> Result<ExitCode> {
    let case = |name: &PathBuf| {
        name.to_str()
            .and_then(direct::case)
            .expect("parse_args accepts only known case names")
    };
    if options.child {
        let result = direct::measure(case(&options.models[0]), options.repeat, options.warmup)?;
        println!("{}", serde_json::to_string(&result)?);
        return Ok(ExitCode::SUCCESS);
    }
    let cases: Vec<&direct::Case> = if options.models.is_empty() {
        direct::CASES.iter().collect()
    } else {
        options.models.iter().map(case).collect()
    };
    let mut results = Vec::with_capacity(cases.len());
    for case in cases {
        results.push(measure_in_child(
            Path::new(case.id),
            true,
            options.repeat,
            options.warmup,
        )?);
    }
    let report = direct::DirectReport {
        schema_version: direct::DIRECT_SCHEMA_VERSION,
        environment: environment(),
        repeat: options.repeat,
        warmup: options.warmup,
        cases: results,
    };
    if options.json {
        println!("{}", serde_json::to_string_pretty(&report)?);
    } else {
        print!("{}", direct::markdown(&report));
    }
    Ok(ExitCode::SUCCESS)
}

fn main() -> ExitCode {
    match run() {
        Ok(code) => code,
        Err(error) => {
            eprintln!("caekit-bench: {error}");
            ExitCode::FAILURE
        }
    }
}
