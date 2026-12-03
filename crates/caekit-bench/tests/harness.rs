//! The `caekit-bench` executable on the reference models: the JSON result document, the
//! Markdown table, and the exit codes for bad arguments and bad models; and its `--direct`
//! mode on generated matrices.
//!
//! The harness starts child processes, which WASI cannot do, so these tests are native only,
//! like the command-line tests.
#![cfg(not(target_family = "wasm"))]

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use caekit::{Model, solve};
use serde_json::Value;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn bench(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_caekit-bench"))
        .current_dir(root())
        .args(args)
        .output()
        .expect("the caekit-bench executable starts")
}

fn stderr(output: &Output) -> String {
    String::from_utf8_lossy(&output.stderr).into_owned()
}

#[test]
fn json_result_matches_the_run_report() {
    let output = bench(&[
        "--repeat",
        "3",
        "--warmup",
        "1",
        "--json",
        "examples/cooling_channel.json",
    ]);
    assert!(output.status.success(), "{}", stderr(&output));
    let result: Value = serde_json::from_slice(&output.stdout).expect("JSON result document");
    assert_eq!(result["schema_version"], 1);
    assert_eq!(result["repeat"], 3);
    assert_eq!(result["warmup"], 1);
    let env = &result["environment"];
    assert_eq!(env["caekit_version"], env!("CARGO_PKG_VERSION"));
    assert!(
        env["rustc"]
            .as_str()
            .is_some_and(|rustc| rustc.starts_with("rustc ")),
        "{env}"
    );
    assert!(["debug", "release"].contains(&env["profile"].as_str().unwrap_or_default()));

    let model =
        Model::from_json(&std::fs::read(root().join("examples/cooling_channel.json")).unwrap())
            .unwrap();
    let report = solve(&model).unwrap();
    let [measured] = result["models"].as_array().expect("models list").as_slice() else {
        panic!("one model was measured: {result}");
    };
    assert_eq!(measured["model"], "examples/cooling_channel.json");
    assert_eq!(measured["model_sha256"], report.model_sha256.as_str());
    assert_eq!(measured["stop_reason"], "converged");
    let stages = measured["stages"].as_array().expect("stages list");
    assert_eq!(stages.len(), report.convergence.len());
    for (stage, expected) in stages.iter().zip(&report.convergence) {
        assert_eq!(stage["stage"], expected.stage.as_str());
        assert_eq!(stage["algorithm"], expected.algorithm.as_str());
        assert_eq!(stage["iterations"], expected.iterations);
    }

    let timings = measured["timings"].as_array().expect("timings list");
    let steps: Vec<_> = timings
        .iter()
        .map(|timing| timing["step"].as_str().unwrap())
        .collect();
    assert_eq!(steps, ["parse_and_validate", "solve", "write_report"]);
    for timing in timings {
        let [min, median, max] =
            ["min_s", "median_s", "max_s"].map(|key| timing[key].as_f64().unwrap());
        assert!(0.0 <= min && min <= median && median <= max, "{timing}");
    }

    let peak = &measured["peak_rss_bytes"];
    if cfg!(target_os = "linux") {
        assert!(
            peak.as_u64().is_some_and(|bytes| bytes > 0),
            "Linux reports VmHWM: {peak}"
        );
    } else {
        assert!(peak.is_null(), "{peak}");
    }
}

#[test]
fn table_lists_every_reference_model() {
    let output = bench(&["--repeat", "1", "--warmup", "0"]);
    assert!(output.status.success(), "{}", stderr(&output));
    let table = String::from_utf8(output.stdout).unwrap();
    assert!(
        table.contains("| Model | Parse and validate | Solve | Write report |"),
        "{table}"
    );
    let mut names: Vec<_> = std::fs::read_dir(root().join("examples"))
        .unwrap()
        .map(|entry| entry.unwrap().file_name().into_string().unwrap())
        .filter(|name| name.ends_with(".json"))
        .collect();
    names.sort();
    let rows: Vec<_> = table
        .lines()
        .filter(|line| line.starts_with("| `"))
        .collect();
    assert_eq!(rows.len(), names.len(), "{table}");
    for (row, name) in rows.iter().zip(&names) {
        assert!(
            row.starts_with(&format!("| `{name}` |")),
            "{row} should describe {name}"
        );
    }
}

#[test]
fn rejects_bad_arguments() {
    for (args, message) in [
        (&["--repeat", "0"][..], "--repeat must be at least 1"),
        (&["--warmup", "x"][..], "--warmup needs a whole number"),
        (&["--repeat"][..], "--repeat needs a value"),
        (&["--fast"][..], "unknown option --fast"),
        (&["examples/missing.json"][..], "examples/missing.json"),
    ] {
        let output = bench(args);
        assert_eq!(output.status.code(), Some(1), "{args:?}");
        assert!(
            stderr(&output).contains(message),
            "{args:?}: {}",
            stderr(&output)
        );
    }
    let largest = usize::MAX.to_string();
    let output = bench(&["--warmup", &largest, "examples/axial_bar.json"]);
    assert_eq!(output.status.code(), Some(1));
    assert!(
        stderr(&output).contains("exceed the largest count"),
        "{}",
        stderr(&output)
    );
}

/// A model whose solve is limited to one iteration stops without convergence. It is still
/// measured and marked, the other models are measured too, and the exit code is 2.
#[test]
fn marks_a_run_without_convergence() {
    let mut model: Value =
        serde_json::from_slice(&std::fs::read(root().join("examples/elastic_solid.json")).unwrap())
            .unwrap();
    model["linear_solver"] = serde_json::json!({
        "relative_residual_tolerance": 1e-12,
        "absolute_residual_tolerance": 0.0,
        "max_iterations": 1
    });
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("bench_unconverged.json");
    std::fs::write(&path, serde_json::to_vec(&model).unwrap()).unwrap();
    let output = bench(&[
        "--repeat",
        "1",
        "--warmup",
        "0",
        path.to_str().unwrap(),
        "examples/axial_bar.json",
    ]);
    assert_eq!(output.status.code(), Some(2), "{}", stderr(&output));
    assert!(stderr(&output).contains("at least one model stopped without convergence"));
    let table = String::from_utf8(output.stdout).unwrap();
    assert!(
        table.contains("| `bench_unconverged.json` (not converged) |"),
        "{table}"
    );
    assert!(table.contains("| `axial_bar.json` |"), "{table}");
}

/// An argument that is not UTF-8 is a file name, not a reason to panic: the harness reports
/// the missing file with exit code 1. This needs no such file to exist, so it runs on every Unix.
#[cfg(unix)]
#[test]
fn reports_a_missing_file_whose_name_is_not_utf8() {
    use std::os::unix::ffi::OsStrExt;
    let output = Command::new(env!("CARGO_BIN_EXE_caekit-bench"))
        .current_dir(root())
        .arg(std::ffi::OsStr::from_bytes(b"examples/missing_\xff.json"))
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(1), "{}", stderr(&output));
    assert!(
        stderr(&output).contains("examples/missing_"),
        "{}",
        stderr(&output)
    );
}

/// File names are passed to the measuring process as they are, without a UTF-8 conversion.
/// Linux only: the macOS file system refuses to create a name that is not UTF-8
/// (`EILSEQ`, "Illegal byte sequence", seen on the macOS CI runner).
#[cfg(target_os = "linux")]
#[test]
fn measures_a_file_name_that_is_not_utf8() {
    use std::os::unix::ffi::OsStrExt;
    let path = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(std::ffi::OsStr::from_bytes(b"bench_\xff.json"));
    std::fs::copy(root().join("examples/axial_bar.json"), &path).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_caekit-bench"))
        .current_dir(root())
        .args(["--repeat", "1", "--warmup", "0"])
        .arg(&path)
        .output()
        .unwrap();
    assert!(output.status.success(), "{}", stderr(&output));
}

#[test]
fn rejects_an_invalid_model() {
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("bench_invalid_model.json");
    std::fs::write(&path, br#"{"schema_version": 1, "unknown": true}"#).unwrap();
    let output = bench(&[path.to_str().unwrap()]);
    assert_eq!(output.status.code(), Some(1));
    assert!(
        stderr(&output).contains("bench_invalid_model.json"),
        "{}",
        stderr(&output)
    );
}

#[test]
fn help_names_the_options() {
    let output = bench(&["--help"]);
    assert!(output.status.success());
    let help = String::from_utf8(output.stdout).unwrap();
    for option in ["--repeat", "--warmup", "--json", "--direct", "--release"] {
        assert!(help.contains(option), "{help}");
    }
}

#[test]
fn direct_records_the_factor_and_the_refinement() {
    let output = bench(&[
        "--direct", "--repeat", "2", "--warmup", "0", "--json", "g1-k16",
    ]);
    assert!(output.status.success(), "{}", stderr(&output));
    let result: Value = serde_json::from_slice(&output.stdout).expect("JSON result document");
    assert_eq!(result["schema_version"], 1);
    assert_eq!(result["repeat"], 2);
    let [case] = result["cases"].as_array().expect("cases list").as_slice() else {
        panic!("one case was measured: {result}");
    };
    // The same integers as the golden values of the conformance suite (tests/ordering.rs).
    assert_eq!(case["case"], "g1-k16");
    assert_eq!(case["size"], 3375);
    assert_eq!(case["pattern_edges"], 21014);
    assert_eq!(case["factor_lower_entries"], 404731);
    assert!(
        case["refinement_steps"]
            .as_u64()
            .is_some_and(|steps| steps <= 5)
    );
    let steps: Vec<&str> = case["timings"]
        .as_array()
        .expect("timings list")
        .iter()
        .map(|timing| timing["step"].as_str().expect("step name"))
        .collect();
    assert_eq!(
        steps,
        [
            "pattern",
            "order",
            "analyze",
            "factor",
            "refine",
            "solve_direct"
        ]
    );

    let table = bench(&["--direct", "--repeat", "1", "--warmup", "0", "g3-k16"]);
    assert!(table.status.success(), "{}", stderr(&table));
    let table = String::from_utf8(table.stdout).expect("UTF-8 table");
    assert!(
        table.contains("| G3 five-tet Laplacian, k = 16 (`g3-k16`) | 3375 | 18270 | 211246 |"),
        "{table}"
    );
}

#[test]
fn direct_rejects_an_unknown_case() {
    let output = bench(&["--direct", "g1-k99"]);
    assert_eq!(output.status.code(), Some(1));
    assert!(
        stderr(&output).contains("unknown direct-solver case g1-k99"),
        "{}",
        stderr(&output)
    );
}

#[test]
fn direct_measures_a_quasidefinite_case() {
    let output = bench(&[
        "--direct", "--repeat", "1", "--warmup", "0", "--json", "g5-k8",
    ]);
    assert!(output.status.success(), "{}", stderr(&output));
    let result: Value = serde_json::from_slice(&output.stdout).expect("JSON result document");
    let [case] = result["cases"].as_array().expect("cases list").as_slice() else {
        panic!("one case was measured: {result}");
    };
    assert_eq!(case["case"], "g5-k8");
    assert_eq!(case["size"], 1115);
    let steps: Vec<&str> = case["timings"]
        .as_array()
        .expect("timings list")
        .iter()
        .map(|timing| timing["step"].as_str().expect("step name"))
        .collect();
    assert_eq!(
        steps,
        ["pattern", "order", "analyze", "solve_quasidefinite"]
    );
}

#[test]
fn direct_measures_an_lu_case() {
    let output = bench(&[
        "--direct",
        "--repeat",
        "1",
        "--warmup",
        "0",
        "--json",
        "g11-m10000",
    ]);
    assert!(output.status.success(), "{}", stderr(&output));
    let result: Value = serde_json::from_slice(&output.stdout).expect("JSON result document");
    let [case] = result["cases"].as_array().expect("cases list").as_slice() else {
        panic!("one case was measured: {result}");
    };
    assert_eq!(case["case"], "g11-m10000");
    assert_eq!(case["size"], 20000);
    let steps: Vec<&str> = case["timings"]
        .as_array()
        .expect("timings list")
        .iter()
        .map(|timing| timing["step"].as_str().expect("step name"))
        .collect();
    assert_eq!(steps, ["order", "factor", "refine", "solve_lu"]);
}
