# Benchmarks

`caekit-bench` measures the reference path on model files, and with `--ordering` the
structural steps of the sparse direct solver on generated matrices
([below](#ordering-and-symbolic-analysis)). The [roadmap](ROADMAP.md#priorities)
puts accuracy first and speed second, and this page is where measured speed is recorded.
[AGENTS.md section 4](../AGENTS.md#4-evidence) says what a recorded figure must state.

## Run

From the repository root:

```sh
cargo run --release --locked -p caekit-bench
cargo run --release --locked -p caekit-bench -- --repeat 50 --warmup 5 examples/elastic_solid.json
cargo run --release --locked -p caekit-bench -- --json
cargo run --release --locked -p caekit-bench -- --ordering
```

| Option | Meaning |
| --- | --- |
| `--repeat N` | Timed repetitions per model; default 20, at least 1 |
| `--warmup N` | Untimed repetitions before them; default 3, may be 0 |
| `--json` | Write the result as a JSON document instead of a Markdown table |
| `--ordering` | Measure the [ordering and symbolic analysis](#ordering-and-symbolic-analysis) of generated matrices instead of model files; case names may follow |
| `--help` | Print the usage |

Without model files, it measures every `.json` file of `examples/` in name order. The
Markdown table can be pasted into this page. Exit code 0 means every model converged, 2 that at least one
stopped without convergence, and 1 an argument, model or I/O error.

## What is measured

| Quantity | How |
| --- | --- |
| Parse and validate | Wall time of `Model::from_json` on the bytes of the file, which are read before timing starts |
| Solve | Wall time of `caekit::solve` |
| Write report | Wall time of serializing the run report to compact JSON in memory |
| Iterations per stage | `iterations` of each `Convergence` of the run report |
| Peak resident memory of the process | `VmHWM` of `/proc/self/status` after the last repetition, on Linux only. It counts every page the process touched, including those of the executable and the runtime, so it is an upper bound and not the memory of the model alone. |
| Environment | caekit version, build profile, `rustc --version` of the compiler that built the harness, operating system and architecture; on Linux also `PRETTY_NAME` of `/etc/os-release`, the first `model name` of `/proc/cpuinfo` (absent on processors whose kernel does not report one) and the available logical CPUs |

- Each model runs in a fresh child process, so its peak memory never includes another model.
- Warm-up repetitions run first and are not timed. The table gives the median of the timed
  repetitions and, in brackets, the minimum. The JSON document also has the maximum.
- Every repetition must produce the same report, byte for byte. A difference is an error,
  because a non-deterministic solve has no stable time to measure.
- The library crates have no clock. The harness can only time the public steps above, not
  the numerical stages inside `solve`. Iteration counts are the per-stage measure: they are
  deterministic, so they show a change of work that the clock cannot resolve.
- The memory of the model alone would need a counting allocator. Implementing `GlobalAlloc`
  needs `unsafe`, which [AGENTS.md](../AGENTS.md#code) forbids outside the binding crates.

## Reference models

Measured on 2026-11-30 with the change that adds this page and `caekit-bench`; the library
crates and the reference models are unchanged from commit `413324d`. Release profile,
rustc 1.97.0 (2d8144b78 2026-07-07). The machine was a shared cloud virtual machine: Intel
Xeon Processor @ 2.10GHz, 4 logical CPUs available and 1 used, Ubuntu 24.04.5 LTS, Linux
kernel 6.18.44. The command was `cargo run --release --locked -p caekit-bench`, with the
defaults of 20 timed repetitions after 3 warm-up runs.

| Model | Parse and validate | Solve | Write report | Iterations per stage | Peak resident memory of the process |
| --- | --- | --- | --- | --- | --- |
| `axial_bar.json` | 8.72 µs (7.24 µs) | 9.06 µs (7.29 µs) | 4.00 µs (2.88 µs) | elastic_equilibrium 5 | 3.7 MiB |
| `cooling_channel.json` | 77.0 µs (68.2 µs) | 117 µs (107 µs) | 34.8 µs (30.1 µs) | unit_gradient_axial_momentum 16, coupled_wall_coolant_energy 8 | 3.7 MiB |
| `elastic_solid.json` | 38.4 µs (25.7 µs) | 49.2 µs (37.4 µs) | 12.0 µs (8.77 µs) | solid_elastic_equilibrium 12 | 3.8 MiB |
| `heat_conduction.json` | 38.4 µs (32.5 µs) | 28.4 µs (24.8 µs) | 7.24 µs (6.17 µs) | solid_heat_conduction 1 | 3.8 MiB |
| `laminar_channel.json` | 17.8 µs (16.7 µs) | 34.0 µs (33.2 µs) | 7.04 µs (6.50 µs) | unit_gradient_axial_momentum 16 | 3.5 MiB |
| `multimaterial_heat_conduction.json` | 58.6 µs (45.9 µs) | 45.0 µs (39.4 µs) | 10.5 µs (9.46 µs) | solid_heat_conduction 3, solid_interface_equilibration 1 | 3.9 MiB |
| `thermoelastic_solid.json` | 31.7 µs (29.3 µs) | 41.1 µs (38.4 µs) | 12.1 µs (10.4 µs) | solid_heat_conduction 0, solid_elastic_equilibrium 4 | 3.8 MiB |

### How far these times can be trusted

The same command was run a second time, directly after the first. The iterations of every
stage were identical, and the peak memory differed by at most 0.2 MiB. The median times
moved in both directions. Each cell gives the first and the second median and, in
brackets, the larger divided by the smaller, computed from the medians as printed:

| Model | Parse and validate | Solve | Write report |
| --- | --- | --- | --- |
| `axial_bar.json` | 8.72 µs → 13.2 µs (1.51) | 9.06 µs → 12.5 µs (1.38) | 4.00 µs → 4.69 µs (1.17) |
| `cooling_channel.json` | 77.0 µs → 78.9 µs (1.02) | 117 µs → 118 µs (1.01) | 34.8 µs → 33.9 µs (1.03) |
| `elastic_solid.json` | 38.4 µs → 45.4 µs (1.18) | 49.2 µs → 59.4 µs (1.21) | 12.0 µs → 13.4 µs (1.12) |
| `heat_conduction.json` | 38.4 µs → 29.1 µs (1.32) | 28.4 µs → 22.0 µs (1.29) | 7.24 µs → 6.23 µs (1.16) |
| `laminar_channel.json` | 17.8 µs → 30.4 µs (1.71) | 34.0 µs → 49.3 µs (1.45) | 7.04 µs → 9.88 µs (1.40) |
| `multimaterial_heat_conduction.json` | 58.6 µs → 49.2 µs (1.19) | 45.0 µs → 40.9 µs (1.10) | 10.5 µs → 9.68 µs (1.08) |
| `thermoelastic_solid.json` | 31.7 µs → 54.2 µs (1.71) | 41.1 µs → 64.1 µs (1.56) | 12.1 µs → 17.3 µs (1.43) |

Two conclusions follow:

- On this machine, the medians of unchanged code moved between two consecutive runs by up
  to a factor of 1.71 for parsing, 1.56 for solving and 1.43 for writing the report. A
  smaller difference between two runs is not a measurement. Compare iteration counts, which
  are deterministic, or measure both versions in alternation on a quiet machine.
- The reference models solve in about 9 to 120 µs, which is comparable to the time it takes
  to parse them, so the solve does not dominate what is measured. Speed decisions, such as
  when the direct solver needs its supernodal stage, need larger benchmark models.
  [Priority 2 of the roadmap](ROADMAP.md#2-verification-and-benchmarking)
  lists them.

## Ordering and symbolic analysis

`caekit-bench --ordering` measures the first stage of the in-house direct solver
([roadmap, priority 1](ROADMAP.md#1-numerical-core-maturation)) on generated matrices of the
[conformance suite](conformance.md#2a-generated-families-no-data-no-licence-all-reference-answers-derived),
because no model uses the direct solver yet. Each case runs in its own process, as a model
does. Per repetition, from a `SparseAssembly` built before timing starts, it times three
steps:

| Step | What is timed |
| --- | --- |
| Pattern | `SparseAssembly::pattern`: the symmetrized structural pattern |
| Order | `approximate_minimum_degree` on that pattern |
| Analyze | `SymbolicFactorization::analyze`: elimination tree and column counts |

Every repetition must give the same ordering and factor structure; a difference is an
error. The entries of L are deterministic and equal the golden values of
`crates/caekit-conformance/tests/ordering.rs`, so they show a change of the ordering
independently of the clock. The JSON document (`--ordering --json`) has its own
`schema_version` 1 and lists `cases` instead of `models`.

Measured on 2026-12-02 with the change that adds the ordering, on top of commit `b2cb247`,
with `cargo run --release --locked -p caekit-bench -- --ordering` (20 timed repetitions after
3 warm-up runs). Release profile, rustc 1.97.0 (2d8144b78 2026-07-07). The machine was a
shared cloud virtual machine: Intel Xeon Processor @ 2.10GHz, 4 logical CPUs available and 1
used, Ubuntu 24.04.5 LTS, Linux kernel 6.18.44.

| Case | Rows | Edges of A | Entries of L below the diagonal | Pattern | Order | Analyze | Peak resident memory of the process |
| --- | --- | --- | --- | --- | --- | --- | --- |
| G1 Kuhn Laplacian, k = 16 (`g1-k16`) | 3375 | 21014 | 404731 | 3.00 ms (2.71 ms) | 9.31 ms (8.95 ms) | 2.07 ms (2.02 ms) | 17.5 MiB |
| G1 Kuhn Laplacian, k = 32 (`g1-k32`) | 29791 | 197190 | 12552726 | 36.1 ms (33.6 ms) | 104 ms (98.4 ms) | 49.0 ms (47.3 ms) | 116.1 MiB |
| G3 five-tet Laplacian, k = 16 (`g3-k16`) | 3375 | 18270 | 211246 | 2.89 ms (2.34 ms) | 11.0 ms (9.27 ms) | 1.35 ms (1.22 ms) | 14.8 MiB |
| G3 five-tet Laplacian, k = 32 (`g3-k32`) | 29791 | 170190 | 6860651 | 27.7 ms (26.4 ms) | 117 ms (112 ms) | 28.9 ms (28.5 ms) | 92.7 MiB |
| G2 7-point Laplacian, k = 16 (`g2-3d-k16`) | 4096 | 11520 | 285515 | 1.55 ms (1.49 ms) | 12.4 ms (12.1 ms) | 1.32 ms (1.27 ms) | 6.6 MiB |
| G2 7-point Laplacian, k = 32 (`g2-3d-k32`) | 32768 | 95232 | 7574286 | 14.9 ms (14.0 ms) | 138 ms (122 ms) | 30.8 ms (28.8 ms) | 30.5 MiB |
| G4 free elastic stiffness, k = 16 (`g4-k16`) | 14739 | 293955 | 7069920 | 62.1 ms (56.8 ms) | 22.0 ms (20.9 ms) | 27.3 ms (26.9 ms) | 107.4 MiB |

- The peak memory includes generating the matrix in the same process; G1, G3 and G4 build a
  tetrahedral mesh first, G2 does not.
- G4 has three unknowns per vertex. The ordering merges them into supervariables, so it
  orders 14739 rows faster than G1 orders 3375.
- The time noise of [the reference models](#how-far-these-times-can-be-trusted) applies here
  too; the entries of L do not move.

## Recording a result

- Give the date, the commit, the command, and the environment line that the harness prints.
- For a change that is meant to be faster, measure the version before and after it on the
  same machine, and give both tables.
- A change that slows a recorded benchmark states the measured cost and the reason
  ([Priorities](ROADMAP.md#priorities)).
