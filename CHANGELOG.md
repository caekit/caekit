# Changelog

All notable changes to CAEKit are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the versions follow
[Semantic Versioning](https://semver.org/spec/v2.0.0.html). Every crate and package of the
workspace carries the same version. Before 1.0 a minor version may change the Rust API;
version 1 of the model document keeps its meaning across all of them.

## [Unreleased]

### Added

- Versioned model document (schema version 1) with strict decoding: unknown versions,
  fields, physics kinds and condition kinds are errors. A value that fails validation is
  named by its JSON path; a structural error is reported by the JSON parser without a
  path.
- Run report (schema version 1) with the SHA-256 identity of the typed model, mesh
  metrics, execution record, convergence evidence with a recomputed true residual, signed
  conservation balances and the requested quantities with units and sample positions.
- Physics kinds `axial_bar`, `laminar_channel`, `cooling_channel`, `elastic_solid`,
  `heat_conduction`, `multimaterial_heat_conduction` and `thermoelastic_solid`, each
  verified against an analytical reference.
- Rust crates `caekit`, `caekit-mechanics`, `caekit-fluids`, `caekit-thermal`,
  `caekit-mesh`, `caekit-numerics` and `caekit-types`, with documentation of every public
  item.
- `caekit-cli`: the `caekit` command with `check` and `run`, and exit codes 0, 1 and 2 for
  a converged run, an error and a run that stopped without convergence.
- Python package `caekit`: `solve` and `check` for mappings, JSON text, bytes and paths,
  with `InvalidModelError` and `CalculationError`.
- npm package `caekit-wasm` for Node.js and browsers: `solve`, `check` and `version`, with
  TypeScript declarations of the result document.
- Native and WASI builds that agree to a relative 1e-10 on every reference model. Their
  reports are bitwise identical apart from the execution record, because residual norms and
  mesh edge lengths use only correctly rounded operations instead of `f64::hypot`.
- `caekit-bench`, an unpublished benchmark harness. For each model file, it records the
  wall time of parsing, solving and writing the report, the iterations of each stage, the
  peak resident memory of the process on Linux and the environment, and it rejects a run whose report differs between
  repetitions. The method and the first results are in `docs/benchmarks.md`.
- `caekit-numerics`: the structural steps of a sparse direct solver. `SymmetricPattern`
  (also from `SparseAssembly::pattern`) holds the symmetrized structural pattern,
  `approximate_minimum_degree` computes a fill-reducing `Permutation`, and
  `SymbolicFactorization` gives the elimination tree and the column counts of the factor.
  They use integer arithmetic only and are bitwise identical natively and under WASI.
- `caekit-numerics`: `SparseAssembly::solve_direct` and `LdltFactorization`, a simplicial
  LDLᵀ direct solve of symmetric positive definite systems with refinement by the rule of
  LAPACK DGERFS, a condition estimate of the equilibrated matrix (Higham's algorithm, as
  LAPACK DLACN2), and acceptance by the componentwise backward error and the normwise ratios
  of LAPACK, all on the original system. A row solved exactly counts 0 in the componentwise
  backward error, here and in the conformance suite's C3. A pivot that is not positive, an estimated reciprocal
  condition number below 2⁻⁵³ or an inaccurate answer refuses the solve with no field. No
  physics kind uses it yet. `caekit-bench --direct` measures every stage on generated
  matrices. On every system that the reference models solve with the conjugate gradient, it
  agrees with the conjugate gradient within a rigorous bound.
- `caekit-numerics`: the feature `system-capture`, off by default and for tests only, whose
  `capture` records the systems that the conjugate gradient solves on the calling thread. It
  never changes a result.
- `caekit-numerics`: `SparseAssembly::solve_quasidefinite` and `UnknownSign`, a regularized
  quasidefinite LDLᵀ for symmetric indefinite systems whose unknowns the caller declares
  positive or negative, such as saddle point and constraint systems. It refines and judges the
  answer on the original system, and refuses a singular system even with a consistent
  right-hand side, by inverse iteration with the regularized matrix. Systems whose
  equilibrated inverse exceeds about 10⁶ in norm are refused: a documented limit of the
  regularization. No physics kind uses it yet; `caekit-bench --direct` measures it on
  generated saddle point systems.
- `caekit-numerics`: `SparseAssembly::solve_lu`, `solve_lu_ordered`, `lu_column_order` and
  `LuFactorization`, a left-looking sparse LU with threshold partial pivoting for square,
  possibly nonsymmetric systems, with power-of-two equilibration, the column order of the
  pattern of AᵀA, refinement and acceptance on the original system, an RCOND estimate from
  solves with A and Aᵀ, and a singularity test against the backward-error bound of the
  factors. `FactorizationError` gains `ColumnBreakdown` and `Growth`; the record gains the
  optional fields `pivot_breakdown_column` and `reciprocal_pivot_growth`. No physics kind uses
  it yet; `caekit-bench --direct` measures it. Each entry of `Â` is scaled by one exact power
  of two, so an entry far below its row's largest no longer switches the equilibration off.
  The singularity tests of the LU and the quasidefinite solve form their start vector in
  binary64, so wasm32 agrees with native, and no longer overflows, beyond 65 535 unknowns.
- The direct solves and the conformance criterion C3 use the sparse backward error of
  Arioli, Demmel and Duff (ω = max(ω₁, ω₂)), so that a homogeneous constraint row no longer
  pins ω at 1. τᵢ is formed so that it overflows only when its exact value does, and a
  denominator that overflows is replaced by `f64::MAX`, an underestimate, so that ω stays an
  upper bound: a representable answer near the overflow threshold is no longer refused with a
  NaN ω, and a wrong one is still refused. The optional record fields `backward_error_omega2` and
  `static_regularization` report its second part and the regularization.
- `Convergence::new`, and the optional record fields `pivot_breakdown_row`,
  `reciprocal_condition_estimate` and `componentwise_backward_error` of a direct solve in the
  run report and its TypeScript declarations. They are omitted when they do not apply, so
  existing reports do not change. Code that builds a `Convergence` with a struct literal must
  set them.
- `caekit-conformance`, an unpublished conformance suite of the core layer. It judges every
  solver run on a generated problem from the original matrix as a verified answer, an
  honest refusal or a wrong answer, with acceptance ratios taken from the LAPACK test
  routines, and it tests the Jacobi-preconditioned conjugate gradient on the generated
  families G1 to G9 natively and under WASI. The criteria, problems and measured figures
  are in `docs/conformance.md`.
- Documentation for evaluating and adopting CAEKit: `docs/VISION.md` (mission, users,
  scope and non-goals), `docs/CAPABILITIES.md` (the engineering problems solved today with
  their inputs, outputs, supported and unsupported conditions and verification evidence,
  and what is planned; `elastic_solid` is listed as experimental until its error in
  bending is measured), `docs/examples.md` (worked examples in Rust, Python and
  JavaScript, each checked against a closed-form value and executed by the tests, and a
  shell batch script whose exit codes the command-line tests cover) and
  `llms.txt`, an index of the documentation for AI tools.
- `scripts/check-docs.mjs` fails when a physics kind lacks a status row or a section that
  links its physics page in `docs/CAPABILITIES.md`, or an entry in `llms.txt` that links
  its physics page; when either file names a kind that does not exist; and when a link of
  `llms.txt` names a missing file or heading.

### Changed

- The README and the package descriptions present CAEKit as a general-purpose, embeddable
  engineering simulation library, organised by the engineering problems it solves.
- `docs/ROADMAP.md` is ordered by eight priorities, from maturing the existing capabilities
  to optional graphical interfaces, with acceptance criteria for every new capability. The
  comparison with a commercial suite moved to a technical reference section. No decision,
  prerequisite or open decision was dropped.
- `docs/ROADMAP.md` is ordered by seven priorities: numerical core maturation,
  verification and benchmarking, ten release capabilities, API and integration,
  documentation and executable examples, release 0.1.0, and expansion after the release.
  Release 0.1.0 requires ten capabilities (linear elastic deformation, stress and strain
  analysis, steady-state and transient heat transfer, thermal expansion, modal analysis,
  pressure drop analysis, 2D laminar flow, electrostatic analysis and conjugate heat
  transfer), each with a minimum scope, its limits, dependencies and acceptance criteria.
  The maintainer's decisions R1 to R6 are recorded: linear tetrahedra only in 0.1.0 with
  an accuracy-cost baseline, a per-mode energy balance for modal analysis, Taylor-Hood
  laminar flow open to a later finite-volume method, an optional Reynolds limit for
  pressure drop, `cooling_channel` as the conjugate heat transfer of 0.1.0, and backward
  Euler with results at requested times for transient heat transfer. A new principle, the
  required accuracy at minimum cost, is stated in the roadmap and `docs/VISION.md`: 0.1.0
  offers one method per capability and no method selection, and advanced methods
  (quadratic tetrahedra, higher-order and adaptive time stepping, other model dimensions
  and flow methods) arrive after the release together with their benchmark-driven
  automatic selection. The open decision on the convergence of non-iterative stages is
  settled: every stage keeps the common `Convergence` record, and each method adds its own
  verification metrics in optional, documented fields, so no open decision blocks the
  release any more. `docs/CAPABILITIES.md` shows the status of each
  release capability today.

[Unreleased]: https://github.com/caekit/caekit/commits/master
