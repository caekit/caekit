# Architecture

CAEKit turns a versioned model document into a run report. This page describes how the
workspace is divided, which way dependencies point and where a change belongs.
[AGENTS.md](../AGENTS.md) holds the rules that apply to every change.

## From model to report

1. A surface hands the model to `caekit::Model::from_json` as UTF-8 JSON. The surfaces are
   the Rust API, the `caekit` command-line tool, the Python package and the WebAssembly
   package.
2. `from_json` reads `schema_version` before anything else, decodes the typed model and
   validates geometry, meshes, conditions and the requested outputs. Unknown versions,
   fields and kinds are errors: the JSON parser reports an unknown field or kind without a
   path, an unsupported version is named, and a value that fails validation is named by
   its JSON path ([errors](model.md#errors)). Validation returns a `ModelCheck` with the
   metrics of every mesh.
3. `caekit::solve` dispatches on the `Physics` variant to a domain solver. The solver
   returns a `Solution`: its method name, one `Convergence` per numerical stage, the
   conservation balances and the quantities.
4. `solve` rejects quantities that are not finite, keeps the requested outputs, takes the
   run's stop reason from the first stage that did not converge, hashes the typed model
   and builds the `RunReport` with the `Execution` record of the reference CPU path.
5. The surface writes the report as JSON. [Model and result documents](model.md)

Because every surface exchanges the same two JSON documents, a new physics kind, field
or output reaches the command-line tool and both bindings without a change to them.

## Crates

```text
 caekit-cli     caekit-py     caekit-wasm       surfaces: translate documents, no physics
       \            |            /              (caekit-bench, the benchmark tool, sits here too)
                 caekit                         model, dispatch, coupled cases, run report
       /            |            \
caekit-fluids  caekit-thermal  caekit-mechanics domain solvers
       \            |            /
     caekit-mesh         caekit-numerics        meshes and regions · sparse systems
          |
     caekit-types                               shared values, balances and errors

caekit-conformance, the conformance suite of the core layer, depends directly on
caekit-mesh, caekit-numerics and caekit-types.
```

| Crate | Depends on | Responsibility | Published to |
| --- | --- | --- | --- |
| `caekit-types` | | `Error` and the input checks, `Output`, `Quantity`, `Balance`, `Pressure`, `MaterialSource`, `Solution` | crates.io |
| `caekit-numerics` | | `SparseAssembly`, `ConstrainedSystem`, `LinearSettings`, `Convergence`, `StopReason`; Jacobi-preconditioned conjugate gradient and sparse direct solvers in binary64; the test-only feature `system-capture` | crates.io |
| `caekit-mesh` | `caekit-types` | `LineMesh`, `AxisFrame`, `TetraMesh`, `FaceRegion`, `GeometryRevision`, mesh metrics and quality | crates.io |
| `caekit-fluids` | mesh, numerics, types | Laminar channel momentum, mass flow and pressure recovery | crates.io |
| `caekit-thermal` | mesh, numerics, types | Solid heat conduction for one or several materials; wall conduction and coolant energy transport across nonmatching meshes | crates.io |
| `caekit-mechanics` | mesh, numerics, types | Axial bar, three-dimensional elasticity, thermal expansion from nodal temperatures | crates.io |
| `caekit` | all of the above | `Model`, `Physics`, `solve`, `RunReport`, and the coupled cases in `caekit::physics` | crates.io |
| `caekit-cli` | `caekit` | The `caekit` executable: arguments, file I/O, exit codes | crates.io, GitHub Releases |
| `caekit-bench` | `caekit`; `caekit-conformance` and `caekit-numerics` for `--direct` | The benchmark harness: wall time, iterations and peak memory of the reference path, and of the stages of the sparse direct solver on generated matrices ([benchmarks.md](benchmarks.md)) | Not published |
| `caekit-conformance` | mesh, numerics, types | The conformance suite of the core layer: acceptance criteria, generated problems and the harness that judges a solver run against the original matrix ([conformance.md](conformance.md)) | Not published |
| `caekit-py` | `caekit` | The Python package `caekit` (PyO3, abi3) | PyPI |
| `caekit-wasm` | `caekit` | The npm package `caekit-wasm` (wasm-bindgen) and its TypeScript declarations | npm |

The workspace also holds `docs/` as the unpublished package `caekit-docs`. Its only
content is `doctests.rs`, which compiles the Rust examples of the Markdown pages.

## Layers and their roles

The library is the centre of CAEKit, not any of its interfaces. Each concern has one home,
and the layers above a concern use it only through its public items.

| Concern | Lives in | Holds | Never holds |
| --- | --- | --- | --- |
| Public API | `caekit`: `lib.rs`, `model.rs`, `result.rs` | `Model`, `ModelCheck`, `solve`, `RunReport`, the two schema versions | Host types such as files, Python objects or JavaScript values |
| Physics dispatch and coupling | `caekit::solve`, `Physics` and `caekit::physics` | The choice of solver for a kind; cases that pass data between domains | Discretization or linear algebra of a single domain |
| Domain solvers | `caekit-mechanics`, `caekit-thermal`, `caekit-fluids` | Validation, assembly, recovery and balances of one domain | A dependency on another domain crate |
| Shared numerical methods | `caekit-numerics` | Sparse assembly, constrained systems, iterative solves, convergence records | Physics, units other than those the caller names |
| Mesh and geometry | `caekit-mesh` | Line and tetrahedral meshes, regions, geometry revisions, metrics and quality | Physics |
| Shared values | `caekit-types` | `Error`, `Output`, `Quantity`, `Balance`, `Pressure`, `MaterialSource`, `Solution` | Solvers |
| Language bindings | `caekit-py`, `caekit-wasm` | Conversion between the host and the two JSON documents, error mapping | Physics or numerics |
| Command line | `caekit-cli` | Arguments, file I/O, exit codes | Physics or numerics; a place in the dependencies of the library crates |
| Verification and measurement | `caekit-conformance`, `caekit-bench`, `caekit-docs` | The conformance suite, the benchmark harness and the compiled documentation examples ([Crates](#crates)) | A place in the dependencies of the library crates |

A surface can be added or removed without changing any report. A graphical interface
would be a separate project built on the published packages, outside this repository
([roadmap](ROADMAP.md#optional-graphical-interfaces)). Changes to this layering
that are under consideration, such as a shared finite-element crate, a formats crate or a
coupling layer, are items of the [roadmap](ROADMAP.md#priorities) and do not apply until a
change implements them.

## Rules of the layering

- **Dependencies point downward only.** A domain crate never depends on another domain
  crate. A case that couples two kinds of physics lives in `caekit::physics`:
  `cooling_channel` passes the mass flow of the fluid solve to the thermal solve, and
  `thermoelastic_solid` passes nodal temperatures of the thermal solve to mechanics.
- **`caekit-numerics` knows no physics.** It receives a matrix, a right-hand side and
  stopping settings, and it returns the solution with its convergence record. The caller
  names the stage and the unit of the residual.
- **Library crates are pure computation.** They do no I/O and use no threads, clock,
  environment or random numbers, so they build for `wasm32-unknown-unknown` and give the
  same result on every platform. Ordered collections (`BTreeMap`) keep assembly and
  serialization deterministic. File and process handling belongs to the surfaces.
- **Results use correctly rounded operations.** IEEE 754 fixes the bits of `+`, `−`, `×`,
  `÷` and `sqrt`, but Rust leaves `f64::hypot`, `powi`, `powf` and the transcendental
  functions to the platform's libm. `caekit_numerics::norm` and the edge lengths of
  `caekit-mesh` therefore scale by a power of two and take a square root instead of folding
  with `hypot`. With `hypot`, six of the seven reference reports differed in their last bits
  between the native and the WASI build, including a balance and the cell index of the mesh
  quality. Without it, all seven are bitwise identical apart from the `execution` record
  (both debug builds on x86_64 Linux with rustc 1.97.0, the WASI one run by Node.js, compared with
  `caekit run` on every file in `examples/`). The mesh quality metric still uses `powf`,
  which the open decision on [deterministic math](ROADMAP.md#open-decisions) covers.
- **Surfaces translate.** The command-line tool, the bindings and any future graphical
  interface convert between their host and the two JSON documents and map errors. They
  contain no physics and no numerics.
- **Validation comes before assembly.** A solver may rely on what `validate` established,
  and says so where it does. No model input may cause a panic.
- **Errors name their origin.** `Error::InvalidModel` carries the JSON path of the field,
  and `Error::NonFiniteResult` names the quantity that left the finite binary64 range.

## Where a change belongs

**A new physics kind.**

1. Put the solver in the domain crate that owns the physics. If it couples two domains,
   put the coupling in `crates/caekit/src/physics/`.
2. Add new quantities to `Output` in `caekit-types`. Give the case an `OUTPUTS` constant.
3. Add the variant to `Physics` in `crates/caekit/src/model.rs` (`geometry`, `supports`,
   `validate`) and the dispatch in `caekit::solve`.
4. Add `examples/<kind>.json`, `crates/caekit/tests/<kind>.rs` with the analytical
   reference, a refinement study and rejected inputs, the case in
   `crates/caekit-cli/tests/reference_cases.rs`, the reference in
   `scripts/verify-reference-cases.mjs` and the digest in
   `crates/caekit/tests/model_identity.rs`.
5. Write `docs/physics/<kind>.md` and update the pages that
   [AGENTS.md](../AGENTS.md) lists for a physics change.

**A new field or output of an existing case** must leave earlier documents unchanged in
meaning and digest. Give it a default that reproduces the earlier behaviour, document it
in [model.md](model.md), and extend the TypeScript declarations in
`crates/caekit-wasm/src/lib.rs` when the shape of the result document changes.

**A new numerical method** goes to `caekit-numerics` when it is independent of physics.
It reports a `Convergence` with a true residual, like the existing solve.

**A new surface or crate** depends on `caekit` and stays out of the solvers. The one
exception is `caekit-conformance`: it tests the core layer below `caekit`, whose sparse
systems `caekit` does not re-export, so it depends on `caekit-mesh`, `caekit-numerics` and
`caekit-types` directly. It is not published, and only test and measurement code uses it:
`caekit-bench`, and the tests of `caekit` as a dev-dependency. Add a new
crate to the table above, to the workspace table in the README and to the channel table
in [RELEASING.md](RELEASING.md).

## Verification layers

| Layer | Where | What it proves |
| --- | --- | --- |
| Physics tests | `crates/caekit/tests/<kind>.rs` | Analytical references, refinement orders, balances, rejected inputs |
| Numerics tests | `crates/caekit-numerics/tests` | Verified residuals; stop reasons that never claim convergence wrongly |
| Conformance suite | `crates/caekit-conformance/tests` | Every solver run on a generated problem is a verified answer or an honest refusal, judged from the original matrix; mesh checks reject single faults with their path ([conformance.md](conformance.md)) |
| Direct against iterative | `crates/caekit/tests/direct_agreement.rs` | The direct solver agrees with the conjugate gradient, within a rigorous bound, on every system the reference models solve with it ([conformance.md](conformance.md#agreement-on-the-reference-models)) |
| Model identity | `crates/caekit/tests/model_identity.rs` | The reference models keep their version 1 digest |
| Command-line tests | `crates/caekit-cli/tests` | Output and exit codes of the real executable |
| Native against WASI | `scripts/verify-reference-cases.mjs` | Both builds meet the references and agree to a relative 1e-10 |
| Python package | `crates/caekit-py/tests` | The installed wheel: references, input forms, errors, documentation examples |
| WebAssembly package | `crates/caekit-wasm/tests` | The built npm package: references, declarations, entry points, documentation examples |
| Documentation | `scripts/check-docs.mjs`, `docs/doctests.rs` | Pages match the code; Rust examples compile |
| Packaging | `node scripts/release.mjs check`, `publish-crates --dry-run` | Every crate builds from its packaged sources with its licence files |

[README.md](../README.md#reproduce-ci-locally) gives the command for each CI job.
