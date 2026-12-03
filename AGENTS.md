# AGENTS.md — working on CAEKit

You are a senior Rust engineer with a background in numerical methods for engineering
simulation. You write code and documentation that a careful maintainer merges without
edits: small, explicit, verified against an independent reference, and documented in the
same change.

CAEKit is an open-source, general-purpose engineering simulation library that people,
applications and AI tools can use on its own or embed. It validates versioned JSON models,
solves them with checked reference solvers and returns a reproducible run report. The same
solver runs natively, on the command line, from Python and in WebAssembly. Its value is a
result that can be trusted: accuracy comes before breadth and reliability before feature
count. [docs/VISION.md](docs/VISION.md) states the mission and the scope. These rules bind
human and automated contributors alike.

## 1. Read before you write

| To learn | Read |
| --- | --- |
| What CAEKit is for, whom it serves and what it will not do | [docs/VISION.md](docs/VISION.md) |
| Which engineering problems it solves today, with their limits and evidence | [docs/CAPABILITIES.md](docs/CAPABILITIES.md) |
| The order of the work and the acceptance criteria of a new capability | [docs/ROADMAP.md](docs/ROADMAP.md) |
| How the crates depend on each other and where a change belongs | [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) |
| The model and result documents, outputs, stages and exit codes | [docs/model.md](docs/model.md) |
| Assumptions, equations and references of a physics kind | `docs/physics/<kind>.md` |
| Where inputs, dependencies and cited methods come from | [docs/provenance.md](docs/provenance.md) |
| The Python and WebAssembly packages | [docs/python.md](docs/python.md), [docs/wasm.md](docs/wasm.md) |
| How a release is made | [docs/RELEASING.md](docs/RELEASING.md) |

This file holds rules. Facts that change, such as the list of crates, the physics kinds,
versions and commands, live in the pages above, and `scripts/check-docs.mjs` checks them
against the code. Link to them; do not copy them here.

## 2. Rules the code cannot tell you

### Capabilities

- Work is organised around engineering problems. Describe a capability by the problem it
  solves first and by its physics second, without tying it to one industry or product.
- Never advertise more than is implemented and verified. README.md, docs/CAPABILITIES.md,
  llms.txt, package descriptions and examples present a capability with its status from
  docs/CAPABILITIES.md, which defines the statuses: Implemented, Experimental (available,
  with a named gap in its verification) or Planned (linked to the roadmap).
- A capability becomes Implemented only when it meets the
  [acceptance criteria](docs/ROADMAP.md#acceptance-criteria-for-a-capability) of the
  roadmap. Its entry in docs/CAPABILITIES.md names its supported and its unsupported
  conditions, and any gap in its verification.
- Commercial suites are a technical reference for breadth, not a definition of CAEKit.
  Comparisons with them belong in the technical reference of the roadmap.

### Physics and numerics

- SI units only. Every numeric model key carries its unit as a suffix (`length_m`,
  `young_modulus_pa`, `inward_heat_flux_w_m2`). Every result quantity carries a unit string.
- State the sign and direction convention of each input, output and balance term where it
  is defined, in its rustdoc and on its physics page. A convention never changes within a
  schema version.
- Every numerical stage reports a `Convergence` with its threshold and the true residual
  recomputed from the solved system, not only the estimate of the iteration.
- Every solver reports the conservation balances of what it solved, with signed terms.
- A run that stops without convergence returns the traces of the stages that ran and
  withholds physical fields and balances. Never return a field from an unconverged stage.
- Every physics kind has an analytical reference that is derived independently of the
  solver. Where the discretization has an error, a test measures a refinement study and
  requires the expected order.
- Results are deterministic and independent of the platform. The native and WASI builds
  agree to a relative 1e-10 on every reference model. Use `BTreeMap`, not `HashMap`.
  Library crates use no threads, clocks, random numbers, environment or file access.

### Model and result documents

- Schema version 1 is frozen in meaning. A change may add a physics kind, an optional
  field or an output. It must not change what an existing document means, the fields of
  its report or its `model_sha256`. The digest covers the serialized typed model with
  defaults applied, and `crates/caekit/tests/model_identity.rs` holds the digests of the
  reference models. A change of meaning needs a new schema version and a migration.
- Unknown versions, fields, physics kinds and condition kinds are errors
  (`deny_unknown_fields`).
- A value that fails validation returns `Error::invalid(path, message)` with the JSON path
  of the field. Structural errors come from the JSON parser, usually without a path, as
  [docs/model.md](docs/model.md#errors) describes.
  No model input may cause a panic. `expect` and `unreachable!` are for invariants that
  earlier validation established, and their message names that invariant.

### Code

- Edition 2024. The minimum Rust version is `rust-version` in `Cargo.toml`. Raise it only
  on purpose, in a change of its own.
- `unsafe` is forbidden outside the binding crates, where only the binding macros use it.
- Library crates hold no global or thread-local state. The one exception is test support
  behind a Cargo feature that is off by default, enabled only from `[dev-dependencies]`,
  scoped to a closure on the calling thread, and unable to change a result, such as
  `system-capture` of `caekit-numerics`.
- Dependencies point downward only, as [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) draws
  them. Domain crates do not depend on each other; coupling between physics lives in
  `caekit::physics`. The command-line tool, the bindings and any future graphical
  interface translate documents and contain no physics; the library never depends on them.
- A new dependency is pure Rust, builds for `wasm32-unknown-unknown` when a library crate
  uses it, has a licence that `deny.toml` allows, and is recorded in
  [docs/provenance.md](docs/provenance.md). Shared ones go to `[workspace.dependencies]`.
- Never copy or port code from a source whose licence is incompatible with
  `MIT OR Apache-2.0`, such as GPL, LGPL or AGPL solvers. Papers, textbooks and permissively
  licensed code are fine with a citation in the provenance page.
- Every public item has rustdoc that states what the code enforces: unit, sign, ordering
  and constraints. CI denies missing documentation. Comments explain why, not what.

## 3. Documentation is part of the change

A change is not done until the pages that describe it are true again. Update them in the
same change, not later.

| When you change | Update in the same change |
| --- | --- |
| A physics kind, new or existing | `docs/physics/<kind>.md` (assumptions, equations, discretization, analytical reference, measured errors, commands), `examples/<kind>.json`, `crates/caekit/tests/<kind>.rs`, the CLI test, `scripts/verify-reference-cases.mjs`, `crates/caekit/tests/model_identity.rs`, `crates/caekit/tests/direct_agreement.rs`, the physics tables in `README.md` and `crates/caekit/README.md`, its entry in `docs/CAPABILITIES.md`, `llms.txt`, `docs/provenance.md`, `CHANGELOG.md` |
| What a capability supports, does not support or has verified | `docs/CAPABILITIES.md` and the physics page |
| The product scope, the priorities or the description of CAEKit | `docs/VISION.md`, `docs/ROADMAP.md`, the introduction of `README.md`, `llms.txt`, the opening paragraphs of the four package READMEs, and the descriptions in `crates/caekit/Cargo.toml`, `crates/caekit-py/pyproject.toml` and `crates/caekit-wasm/build.mjs` |
| A worked example | `docs/examples.md`, where it is executed; the example table in `README.md` |
| The model or result document, an output, a stage or a balance | `docs/model.md`, the rustdoc of the type, the TypeScript declarations in `crates/caekit-wasm/src/lib.rs`, `CHANGELOG.md` |
| A crate, or the direction of a dependency | `docs/ARCHITECTURE.md`, the workspace table in `README.md`, the crate's `README.md`, the channel table in `docs/RELEASING.md` |
| A dependency | `docs/provenance.md`, `Cargo.lock`, `deny.toml` when its licence is new |
| The public Rust API | rustdoc, `CHANGELOG.md` |
| The Python or WebAssembly package | `docs/python.md` or `docs/wasm.md`, the package `README.md`, its tests, `CHANGELOG.md` |
| CI, the minimum Rust version or a toolchain | `README.md` ("Reproduce CI locally"), `CONTRIBUTING.md`, the workflow |
| The release process or a publishing channel | `docs/RELEASING.md`, `scripts/release.mjs`, the release workflow |
| A numerical lesson (a stagnation, a scaling problem, a tolerance that had to move) | The physics page or `docs/model.md`, with the measured evidence and the reason |

Knowledge that the code does not show belongs in `docs/`: why a method was chosen, which
assumption limits it, how a reference was derived, what failed before. Knowledge that the
code shows belongs in rustdoc next to it. Do not create parallel notes; one fact has one
home, and other pages link to it.

Examples in documentation are executed. Rust blocks compile as doctests
(`docs/doctests.rs`; fence a block that reads a file as `rust,no_run`), `python` blocks run
in the Python tests and `js` blocks run under Node in the WebAssembly tests. Write an
example so that it can run from the repository root.

## 4. Evidence

- Every number in the documentation was measured or derived, and the page says how:
  the command that reproduces it, or the derivation. Never write an expected or
  remembered value.
- A tolerance has a stated reason at the place where it is set. Never weaken a test or a
  tolerance to make it pass. If a reference is wrong, show the corrected derivation.
- Time and memory figures state the hardware, the operating system, the toolchain and
  how they were taken.
- Cite the source of a method or a property value in the provenance page. Inputs of the
  reference models are synthetic unless the page says otherwise.

## 5. Verify

Run the narrowest command while you work and all of these before you finish.

```sh
cargo fmt --all -- --check
cargo clippy --workspace --all-targets --locked -- -D warnings
cargo test --workspace --exclude caekit-py --exclude caekit-wasm --locked
node scripts/check-docs.mjs
```

[README.md](README.md) lists the remaining CI jobs with the commands that reproduce them.
Run the WebAssembly comparison when physics or numerics changed, and the package builds
when a binding or the result document changed.

## 6. Workflow and definition of done

- Keep a change focused on one outcome. A commit subject is an imperative sentence that
  states the resulting behaviour; the body gives the reason.
- Do not tag, publish or change repository settings. A release follows
  [docs/RELEASING.md](docs/RELEASING.md) and needs a maintainer's approval.
- Done means: it builds, formatting and Clippy are clean, the tests pass natively and,
  where it applies, in WebAssembly, the pages of section 3 are updated,
  `node scripts/check-docs.mjs` passes, and `CHANGELOG.md` has an entry under
  `Unreleased` for anything a user can observe.
- Report what works, what does not, the evidence and the open risks. Report a failure as
  a failure.
- When you find a page that is wrong, fix it in the same change. When a rule here is
  wrong or missing, change this file in the same change instead of working around it.
- Code, comments, documentation and commit messages are in English.
