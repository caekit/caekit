# Roadmap (draft)

> **Status: draft proposal.** Only the items under [Decisions taken](#decisions-taken) are
> decided; the rest waits for a maintainer to accept it. Priorities and phases set an
> order, not dates. Items that would change a principle are listed under
> [Open decisions](#open-decisions) and are not settled.

## Goal

CAEKit grows into a general-purpose, embeddable engineering simulation library, one
verified capability at a time. [VISION.md](VISION.md) gives the mission and the users;
[CAPABILITIES.md](CAPABILITIES.md) says what exists today.

- Every capability stays verified, deterministic and reproducible. The same document gives
  the same report natively, from Python and in WebAssembly.
- Breadth grows only as fast as the evidence for it. Each capability arrives with an
  independent reference and meets the [acceptance criteria](#acceptance-criteria-for-a-capability).
- The differentiator is transparency, not feature count: true residuals, signed balances,
  model digests, and no fields from a run that did not converge.

## Priorities

Decided: work follows these eight priorities. Work on a later priority does not displace
open work on an earlier one. Within a priority, the list order is the order of the work,
subject to the prerequisites that each item names.

| Order | Priority | What it means |
| --- | --- | --- |
| 1 | [Mature and verify existing capabilities](#1-mature-and-verify-existing-capabilities) | Close the verification gaps of what exists, measure its speed, and build the core numerics that later work depends on |
| 2 | [Usability, public APIs and integration](#2-usability-public-apis-and-integration) | Make CAEKit easy to discover, call and connect: schemas, capability discovery, mesh import and result export, a reviewed API |
| 3 | [Reliable, installable packages](#3-reliable-installable-packages) | Prepare a basic usage example for every implemented capability, then publish to crates.io, PyPI, npm and GitHub Releases from one approved tag |
| — | [Release 0.1.0](#3-reliable-installable-packages), the end of priority 3 | The first usable version: the verified capabilities of priorities 1 to 3, installable, each with a worked example |
| 4 | [Expand the practical engineering and integration examples](#4-expand-the-practical-engineering-and-integration-examples) | More executed examples of direct use and of embedding, as capabilities arrive and users ask for them |
| 5 | [Expand engineering capabilities incrementally](#5-expand-engineering-capabilities-incrementally) | New physics and elements, in phases ordered by their prerequisites |
| 6 | [Composable multiphysics and general-purpose coupling](#6-composable-multiphysics-and-general-purpose-coupling) | Couple physics from verified parts instead of one hand-written kind per combination |
| 7 | [Scalability and performance](#7-scalability-and-performance) | Parallel backends and large models, checked against the serial reference path |
| 8 | [Optional graphical interfaces](#8-optional-graphical-interfaces) | Considered later, as a consumer of the packages |

**Release 0.1.0.** The first release closes priority 3 and comes before the new physics of
priority 5. CAEKit is then an installable library that people can use while new
capabilities are developed, and feedback from real users can shape the later priorities.
The basic usage examples are prepared before the release, so that every capability that
0.1.0 ships shows how it is used; priority 4 extends them after the release.

**Relation to the decision on accuracy and speed.** The earlier decision that accuracy
comes first, speed second and breadth third still holds within these priorities:

| Concern | Where it lives now |
| --- | --- |
| Accuracy | Priority 1, and the accuracy and verification criteria of every capability. Every method meets its independent reference, its refinement order and its true residual before anything is built on it. |
| Speed of each method | Priority 1 for what exists, and the performance criterion of every capability. Every numerical method has a benchmark, measured with `caekit-bench` and recorded in [benchmarks.md](benchmarks.md) with the hardware, operating system, toolchain and command ([AGENTS.md section 4](../AGENTS.md#4-evidence)). A change that slows a recorded benchmark states the measured cost and the reason. Speed comes first from algorithms on the serial reference path. |
| Scale | Priority 7: parallel execution stays an [open decision](#open-decisions). |
| Breadth | Priorities 5 and 6. A phase that adds physics starts only when the numerics it needs are verified and measured. The most demanding capabilities may use a specialised method instead of a general one. |

## Principles that do not change

Every priority is bound by the rules in [AGENTS.md section 2](../AGENTS.md#2-rules-the-code-cannot-tell-you),
and this page relaxes none of them. These rules shape the order of the plan most:

- SI units only, a declarative versioned JSON model, and schema version 1 frozen in meaning ([model.md](model.md)).
- Every stage reports a `Convergence` with the recomputed true residual and signed
  balances. An unconverged stage returns no fields or balances.
- Library crates are pure Rust. They use no threads, clock, I/O, environment or random
  numbers, and they build for `wasm32-unknown-unknown` ([ARCHITECTURE.md](ARCHITECTURE.md#rules-of-the-layering)).
- Every physics kind has an analytical reference derived independently of the solver.
  Where the discretization has an error, a refinement study shows the expected order.
- No code from GPL, LGPL or AGPL sources and no copyleft dependencies. Papers, textbooks
  and permissively licensed code are cited in [provenance.md](provenance.md)
  ([AGENTS.md, Code](../AGENTS.md#code)).
- The library stays independent of every interface. The command-line tool, the bindings
  and any future graphical interface consume the documents and contain no physics
  ([ARCHITECTURE.md](ARCHITECTURE.md#layers-and-their-roles)).

## Acceptance criteria for a capability

A capability becomes Implemented in [CAPABILITIES.md](CAPABILITIES.md) only when it meets
every criterion below, in addition to the item-specific references that its roadmap entry
names. The criteria collect the rules of [AGENTS.md](../AGENTS.md) and the decided
[priorities](#priorities) of this page, which add the performance criterion; where they differ,
AGENTS.md is authoritative and this table is corrected.

| Area | Criterion |
| --- | --- |
| Accuracy | It meets an analytical reference derived independently of the solver, with a tolerance whose reason is stated where it is set. Where the discretization has an error, a refinement study measures the expected order. |
| Verification | Each stage reports its threshold and the recomputed true residual; signed balances close; an unconverged run withholds fields and balances; native and WASI builds agree to a relative 1e-10 on its reference model; the digest of that model is frozen in `crates/caekit/tests/model_identity.rs`. |
| Performance | Its reference model, and a refined benchmark model once those exist, are measured with `caekit-bench` and recorded in [benchmarks.md](benchmarks.md). Its reference model fits the wasm32 address space; larger benchmark models may run native only. |
| Usability | Inputs are named engineering quantities with SI unit suffixes; every value that fails validation names its JSON path and the violated requirement; earlier documents keep their meaning; it works from Rust, the command line, Python and WebAssembly without code specific to a surface. |
| Documentation | Its physics page (assumptions, equations, discretization, reference, measured errors, commands), its entry in [CAPABILITIES.md](CAPABILITIES.md) with supported and unsupported conditions, its outputs and stages in [model.md](model.md), the README, [llms.txt](../llms.txt), [provenance.md](provenance.md) and the changelog. |
| Testing | `crates/caekit/tests/<kind>.rs` with the reference, the refinement study and rejected inputs; the command-line reference case; the native and WASI comparison in `scripts/verify-reference-cases.mjs`; the Python and WebAssembly package tests, which solve every saved model. |

## 1. Mature and verify existing capabilities

The capabilities that exist today are listed in [CAPABILITIES.md](CAPABILITIES.md). In
order:

1. **A core conformance suite**, written before the solver it tests: every solver returns
   a verified answer or an honest refusal, never a wrong one
   ([accepted; its generated tier runs for the conjugate gradient](conformance.md)).
2. **Benchmark models**: refined versions of the reference models, generated by a script,
   large enough that the solve dominates the measured time. The reference models solve in
   about 9 to 120 µs, comparable to parsing them
   ([benchmarks.md](benchmarks.md#how-far-these-times-can-be-trusted)).
3. **Close the verification gaps of implemented capabilities.** `elastic_solid` is
   verified only on affine fields, which linear tetrahedra reproduce exactly. Add a
   refinement study on a closed-form solution with a curved displacement field and record
   the measured orders of displacement and stress on its physics page. A candidate that
   the existing condition kinds can express: a block of length `L` under a uniform axial
   body force `b`, with `u_x = 0` on `x = 0`, sliding supports on the four lateral faces
   and a free end. Then `u_y = u_z = 0`, equilibrium gives `σ_xx = b (L − x)`, and
   `u_x = b (L x − x²/2)/(λ + 2μ)`, which linear tetrahedra cannot reproduce exactly.
4. **An in-house sparse direct solver** ([decided](#decisions-taken)), built in this order:
   1. Fill-reducing ordering (approximate minimum degree) and symbolic analysis.
   2. Simplicial LDLᵀ for symmetric positive definite systems.
   3. Pivoting for symmetric indefinite systems (contact, mixed formulations).
   4. LU for nonsymmetric systems.
   5. Supernodal factorization, once the benchmarks show that the simplicial
      factorization limits the reference models.

- **Prerequisites:** the open decision on the convergence of non-iterative stages, for
  the direct solver.
- **Exit criteria:**
  - The conformance suite passes on the existing conjugate gradient.
  - The direct solver gives bitwise-identical results on every CI host and under WASI, and
    agrees with the existing conjugate gradient on every reference model that both solve.
  - Each direct-solver stage has a recorded benchmark before the next stage starts.
  - Direct stages report a threshold, stop reasons (pivot breakdown) and the recomputed
    residual ‖b − Ax‖, all defined in [model.md](model.md).
  - The elastic refinement study meets its measured order, and CAPABILITIES.md lists
    `elastic_solid` as Implemented without the gap.

## 2. Usability, public APIs and integration

1. **A machine-readable model schema.** A JSON Schema of model version 1 and result
   version 1, shipped with the packages, so that editors, form builders and AI tools can
   write valid documents without reading Rust. The schema describes structure only:
   positivity, mesh topology and the consistency of regions stay in `check`, which remains
   authoritative. How the schema is produced is an [open decision](#open-decisions).
2. **Capability discovery.** One call on every surface (Rust, the command line, Python and
   JavaScript) that lists the physics kinds with their outputs, stages and units as a JSON
   document. It is derived from the same constants that validation uses (the `OUTPUTS`
   constants behind `Physics::supports`), so it cannot drift from what `check` accepts. A
   new document needs its own versioning, which the same open decision covers.
3. **Mesh import and result export**, in a new crate `caekit-formats` with parsers and
   writers that work on strings or bytes and do no file I/O: Gmsh MSH 4.1 import (the file
   format only, no Gmsh code) and VTU export for viewers such as ParaView, available from
   all three surfaces.
4. **A review of the public Rust API before 1.0**: which lower-crate types `caekit`
   re-exports, how bindings map `Error` variants, and the semver policy for the 1.x
   series.

- **Prerequisites:** the open decision on the machine-readable schema, for items 1 and 2;
  the crate layout accepted in [ARCHITECTURE.md](ARCHITECTURE.md), for item 3.
- **Exit criteria:**
  - The schema accepts every reference model, rejects the structurally invalid models of
    the test suites, and a test fails when a field of the Rust types is missing from it.
  - A test compares the capability listing with `Physics::supports` for every kind and
    output.
  - Mesh import and export pass round-trip tests, and imported meshes give the same reports
    as the equivalent inline meshes.

## 3. Reliable, installable packages

Priority 3 ends with release 0.1.0, the first usable version. In order:

1. **Basic usage examples**, moved before the release from
   [priority 4](#4-expand-the-practical-engineering-and-integration-examples): one worked
   example per implemented capability, starting with those that have none
   ([CAPABILITIES.md](CAPABILITIES.md) lists them), in the form of
   [examples.md](examples.md). The examples of direct use and of embedding on each surface
   already exist.
2. **Release 0.1.0** following [RELEASING.md](RELEASING.md): the crates on crates.io, the
   Python wheels on PyPI, the npm package and the command-line binaries on GitHub
   Releases, from one tag approved by a maintainer. Right after it, every registry moves
   to trusted publishing, as RELEASING.md describes; crates.io and npm accept a trusted
   publisher only for a package that already exists.

- **Prerequisites:** for the release, the exit criteria of priorities 1 and 2 and the
  basic usage examples of item 1; the one-time setup in RELEASING.md, done by a
  maintainer.
- **Exit criteria:**
  - Every implemented capability has a worked example that runs in CI from the page that
    shows it and states the independent check of its result.
  - The release workflow's tests pass on the published artifacts: the Python tests on the
    installed wheels and the smoke test of the packed npm package.
  - The pre-release note leaves the README, and the install commands of the README work
    on a clean machine.

## 4. Expand the practical engineering and integration examples

The basic usage examples arrive before release 0.1.0, in
[priority 3](#3-reliable-installable-packages). After the release:

1. **Worked examples** of direct use and of embedding, one per surface:
   [examples.md](examples.md). The Rust, Python and JavaScript examples check their result
   against a closed-form value; the shell example shows exit-code handling. Done in this
   form; extend it as capabilities arrive, so that every capability that becomes
   Implemented after 0.1.0 has its worked example.
2. **Examples that users ask for**: the uses and integrations that feedback on the
   published packages shows to be missing.
3. **A browser example** with a test that runs it, once the documentation tests can run
   `html` blocks.

- **Exit criteria:** every Rust, Python and JavaScript example runs in CI from the page
  that shows it and states the independent check of its result; a shell example relies
  only on behaviour that the command-line tests cover.

## 5. Expand engineering capabilities incrementally

New physics arrives in phases ordered by prerequisites.

- An item enters a phase only after its prerequisites, including the open decisions it
  names, are done. Within a phase, the list order is the order of the work.
- Every item meets the [acceptance criteria](#acceptance-criteria-for-a-capability). The
  exit criteria below list only what is specific to each phase.
- New solvers, element orders and options are opt-in through optional fields. A field that
  is absent is skipped when the model is serialized (`skip_serializing_if`), so existing
  reports and `crates/caekit/tests/model_identity.rs` stay unchanged.
- A new crate follows [where a change belongs](ARCHITECTURE.md#where-a-change-belongs).

### Phase 1: elements, solvers and electrostatics

- **New crates:**
  - `caekit-fem`: shape functions, quadrature, and generic scalar and vector operators. It
    sits below the domain crates.
  - `caekit-electromagnetics`.
  - An existing kind moves to `caekit-fem` only if its reports stay bitwise identical.
- **Deliverables:**
  - GMRES or BiCGStab with ILU.
  - A generalized eigen solver.
  - Quadratic tetrahedra, hexahedra, and triangles for 2D and axisymmetric cases.
  - Mass matrix assembly.
  - Electrostatics and DC conduction.
- **Prerequisites:**
  - Open decision on the convergence of non-iterative stages.
  - The crate layout accepted in [ARCHITECTURE.md](ARCHITECTURE.md).
- **Exit criteria:**
  - Eigen stages report a threshold, stop reasons and the recomputed residual
    ‖Kx − λMx‖, defined in [model.md](model.md).
  - Quadratic elements show the expected order.
  - References: a coaxial capacitor or slab potential; exact total mass and rigid-body
    kinetic energy from the mass matrix.

### Phase 2: linear dynamics and frequency domain

- **New crates:** `caekit-acoustics`.
- **Deliverables:**
  - Structural and acoustic modal analysis and linear buckling.
  - Harmonic response and response spectrum (mode combination).
  - Helmholtz acoustics.
  - A fixed-step implicit time integrator, with transient conduction and structural dynamics.
  - Beams and linear shells (MITC).
  - Bonded contact and MPC with Lagrange multipliers, solved by LDLᵀ.
  - Submodeling through mapped boundary displacements.
  - Lumped thermal networks.
  - Time and frequency series outputs.
- **Prerequisites:**
  - LDLᵀ and LU from priority 1; the eigen solver, the mass matrix and the elements from
    Phase 1.
  - Open decisions on complex results (including a complex solve) and on large fields and
    series.
- **Exit criteria:**
  - Closed-form references:
    - beam and simply supported plate frequencies
    - Euler critical load
    - single-degree-of-freedom free and forced response
    - a constant-stress patch test across a nonmatching tie
    - a series and parallel resistor network
    - a hand-computed SRSS combination on a two-mode model
    - a submodel of a linear field reproduces its parent exactly
  - Temporal refinement shows the expected order.
  - The order and normalization of eigenpairs are documented.

### Phase 3: design exploration

This phase can run alongside Phase 2.

- **Deliverables:**
  - A study document that references models by `model_sha256`, for sweeps and design points.
  - Deterministic DOE.
  - Derivative-free optimization and polynomial surrogates.
  - Sampling-based UQ, only once the random-numbers decision is made.
- **Prerequisites:**
  - Open decision on top-level documents.
  - The random-numbers decision, for sampling and UQ.
- **Exit criteria:**
  - Each design point gives a report bitwise identical to the standalone run of that model.
  - The study digest is stable.
  - The known minimum of a closed-form objective is found.
  - A surrogate is exact for a polynomial response of matching order.

### Phase 4: nonlinear framework

- **Deliverables:**
  - A Newton driver with load stepping and line search, reporting one `Convergence` per step.
  - Then, in order:
    - temperature-dependent properties from cited tables
    - large deflection
    - J2 plasticity
    - hyperelasticity: compressible first, then mixed u-p on LDLᵀ
    - nonlinear and layered composite shells
    - view-factor radiation
    - nonlinear 2D magnetostatics
    - stress-life fatigue with rainflow counting
- **Prerequisites:**
  - The LDLᵀ solver from priority 1.
  - Phase 2 time stepping, for history-dependent models.
  - Open decision on deterministic math.
- **Exit criteria:**
  - Quadratic Newton convergence is measured.
  - Closed-form references:
    - an elastic-plastic thick-walled cylinder
    - uniaxial neo-Hookean stretch
    - the elastica
    - classical laminate theory
    - parallel-plate or concentric-cylinder view factors
    - nonlinear conductivity and permeability in a 1D slab (Kirchhoff transform)
    - a hand-computed Miner sum on an ASTM E1049 rainflow history

### Phase 5: flow and vector fields

- **Deliverables:**
  - A 3D unstructured cell-centred FV core with a polyhedral mesh type and import.
  - Incompressible Navier-Stokes.
  - 3D conjugate heat transfer.
  - Natural convection (Boussinesq).
  - Stokes and power-law flow on Taylor-Hood elements.
  - RANS.
  - Nedelec elements, 3D magnetostatics and eddy current.
- **Prerequisites:**
  - LDLᵀ and LU from priority 1; GMRES or BiCGStab and the quadratic elements of
    Phase 1.
  - The Phase 2 time integrator.
  - The Phase 4 Newton driver.
  - Open decisions on the flow reference rule and on complex results.
- **Exit criteria:**
  - Kovasznay flow (steady) and Taylor-Green flow (transient) exact solutions.
  - Mass, momentum and energy balances close.
  - Magnetostatics: the field of an infinite conductor or a coaxial line.
  - Eddy current: skin depth in a half-space.
  - The MMS order on tetrahedral and polyhedral meshes, and the criteria for RANS and natural
    convection, follow the flow reference rule.

### Phase 6: advanced physics

- **New crates:** particles, kinetics and optics, as the layering requires.
- **Deliverables:**
  - Nonlinear contact with friction.
  - Fracture parameters on supplied cracked meshes.
  - Explicit dynamics.
  - Compressible flow, VOF, and species transport with 0D kinetics.
  - DEM.
  - EM eigenmode and full-wave FEM.
  - Sequential optics.
- **Prerequisites:**
  - Phase 2 transient, before explicit dynamics.
  - Phase 4 Newton, before contact.
  - The Phase 5 FV core, before compressible flow and VOF.
  - Phase 5 Nedelec elements, before EM.
  - Open decisions on chaotic-run agreement, random numbers (DEM packing) and the convergence
    of non-iterative stages.
- **Exit criteria:**
  - Hertz contact.
  - A Westergaard centre crack.
  - A wave in a rod.
  - The Sod shock tube.
  - Rigid translation of a VOF interface.
  - First-order kinetics `exp(−kt)`.
  - Hertz impact of two spheres (DEM).
  - Cavity modes.
  - Thin-lens and paraxial formulas.

## 6. Composable multiphysics and general-purpose coupling

Today each coupled case is one hand-written physics kind: `cooling_channel` couples flow
and heat two ways by partitioned Gauss-Seidel with conservative 1D interval mapping, and
`thermoelastic_solid` passes temperatures one way to mechanics on a shared mesh. A new
combination of physics therefore needs a new kind, which does not scale to the breadth of
priority 5. In order:

1. **One-way Joule heating** in `caekit::physics`, from the Phase 1 electrostatics and the
   existing conduction.
2. **Relaxation** (Aitken or quasi-Newton) and **2D and 3D surface mapping** that
   generalize the `cooling_channel` coupling scheme.
3. **A coupling layer** that composes verified single-physics solvers through declared
   field transfers, instead of one kind per pair. Its document shape depends on the
   schema version 2 [open decision](#open-decisions); until that is decided, new couplings
   stay additive kinds under version 1.
4. **Piezoelectric and vibro-acoustic coupling.**

- **Prerequisites:** Phase 1 electrostatics, for item 1; the Phase 4 Newton driver, for
  item 2; the schema version 2 decision, for item 3; Phase 1 electrostatics and Phase 2
  acoustics, for item 4.
- **Exit criteria:**
  - A Joule-heated wire with a parabolic temperature profile.
  - A coupled solve matches the monolithic solve of the same equations.
  - Conservative mapping transfers the integral of the mapped quantity exactly, to
    rounding, between nonmatching surface meshes.
  - A static piezoelectric bar; a coupled 1D structure-acoustic column.
  - The existing coupled kinds keep their reports and digests.

## 7. Scalability and performance

- **Deliverables:**
  - Sum reductions in a fixed block order, so that a parallel backend can reproduce the
    serial result. The reference models are re-verified afterwards.
  - A backend trait in `caekit-numerics`.
  - A native-only execution crate: threads first, then MPI or GPU if the decision allows.
  - Refinement of supplied meshes by conforming bisection.
  - A project graph document.
- **Prerequisites:**
  - Open decisions on threads, MPI and GPU, and on top-level documents. Remeshing also needs
    the automatic-meshing decision.
  - Physics breadth from Phases 1 to 5.
- **Exit criteria:**
  - Accelerated backends reproduce the reference report under the agreed rule.
  - The project document has a stable digest.

## 8. Optional graphical interfaces

Not a current priority. A graphical interface could make CAEKit usable without writing a
document by hand. When it is considered:

- It is a separate project, not part of this repository, built on the published packages,
  for example on the WebAssembly package in a browser. It contains no physics or numerics
  and never becomes a dependency of the library crates.
- It writes model documents and reads reports, so a run from the interface gives the same
  report as the same document from any other surface.
- **Prerequisites:** the schema and capability discovery of priority 2, VTU export or an
  equivalent result view, and the published packages of priority 3.

## Decisions taken

| Decision | Choice | Reason |
| --- | --- | --- |
| Priority | Accuracy, then speed, then breadth ([Priorities](#priorities)) | The value of CAEKit is a result that can be trusted and reproduced. |
| Product priorities | The eight [priorities](#priorities), in that order | Users can rely on, install and integrate what exists before it grows; breadth and scale follow evidence. |
| First release | Release 0.1.0 at the end of [priority 3](#3-reliable-installable-packages), after the basic usage examples and before the new physics of priority 5 | CAEKit is then a usable library while new capabilities are developed, and feedback from real users starts early. |
| Positioning | A general-purpose, embeddable library defined by the engineering problems it solves ([VISION.md](VISION.md)) | Commercial suites are a [technical reference](#technical-reference-comparison-with-a-commercial-suite) for breadth; they do not define CAEKit's identity or order. |
| Direct solver | In-house, simplicial first, supernodal only when benchmarks require it ([priority 1](#1-mature-and-verify-existing-capabilities)) | It keeps the reference path deterministic and free of dependencies. The reference models are small, and the simplicial factorization is the part of a direct solver that is simplest to verify. `faer` (MIT) stays a candidate for the supernodal stage if an in-house one cannot meet a measured need, with default features off, no runtime SIMD or FMA dispatch and bitwise-identical results on CI hosts. |
| Conformance acceptance | LAPACK's THRESH = 30 for the residual, componentwise, reconstruction and forward-error ratios; the conjugate gradient is gated by its normwise backward error against `rtol` and by the agreement of its reported and recomputed residuals; the componentwise backward error gates direct solvers and is only reported for iterative ones ([conformance.md, decisions 1 to 3](conformance.md#5-decisions)) | The ratios and the threshold are the ones LAPACK's own test suite uses, so a pass means the same as there. Iterative solvers stop on a normwise residual, so only that can be required of them. |
| Near-singular systems | A direct solve with RCOND < ε is refused with no field, instead of returning x with a warning as LAPACK DGESVX does ([decision 4](conformance.md#5-decisions)) | It follows the rule that a run returns no field from a stage that did not converge. |
| Determinism oracle | SHA-256 golden hashes, bitwise equal natively and under WASI, for problems generated with +, −, ×, ÷ and sqrt only; problems that use transcendentals get a stated tolerance ([decision 5](conformance.md#5-decisions)) | Rust and WebAssembly guarantee bitwise results for these operations and not for `sin`, `exp`, `powf` or `hypot`; `hypot` was measured to differ between the native and the WASI build. |
| Symbolic pattern | The structural pattern of the element graph, kept even where entries assemble to exactly 0.0, as `SparseAssembly` already stores it ([decision 6](conformance.md#5-decisions)) | The ordering and the fill then do not depend on values or cancellation, so they can be checked exactly. |
| Collection matrices | The SuiteSparse CI list, fetched as a cache pinned by SHA-256 once `sparse.tamu.edu` is reachable, never inside a published crate; informative only, the roadmap's exit criteria stay on CAEKit's own models ([decisions 7 and 9](conformance.md#5-decisions)) | The matrices are CC-BY 4.0 and the collection publishes no hashes, so CAEKit pins its own. |
| NAFEMS benchmarks | Cite test numbers and target values only; re-derive the geometry and generate CAEKit's own meshes. T4 and the patch and Lamé cases first, LE1 and LE10 after stress recovery ([decision 8](conformance.md#5-decisions)) | The reuse terms of NAFEMS are unknown, and FeenoX, which states the targets, is GPL. |
| Conformance CI sizes | Fixed only after CAEKit's own fill and WASI time are measured; start with G1 at k ≤ 16 and the CI collection list ([decision 10](conformance.md#5-decisions)) | The research-run timings are not committed evidence. |

Methods are taken from published sources and cited in [provenance.md](provenance.md) when
they are implemented. No code is ported from CSparse or from SuiteSparse LDL, which are LGPL-2.1+
licensed. AMD, CAMD and COLAMD are BSD-3-licensed.

## Open decisions

| Decision | Options | Blocks |
| --- | --- | --- |
| Convergence of non-iterative stages | A `Convergence` with a threshold, the recomputed residual and a pivot-breakdown stop reason; or a new additive stage record. Covers direct, eigen, explicit, FDTD and ray tracing. | Direct solver (priority 1), Phase 1, Phase 6, FDTD |
| Deterministic math | A pure-Rust `libm` for transcendentals in library crates; or the platform libm with a stated tolerance | Phase 4 onwards (hyperelasticity, kinetics, turbulence) |
| Agreement for chaotic runs | Statistics-based comparison; or exclude chaotic methods | LES, DEM, explicit dynamics with contact |
| Random numbers | A seeded generator whose seed is a model input covered by `model_sha256`; quasi-random sequences; or keep the ban | UQ sampling, Monte Carlo radiation, DPM, DEM packing, non-sequential optics |
| Threads, MPI, GPU | A separate native-only execution crate with bitwise or stated-tolerance agreement; an exception to the pure-Rust dependency rule for that crate, or no MPI or GPU | Priority 7 |
| Reference rule for flows without a closed form | MMS or exact Navier-Stokes solutions as the reference, with published benchmarks as secondary checks. This requires an amendment to AGENTS.md. | RANS, natural convection, Phase 5 MMS |
| Complex results | Real and imaginary parts, or magnitude and phase; a complex sparse solve, or a real 2×2 block form | Harmonic response, acoustics, eddy current, rotordynamics, full-wave EM |
| Top-level documents | Study and project documents with their own schema versions that reference models by digest | Phase 3, the project graph of priority 7 |
| Large fields and series | Inline JSON only; or a binary side file written by the surfaces and referenced by digest | Phase 2 series, large models |
| Schema version 2 | Keep one kind per case; or a generic case structure with a migration path | Breadth beyond additive kinds, the coupling layer of priority 6 |
| Automatic meshing | An in-repository pure-Rust mesher with exact predicates; or external meshers only | Meshing, remeshing |
| Machine-readable schema and capability listing | Generate the JSON Schema from the Rust types with a derive crate (a new dependency, recorded in provenance.md); or write it by hand and test it against the types and the reference models. Version the capability listing as its own document, or as part of the result schema. | Priority 2, items 1 and 2 |

## Out of scope

- **Never:**
  - A CAD kernel, geometry repair, or a GUI pre- and post-processor in this repository.
    VTU export (priority 2) serves external viewers such as ParaView. A GUI could be a
    separate project built on the published packages
    ([priority 8](#8-optional-graphical-interfaces)).
  - A licence manager or feature gating, a cloud job service, or an SPDM (simulation process
    and data management) server. Reports stay content-addressed so that external tools can
    index them.
  - An imperative scripting language inside the model. Scripting stays in Python or JS that
    writes documents.
  - Unit systems in the model document. SI only.
  - Proprietary material or part databases.
- **Not planned (open to a roadmap proposal):** printed-circuit signal and power
  integrity, electronics reliability, engine combustion, electric machine design,
  hydrodynamics of floating bodies, additive-manufacturing process simulation.

## How to propose a roadmap item

1. Open an issue or a pull request that adds or changes one item. Name:
   - the engineering problem it solves and the users it serves
   - the priority it belongs to
   - the owning crate ([where a change belongs](ARCHITECTURE.md#where-a-change-belongs))
   - the prerequisites
   - the independent reference, and any criterion beyond the
     [acceptance criteria](#acceptance-criteria-for-a-capability)
   - optionally, the row of the [technical reference](#technical-reference-comparison-with-a-commercial-suite)
     it corresponds to
2. If the item touches a principle, add a row to [Open decisions](#open-decisions). Once a
   maintainer accepts it, amend [AGENTS.md](../AGENTS.md) in a change of its own before
   implementing it.
3. Implement it together with the pages that
   [AGENTS.md section 3](../AGENTS.md#3-documentation-is-part-of-the-change) requires and
   the evidence that [section 4](../AGENTS.md#4-evidence) requires.
4. In the same change, remove the item from its priority, list it as Implemented in
   [CAPABILITIES.md](CAPABILITIES.md) and set the Horizon of its technical-reference row
   to Today. If the item is a physics kind, add it to
   [README.md](../README.md#what-caekit-solves-today) and [llms.txt](../llms.txt).

## Technical reference: comparison with a commercial suite

This section compares CAEKit with the Ansys product family because that family spans most
of engineering simulation, which makes it a useful checklist of capabilities and methods.
It is a technical reference only: it does not define what CAEKit is, whom it serves or
the order of its priorities.

> CAEKit is not affiliated with or endorsed by Ansys, Inc. or Synopsys, Inc. Ansys and other
> product names are trademarks of their respective owners. They appear here only for
> comparison, and this page does not claim feature parity.

### Capability map

The current capabilities are listed in [CAPABILITIES.md](CAPABILITIES.md) and the crates in
[ARCHITECTURE.md](ARCHITECTURE.md#crates).

How to read the columns:

- **Fits:** possible under the current rules once the prerequisites exist.
- **Needs decision:** blocked by the named [open decision](#open-decisions).
- **Never:** see [Out of scope](#out-of-scope).
- **Horizon:** **Today** is implemented. **Priority 1** to **Priority 8** are the
  [priorities](#priorities), and **Phase 1** to **Phase 6** are the phases of
  [priority 5](#5-expand-engineering-capabilities-incrementally). **Later** means the item
  fits but nothing schedules it yet.

| Ansys area | Ansys logic | CAEKit today | Fit | Horizon |
| --- | --- | --- | --- | --- |
| MAPDL input deck, Workbench project | One file defines mesh, materials, loads and settings | Versioned JSON model, `deny_unknown_fields` | Fits | Today |
| Model and mesh checks | Checks before the solve | `check`: validation errors with a JSON path, parser errors that name the unknown key or type ([errors](model.md#errors)), mesh metrics | Fits | Today |
| Mechanical linear static | `K u = f`, reactions, stress | Linear (4-node) tetrahedra, axial bar, signed balances | Fits | Today |
| Element library (SOLID186/187, BEAM188, SHELL181) | Quadratic solids, hexahedra, beams, shells | Linear tetrahedra and line elements | Fits | Phase 1, Phase 2 |
| Composites (ACP) | Layered shells, failure criteria | None | Fits | Phase 4 |
| Sparse direct, PCG, Lanczos | Direct, iterative and eigen solvers | Jacobi-preconditioned CG (SPD only) | Fits (in-house direct solver, [decided](#decisions-taken)) | Priority 1 (direct), Phase 1 (eigen) |
| Modal, buckling, harmonic, response spectrum | Eigenproblems, frequency response, mode combination | None | Needs decision: complex results (harmonic) | Phase 2 |
| Rotordynamics | Gyroscopic eigenproblem, Campbell diagram | None | Needs decision: complex results | Later |
| Submodeling | Cut-boundary displacements taken from a coarse model | None | Fits | Phase 2 |
| Substructuring (CMS), Twin Builder ROMs | Reduced matrices, system-level models | None | Fits | Later |
| Transient structural and thermal | Implicit time integration | None (steady and static only) | Fits | Phase 2 |
| Nonlinear statics (NLGEOM, plasticity, hyperelasticity) | Newton with load steps | None | Needs decision: deterministic math | Phase 4 |
| Bonded contact, MPC | Ties between nonmatching meshes | Ideal contact on conforming meshes | Fits | Phase 2 |
| Nonlinear contact, friction | Contact search, active set or penalty | None | Fits | Phase 6 |
| Fatigue, fracture | Rainflow and Miner; J-integral, SIF | None | Fits | Phase 4, Phase 6 |
| Explicit dynamics (LS-DYNA, Autodyn) | Central difference | None | Needs decision: chaotic-run agreement (with contact) | Phase 6 |
| Multibody dynamics (Motion) | Rigid bodies and joints | None | Fits | Later |
| Steady-state thermal | FE conduction with convection | Single and multimaterial conduction | Fits | Today |
| Thermal networks | Lumped nodes and conductors | Thermal circuit used only as a test reference | Fits | Phase 2 |
| Surface-to-surface radiation | View factors, radiosity, `T^4` | None | Fits | Phase 4 |
| DO and Monte Carlo radiation | Discrete ordinates, ray sampling | None | Needs decision: random numbers (Monte Carlo) | Later |
| Fluent, CFX (laminar, RANS) | Unstructured FV, pressure-velocity coupling | 1D fully developed channel | Needs decision: flow reference rule | Phase 5 |
| Icepak (electronics cooling) | 3D conjugate heat transfer | 1D wall-coolant coupling (`cooling_channel`) | Fits | Phase 5 |
| LES, scale-resolving flow | Chaotic transient | None | Needs decision: chaotic-run agreement | Later |
| Compressible, VOF, species transport | Riemann fluxes, interface capturing, reactions | None | Fits | Phase 6 |
| DPM | Lagrangian particles with stochastic dispersion | None | Needs decision: random numbers | Later |
| Polyflow | Mixed FE for non-Newtonian flow | None | Fits | Phase 5 |
| Chemkin | Stiff 0D and 1D kinetics | None | Needs decision: deterministic math | Phase 6 (0D), Later (1D) |
| Rocky (DEM) | Explicit particle contact | None | Needs decision: chaotic-run agreement, random numbers (packing) | Phase 6 |
| Maxwell electrostatics, DC conduction | Scalar potential Poisson problem | None (the conduction operator is analogous) | Fits | Phase 1 |
| Maxwell magnetostatics, eddy current | `A` formulation, edge elements, complex values | None | Needs decision: complex results | Phase 4 (2D), Phase 5 (3D) |
| HFSS (FEM full-wave, eigenmode) | Nedelec elements, complex fields | None | Needs decision: complex results | Phase 6 |
| Lumerical (FDTD, mode solvers) | Explicit time-domain EM | None | Needs decision: convergence of non-iterative stages | Later |
| Zemax OpticStudio (sequential) | Deterministic ray trace | None | Needs decision: convergence of non-iterative stages | Phase 6 |
| Speos (non-sequential) | Monte Carlo ray tracing | None | Needs decision: random numbers | Later |
| Mechanical acoustics | Helmholtz equation, acoustic modes | None | Needs decision: complex results | Phase 2 |
| Workbench thermal to structural | One-way load transfer | `thermoelastic_solid`, same mesh | Fits | Today |
| System Coupling | Partitioned two-way coupling with mapping | Two-way partitioned Gauss-Seidel with conservative 1D interval mapping (`cooling_channel`) | Fits | Today (1D), Priority 6 (relaxation, surface mapping) |
| Parameters, design points | One table row is one project update | None | Needs decision: top-level documents | Phase 3 |
| DesignXplorer, optiSLang | DOE, surrogates, optimization, UQ | None | Needs decision: random numbers (sampling) | Phase 3 |
| Topology optimization | Adjoint sensitivities | None | Fits | Later |
| Ansys Meshing, Fluent Meshing | Automatic tetrahedral, hexahedral and polyhedral meshing | Meshes supplied in JSON | Needs decision: automatic meshing | Later |
| SpaceClaim, Discovery (CAD) | B-rep modelling and repair | `GeometryRevision` identity only | Never | — |
| CFD-Post, EnSight, PyDPF | Post-processing of result files | JSON report only | Fits | Priority 2 (VTU export) |
| PyAnsys | Python drives a solver process | `caekit-py` and `caekit-wasm` run the solver in process | Fits | Today |
| HPC (SMP, DMP, GPU) | Threads, MPI, GPU kernels | One thread, binary64 | Needs decision: threads, MPI, GPU | Priority 7 |
| Granta materials | Curated property library | Constant properties with `MaterialSource` | Fits (cited data only) | Phase 4 (cited tables) |
| Verification Manual | Benchmark cases per release | Analytical reference per kind; native against WASI comparison | Fits | Today |
| Workbench GUI | Interactive pre- and post-processing | None; documents, packages and the command-line tool | Fits as a separate project, never in this repository | Priority 8 |

Not planned, and open to a roadmap proposal: SIwave (PCB SI/PI), Sherlock (electronics
reliability), Forte (engine combustion), Motor-CAD (electric machines), AQWA
(hydrodynamics) and Additive (AM process simulation).

### Where CAEKit is already similar

The rows of the map whose horizon is Today are similar as well.

| Ansys logic | CAEKit counterpart |
| --- | --- |
| Solution log with residual norms | `Convergence` with the recomputed true residual |
| Reaction and flux sums (FSUM, flux reports) | Signed `Balance` terms on every solve |
| Named selections drive loads | Named face and volume regions |
| MAPDL batch mode (`-b`) | `caekit run` with exit codes |

### Where CAEKit differs on purpose

| Topic | Ansys | CAEKit resolution |
| --- | --- | --- |
| Scale | Threads, MPI and GPU in the solver | The serial binary64 reference path defines the result. An accelerated backend lives outside the library crates and is checked against that path ([open decision](#open-decisions)). |
| Memory | Native address space | wasm32 can address at most 4 GiB. Reference models stay sized for wasm32, the WebAssembly path keeps an iterative solver, and large-model cases run native only. |
| Unconverged runs | Workflows can display intermediate results | Traces only. Fields and balances are withheld. |
| Input problems | A mix of warnings and errors | Every input problem is an error: a JSON path for a value that fails validation, the parser's description for a structural error, the version for an unsupported schema version ([errors](model.md#errors)). |
| Stochastic methods | Monte Carlo and random sampling | No random numbers today ([open decision](#open-decisions)). |
| Geometry | CAD and meshing in the product | Meshes are supplied in JSON today. Priority 2 adds mesh import. There is no geometry kernel. |
| Evolution | Defaults may change between releases | Additive kinds and optional fields under schema version 1. The meaning and digest of existing documents never change. |
| Material data | Curated libraries | Synthetic or cited values only, recorded in [provenance.md](provenance.md). |
| Delivery | A desktop suite with a licence server | A library embedded in the caller's process, under MIT or Apache-2.0, with optional interfaces built on it. |
