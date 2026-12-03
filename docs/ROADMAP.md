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

The first release, 0.1.0, is defined by [ten engineering capabilities](#3-the-ten-release-capabilities)
that must be verified, documented, benchmarked and available from Rust, the command line,
Python and WebAssembly before it is published.

## Priorities

Decided: work follows these seven priorities. Work on a later priority does not displace
open work on an earlier one. Within a priority, the list order is the order of the work,
subject to the prerequisites that each item names. A method or a capability carries its
own tests and benchmark from the change that adds it
([acceptance criteria](#acceptance-criteria-for-a-capability)); priority 2 is the
workspace-wide part of verification and benchmarking, not a later substitute for it.

| Order | Priority | What it means |
| --- | --- | --- |
| 1 | [Numerical core maturation](#1-numerical-core-maturation) | The sparse direct solver, finite-element building blocks, an eigen solver, a time integrator and a Newton driver: the numerics that the release capabilities need |
| 2 | [Verification and benchmarking](#2-verification-and-benchmarking) | Benchmark models, the conformance suite on every new solver, and the closing of the verification gaps of what exists |
| 3 | [The ten release capabilities](#3-the-ten-release-capabilities) | Implement and mature ten capabilities in structures, heat transfer, flow and electrostatics until each meets the acceptance criteria |
| 4 | [API, usability and integration](#4-api-usability-and-integration) | Schemas, capability discovery, mesh import and result export, covering the ten capabilities on every surface |
| 5 | [Documentation and executable examples](#5-documentation-and-executable-examples) | An executed worked example for each release capability, and documentation that is true for the release |
| 6 | [Release 0.1.0](#6-release-010) | Publish to crates.io, PyPI, npm and GitHub Releases from one approved tag, once priorities 1 to 5 are done |
| 7 | [Expansion after 0.1.0](#7-expansion-after-010) | Further capabilities in phases, general-purpose coupling, scalability, more examples and, later, optional graphical interfaces |

**Why this order.** Each release capability that does not exist yet needs numerics that
`caekit-numerics` lacks today, so the numerical core comes first and is verified before
anything is built on it. The release then covers the basic problems of structures, heat
transfer, flow and electrostatics, so that its first users can apply it to real work and
their feedback can shape priority 7.

**What moved before the release.** The ten capabilities bring forward work that earlier
versions of this page placed after the release: electrostatics, the eigen solver, mass
matrices and quadratic triangles (formerly Phase 1); structural modal analysis, the time
integrator and transient conduction (formerly Phase 2); the Newton driver (formerly
Phase 4); and two-dimensional Taylor-Hood flow (formerly Phase 5). With them, the
maintainer settled the open decision on the convergence of non-iterative stages as the
[stage verification records](#decisions-taken) and took [six decisions](#decisions-for-release-010)
for the release. Nothing else was dropped or moved.

**Relation to the decision on accuracy and speed.** The earlier decision that accuracy
comes first, speed second and breadth third still holds within these priorities:

| Concern | Where it lives now |
| --- | --- |
| Accuracy | Priorities 1 and 2, and the accuracy and verification criteria of every capability. Every method meets its independent reference, its refinement order and its true residual before anything is built on it. |
| Speed of each method | Priorities 1 and 2 for the numerics and what exists, and the performance criterion of every capability. Every numerical method has a benchmark, measured with `caekit-bench` and recorded in [benchmarks.md](benchmarks.md) with the hardware, operating system, toolchain and command ([AGENTS.md section 4](../AGENTS.md#4-evidence)). A change that slows a recorded benchmark states the measured cost and the reason. Speed comes first from algorithms on the serial reference path. |
| Scale | [Priority 7](#scalability-and-performance): parallel execution stays an [open decision](#open-decisions). |
| Breadth | Priority 3 for the ten release capabilities, then [priority 7](#capability-expansion-in-phases). A capability starts only when the numerics it needs are verified and measured. The most demanding capabilities may use a specialised method instead of a general one. |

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

## Required accuracy at minimum cost

Decided: CAEKit should reach the required accuracy with the least execution time and the
least memory. This principle guides every choice of method, such as an element order, a
linear solver, a discretization, the dimension of a model or a time step, and it relaxes no
rule of [AGENTS.md](../AGENTS.md).

- **Benchmark-driven.** Where CAEKit offers more than one method for a problem, the
  methods are compared on the same reference problems at equivalent measured accuracy,
  and their execution time and peak memory are recorded in [benchmarks.md](benchmarks.md)
  with the hardware, operating system, toolchain and command. The accuracy is measured
  against the analytical reference of the problem, not estimated.
- **One method per capability in 0.1.0.** Release 0.1.0 offers one method for each
  capability, the simplest one that meets its acceptance criteria, and no field that
  selects a method, an element order or a time scheme.
- **Advanced methods arrive with their selection.** Alternative methods, such as quadratic
  elements, higher-order time schemes, adaptive time steps, other model dimensions or
  other discretizations, arrive after 0.1.0 together with automatic selection from the
  characteristics, size and target accuracy of a problem, and with a manual choice wherever
  one applies ([priority 7](#benchmark-driven-method-selection)). None of them is a
  requirement of release 0.1.0. A model that names no method keeps the 0.1.0 method, so
  earlier documents keep their meaning and digests.
- **Every method stands on its own.** Each method meets the
  [acceptance criteria](#acceptance-criteria-for-a-capability) by itself, and the report
  names the method that ran.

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

**Release gate.** Release 0.1.0 needs each of the ten capabilities of
[priority 3](#3-the-ten-release-capabilities) to be Implemented, not Experimental, in
[CAPABILITIES.md](CAPABILITIES.md). Beyond the criteria above, each one has, before the
release: a refined benchmark model recorded in [benchmarks.md](benchmarks.md), not only
its reference model; an entry in the JSON Schema and the capability listing of
[priority 4](#4-api-usability-and-integration); and an executed worked example of
[priority 5](#5-documentation-and-executable-examples). A benchmark records a measurement
and sets no speed target.

## 1. Numerical core maturation

`caekit-numerics` holds one solver today, a Jacobi-preconditioned conjugate gradient for
symmetric positive definite systems. The release capabilities need more. In order:

1. **A core conformance suite**, written before the solver it tests: every solver returns
   a verified answer or an honest refusal, never a wrong one
   ([accepted; its generated tier runs for the conjugate gradient](conformance.md)).
2. **An in-house sparse direct solver** ([decided](#decisions-taken)), built in this order:
   1. Fill-reducing ordering (approximate minimum degree) and symbolic analysis
      ([done](conformance.md#3b-ordering-and-symbolic-analysis): checked by C7 against
      brute-force elimination and [benchmarked](benchmarks.md#direct-solver)).
   2. Simplicial LDLᵀ for symmetric positive definite systems: elasticity, conduction,
      electrostatics and the shifted systems of the eigen solver
      ([done](conformance.md#3c-simplicial-ldl-factorization): verified on every symmetric positive definite
      problem of the suite whose equilibrated condition estimate is at least 2⁻⁵³, refuses the
      others with the reason, and is
      [benchmarked](benchmarks.md#direct-solver). It agrees with the conjugate gradient on
      all nine systems that the reference models solve with it, within a rigorous bound
      rather than a tolerance ([3c](conformance.md#agreement-on-the-reference-models)). The
      systems are small, at most 32 unknowns and three of them trivial, so this checks that the
      two solvers see the same system and give the same answer, not their behaviour at scale;
      the coupled energy stage of `cooling_channel` is a partitioned Gauss-Seidel iteration
      and not part of the comparison. The WASI run is verified in CI on Node.js 24, every WASI
      test target and reference case passing; an older Node.js of the development environment
      crashed in V8's garbage collector in one debug physics test, which CI does not reproduce.
   3. Symmetric indefinite systems with a known sign structure, the Stokes saddle point of
      laminar flow and constraint systems, by a regularized quasidefinite LDLᵀ
      ([decided](#decisions-taken); [implemented](conformance.md#3d-regularized-quasidefinite-ldl-factorization):
      verified on the nonsingular saddle point and constraint systems of the suite, refuses
      singular ones such as an undetermined pressure level, and is
      [benchmarked](benchmarks.md#direct-solver)). The caller declares the sign of each
      unknown. A general indefinite solve with pivoting follows after 0.1.0
      ([Phase 1](#phase-1-elements-solvers-and-dc-conduction)).
   4. LU for nonsymmetric systems: the Newton steps of laminar flow
      ([decided](#decisions-taken); [implemented](conformance.md#3e-sparse-lu-factorization):
      a left-looking LU with threshold partial pivoting, verified on every nonsingular problem
      of the suite that it accepts, refusing singular and near-singular ones, and
      [benchmarked](benchmarks.md#direct-solver); reviewed independently and fuzzed on 3 December
      2026, with its findings fixed).
   5. Supernodal factorization, once the benchmarks show that the simplicial
      factorization limits the reference models. It is not a release requirement.
3. **Finite-element building blocks** in a new crate `caekit-fem`, below the domain crates:
   shape functions and quadrature for linear tetrahedra and for linear and quadratic
   triangles,
   generic scalar and vector operators, and consistent mass and heat-capacity matrices;
   and a two-dimensional triangular mesh type in `caekit-mesh`. An existing kind moves to
   `caekit-fem` only if its reports stay bitwise identical. Quadratic tetrahedra follow
   after 0.1.0 ([decision R1](#decisions-for-release-010)).
4. **A generalized symmetric eigen solver** for the lowest eigenpairs of `K x = λ M x`, by
   shift-invert on the LDLᵀ factorization (Lanczos with full reorthogonalization, or
   subspace iteration). Its starting vectors are fixed by a stated rule instead of drawn at
   random, and it uses only correctly rounded operations, so that native and WASI results
   agree.
5. **A fixed-step implicit time integrator** for first-order systems `C ẏ + K y = f(t)`:
   backward Euler. Higher-order schemes and adaptive steps follow after 0.1.0
   ([decision R6](#decisions-for-release-010)).
6. **A Newton driver** with line search for stationary nonlinear systems, reporting one
   `Convergence` per iteration with the recomputed nonlinear residual. Load stepping
   follows in [Phase 4](#phase-4-nonlinear-framework).

Krylov solvers with ILU (GMRES or BiCGStab) are not needed for the release models, which
the direct solver covers; they stay in [Phase 1](#phase-1-elements-solvers-and-dc-conduction).

- **Prerequisites:** the crate layout of `caekit-fem` accepted in
  [ARCHITECTURE.md](ARCHITECTURE.md).
- **Exit criteria:**
  - The conformance suite passes on the existing conjugate gradient and on every new
    solver.
  - The direct solver gives bitwise-identical results on every CI host and under WASI, and
    agrees with the existing conjugate gradient on every reference model that both solve.
  - Each direct-solver stage has a recorded benchmark before the next stage starts.
  - Every new stage reports the common `Convergence` record and its method's metrics, as
    the [stage verification records](#decisions-taken) decide: a direct stage its threshold,
    its stop reasons (pivot breakdown) and the recomputed residual ‖b − Ax‖; an eigen
    stage its threshold, its stop reasons, the recomputed residual ‖Kx − λMx‖ of every
    returned pair and the departure from M-orthonormality; a Newton stage the nonlinear
    residual of every iteration. All of them are defined in [model.md](model.md).
  - The eigen solver reproduces a generated pencil whose discrete eigenvalues are known in
    closed form, such as the one-dimensional Laplacian with a consistent mass matrix.
  - Shape functions reproduce polynomials of their degree exactly, each quadrature rule
    integrates its stated degree exactly, and a mass matrix gives the exact total mass and
    rigid-body kinetic energy.
  - The time integrator shows its order on `y′ = −k y`, and the Newton driver shows
    quadratic convergence on a nonlinear system with a known root.

## 2. Verification and benchmarking

1. **Benchmark models**: refined versions of the reference models, generated by a script,
   large enough that the solve dominates the measured time. The reference models solve in
   about 9 to 120 µs, comparable to parsing them
   ([benchmarks.md](benchmarks.md#how-far-these-times-can-be-trusted)). Every capability of
   priority 3 adds its own benchmark model with the same generator.
2. **Close the verification gaps of implemented capabilities.** `elastic_solid` is
   verified only on affine fields, which linear tetrahedra reproduce exactly. Add a
   refinement study on a closed-form solution with a curved displacement field and record
   the measured orders of displacement and stress on its physics page. A candidate that
   the existing condition kinds can express: a block of length `L` under a uniform axial
   body force `b`, with `u_x = 0` on `x = 0`, sliding supports on the four lateral faces
   and a free end. Then `u_y = u_z = 0`, equilibrium gives `σ_xx = b (L − x)`, and
   `u_x = b (L x − x²/2)/(λ + 2μ)`, which linear tetrahedra cannot reproduce exactly.
   Measure the stress error of `thermoelastic_solid` on its temperature-gradient case as
   well; today only its displacement error is measured.
3. **Finite-element benchmarks** of [conformance.md](conformance.md#2c-fe-discretization-benchmarks):
   the patch tests first, then NAFEMS T4 and the Lamé cases, and LE1 and LE10 once stress
   recovery exists ([decision 8](conformance.md#5-decisions)).
4. **The native and WASI comparison** of every new solver of priority 1, in the
   conformance suite and in `scripts/verify-reference-cases.mjs`.
5. **Accuracy-cost records**, by the [principle](#required-accuracy-at-minimum-cost) of
   required accuracy at minimum cost: for the method of each release capability, the
   benchmark records the error against the analytical reference at each refinement level,
   with the execution time and peak memory, in [benchmarks.md](benchmarks.md). These
   records are the baseline that the advanced methods of
   [priority 7](#benchmark-driven-method-selection) are compared against.

- **Exit criteria:**
  - Every existing kind has a benchmark model whose solve dominates its measured time,
    recorded in [benchmarks.md](benchmarks.md).
  - The elastic refinement study meets its measured order, and CAPABILITIES.md lists
    `elastic_solid` as Implemented without the gap.
  - The measured stress orders of `elastic_solid` and `thermoelastic_solid` are recorded
    on their physics pages.

## 3. The ten release capabilities

Release 0.1.0 needs these ten capabilities. The minimum scope is what 0.1.0 must support;
anything beyond it is welcome but does not delay the release. Every capability meets the
[acceptance criteria](#acceptance-criteria-for-a-capability) and the
[release gate](#acceptance-criteria-for-a-capability); each entry below names only what
is specific to it. The current status of each is in [CAPABILITIES.md](CAPABILITIES.md#release-010).

| Capability | Minimum 0.1.0 scope | Builds on |
| --- | --- | --- |
| [Linear elastic deformation](#linear-elastic-deformation) | 3D linear elasticity | `elastic_solid` |
| [Stress and strain analysis](#stress-and-strain-analysis) | 3D static analysis | `elastic_solid`, `thermoelastic_solid` |
| [Steady-state heat transfer](#steady-state-heat-transfer) | 3D conduction, convection boundaries, multiple materials | `heat_conduction`, `multimaterial_heat_conduction` |
| [Transient heat transfer](#transient-heat-transfer) | Time-dependent heat conduction | A new kind |
| [Thermal expansion](#thermal-expansion) | Temperature-induced deformation and stress | `thermoelastic_solid` |
| [Modal analysis](#modal-analysis) | Natural frequencies and vibration modes | A new kind |
| [Pressure drop analysis](#pressure-drop-analysis) | Basic pipe and channel flow | `laminar_channel`, and a circular pipe |
| [Laminar flow](#laminar-flow) | 2D incompressible flow | A new kind |
| [Electrostatic analysis](#electrostatic-analysis) | Electric potential and field | A new kind |
| [Conjugate heat transfer](#conjugate-heat-transfer) | Basic fluid-solid heat transfer | `cooling_channel` |

The order of the work follows the prerequisites:

1. The capabilities that exist: steady-state heat transfer, thermal expansion, conjugate
   heat transfer and the parallel-plate part of pressure drop analysis need a benchmark
   model and, where missing, measured evidence.
2. The circular pipe of pressure drop analysis, which needs no new numerics.
3. Linear elastic deformation and stress and strain analysis, after the gap of
   [priority 2](#2-verification-and-benchmarking) is closed.
4. Electrostatic analysis, on the scalar operator of `caekit-fem`.
5. Transient heat transfer, on the time integrator.
6. Modal analysis, on the eigen solver.
7. Laminar flow, on quadratic triangles, LU and the Newton driver.

- **Exit criteria:** CAPABILITIES.md lists all ten capabilities as Implemented, and each
  meets the release gate except for the work of priorities 4 and 5.

### Linear elastic deformation

| | |
| --- | --- |
| Engineering problem | How a three-dimensional part deforms under surface loads, body forces and supports, and which reactions the supports carry |
| Minimum 0.1.0 scope | Static, isotropic, linear elasticity with small strain and one material on linear tetrahedra. Displacement per component, traction and pressure boundaries, a uniform body force, and supports that remove all six rigid-body modes |
| Builds on | `elastic_solid` on linear tetrahedra, which is Experimental because its error on curved fields is not measured |
| Work before the release | The curved-field refinement study of [priority 2](#2-verification-and-benchmarking); a benchmark model; the accuracy-cost record of priority 2 |
| Not in 0.1.0 | Several materials, anisotropy, contact, large deformation, plasticity, dynamics other than modal analysis, buckling, beams and shells, point loads and elastic supports, quadratic tetrahedra and any selection of element order or solver (planned in [priority 7](#benchmark-driven-method-selection)). Linear tetrahedra are too stiff in bending and near incompressibility; the physics page states the measured error |
| Technical dependencies | The verification and benchmarking of priority 2 |
| Specific acceptance | The existing patch test and load integrals; the curved-field reference with its measured displacement order (2 in the L2 norm expected for linear elements) |
| Decisions | [R1](#decisions-for-release-010), decided |

### Stress and strain analysis

| | |
| --- | --- |
| Engineering problem | The stresses and strains in a statically loaded three-dimensional part, to compare them with allowable values and locate their peaks |
| Minimum 0.1.0 scope | The Cauchy stress tensor, the von Mises stress, the small-strain tensor and the principal stresses of the static analysis of [linear elastic deformation](#linear-elastic-deformation) and of [thermal expansion](#thermal-expansion), at cell centroids, with the strain energy and the support reactions |
| Builds on | The `cauchy_stress`, `von_mises_stress` and `elastic_energy` outputs of `elastic_solid` and `thermoelastic_solid`. Strain and principal-stress outputs are new; they are additive outputs, so existing reports and digests do not change |
| Work before the release | Strain and principal-stress outputs with a stated ordering and sign convention (tension positive); the measured stress and strain orders; a second reference with a stress gradient in more than one direction |
| Not in 0.1.0 | Nodal stress recovery (averaging or superconvergent patch recovery), stress linearization, failure criteria other than von Mises, fatigue. At re-entrant corners and point supports the stress is singular and does not converge; the physics page states this |
| Technical dependencies | Linear elastic deformation; the stress refinement of priority 2 |
| Specific acceptance | On the curved-field reference, `σ_xx = b (L − x)` and `ε_xx = b (L − x)/(λ + 2μ)` with their measured orders (1 expected for cell values of linear tetrahedra); the Lamé solution of a thick-walled cylinder under internal pressure; a balance of the strain energy against half the work of the applied loads and the support reactions (Clapeyron's theorem), with signed terms |
| Decisions | [R1](#decisions-for-release-010), decided |

### Steady-state heat transfer

| | |
| --- | --- |
| Engineering problem | The temperatures, heat fluxes and heat rates in a solid part or an assembly of materials with fixed temperatures, applied heat flux, surface convection and internal heat generation |
| Minimum 0.1.0 scope | Steady three-dimensional conduction on tetrahedra; one or several isotropic materials of constant conductivity in ideal contact; temperature, heat flux, insulation and convection boundaries; a uniform heat source per region |
| Builds on | `heat_conduction` and `multimaterial_heat_conduction`, both Implemented |
| Work before the release | A benchmark model for each kind; a worked example for `multimaterial_heat_conduction`, which has none |
| Not in 0.1.0 | Temperature-dependent or anisotropic conductivity, radiation, contact resistance and nonconforming interfaces, spatially varying flux or source |
| Technical dependencies | The benchmark generator of priority 2 |
| Specific acceptance | The existing references: linear profile, flux with convection, parabolic profile with a source, a two-layer and a curved two-material profile, with measured second-order temperature and first-order flux convergence; regional and interface balances |
| Decisions | None |

### Transient heat transfer

| | |
| --- | --- |
| Engineering problem | How the temperatures of a part evolve after a change of boundary temperature, heat flux, convection or heat generation, such as heat-up and cool-down times |
| Minimum 0.1.0 scope | Transient three-dimensional conduction `ρ c_p ∂T/∂t = ∇·(k ∇T) + q` on tetrahedra; one or several materials with constant conductivity, density and specific heat; a uniform initial temperature or an initial nodal field; the boundary conditions of steady-state heat transfer, constant in time; a fixed time step with backward Euler; the temperature field, boundary heat rates and stored energy at requested times, at most a stated number of them, inline in the report; one `Convergence` per time step |
| Builds on | A new additive kind on the conduction assembly and the heat-capacity matrix |
| Work before the release | The kind, its outputs at requested times, its stage records and its balances |
| Not in 0.1.0 | Boundary values that vary in time, higher-order time schemes and adaptive time steps (planned in [priority 7](#benchmark-driven-method-selection)), phase change, temperature-dependent properties, radiation, moving sources, thermal stress during the transient |
| Technical dependencies | The time integrator and the heat-capacity matrix of priority 1 |
| Specific acceptance | A slab with fixed face temperatures `T_s`, insulated lateral faces and an initial field `T_s + A sin(π x/L)`, whose exact solution is `T_s + A sin(π x/L) exp(−π² α t/L²)` with `α = k/(ρ c_p)`; the measured temporal order (1 for backward Euler) and spatial order (2); the steady solution of steady-state heat transfer as the long-time limit; per step, the change of stored energy equals the net boundary inflow and the generation over the step, as signed terms; a run that stops at a step returns no fields |
| Decisions | [R6](#decisions-for-release-010), decided. Long histories beyond the requested times stay with the open decision on large fields and series |

### Thermal expansion

| | |
| --- | --- |
| Engineering problem | The deformation and stress that a temperature field causes in a part that cannot expand freely |
| Minimum 0.1.0 scope | Steady conduction followed by one-way thermoelastic equilibrium on the same tetrahedral mesh; one material with a constant expansion coefficient and a stress-free reference temperature; the thermal conditions of steady-state heat transfer and the mechanical conditions of linear elastic deformation |
| Builds on | `thermoelastic_solid`, Implemented |
| Work before the release | The measured stress order of priority 2; the strain outputs of [stress and strain analysis](#stress-and-strain-analysis), with the thermal strain reported separately from the total; a benchmark model; a worked example, since it has none today |
| Not in 0.1.0 | Several materials, temperature-dependent properties, deformation feeding back into heat flow, thermal stress during a transient |
| Technical dependencies | Steady-state heat transfer, linear elastic deformation, stress and strain analysis |
| Specific acceptance | The existing stress-free expansion, restrained expansion and temperature-gradient references, with the measured displacement and stress orders |
| Decisions | [R1](#decisions-for-release-010), decided |

### Modal analysis

| | |
| --- | --- |
| Engineering problem | The natural frequencies and vibration mode shapes of a three-dimensional part, to keep them away from the frequencies that excite it |
| Minimum 0.1.0 scope | Undamped free vibration of an isotropic linear elastic solid on linear tetrahedra with a consistent mass matrix from the density; the displacement supports of linear elastic deformation, or none; the lowest requested number of modes; natural frequencies in Hz, mass-normalized mode shapes, and participation factors and effective masses per global direction |
| Builds on | A new additive kind on the stiffness of `elastic_solid` and a new mass matrix |
| Work before the release | The kind, its outputs, the ordering and sign rule of its modes, its stage records and its balances |
| Not in 0.1.0 | Damping, prestress, rotating parts, harmonic and transient response, buckling, acoustic modes, beams and shells, modes in a frequency band, lumped masses |
| Technical dependencies | The eigen solver, LDLᵀ and the mass matrix of priority 1; linear elastic deformation |
| Specific acceptance | A prismatic bar fixed at one end with sliding supports on its lateral faces, whose axial modes, identified by their shapes, have `ω_n = (2n − 1) π/(2L) √((λ + 2μ)/ρ)`, with the measured eigenvalue order (2 expected for linear tetrahedra) and frequencies that approach the exact ones from above, as a consistent mass matrix gives; six zero frequencies, to a stated threshold, for a body without supports; the exact total mass; the recomputed residual ‖Kφ − ω²Mφ‖ of every mode; per mode, the signed balance of kinetic against strain energy, `ω² φᵀMφ/2 − φᵀKφ/2`, closes, and the sum of the effective masses is reported against the total mass as a ratio, not as a balance; a stated ordering, normalization and sign rule, also for repeated frequencies |
| Decisions | [R1](#decisions-for-release-010) and [R2](#decisions-for-release-010), and the [stage verification records](#decisions-taken), all decided |

### Pressure drop analysis

| | |
| --- | --- |
| Engineering problem | The pressure loss for a given flow, or the flow for a given pressure difference, in a straight pipe or a narrow channel |
| Minimum 0.1.0 scope | Steady, fully developed, laminar flow of an incompressible Newtonian fluid in a circular pipe and between parallel plates; a pressure drive or a volume-flow drive; pressure loss, flow rates, velocity profile, wall shear and Reynolds number |
| Builds on | `laminar_channel` for parallel plates, Implemented. The circular pipe is new: an additive kind, or an optional cross-section field whose absence keeps today's plates and digests |
| Work before the release | The circular pipe on a radial line mesh; an optional Reynolds limit for the pipe and the channel, absent by default, beyond which the run stops with a stated stop reason and returns no fields; a benchmark model for each geometry |
| Not in 0.1.0 | Turbulent and transitional flow, entrance length, fittings and other minor losses, rough walls, ducts other than circular pipes and parallel plates, pipe networks, compressibility, non-Newtonian fluids. Without the optional limit, the solver does not check that the flow is laminar, and the physics page states the limit |
| Technical dependencies | None beyond the existing line meshes and solvers |
| Specific acceptance | Hagen-Poiseuille, `Δp = 128 μ L Q/(π D⁴)` with the parabolic profile, and the measured order of the radial discretization; the axial balance of the pressure force against the wall shear force; both drives |
| Decisions | [R4](#decisions-for-release-010), decided |

### Laminar flow

| | |
| --- | --- |
| Engineering problem | The velocity and pressure of a slow, viscous flow in a two-dimensional geometry, such as a channel with a step or an obstacle, or a driven cavity, and the forces on its walls |
| Minimum 0.1.0 scope | Steady two-dimensional incompressible Navier-Stokes flow of a Newtonian fluid with constant density and viscosity, with Stokes flow as its limit; Taylor-Hood triangles (quadratic velocity, linear pressure); no-slip walls with an optional tangential wall velocity, prescribed inlet velocity as a uniform value or as nodal values, prescribed outlet pressure or a traction-free outlet, and symmetry lines; velocity and pressure fields, the flow rate through each boundary and the force on each wall |
| Builds on | A new additive kind in `caekit-fluids` on `caekit-fem` ([R3](#decisions-for-release-010)). The absence of a method field means Taylor-Hood, so a later finite-volume method can be added as an option without changing the meaning of existing documents |
| Work before the release | The kind, its conditions, outputs, stage records and balances |
| Not in 0.1.0 | Transient flow, turbulence, three dimensions, heat transfer in the flow, compressibility, free surfaces, non-Newtonian fluids, stabilized formulations. Without stabilization, the Galerkin formulation fails at high cell Reynolds numbers: Newton may then not converge and the run returns no field. The physics page states the measured limit |
| Technical dependencies | Quadratic triangles and the triangular mesh, the quasidefinite LDLᵀ, LU and the Newton driver of priority 1. The quasidefinite solve refuses a singular system, so the kind fixes the pressure level itself where no boundary does, for example in a driven cavity, by pinning one pressure unknown (decided on 3 December 2026; a mean-pressure constraint would add a dense row to the pattern of AᵀA that orders the LU). The kind then recomputes the continuity equation of the pinned unknown, the net flux through the boundary, and reports it in its balances |
| Specific acceptance | Plane Poiseuille and Couette flows, which lie in the Taylor-Hood space and are reproduced to rounding; the Kovasznay flow, an exact Navier-Stokes solution, with measured orders (3 for velocity and 2 for pressure in the L2 norm expected); quadratic Newton convergence; signed mass and momentum balances over the boundaries; the measured discrete divergence |
| Decisions | [R3](#decisions-for-release-010), decided. The open decision on a reference rule for flows without a closed form is not needed while every reference is an exact solution |

### Electrostatic analysis

| | |
| --- | --- |
| Engineering problem | The electric potential, electric field and electrode charges in insulating materials between electrodes, and the capacitance of an electrode arrangement |
| Minimum 0.1.0 scope | Three-dimensional linear electrostatics `−∇·(ε ∇φ) = ρ_v` with `E = −∇φ` on tetrahedra; one or several isotropic dielectrics of constant permittivity; fixed-potential electrodes, a surface charge density, and zero normal electric displacement where nothing is assigned; a uniform volume charge per region; potential, electric field, electric displacement, the charge of each electrode, the capacitance between two electrodes and the field energy |
| Builds on | A new additive kind in a new crate `caekit-electromagnetics`, on the scalar operator of `caekit-fem`, because a domain crate cannot use the conduction operator of `caekit-thermal` |
| Work before the release | The crate, the kind, its conditions and outputs, and its balances |
| Not in 0.1.0 | DC conduction ([Phase 1](#phase-1-elements-solvers-and-dc-conduction)), anisotropic or field-dependent permittivity, floating electrodes, unbounded domains other than by truncation at a stated boundary, time-varying fields, magnetics, forces on conductors |
| Technical dependencies | `caekit-fem` and LDLᵀ of priority 1, or the existing conjugate gradient |
| Specific acceptance | A parallel-plate capacitor, reproduced exactly; two dielectric layers in series; a coaxial capacitor, `φ(r) = V ln(r_o/r)/ln(r_o/r_i)` with capacitance `2π ε/ln(r_o/r_i)` per unit length, with measured orders (2 for potential, 1 for field); Gauss's law as a signed balance, in which the electrode and boundary charges and the volume charge sum to zero; the field energy against `C V²/2` |
| Decisions | None beyond the crate layout in [ARCHITECTURE.md](ARCHITECTURE.md) |

### Conjugate heat transfer

| | |
| --- | --- |
| Engineering problem | How much heat a coolant removes from a heated solid wall, and the temperatures of the coolant and the wall |
| Minimum 0.1.0 scope | Laminar channel flow, wall conduction and coolant energy transport, coupled two-way across nonmatching meshes with a supplied film coefficient: today's `cooling_channel` ([R5](#decisions-for-release-010)) |
| Builds on | `cooling_channel`, Implemented |
| Work before the release | A benchmark model; a worked example, since it has none today |
| Not in 0.1.0 | A film coefficient computed from the flow, heat flux or convection on the hot face, a resolved two- or three-dimensional conjugate solve and the selection between 1D, 2D and 3D models (planned in [priority 7](#benchmark-driven-method-selection)), turbulence, temperature-dependent properties, phase change |
| Technical dependencies | Pressure drop analysis and steady-state heat transfer |
| Specific acceptance | The existing thermal-circuit reference, the closing energy balances and the first-order refinement of the upwind energy equation |
| Decisions | [R5](#decisions-for-release-010), decided |

## 4. API, usability and integration

1. **A machine-readable model schema.** A JSON Schema of model version 1 and result
   version 1, covering the ten release capabilities and shipped with the packages, so that
   editors, form builders and AI tools can write valid documents without reading Rust. The
   schema describes structure only: positivity, mesh topology and the consistency of
   regions stay in `check`, which remains authoritative. How the schema is produced is an
   [open decision](#open-decisions).
2. **Capability discovery.** One call on every surface (Rust, the command line, Python and
   JavaScript) that lists the physics kinds with their outputs, stages and units as a JSON
   document. It is derived from the same constants that validation uses (the `OUTPUTS`
   constants behind `Physics::supports`), so it cannot drift from what `check` accepts. A
   new document needs its own versioning, which the same open decision covers.
3. **Mesh import and result export**, in a new crate `caekit-formats` with parsers and
   writers that work on strings or bytes and do no file I/O: Gmsh MSH 4.1 import of
   tetrahedral and triangular meshes (the file format only, no Gmsh code) and VTU export
   for viewers such as ParaView, including mode shapes and the fields at requested times,
   available from all three surfaces.
4. **Every release capability on every surface**: the Rust API, the command line, Python
   and WebAssembly, with TypeScript declarations of its outputs and the package tests that
   solve every saved model.
5. **A review of the public Rust API before 1.0**: which lower-crate types `caekit`
   re-exports, how bindings map `Error` variants, and the semver policy for the 1.x
   series. It is not a release gate for 0.1.0.

- **Prerequisites:** the open decision on the machine-readable schema, for items 1 and 2;
  the crate layout accepted in [ARCHITECTURE.md](ARCHITECTURE.md), for item 3.
- **Exit criteria:**
  - The schema accepts every reference model, rejects the structurally invalid models of
    the test suites, and a test fails when a field of the Rust types is missing from it.
  - A test compares the capability listing with `Physics::supports` for every kind and
    output.
  - Mesh import and export pass round-trip tests, and imported meshes give the same reports
    as the equivalent inline meshes.

## 5. Documentation and executable examples

The physics page, the model documentation and the capability entry of each capability are
written in the change that adds it ([AGENTS.md section 3](../AGENTS.md#3-documentation-is-part-of-the-change));
this priority does not defer them. In order:

1. **Worked examples** of direct use and of embedding, one per surface:
   [examples.md](examples.md). The Rust, Python and JavaScript examples check their result
   against a closed-form value; the shell example shows exit-code handling. Done in this
   form.
2. **One worked example per release capability**, starting with those that have none
   ([CAPABILITIES.md](CAPABILITIES.md) lists them), in the form of
   [examples.md](examples.md).
3. **A documentation review for the release**: README.md, CAPABILITIES.md, llms.txt and the
   package READMEs present the ten capabilities with their status, their supported and
   unsupported conditions and their evidence, and advertise nothing more.

- **Exit criteria:** every release capability has a worked example that runs in CI from the
  page that shows it and states the independent check of its result; a shell example relies
  only on behaviour that the command-line tests cover; `node scripts/check-docs.mjs` passes.

## 6. Release 0.1.0

1. **Release 0.1.0** following [RELEASING.md](RELEASING.md): the crates on crates.io, the
   Python wheels on PyPI, the npm package and the command-line binaries on GitHub
   Releases, from one tag approved by a maintainer. Right after it, every registry moves
   to trusted publishing, as RELEASING.md describes; crates.io and npm accept a trusted
   publisher only for a package that already exists.

- **Prerequisites:** the exit criteria of priorities 1 to 5, including the
  [release gate](#acceptance-criteria-for-a-capability) for each of the ten capabilities;
  the one-time setup in RELEASING.md, done by a maintainer.
- **Exit criteria:**
  - The release workflow's tests pass on the published artifacts: the Python tests on the
    installed wheels and the smoke test of the packed npm package.
  - The pre-release note leaves the README, and the install commands of the README work
    on a clean machine.

## 7. Expansion after 0.1.0

After the release, work continues in this order: capability expansion in phases,
general-purpose coupling, then scalability. Benchmark-driven method selection follows as
its prerequisites arrive. Examples grow with every capability and with the feedback of
users. Graphical interfaces are considered last.

### Capability expansion in phases

New physics arrives in phases ordered by prerequisites.

- An item enters a phase only after its prerequisites, including the open decisions it
  names, are done. Within a phase, the list order is the order of the work.
- Every item meets the [acceptance criteria](#acceptance-criteria-for-a-capability). The
  exit criteria below list only what is specific to each phase.
- New solvers, element orders and options are opt-in through optional fields. A field that
  is absent is skipped when the model is serialized (`skip_serializing_if`), so existing
  reports and `crates/caekit/tests/model_identity.rs` stay unchanged.
- A new crate follows [where a change belongs](ARCHITECTURE.md#where-a-change-belongs).

#### Phase 1: elements, solvers and DC conduction

- **Deliverables:**
  - A general symmetric indefinite direct solve with threshold Bunch–Kaufman pivoting and
    delayed pivots, in a multifrontal or supernodal factorization (as MA57 and MUMPS), for
    systems whose sign structure is not known in advance, such as contact and some mixed
    formulations; C6 checks its inertia.
  - GMRES or BiCGStab with ILU.
  - Hexahedra, and triangles for plane and axisymmetric solids and heat conduction.
  - DC conduction in `caekit-electromagnetics`.
- **Prerequisites:** `caekit-fem` and the triangular mesh of priority 1.
- **Exit criteria:**
  - Hexahedra and the plane and axisymmetric triangles show the expected order, and join
    the accuracy-cost comparisons of priority 2.
  - The Krylov solvers agree with the direct solver on every reference model that both
    solve.
  - References: the resistance `L/(σ A)` of a straight conductor and a two-conductor
    series path.

#### Phase 2: linear dynamics and frequency domain

- **New crates:** `caekit-acoustics`.
- **Deliverables:**
  - Acoustic modal analysis and linear buckling.
  - Harmonic response and response spectrum (mode combination).
  - Helmholtz acoustics.
  - Structural transient dynamics on the time integrator of priority 1.
  - Beams and linear shells (MITC).
  - Bonded contact and MPC with Lagrange multipliers, solved by LDLᵀ.
  - Submodeling through mapped boundary displacements.
  - Lumped thermal networks.
  - Time and frequency series outputs beyond the requested times of transient heat
    transfer.
- **Prerequisites:**
  - LDLᵀ, LU, the eigen solver, the mass matrix and the time integrator from priority 1;
    modal analysis and transient heat transfer from priority 3; the elements from Phase 1.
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
  - The order and normalization of eigenpairs follow the rule of modal analysis.

#### Phase 3: design exploration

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

#### Phase 4: nonlinear framework

- **Deliverables:**
  - Load stepping for the Newton driver of priority 1, reporting one `Convergence` per step.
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
  - The LDLᵀ solver and the Newton driver from priority 1.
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

#### Phase 5: flow and vector fields

- **Deliverables:**
  - A 3D unstructured cell-centred FV core with a polyhedral mesh type and import.
  - Three-dimensional and transient incompressible Navier-Stokes, beyond the
    two-dimensional laminar flow of priority 3.
  - Resolved 3D conjugate heat transfer.
  - Natural convection (Boussinesq).
  - Power-law flow on Taylor-Hood elements.
  - RANS.
  - Nedelec elements, 3D magnetostatics and eddy current.
- **Prerequisites:**
  - LDLᵀ, LU and the Newton driver from priority 1; GMRES or BiCGStab and the elements
    of Phase 1.
  - Laminar flow from priority 3 and the Phase 2 time stepping.
  - Open decisions on the flow reference rule and on complex results.
- **Exit criteria:**
  - Kovasznay flow (steady) and Taylor-Green flow (transient) exact solutions on the FV
    core.
  - Mass, momentum and energy balances close.
  - Magnetostatics: the field of an infinite conductor or a coaxial line.
  - Eddy current: skin depth in a half-space.
  - The MMS order on tetrahedral and polyhedral meshes, and the criteria for RANS and natural
    convection, follow the flow reference rule.

#### Phase 6: advanced physics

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
  - Phase 4 Newton load stepping, before contact.
  - The Phase 5 FV core, before compressible flow and VOF.
  - Phase 5 Nedelec elements, before EM.
  - Open decisions on chaotic-run agreement, random numbers (DEM packing) and the
    verification record of methods that solve no system.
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

### Benchmark-driven method selection

This puts the [principle](#required-accuracy-at-minimum-cost) of required accuracy at minimum
cost into practice. Release 0.1.0 has one method per capability; the advanced methods
below arrive after it, each together with its automatic selection and, where it applies, a
manual choice. None of it is a requirement of release 0.1.0. In order:

1. **Adaptive time stepping and a higher-order time scheme** (Crank-Nicolson or BDF2) for
   transient heat transfer ([R6](#decisions-for-release-010)): the step grows where the
   solution changes slowly and shrinks where it changes fast, controlled by a local error
   estimate, so that a stated accuracy is kept with fewer steps.
2. **Quadratic tetrahedra with automatic selection of the element order** for the
   structural capabilities ([R1](#decisions-for-release-010)), from the characteristics,
   size and target accuracy of a problem. They must reproduce quadratic fields exactly and
   show the expected orders: 3 for displacement, 2 for cell stress and 4 for eigenvalues.
   Whether the heat stage of `thermoelastic_solid` on a quadratic mesh also uses quadratic
   elements is settled by the same comparison.
3. **Selection between 1D, 2D and 3D conjugate heat transfer models**
   ([R5](#decisions-for-release-010)), once the resolved models of Phase 5 exist.
4. **Selection between finite-element and finite-volume flow methods**
   ([R3](#decisions-for-release-010)), once the finite-volume core of Phase 5 exists.

- **Rules:**
  - A method and its selection arrive in the same change, and the new method meets the
    [acceptance criteria](#acceptance-criteria-for-a-capability) on its own.
  - A model opts in through an optional field. A model that names nothing keeps the
    method of 0.1.0, so existing documents keep their meaning and digests.
  - It is deterministic: it depends only on the model and on fixed rules derived from the
    recorded benchmarks, never on timings taken during a run, because library crates use no
    clock. The same document selects the same method on every platform.
  - The report names the selected method, element order, model dimension or time steps.
- **Prerequisites:** the accuracy-cost records of
  [priority 2](#2-verification-and-benchmarking) as the baseline, and the same records for
  each new method; a local error
  estimate for item 1; for a target accuracy given as a model input, an a posteriori error
  estimate whose reliability is measured against the analytical references.
- **Exit criteria:**
  - On the benchmark set, every selection meets the target accuracy, measured against the
    analytical reference.
  - It needs no more execution time and memory than the best single method by more than a
    stated margin, measured and recorded in [benchmarks.md](benchmarks.md).
  - Adaptive time stepping reaches the accuracy of the fixed-step run of the same tolerance
    with fewer steps, on the transient references.

### General-purpose coupling

Today each coupled case is one hand-written physics kind: `cooling_channel` couples flow
and heat two ways by partitioned Gauss-Seidel with conservative 1D interval mapping, and
`thermoelastic_solid` passes temperatures one way to mechanics on a shared mesh. A new
combination of physics therefore needs a new kind, which does not scale to the breadth of
the phases above. In order:

1. **One-way Joule heating** in `caekit::physics`, from the DC conduction of Phase 1 and
   the existing conduction.
2. **Relaxation** (Aitken or quasi-Newton) and **2D and 3D surface mapping** that
   generalize the `cooling_channel` coupling scheme.
3. **A coupling layer** that composes verified single-physics solvers through declared
   field transfers, instead of one kind per pair. Its document shape depends on the
   schema version 2 [open decision](#open-decisions); until that is decided, new couplings
   stay additive kinds under version 1.
4. **Piezoelectric and vibro-acoustic coupling.**

- **Prerequisites:** Phase 1 DC conduction, for item 1; the Newton driver of priority 1,
  for item 2; the schema version 2 decision, for item 3; the electrostatics of priority 3
  and the Phase 2 acoustics, for item 4.
- **Exit criteria:**
  - A Joule-heated wire with a parabolic temperature profile.
  - A coupled solve matches the monolithic solve of the same equations.
  - Conservative mapping transfers the integral of the mapped quantity exactly, to
    rounding, between nonmatching surface meshes.
  - A static piezoelectric bar; a coupled 1D structure-acoustic column.
  - The existing coupled kinds keep their reports and digests.

### Scalability and performance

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

### More examples

1. **One worked example per capability** that becomes Implemented after 0.1.0.
2. **Examples that users ask for**: the uses and integrations that feedback on the
   published packages shows to be missing.
3. **A browser example** with a test that runs it, once the documentation tests can run
   `html` blocks.

- **Exit criteria:** as in [priority 5](#5-documentation-and-executable-examples).

### Optional graphical interfaces

Not a current priority. A graphical interface could make CAEKit usable without writing a
document by hand. When it is considered:

- It is a separate project, not part of this repository, built on the published packages,
  for example on the WebAssembly package in a browser. It contains no physics or numerics
  and never becomes a dependency of the library crates.
- It writes model documents and reads reports, so a run from the interface gives the same
  report as the same document from any other surface.
- **Prerequisites:** the schema and capability discovery of priority 4, VTU export or an
  equivalent result view, and the published packages of priority 6.

## Decisions taken

| Decision | Choice | Reason |
| --- | --- | --- |
| Priority | Accuracy, then speed, then breadth ([Priorities](#priorities)) | The value of CAEKit is a result that can be trusted and reproduced. |
| Product priorities | The seven [priorities](#priorities), in that order. They replace the earlier eight priorities, which placed the release before any new physics | The numerical core is verified before the capabilities that use it, and the capabilities before the interfaces and documentation that present them; breadth and scale beyond the release follow evidence. |
| First release | Release 0.1.0 is [priority 6](#6-release-010): it follows priorities 1 to 5 and needs the [ten capabilities](#3-the-ten-release-capabilities) of priority 3 to be Implemented. This replaces the earlier decision to release at the end of the packaging priority, after the basic usage examples | The first release covers the basic problems of structures, heat transfer, flow and electrostatics, so that its first users can apply it to real work and give feedback before breadth grows further. |
| Method selection | The required accuracy at minimum execution time and memory: one method per capability in 0.1.0, with no selection field; advanced methods arrive after 0.1.0 together with their automatic selection and, where it applies, a manual choice, and benchmarks at equivalent accuracy decide between them ([principle](#required-accuracy-at-minimum-cost)) | Accuracy comes first; among methods that reach it, the cheapest one serves users best, and only measurements can show which one that is. |
| Positioning | A general-purpose, embeddable library defined by the engineering problems it solves ([VISION.md](VISION.md)) | Commercial suites are a [technical reference](#technical-reference-comparison-with-a-commercial-suite) for breadth; they do not define CAEKit's identity or order. |
| Direct solver | In-house, simplicial first, supernodal only when benchmarks require it, which is not a release requirement ([priority 1](#1-numerical-core-maturation)) | It keeps the reference path deterministic and free of dependencies. The reference models are small, and the simplicial factorization is the part of a direct solver that is simplest to verify. `faer` (MIT) stays a candidate for the supernodal stage if an in-house one cannot meet a measured need, with default features off, no runtime SIMD or FMA dispatch and bitwise-identical results on CI hosts. |
| Conformance acceptance | LAPACK's THRESH = 30 for the residual, componentwise, reconstruction and forward-error ratios; the conjugate gradient is gated by its normwise backward error against `rtol` and by the agreement of its reported and recomputed residuals; the componentwise backward error gates direct solvers and is only reported for iterative ones ([conformance.md, decisions 1 to 3](conformance.md#5-decisions)) | The ratios and the threshold are the ones LAPACK's own test suite uses, so a pass means the same as there. Iterative solvers stop on a normwise residual, so only that can be required of them. |
| Stage verification records | Decided on 2 December 2026, settling the open decision on the convergence of non-iterative stages. Every numerical stage keeps the common `Convergence` record: its stage and method, whether it converged and why it stopped, its threshold, and the residual recomputed from the solved system, with its unit. Whether a stage converged is decided on these common fields. Each method adds its own verification metrics in optional fields whose names, units and meanings are fixed in [model.md](model.md) and the TypeScript declarations, never as a free-form list: a direct solve its pivot breakdown, RCOND estimate and componentwise backward error; an eigen solve the residual ‖Kx − λMx‖ of every pair and the departure from M-orthonormality; a Newton solve the nonlinear residual of every iteration; a time-stepping run one record per step ([R6](#decisions-for-release-010)). A metric that does not apply is not serialized, so existing reports do not change. The componentwise backward error also gates direct solvers, as the conformance acceptance requires | A user or a tool reads the same fields in every report to see whether a result can be trusted, without knowing the method; a new solver adds its metrics without a new report structure. |
| Nonsymmetric systems | Decided on 3 December 2026: for release 0.1.0, a left-looking sparse LU (Gilbert and Peierls 1988) with threshold partial pivoting by rows, τ = 2⁻³ with preference for the original diagonal and ties to the smallest row, power-of-two equilibration, the column order of the approximate minimum degree of the pattern of AᵀA, DGERFS refinement and acceptance on the original system, an RCOND estimate from solves with A and Aᵀ, and a singularity test that refuses when the estimated smallest singular value of the factors is at most 2β, with β the backward-error bound of the factorization. The 8 steps of inverse iteration behind that estimate are measured on boundary cases, not proven to converge, and the documentation says so. The laminar flow kind pins one pressure unknown | Every pressure diagonal of the Navier-Stokes Jacobian is zero and its velocity block has an indefinite symmetric part at moderate Reynolds numbers, so the regularized route of 2.3 loses its guarantee; the pattern of AᵀA orders the LU robustly whatever pivots are chosen. |
| Symmetric indefinite systems | Decided on 2 December 2026: for release 0.1.0, a regularized quasidefinite LDLᵀ. The caller declares the sign of each unknown; the solver adds ±δ, δ = 2⁻²⁶, to the diagonal of the equilibrated matrix, factors without pivoting, refines against the original matrix and accepts or refuses on the original system. A singular matrix is refused, even with a consistent right-hand side, by inverse iteration with the regularized matrix (a singular Â gives it an eigenvalue within δ of zero). Systems with `‖Â⁻¹‖` beyond about 10⁶ are refused: a documented limit of the regularization. The signs of D are those of the regularized matrix, not the inertia of A. A general indefinite solve with delayed pivoting stays a later goal ([Phase 1](#phase-1-elements-solvers-and-dc-conduction)) ([3d](conformance.md#3d-regularized-quasidefinite-ldl-factorization)) | It reuses the verified simplicial factorization and covers the release's saddle point systems, whose sign structure the physics knows; pivoting with delayed pivots needs a frontal factorization that the release does not otherwise need. |
| Sparse backward error | Decided on 2 December 2026: the direct solvers and the conformance criterion C3 use the backward error of Arioli, Demmel and Duff (1989), ω = max(ω₁, ω₂). A row whose componentwise denominator (\|A\|\|x\|+\|b\|)ᵢ is at most τᵢ = 1000 n u (‖Aᵢ‖∞ ‖x‖∞ + \|bᵢ\|) is measured by ω₂, with the denominator (\|A\|\|x\|)ᵢ + ‖Aᵢ‖∞ ‖x‖∞, and reported in `backward_error_omega2`; τᵢ is formed with its small factor first, so that it overflows only when its exact value does, and a denominator that overflows is replaced by `f64::MAX`, which understates it and keeps the ratio an upper bound (3 December 2026) | With the componentwise error of DGERFS alone, a homogeneous constraint row such as x_v = 0 gives ω = 1 for any rounding-sized x_v, so a correct constraint system could never be accepted; the specification of HSL MA57 cites the same paper for its error estimates. |
| Near-singular systems | A direct solve with RCOND < ε is refused with no field, instead of returning x with a warning as LAPACK DGESVX does ([decision 4](conformance.md#5-decisions)). RCOND is estimated for the symmetrically equilibrated matrix, as LAPACK DPOSVX does after equilibration, so a badly scaled but well-posed matrix is not refused ([3c](conformance.md#3c-simplicial-ldl-factorization)) | It follows the rule that a run returns no field from a stage that did not converge. |
| Determinism oracle | SHA-256 golden hashes, bitwise equal natively and under WASI, for problems generated with +, −, ×, ÷ and sqrt only; problems that use transcendentals get a stated tolerance ([decision 5](conformance.md#5-decisions)) | Rust and WebAssembly guarantee bitwise results for these operations and not for `sin`, `exp`, `powf` or `hypot`; `hypot` was measured to differ between the native and the WASI build. |
| Symbolic pattern | The structural pattern of the element graph, kept even where entries assemble to exactly 0.0, as `SparseAssembly` already stores it ([decision 6](conformance.md#5-decisions)) | The ordering and the fill then do not depend on values or cancellation, so they can be checked exactly. |
| Collection matrices | The SuiteSparse CI list, fetched as a cache pinned by SHA-256 once `sparse.tamu.edu` is reachable, never inside a published crate; informative only, the roadmap's exit criteria stay on CAEKit's own models ([decisions 7 and 9](conformance.md#5-decisions)) | The matrices are CC-BY 4.0 and the collection publishes no hashes, so CAEKit pins its own. |
| NAFEMS benchmarks | Cite test numbers and target values only; re-derive the geometry and generate CAEKit's own meshes. T4 and the patch and Lamé cases first, LE1 and LE10 after stress recovery ([decision 8](conformance.md#5-decisions)) | The reuse terms of NAFEMS are unknown, and FeenoX, which states the targets, is GPL. |
| Conformance CI sizes | Fixed only after CAEKit's own fill and WASI time are measured; start with G1 at k ≤ 16 and the CI collection list ([decision 10](conformance.md#5-decisions)) | The research-run timings are not committed evidence. |

Methods are taken from published sources and cited in [provenance.md](provenance.md) when
they are implemented. No code is ported from CSparse or from SuiteSparse LDL, which are LGPL-2.1+
licensed. AMD, CAMD and COLAMD are BSD-3-licensed.

### Decisions for release 0.1.0

The maintainer took these decisions on 2 December 2026 for the
[ten release capabilities](#3-the-ten-release-capabilities), and revised R1 and R6 the same
day so that 0.1.0 has one method per capability and no method selection. The future work
they name is planned in [priority 7](#benchmark-driven-method-selection) and does not block
the release.

| ID | Decision | Choice | Planned after 0.1.0 |
| --- | --- | --- | --- |
| R1 | Element order of the three-dimensional structural capabilities | Linear tetrahedra only in 0.1.0, with no element-order field. Their accuracy, execution time and peak memory are recorded as a baseline ([priority 2](#2-verification-and-benchmarking)) | Quadratic tetrahedra, benchmarked against linear ones at equivalent accuracy, together with automatic selection of the element order from the characteristics, size and target accuracy of a problem |
| R2 | The balance of an eigen stage | Per mode, the signed balance of kinetic against strain energy, `ω² φᵀMφ/2 − φᵀKφ/2`; the sum of the effective masses is reported against the total mass as a ratio, not as a balance | None |
| R3 | Method and home of two-dimensional laminar flow | Taylor-Hood finite elements in `caekit-fluids` on `caekit-fem`, with prescribed velocities as a uniform value or as nodal values. The document and the crates stay open to a finite-volume method: the absence of a method field means Taylor-Hood | Selection between finite-element and finite-volume methods by problem characteristics and benchmark results, once the finite-volume core of Phase 5 exists |
| R4 | The laminar limit of pressure drop analysis | The limit stays stated on the physics page, and the Reynolds number is reported. An optional Reynolds limit, absent by default, stops the run beyond it. No turbulent correlations | None |
| R5 | The scope of conjugate heat transfer | Today's `cooling_channel` for 0.1.0; resolved conjugate solves stay in Phase 5 | Selection between 1D, 2D and 3D models by the required accuracy and the computational cost |
| R6 | Results and stage records of a transient run | Backward Euler with a fixed step; fields at requested times, inline, at most a stated number of them; one `Convergence` per time step | A higher-order scheme and adaptive time stepping that keeps a stated accuracy with fewer steps |

## Open decisions

| Decision | Options | Blocks |
| --- | --- | --- |
| Verification record of methods that solve no system | The [stage verification records](#decisions-taken) ask for a residual recomputed from the solved system, which explicit time integration, FDTD and ray tracing do not have. A stated substitute per method within the common record, such as an energy or conservation error; or an amendment of AGENTS.md for such methods | Explicit dynamics and DEM (Phase 6), FDTD, ray tracing |
| Deterministic math | A pure-Rust `libm` for transcendentals in library crates; or the platform libm with a stated tolerance | Phase 4 onwards (hyperelasticity, kinetics, turbulence) |
| Agreement for chaotic runs | Statistics-based comparison; or exclude chaotic methods | LES, DEM, explicit dynamics with contact |
| Random numbers | A seeded generator whose seed is a model input covered by `model_sha256`; quasi-random sequences; or keep the ban | UQ sampling, Monte Carlo radiation, DPM, DEM packing, non-sequential optics |
| Threads, MPI, GPU | A separate native-only execution crate with bitwise or stated-tolerance agreement; an exception to the pure-Rust dependency rule for that crate, or no MPI or GPU | [Scalability](#scalability-and-performance) (priority 7) |
| Reference rule for flows without a closed form | MMS or exact Navier-Stokes solutions as the reference, with published benchmarks as secondary checks. This requires an amendment to AGENTS.md. | RANS, natural convection, Phase 5 MMS |
| Complex results | Real and imaginary parts, or magnitude and phase; a complex sparse solve, or a real 2×2 block form | Harmonic response, acoustics, eddy current, rotordynamics, full-wave EM |
| Top-level documents | Study and project documents with their own schema versions that reference models by digest | Phase 3, the project graph of priority 7 |
| Large fields and series | Inline JSON only; or a binary side file written by the surfaces and referenced by digest | Long transient histories beyond the requested times of [R6](#decisions-for-release-010); Phase 2 series, large models |
| Schema version 2 | Keep one kind per case; or a generic case structure with a migration path | Breadth beyond additive kinds, the [coupling layer](#general-purpose-coupling) of priority 7 |
| Automatic meshing | An in-repository pure-Rust mesher with exact predicates; or external meshers only | Meshing, remeshing |
| Machine-readable schema and capability listing | Generate the JSON Schema from the Rust types with a derive crate (a new dependency, recorded in provenance.md); or write it by hand and test it against the types and the reference models. Version the capability listing as its own document, or as part of the result schema. | [Priority 4](#4-api-usability-and-integration), items 1 and 2 |

## Out of scope

- **Never:**
  - A CAD kernel, geometry repair, or a GUI pre- and post-processor in this repository.
    VTU export (priority 4) serves external viewers such as ParaView. A GUI could be a
    separate project built on the published packages
    ([priority 7](#optional-graphical-interfaces)).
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
- **Horizon:** **Today** is implemented. **Priority 1** to **Priority 7** are the
  [priorities](#priorities); **Priority 3** is a capability required for release 0.1.0.
  **Phase 1** to **Phase 6** are the [phases](#capability-expansion-in-phases) of
  priority 7. **Later** means the item fits but nothing schedules it yet.

| Ansys area | Ansys logic | CAEKit today | Fit | Horizon |
| --- | --- | --- | --- | --- |
| MAPDL input deck, Workbench project | One file defines mesh, materials, loads and settings | Versioned JSON model, `deny_unknown_fields` | Fits | Today |
| Model and mesh checks | Checks before the solve | `check`: validation errors with a JSON path, parser errors that name the unknown key or type ([errors](model.md#errors)), mesh metrics | Fits | Today |
| Mechanical linear static | `K u = f`, reactions, stress | Linear (4-node) tetrahedra, axial bar, signed balances | Fits | Today |
| Element library (SOLID186/187, BEAM188, SHELL181) | Quadratic solids, hexahedra, beams, shells | Linear tetrahedra and line elements | Fits | Priority 1 (quadratic triangles), Phase 1 (hexahedra), Priority 7 (quadratic tetrahedra with selection), Phase 2 (beams, shells) |
| Composites (ACP) | Layered shells, failure criteria | None | Fits | Phase 4 |
| Sparse direct, PCG, Lanczos | Direct, iterative and eigen solvers | Jacobi-preconditioned CG (SPD only) | Fits (in-house direct solver, [decided](#decisions-taken)) | Priority 1 (direct, eigen), Phase 1 (Krylov with ILU) |
| Modal, buckling, harmonic, response spectrum | Eigenproblems, frequency response, mode combination | None | Fits (modal); needs decision: complex results (harmonic) | Priority 3 (structural modal), Phase 2 |
| Rotordynamics | Gyroscopic eigenproblem, Campbell diagram | None | Needs decision: complex results | Later |
| Submodeling | Cut-boundary displacements taken from a coarse model | None | Fits | Phase 2 |
| Substructuring (CMS), Twin Builder ROMs | Reduced matrices, system-level models | None | Fits | Later |
| Transient structural and thermal | Implicit time integration | None (steady and static only) | Fits | Priority 3 (transient conduction), Phase 2 (structural) |
| Nonlinear statics (NLGEOM, plasticity, hyperelasticity) | Newton with load steps | None | Needs decision: deterministic math | Priority 1 (Newton driver), Phase 4 |
| Bonded contact, MPC | Ties between nonmatching meshes | Ideal contact on conforming meshes | Fits | Phase 2 |
| Nonlinear contact, friction | Contact search, active set or penalty | None | Fits | Phase 6 |
| Fatigue, fracture | Rainflow and Miner; J-integral, SIF | None | Fits | Phase 4, Phase 6 |
| Explicit dynamics (LS-DYNA, Autodyn) | Central difference | None | Needs decision: chaotic-run agreement (with contact) | Phase 6 |
| Multibody dynamics (Motion) | Rigid bodies and joints | None | Fits | Later |
| Steady-state thermal | FE conduction with convection | Single and multimaterial conduction | Fits | Today |
| Thermal networks | Lumped nodes and conductors | Thermal circuit used only as a test reference | Fits | Phase 2 |
| Surface-to-surface radiation | View factors, radiosity, `T^4` | None | Fits | Phase 4 |
| DO and Monte Carlo radiation | Discrete ordinates, ray sampling | None | Needs decision: random numbers (Monte Carlo) | Later |
| Fluent, CFX (laminar, RANS) | Unstructured FV, pressure-velocity coupling | 1D fully developed channel | Fits (2D laminar, exact references); needs decision: flow reference rule (RANS, flows without a closed form) | Priority 3 (2D laminar, pipe), Phase 5 |
| Icepak (electronics cooling) | 3D conjugate heat transfer | 1D wall-coolant coupling (`cooling_channel`) | Fits | Today (1D), Phase 5 (3D), Priority 7 (selection between 1D, 2D and 3D) |
| LES, scale-resolving flow | Chaotic transient | None | Needs decision: chaotic-run agreement | Later |
| Compressible, VOF, species transport | Riemann fluxes, interface capturing, reactions | None | Fits | Phase 6 |
| DPM | Lagrangian particles with stochastic dispersion | None | Needs decision: random numbers | Later |
| Polyflow | Mixed FE for non-Newtonian flow | None | Fits | Phase 5 |
| Chemkin | Stiff 0D and 1D kinetics | None | Needs decision: deterministic math | Phase 6 (0D), Later (1D) |
| Rocky (DEM) | Explicit particle contact | None | Needs decision: chaotic-run agreement, random numbers (packing) | Phase 6 |
| Maxwell electrostatics, DC conduction | Scalar potential Poisson problem | None (the conduction operator is analogous) | Fits | Priority 3 (electrostatics), Phase 1 (DC conduction) |
| Maxwell magnetostatics, eddy current | `A` formulation, edge elements, complex values | None | Needs decision: complex results | Phase 4 (2D), Phase 5 (3D) |
| HFSS (FEM full-wave, eigenmode) | Nedelec elements, complex fields | None | Needs decision: complex results | Phase 6 |
| Lumerical (FDTD, mode solvers) | Explicit time-domain EM | None | Needs decision: verification record of methods that solve no system | Later |
| Zemax OpticStudio (sequential) | Deterministic ray trace | None | Needs decision: verification record of methods that solve no system | Phase 6 |
| Speos (non-sequential) | Monte Carlo ray tracing | None | Needs decision: random numbers | Later |
| Mechanical acoustics | Helmholtz equation, acoustic modes | None | Needs decision: complex results | Phase 2 |
| Workbench thermal to structural | One-way load transfer | `thermoelastic_solid`, same mesh | Fits | Today |
| System Coupling | Partitioned two-way coupling with mapping | Two-way partitioned Gauss-Seidel with conservative 1D interval mapping (`cooling_channel`) | Fits | Today (1D), Priority 7 (relaxation, surface mapping) |
| Parameters, design points | One table row is one project update | None | Needs decision: top-level documents | Phase 3 |
| DesignXplorer, optiSLang | DOE, surrogates, optimization, UQ | None | Needs decision: random numbers (sampling) | Phase 3 |
| Topology optimization | Adjoint sensitivities | None | Fits | Later |
| Ansys Meshing, Fluent Meshing | Automatic tetrahedral, hexahedral and polyhedral meshing | Meshes supplied in JSON | Needs decision: automatic meshing | Later |
| SpaceClaim, Discovery (CAD) | B-rep modelling and repair | `GeometryRevision` identity only | Never | — |
| CFD-Post, EnSight, PyDPF | Post-processing of result files | JSON report only | Fits | Priority 4 (VTU export) |
| PyAnsys | Python drives a solver process | `caekit-py` and `caekit-wasm` run the solver in process | Fits | Today |
| HPC (SMP, DMP, GPU) | Threads, MPI, GPU kernels | One thread, binary64 | Needs decision: threads, MPI, GPU | Priority 7 |
| Granta materials | Curated property library | Constant properties with `MaterialSource` | Fits (cited data only) | Phase 4 (cited tables) |
| Verification Manual | Benchmark cases per release | Analytical reference per kind; native against WASI comparison | Fits | Today |
| Workbench GUI | Interactive pre- and post-processing | None; documents, packages and the command-line tool | Fits as a separate project, never in this repository | Priority 7 |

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
| Geometry | CAD and meshing in the product | Meshes are supplied in JSON today. Priority 4 adds mesh import. There is no geometry kernel. |
| Evolution | Defaults may change between releases | Additive kinds and optional fields under schema version 1. The meaning and digest of existing documents never change. |
| Material data | Curated libraries | Synthetic or cited values only, recorded in [provenance.md](provenance.md). |
| Delivery | A desktop suite with a licence server | A library embedded in the caller's process, under MIT or Apache-2.0, with optional interfaces built on it. |
