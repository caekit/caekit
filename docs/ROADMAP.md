# Roadmap (draft)

> **Status: draft proposal.** Only the items under [Decisions taken](#decisions-taken) are
> decided; the rest waits for a maintainer to accept it.
> The phases set an order, not dates. Items that would change a principle are listed under
> [Open decisions](#open-decisions) and are not settled.
>
> CAEKit is not affiliated with or endorsed by Ansys, Inc. or Synopsys, Inc. Ansys and other
> product names are trademarks of their respective owners. They appear here only for
> comparison, and this page does not claim feature parity.

## Goal

- Over time, an open-source CAE toolkit as broad as a commercial suite: structures, heat,
  fluids, electromagnetics, acoustics, coupling and design exploration.
- Every capability stays verified, deterministic and reproducible. The same document gives
  the same report natively, from Python and in WebAssembly.
- Breadth grows only as fast as the evidence for it. Each capability arrives with an
  independent reference.
- The differentiator is transparency, not feature count: true residuals, signed balances,
  model digests, and no fields from a run that did not converge.

## Priority

Decided: the accuracy and the speed of each computation come before the number of
capabilities.

| Order | Priority | What it means for the plan |
| --- | --- | --- |
| 1 | Accuracy | Every method meets its independent reference, its refinement order and its true residual before anything is built on it. |
| 2 | Speed | Every numerical method has a benchmark, measured with `caekit-bench` and recorded in [benchmarks.md](benchmarks.md) with the hardware, operating system, toolchain and command ([AGENTS.md section 4](../AGENTS.md#4-evidence)). A change that slows a recorded benchmark states the measured cost and the reason. Speed comes first from algorithms on the serial reference path; parallel execution stays an [open decision](#open-decisions). |
| 3 | Breadth | A phase that adds physics starts only when the numerics it needs are verified and measured. The most demanding capabilities may use a specialised method instead of a general one. |

## Principles that do not change

Every phase is bound by the rules in [AGENTS.md section 2](../AGENTS.md#2-rules-the-code-cannot-tell-you),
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

## Ansys to CAEKit map

The current physics kinds are listed in [README.md](../README.md#physics) and the crates in
[ARCHITECTURE.md](ARCHITECTURE.md#crates).

How to read the columns:

- **Fits:** possible under the current rules once the phase prerequisites exist.
- **Needs decision:** blocked by the named [open decision](#open-decisions).
- **Never:** see [Out of scope](#out-of-scope).
- **Horizon:** P0 to P7 are phases of the [phased plan](#phased-plan). **Later** means the
  item fits but no phase has it yet.

| Ansys area | Ansys logic | CAEKit today | Fit | Horizon |
| --- | --- | --- | --- | --- |
| MAPDL input deck, Workbench project | One file defines mesh, materials, loads and settings | Versioned JSON model, `deny_unknown_fields` | Fits | P0 |
| Model and mesh checks | Checks before the solve | `check`: errors with a JSON path, mesh metrics | Fits | P0 |
| Mechanical linear static | `K u = f`, reactions, stress | Linear (4-node) tetrahedra, axial bar, signed balances | Fits | P0 |
| Element library (SOLID186/187, BEAM188, SHELL181) | Quadratic solids, hexahedra, beams, shells | Linear tetrahedra and line elements | Fits | P1, P2 |
| Composites (ACP) | Layered shells, failure criteria | None | Fits | P4 |
| Sparse direct, PCG, Lanczos | Direct, iterative and eigen solvers | Jacobi-preconditioned CG (SPD only) | Fits (in-house direct solver, [decided](#decisions-taken)) | P1 |
| Modal, buckling, harmonic, response spectrum | Eigenproblems, frequency response, mode combination | None | Needs decision: complex results (harmonic) | P2 |
| Rotordynamics | Gyroscopic eigenproblem, Campbell diagram | None | Needs decision: complex results | Later |
| Submodeling | Cut-boundary displacements taken from a coarse model | None | Fits | P2 |
| Substructuring (CMS), Twin Builder ROMs | Reduced matrices, system-level models | None | Fits | Later |
| Transient structural and thermal | Implicit time integration | None (steady and static only) | Fits | P2 |
| Nonlinear statics (NLGEOM, plasticity, hyperelasticity) | Newton with load steps | None | Needs decision: deterministic math | P4 |
| Bonded contact, MPC | Ties between nonmatching meshes | Ideal contact on conforming meshes | Fits | P2 |
| Nonlinear contact, friction | Contact search, active set or penalty | None | Fits | P6 |
| Fatigue, fracture | Rainflow and Miner; J-integral, SIF | None | Fits | P4, P6 |
| Explicit dynamics (LS-DYNA, Autodyn) | Central difference | None | Needs decision: chaotic-run agreement (with contact) | P6 |
| Multibody dynamics (Motion) | Rigid bodies and joints | None | Fits | Later |
| Steady-state thermal | FE conduction with convection | Single and multimaterial conduction | Fits | P0 |
| Thermal networks | Lumped nodes and conductors | Thermal circuit used only as a test reference | Fits | P2 |
| Surface-to-surface radiation | View factors, radiosity, `T^4` | None | Fits | P4 |
| DO and Monte Carlo radiation | Discrete ordinates, ray sampling | None | Needs decision: random numbers (Monte Carlo) | Later |
| Fluent, CFX (laminar, RANS) | Unstructured FV, pressure-velocity coupling | 1D fully developed channel | Needs decision: flow reference rule | P5 |
| Icepak (electronics cooling) | 3D conjugate heat transfer | 1D wall-coolant coupling (`cooling_channel`) | Fits | P5 |
| LES, scale-resolving flow | Chaotic transient | None | Needs decision: chaotic-run agreement | Later |
| Compressible, VOF, species transport | Riemann fluxes, interface capturing, reactions | None | Fits | P6 |
| DPM | Lagrangian particles with stochastic dispersion | None | Needs decision: random numbers | Later |
| Polyflow | Mixed FE for non-Newtonian flow | None | Fits | P5 |
| Chemkin | Stiff 0D and 1D kinetics | None | Needs decision: deterministic math | P6 (0D), Later (1D) |
| Rocky (DEM) | Explicit particle contact | None | Needs decision: chaotic-run agreement, random numbers (packing) | P6 |
| Maxwell electrostatics, DC conduction | Scalar potential Poisson problem | None (the conduction operator is analogous) | Fits | P1 |
| Maxwell magnetostatics, eddy current | `A` formulation, edge elements, complex values | None | Needs decision: complex results | P4 (2D), P5 (3D) |
| HFSS (FEM full-wave, eigenmode) | Nedelec elements, complex fields | None | Needs decision: complex results | P6 |
| Lumerical (FDTD, mode solvers) | Explicit time-domain EM | None | Needs decision: convergence of non-iterative stages | Later |
| Zemax OpticStudio (sequential) | Deterministic ray trace | None | Needs decision: convergence of non-iterative stages | P6 |
| Speos (non-sequential) | Monte Carlo ray tracing | None | Needs decision: random numbers | Later |
| Mechanical acoustics | Helmholtz equation, acoustic modes | None | Needs decision: complex results | P2 |
| Workbench thermal to structural | One-way load transfer | `thermoelastic_solid`, same mesh | Fits | P0 |
| System Coupling | Partitioned two-way coupling with mapping | Two-way partitioned Gauss-Seidel with conservative 1D interval mapping (`cooling_channel`) | Fits | P0 (1D), P4 (relaxation, surface mapping) |
| Parameters, design points | One table row is one project update | None | Needs decision: top-level documents | P3 |
| DesignXplorer, optiSLang | DOE, surrogates, optimization, UQ | None | Needs decision: random numbers (sampling) | P3 |
| Topology optimization | Adjoint sensitivities | None | Fits | Later |
| Ansys Meshing, Fluent Meshing | Automatic tetrahedral, hexahedral and polyhedral meshing | Meshes supplied in JSON | Needs decision: automatic meshing | Later |
| SpaceClaim, Discovery (CAD) | B-rep modelling and repair | `GeometryRevision` identity only | Never | — |
| CFD-Post, EnSight, PyDPF | Post-processing of result files | JSON report only | Fits | P1 (VTU export) |
| PyAnsys | Python drives a solver process | `caekit-py` and `caekit-wasm` run the solver in process | Fits | P0 |
| HPC (SMP, DMP, GPU) | Threads, MPI, GPU kernels | One thread, binary64 | Needs decision: threads, MPI, GPU | P7 |
| Granta materials | Curated property library | Constant properties with `MaterialSource` | Fits (cited data only) | P4 (cited tables) |
| Verification Manual | Benchmark cases per release | Analytical reference per kind; native against WASI comparison | Fits | P0 |

## Where CAEKit is already similar

The P0 rows of the map are similar as well.

| Ansys logic | CAEKit counterpart |
| --- | --- |
| Solution log with residual norms | `Convergence` with the recomputed true residual |
| Reaction and flux sums (FSUM, flux reports) | Signed `Balance` terms on every solve |
| Named selections drive loads | Named face and volume regions |
| MAPDL batch mode (`-b`) | `caekit run` with exit codes |

## Where CAEKit differs on purpose

| Topic | Ansys | CAEKit resolution |
| --- | --- | --- |
| Scale | Threads, MPI and GPU in the solver | The serial binary64 reference path defines the result. An accelerated backend lives outside the library crates and is checked against that path ([open decision](#open-decisions)). |
| Memory | Native address space | wasm32 can address at most 4 GiB. Reference models stay sized for wasm32, the WebAssembly path keeps an iterative solver, and large-model cases run native only. |
| Unconverged runs | Workflows can display intermediate results | Traces only. Fields and balances are withheld. |
| Input problems | A mix of warnings and errors | Every input problem is an error with a JSON path. |
| Stochastic methods | Monte Carlo and random sampling | No random numbers today ([open decision](#open-decisions)). |
| Geometry | CAD and meshing in the product | Meshes are supplied in JSON today. Phase 1 adds mesh import. There is no geometry kernel. |
| Evolution | Defaults may change between releases | Additive kinds and optional fields under schema version 1. The meaning and digest of existing documents never change. |
| Material data | Curated libraries | Synthetic or cited values only, recorded in [provenance.md](provenance.md). |

## Phased plan

- An item enters a phase only after its prerequisites, including the open decisions it
  names, are done. Within a phase, the list order is the order of the work.
- Every item also meets AGENTS.md sections
  [2](../AGENTS.md#2-rules-the-code-cannot-tell-you) to [5](../AGENTS.md#5-verify).
  That means an independent reference, the refinement order, the true residual, withheld
  fields on non-convergence, native and WASI agreement, and documentation.
- New solvers, element orders and options are opt-in through optional fields. A field that
  is absent is skipped when the model is serialized (`skip_serializing_if`), so existing
  reports and `crates/caekit/tests/model_identity.rs` stay unchanged.
- The exit criteria below list only what is specific to each phase.
- A new crate follows [where a change belongs](ARCHITECTURE.md#where-a-change-belongs).

### Phase 0: current

- See [Physics](../README.md#physics) and [Scope and limits](../README.md#scope-and-limits).

### Phase 1: architecture, numerics, elements and interop

- **New crates:**
  - `caekit-fem`: shape functions, quadrature, and generic scalar and vector operators. It
    sits below the domain crates.
  - `caekit-formats`: mesh and result parsers and writers that work on strings or bytes,
    with no file I/O.
  - `caekit-electromagnetics`.
  - An existing kind moves to `caekit-fem` only if its reports stay bitwise identical.
- **Deliverables:**
  - A core conformance suite, written before the solver it tests: every solver returns a
    verified answer or an honest refusal, never a wrong one
    ([accepted; its generated tier runs for the conjugate gradient](conformance.md)).
  - Benchmark models: refined versions of the reference models, generated by a script,
    large enough that the solve dominates the measured time. The reference models solve in
    about 9 to 120 µs, comparable to parsing them
    ([benchmarks.md](benchmarks.md#how-far-these-times-can-be-trusted)).
  - An in-house sparse direct solver ([decided](#decisions-taken)), built in this order:
    1. Fill-reducing ordering (approximate minimum degree) and symbolic analysis.
    2. Simplicial LDLᵀ for symmetric positive definite systems.
    3. Pivoting for symmetric indefinite systems (contact, mixed formulations).
    4. LU for nonsymmetric systems.
    5. Supernodal factorization, once the benchmarks show that the simplicial
       factorization limits the reference models.
  - GMRES or BiCGStab with ILU.
  - A generalized eigen solver.
  - Quadratic tetrahedra, hexahedra, and triangles for 2D and axisymmetric cases.
  - Mass matrix assembly.
  - Gmsh MSH 4.1 import (the file format only, no Gmsh code) and VTU export, available from
    all three surfaces.
  - Electrostatics and DC conduction.
  - One-way Joule heating in `caekit::physics`.
- **Prerequisites:**
  - Open decision on the convergence of non-iterative stages.
  - The crate layout accepted in [ARCHITECTURE.md](ARCHITECTURE.md).
- **Exit criteria:**
  - The direct solver gives bitwise-identical results on every CI host and under WASI, and
    agrees with the existing conjugate gradient on every reference model that both solve.
  - Each direct-solver stage has a recorded benchmark before the next stage starts.
  - Direct and eigen stages report a threshold, stop reasons (pivot breakdown) and the
    recomputed residual (‖b − Ax‖, ‖Kx − λMx‖), all defined in [model.md](model.md).
  - Quadratic elements show the expected order.
  - References: a coaxial capacitor or slab potential; a Joule-heated wire with a parabolic
    temperature profile; exact total mass and rigid-body kinetic energy from the mass matrix.
  - Mesh import and export pass round-trip tests.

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
  - From Phase 1: LDLᵀ and LU, the eigen solver, the mass matrix and the elements.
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
    - relaxation (Aitken or quasi-Newton) and 2D and 3D surface mapping that generalize the
      `cooling_channel` coupling scheme
- **Prerequisites:**
  - The Phase 1 LDLᵀ solver.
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
  - A coupled solve matches the monolithic solve.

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
  - From Phase 1: nonsymmetric solvers, LDLᵀ and quadratic elements.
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
  - Piezoelectric and vibro-acoustic coupling.
  - Sequential optics.
- **Prerequisites:**
  - Phase 2 transient and acoustics, before explicit dynamics and vibro-acoustics.
  - Phase 4 Newton, before contact.
  - The Phase 5 FV core, before compressible flow and VOF.
  - Phase 5 Nedelec elements, before EM.
  - Phase 1 electrostatics, before piezoelectric coupling.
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
  - A static piezoelectric bar.
  - A coupled 1D structure-acoustic column.
  - Thin-lens and paraxial formulas.

### Phase 7: scale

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

## Decisions taken

| Decision | Choice | Reason |
| --- | --- | --- |
| Priority | Accuracy, then speed, then breadth ([Priority](#priority)) | The value of CAEKit is a result that can be trusted and reproduced. |
| Direct solver | In-house, simplicial first, supernodal only when benchmarks require it ([Phase 1](#phase-1-architecture-numerics-elements-and-interop)) | It keeps the reference path deterministic and free of dependencies. The reference models are small, and the simplicial factorization is the part of a direct solver that is simplest to verify. `faer` (MIT) stays a candidate for the supernodal stage if an in-house one cannot meet a measured need, with default features off, no runtime SIMD or FMA dispatch and bitwise-identical results on CI hosts. |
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
| Convergence of non-iterative stages | A `Convergence` with a threshold, the recomputed residual and a pivot-breakdown stop reason; or a new additive stage record. Covers direct, eigen, explicit, FDTD and ray tracing. | P1, P6, FDTD |
| Deterministic math | A pure-Rust `libm` for transcendentals in library crates; or the platform libm with a stated tolerance | P4 onwards (hyperelasticity, kinetics, turbulence) |
| Agreement for chaotic runs | Statistics-based comparison; or exclude chaotic methods | LES, DEM, explicit dynamics with contact |
| Random numbers | A seeded generator whose seed is a model input covered by `model_sha256`; quasi-random sequences; or keep the ban | UQ sampling, Monte Carlo radiation, DPM, DEM packing, Speos-like optics |
| Threads, MPI, GPU | A separate native-only execution crate with bitwise or stated-tolerance agreement; an exception to the pure-Rust dependency rule for that crate, or no MPI or GPU | P7 |
| Reference rule for flows without a closed form | MMS or exact Navier-Stokes solutions as the reference, with published benchmarks as secondary checks. This requires an amendment to AGENTS.md. | RANS, natural convection, P5 MMS |
| Complex results | Real and imaginary parts, or magnitude and phase; a complex sparse solve, or a real 2×2 block form | Harmonic response, acoustics, eddy current, rotordynamics, HFSS-like solvers |
| Top-level documents | Study and project documents with their own schema versions that reference models by digest | P3, P7 project graph |
| Large fields and series | Inline JSON only; or a binary side file written by the surfaces and referenced by digest | P2 series, large models |
| Schema version 2 | Keep one kind per case; or a generic case structure with a migration path | Breadth beyond additive kinds |
| Automatic meshing | An in-repository pure-Rust mesher with exact predicates; or external meshers only | Meshing row, remeshing |

## Out of scope

- **Never:**
  - A CAD kernel, geometry repair, or a GUI pre- and post-processor in this repository.
    Phase 1 adds VTU export for external viewers such as ParaView. A GUI could be a separate
    project built on the WebAssembly package.
  - A licence manager or feature gating, a cloud job service, or an SPDM (simulation process
    and data management) server such as Minerva. Reports stay content-addressed so that
    external tools can index them.
  - An imperative scripting language inside the model. Scripting stays in Python or JS that
    writes documents.
  - Unit systems in the model document. SI only.
  - Proprietary material or part databases.
- **Not planned (open to a roadmap proposal):**
  - SIwave (PCB SI/PI), Sherlock (electronics reliability), Forte (engine combustion).
  - Motor-CAD (electric machines), AQWA (hydrodynamics), Additive (AM process simulation).

## How to propose a roadmap item

1. Open an issue or a pull request that adds or changes one row. Name:
   - the Ansys area
   - the owning crate ([where a change belongs](ARCHITECTURE.md#where-a-change-belongs))
   - the prerequisites
   - the independent reference
2. If the item touches a principle, add a row to [Open decisions](#open-decisions). Once a
   maintainer accepts it, amend [AGENTS.md](../AGENTS.md) in a change of its own before
   implementing it.
3. Implement it together with the pages that
   [AGENTS.md section 3](../AGENTS.md#3-documentation-is-part-of-the-change) requires and
   the evidence that [section 4](../AGENTS.md#4-evidence) requires.
4. In the same change, remove the item from its phase and set the map row's CAEKit today
   column and its Horizon to P0. If the item is a physics kind, add it to
   [README.md](../README.md#physics).
