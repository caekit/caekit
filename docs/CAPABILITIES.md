# Capabilities

This page lists the engineering problems CAEKit solves, how far each is verified, and what
is planned. It is a guide for deciding whether CAEKit fits a problem. The physics page
linked from each capability is authoritative for its equations, discretization and
measured errors, and [model.md](model.md) is authoritative for the documents.

A capability appears here as implemented only when it exists in the code and meets the
evidence rules of [AGENTS.md section 2](../AGENTS.md#physics-and-numerics); an available
capability that misses part of that evidence is listed as experimental with its gap. A
model that names a physics kind, field, condition or output that does not exist is rejected
with an error. A model outside the assumptions of a capability is not detected: read its
unsupported conditions before you rely on a result.

## Status

| Status | Meaning |
| --- | --- |
| Implemented | In the workspace and verified: an analytical reference derived independently of the solver, a refinement study where the discretization has an error, convergence evidence and signed balances, and native and WASI builds that agree to a relative 1e-10. Available from Rust, the command line, Python and WebAssembly. |
| Experimental | Available from every surface, but part of its verification is missing; its entry names the gap. Use it with that gap in mind. |
| Planned | On the [roadmap](ROADMAP.md) and not available. |

**Release status.** Version 0.1.0 is not published yet, so every available capability is
used from a checkout until the first release. [README](../README.md#install) The release
waits for the [ten capabilities below](#release-010).

## Find a capability by problem

| Engineering problem | Physics domain | `physics.kind` | Status |
| --- | --- | --- | --- |
| [How far does a bar stretch under end loads, and with what stress?](#axial-deformation-of-a-bar) | Structural mechanics, 1D | `axial_bar` | Implemented |
| [What pressure drives a laminar flow through a narrow gap between plates?](#laminar-flow-between-parallel-plates) | Fluid mechanics | `laminar_channel` | Implemented |
| [How hot does a coolant get, and how much heat does it remove from a heated wall?](#coolant-heated-through-a-conductive-wall) | Conjugate heat transfer | `cooling_channel` | Implemented |
| [How does a solid part deform under loads, and what stresses and reactions result?](#deformation-and-stress-of-an-elastic-solid) | Structural mechanics, 3D | `elastic_solid` | Experimental |
| [What temperatures and heat flows develop in a solid part?](#temperature-and-heat-flow-in-a-solid) | Heat transfer | `heat_conduction` | Implemented |
| [How does heat flow through an assembly of several materials?](#heat-flow-through-several-materials) | Heat transfer | `multimaterial_heat_conduction` | Implemented |
| [What stresses arise when a heated part is restrained?](#thermal-stress-in-a-restrained-part) | Thermomechanics, one-way coupled | `thermoelastic_solid` | Implemented |

## Release 0.1.0

The [roadmap](ROADMAP.md#3-the-ten-release-capabilities) requires ten capabilities for
release 0.1.0 and gives the minimum scope of each and the work that remains. Their status
today:

| Release capability | Available today as | Status today |
| --- | --- | --- |
| Linear elastic deformation | [`elastic_solid`](#deformation-and-stress-of-an-elastic-solid) | Experimental |
| Stress and strain analysis | The stress outputs of [`elastic_solid`](#deformation-and-stress-of-an-elastic-solid) and [`thermoelastic_solid`](#thermal-stress-in-a-restrained-part); no strain output | Experimental, through `elastic_solid`; strain and principal-stress outputs Planned |
| Steady-state heat transfer | [`heat_conduction`](#temperature-and-heat-flow-in-a-solid), [`multimaterial_heat_conduction`](#heat-flow-through-several-materials) | Implemented |
| Transient heat transfer | None | Planned |
| Thermal expansion | [`thermoelastic_solid`](#thermal-stress-in-a-restrained-part) | Implemented |
| Modal analysis | None | Planned |
| Pressure drop analysis | [`laminar_channel`](#laminar-flow-between-parallel-plates), parallel plates only | Implemented for parallel plates; circular pipe Planned |
| Laminar flow | None; `laminar_channel` is one-dimensional and fully developed | Planned |
| Electrostatic analysis | None | Planned |
| Conjugate heat transfer | [`cooling_channel`](#coolant-heated-through-a-conductive-wall) | Implemented |

## What every capability provides

- **Validation before solving.** `check` reports the metrics of every mesh and the shape
  quality of every tetrahedral mesh. A value that fails validation is an error that names
  its JSON path and the requirement it violates; a structural error, such as an unknown
  field or a wrong type, is reported by the JSON parser, usually without a path.
  [Errors](model.md#errors)
- **Convergence evidence.** Each numerical stage reports its threshold, its iterations,
  its stop reason and the residual recomputed from the solved system.
- **Conservation balances.** Signed terms and their imbalance, reported independently of
  the requested outputs.
- **Reproducibility.** The SHA-256 digest of the typed model, the solver version and the
  execution backend. [Model and result documents](model.md)
- **One document, four surfaces.** The same model gives the same report from Rust, the
  command line, Python and WebAssembly. [Worked examples](examples.md)

Limits shared by every capability today:

- Steady or static solutions with linear constitutive laws and constant properties.
- Meshes are supplied in the model document. There is no mesh import, meshing or geometry
  kernel.
- One CPU thread in IEEE 754 binary64. Large models are limited by the 4 GiB address
  space of wasm32 in the WebAssembly package.
- SI units only.
- The reference cases verify that the equations are solved correctly. They do not
  validate a model of a real part; engineering error also depends on the assumptions, the
  geometry, the mesh and the material data.

## Available capabilities

### Axial deformation of a bar

| | |
| --- | --- |
| Engineering problem | Extension, axial stress and support reaction of a straight bar of uniform cross section under axial end loads, such as a tie rod |
| Physics domain | One-dimensional linear elasticity; `physics.kind` is `axial_bar` |
| Status | Implemented |
| Required inputs | Geometry identity, axis frame, `length_m` and `cross_section_area_m2`; vertices along the axis with the two end region names; `young_modulus_pa` with its source; a condition at each end |
| Outputs | `axial_displacement`, `axial_stress`, `end_displacement`, `reaction_force` |
| Assumptions | Static, small strain, linear elastic, uniform area and modulus, axial loads only, no body force |
| Supported conditions | An axial `displacement` (`value_m`) or `force` (`value_n`) at each end, with at least one displacement |
| Unsupported conditions | Distributed or body loads, varying cross section, bending, buckling of struts, plasticity, dynamics, thermal expansion |
| Verification evidence | `F L/(E A)` on unequal elements: 0.05 mm extension, 10 MPa, −1 kN reaction; exact for linear elements. [Physics page](physics/axial-bar.md), `crates/caekit/tests/axial_bar.rs` |
| Example | `examples/axial_bar.json`; [Size a tie rod for an extension limit](examples.md#size-a-tie-rod-for-an-extension-limit) (Rust) |

### Laminar flow between parallel plates

| | |
| --- | --- |
| Engineering problem | Pressure loss for a given flow, or flow for a given pressure difference, with velocity profile, wall drag and Reynolds number, in a narrow gap between two flat plates |
| Physics domain | Incompressible Newtonian flow, steady and fully developed; `physics.kind` is `laminar_channel` |
| Status | Implemented |
| Required inputs | Geometry identity, axial frame, transverse direction, `length_m`, `gap_m`, `width_m` and port names; vertices across the gap; density and dynamic viscosity with their source; both walls; a drive |
| Outputs | `axial_velocity`, `volume_flow_rate`, `mass_flow_rate`, `pressure_loss`, `absolute_pressure`, `channel_reynolds`, `wall_drag` |
| Assumptions | Laminar, fully developed, constant properties, stationary plates; the width only multiplies the two-dimensional solution |
| Supported conditions | `no_slip` walls; a `pressure` drive (both port pressures) or a `volume_flow` drive (flow rate and outlet pressure); absolute or gauge pressures with an explicit reference |
| Unsupported conditions | Turbulence (the solver does not check that the flow is laminar), entrance development, side walls, pipes and other cross sections, moving walls, compressibility, non-Newtonian fluids, heat transfer (see the cooling channel) |
| Verification evidence | `Δp = 12 μ L Q/(W H³)`: 2.4 Pa, 0.01 kg/s, Reynolds number 200; second-order refinement; both drives; axial force balance. [Physics page](physics/laminar-channel.md), `crates/caekit/tests/laminar_channel.rs` |
| Example | `examples/laminar_channel.json`; [A pressure-loss service for a narrow channel](examples.md#a-pressure-loss-service-for-a-narrow-channel) (JavaScript) |

### Coolant heated through a conductive wall

| | |
| --- | --- |
| Engineering problem | Outlet temperature, heat duty, wall temperatures and interface heat flux of a coolant flowing between parallel plates past a wall whose far face is held hot |
| Physics domain | Conjugate heat transfer: laminar flow, wall conduction and coolant energy transport, coupled two-way across nonmatching meshes; `physics.kind` is `cooling_channel` |
| Status | Implemented |
| Required inputs | `flow` as for the laminar channel; `wall` with its geometry identity (an id different from that of the flow), thickness, conductivity with its source, axial and through-thickness meshes and the hot-face temperature; `coolant` with specific heat and its source, axial mesh and inlet temperature; `interface` with the tied regions and the heat transfer coefficient; optional `coupling_solver` |
| Outputs | The flow outputs, `fluid_bulk_temperature`, `wall_temperature`, `outlet_temperature`, `heat_transfer_rate`, `interface_heat_flux` |
| Assumptions | Uniform hot-face temperature, constant wall conductivity and coolant heat capacity, negligible axial conduction, a prescribed film coefficient, no temperature feedback into the flow |
| Supported conditions | One wall tied to one named hydraulic wall; independent axial subdivisions of wall and coolant |
| Unsupported conditions | Computed film coefficients (supply one from a correlation or a measurement), heat flux or convection on the hot face, temperature-dependent properties, turbulence, phase change, viscous dissipation |
| Verification evidence | Continuous thermal-circuit outlet temperature within 0.5 K on 31 wall and 48 coolant panels; every energy balance closes within 1e-6 W; first-order refinement of the upwind energy equation. [Physics page](physics/cooling-channel.md), `crates/caekit/tests/cooling_channel.rs` |
| Example | `examples/cooling_channel.json` |

### Deformation and stress of an elastic solid

| | |
| --- | --- |
| Engineering problem | Displacements, Cauchy and von Mises stresses, support reactions and strain energy of a three-dimensional part under surface loads and a uniform body force such as self-weight |
| Physics domain | Three-dimensional isotropic linear elasticity on linear tetrahedra; `physics.kind` is `elastic_solid` |
| Status | Experimental: the discretization error for curved displacement fields is not measured yet (below) |
| Required inputs | Geometry revision; tetrahedral mesh with named exterior triangle regions; Young's modulus and Poisson ratio with their source; boundary conditions; optional `body_force_n_m3` |
| Outputs | `displacement_vector`, `cauchy_stress`, `von_mises_stress`, `nodal_reaction`, `elastic_energy` |
| Assumptions | Static, small strain and displacement, one connected solid of one material, conforming mesh |
| Supported conditions | `displacement` per component (`null` leaves a component free), `traction` vector in Pa, `pressure` with an ambient reference; supports must remove all six rigid-body modes |
| Unsupported conditions | Several materials, anisotropy, contact, large deformation, plasticity and other nonlinear materials, dynamics, natural frequencies, buckling, beams and shells, point loads and elastic supports |
| Verification evidence | Exact patch test (0.1 mm extension, −2 MN reaction, 100 J), reversed load through pressure, force and moment integrals of a body load, rejected inputs. [Physics page](physics/elastic-solid.md), `crates/caekit/tests/elastic_solid.rs` |
| Known verification gap | Every reference of `elastic_solid` is affine, which linear tetrahedra reproduce exactly. Its discretization error for a curved displacement field, such as bending, is not measured yet, and linear tetrahedra are known to be too stiff in bending and near incompressibility. The conformance suite measures nodal order 2 for a quartic displacement with the same element (G4 in [conformance.md](conformance.md#2a-generated-families-no-data-no-licence-all-reference-answers-derived)), but with its own assembly on a structured cube and at the vertices only, so it measures neither `elastic_solid` itself nor its stresses. `thermoelastic_solid`, which assembles the same element, measures the displacement error of a quadratic field driven by a temperature gradient ([its page](physics/thermoelastic-solid.md#analytical-checks)), but not under the mechanical loads of `elastic_solid` and not for stresses. [Roadmap](ROADMAP.md#2-verification-and-benchmarking) |
| Example | `examples/elastic_solid.json` |

### Temperature and heat flow in a solid

| | |
| --- | --- |
| Engineering problem | Temperature field, heat flux and heat rate through each surface of a solid part with fixed temperatures, applied heat flux, convection and internal heat generation |
| Physics domain | Steady isotropic heat conduction on linear tetrahedra; `physics.kind` is `heat_conduction` |
| Status | Implemented |
| Required inputs | Geometry revision; tetrahedral mesh with named exterior regions; conductivity with its source; optional `volumetric_heat_source_w_m3`; boundary conditions, at least one fixing the temperature level |
| Outputs | `solid_temperature`, `solid_heat_flux`, `boundary_heat_rate` |
| Assumptions | Steady, one homogeneous material, constant conductivity, uniform source |
| Supported conditions | `temperature`, `heat_flux` (positive into the solid), `insulation`, `convection` with ambient temperature and film coefficient; unassigned surfaces are insulated |
| Unsupported conditions | Transient heating, temperature-dependent or anisotropic conductivity, radiation, contact resistance, spatially varying flux or source |
| Verification evidence | Linear profile, flux with convection and a parabolic profile with a source; refinement measured at the expected second order for temperature and first order for flux. [Physics page](physics/heat-conduction.md), `crates/caekit/tests/heat_conduction.rs` |
| Example | `examples/heat_conduction.json`; [Heat loss through a wall with surface convection](examples.md#heat-loss-through-a-wall-with-surface-convection) (Python) |

### Heat flow through several materials

| | |
| --- | --- |
| Engineering problem | Temperatures and heat flows in an assembly of materials in perfect contact, such as layered walls or inserts, with the heat rate across each interface and an energy balance per region |
| Physics domain | Steady conduction with a conductivity per volume region; `physics.kind` is `multimaterial_heat_conduction` |
| Status | Implemented |
| Required inputs | As for one material, with a `materials` list and `volume_regions` that assign every cell once and may carry their own heat source |
| Outputs | `solid_temperature`, `solid_heat_flux`, `boundary_heat_rate`, `interface_heat_rate` |
| Assumptions | Ideal thermal contact on a conforming mesh, constant isotropic conductivity per region |
| Supported conditions | The boundary conditions of `heat_conduction`; any number of regions and materials |
| Unsupported conditions | Contact resistance, gaps and nonconforming interfaces, radiation across gaps, transient heating |
| Verification evidence | Two-layer reference (310 K at the interface, 10 W across it); curved two-material profile with measured second-order temperature and first-order flux convergence; regional balances. [Physics page](physics/multimaterial-heat-conduction.md), `crates/caekit/tests/multimaterial_heat_conduction.rs` |
| Example | `examples/multimaterial_heat_conduction.json` |

### Thermal stress in a restrained part

| | |
| --- | --- |
| Engineering problem | Displacements, stresses and support reactions caused by a temperature field in a part that cannot expand freely, together with that temperature field |
| Physics domain | Heat conduction followed by thermoelastic equilibrium on the same mesh; `physics.kind` is `thermoelastic_solid` |
| Status | Implemented |
| Required inputs | Shared geometry and mesh; `thermal` as for heat conduction; `mechanical` as for the elastic solid; `expansion` with reference temperature and expansion coefficient; optional `thermal_solver` |
| Outputs | The outputs of `heat_conduction` and of `elastic_solid` |
| Assumptions | One-way coupling from temperature to mechanics, constant properties, small strain, one material |
| Supported conditions | The thermal conditions of `heat_conduction` and the mechanical conditions of `elastic_solid` |
| Unsupported conditions | Deformation feeding back into heat flow, temperature-dependent properties, several materials, transient heating |
| Verification evidence | Stress-free expansion; restrained expansion (−120 MPa, ±12 kN, 3.6 J); a temperature gradient with measured convergence of the displacement. [Physics page](physics/thermoelastic-solid.md), `crates/caekit/tests/thermoelastic_solid.rs` |
| Example | `examples/thermoelastic_solid.json` |

## Planned capabilities

These are on the [roadmap](ROADMAP.md), have no date and are not available. An entry
changes when its roadmap item changes.

| Engineering problem | Planned capability | Roadmap |
| --- | --- | --- |
| Strains and principal stresses in a loaded part | Strain and principal-stress outputs | [Priority 3, release 0.1.0](ROADMAP.md#stress-and-strain-analysis) |
| Heat-up and cool-down of a part | Transient heat conduction | [Priority 3, release 0.1.0](ROADMAP.md#transient-heat-transfer) |
| Natural frequencies and vibration modes of a part | Structural modal analysis | [Priority 3, release 0.1.0](ROADMAP.md#modal-analysis) |
| Pressure loss in a circular pipe | Fully developed laminar pipe flow | [Priority 3, release 0.1.0](ROADMAP.md#pressure-drop-analysis) |
| Viscous flow in a two-dimensional geometry | Steady 2D incompressible laminar flow | [Priority 3, release 0.1.0](ROADMAP.md#laminar-flow) |
| Electric potential, field and capacitance between electrodes | Electrostatics | [Priority 3, release 0.1.0](ROADMAP.md#electrostatic-analysis) |
| Find out from a program what CAEKit accepts | A machine-readable model schema and a capability listing | [Priority 4](ROADMAP.md#4-api-usability-and-integration) |
| Use meshes from a mesher and view results in a post-processor | Gmsh MSH 4.1 import and VTU export | [Priority 4](ROADMAP.md#4-api-usability-and-integration) |
| Bending-dominated parts | Quadratic tetrahedra with automatic element-order selection | [Priority 7](ROADMAP.md#benchmark-driven-method-selection) |
| Plane and axisymmetric cases, hexahedral meshes | Hexahedra, triangles for plane and axisymmetric solids | [Phase 1](ROADMAP.md#phase-1-elements-solvers-and-dc-conduction) |
| Current in conductors | DC conduction | [Phase 1](ROADMAP.md#phase-1-elements-solvers-and-dc-conduction) |
| Heating by electric current | One-way Joule heating | [Priority 7](ROADMAP.md#general-purpose-coupling) |
| Buckling loads, vibration response, transient structural loads | Buckling, harmonic, response spectrum and transient structural analysis | [Phase 2](ROADMAP.md#phase-2-linear-dynamics-and-frequency-domain) |
| Parameter sweeps and design optimisation | Study documents, design of experiments, optimisation | [Phase 3](ROADMAP.md#phase-3-design-exploration) |
| Plasticity, large deflection, radiation | A nonlinear framework | [Phase 4](ROADMAP.md#phase-4-nonlinear-framework) |
| Three-dimensional flow and resolved conjugate heat transfer | A finite-volume flow core | [Phase 5](ROADMAP.md#phase-5-flow-and-vector-fields) |
| Large models | Parallel execution | [Priority 7](ROADMAP.md#scalability-and-performance) |
| The cheapest method that reaches a required accuracy | Adaptive time stepping and higher-order time schemes; automatic selection of element order, model dimension and flow method | [Priority 7](ROADMAP.md#benchmark-driven-method-selection) |

## Discovering capabilities from a program

There is no machine-readable capability listing yet; it is planned under
[priority 4](ROADMAP.md#4-api-usability-and-integration). Until then:

- The `Physics` enum in `crates/caekit/src/model.rs` is the list of physics kinds, and
  the [outputs table](model.md#outputs) gives the outputs that each kind accepts.
- `check` validates a model without solving it. An unknown physics kind or output name is
  rejected with a message that lists the accepted names, and an output that the physics
  kind does not provide is rejected with the path of the entry in `outputs`.
- [llms.txt](../llms.txt) indexes this documentation for AI tools.

## Proposing a capability

Describe the engineering problem first, then the physics that solves it. The
[roadmap](ROADMAP.md#how-to-propose-a-roadmap-item) says how to propose an item and which
acceptance criteria it must meet, and [AGENTS.md section 3](../AGENTS.md#3-documentation-is-part-of-the-change)
lists the pages a change updates, including this one.
