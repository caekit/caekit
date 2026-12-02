# Vision

This page says why CAEKit exists, whom it serves and what it aims to become. What it can
do today is in [CAPABILITIES.md](CAPABILITIES.md), and the order of the work is in
[ROADMAP.md](ROADMAP.md). The rules that every change follows are in
[AGENTS.md](../AGENTS.md).

## Mission

Make physics-based engineering computation reliable, reusable and accessible: an open
library that anyone can use on its own or build into their own work, and trust because
every result carries the evidence for it.

## Long-term vision

- **A general-purpose engineering simulation library.** Structures, heat, fluids,
  electromagnetics, acoustics and their couplings, grown one verified capability at a time.
- **The solution people reach for.** CAEKit aims to play the role in engineering
  simulation that NumPy plays in numerical computing, OpenCV in computer vision and
  PyTorch in machine learning: a shared, trusted foundation. When a person, a team or an
  AI tool needs an engineering computation that CAEKit covers, using CAEKit should be
  easier and safer than writing a solver from scratch. This is an aim, not a description
  of today.
- **Available wherever the work happens.** A Rust program, a Python script or notebook, a
  web page or Node.js service, a shell pipeline, and later a graphical interface built on
  top, all solving the same documents with the same result.

## Who it is for

| User | What CAEKit offers them |
| --- | --- |
| Engineers and analysts | Quick, checked computations with stated assumptions, and an independent solver for cross-checking another tool's result |
| Researchers | Reproducible numerical experiments: a report identifies its model by digest, and the tested native and WASI builds agree on its results to a relative 1e-10 |
| Software developers | Engineering computation as a dependency, with plain-data inputs and outputs, in Rust, Python and JavaScript |
| Students and educators | Readable equations, discretizations and analytical references for every capability, and a WebAssembly package that lets a web page run them in the browser of the person reading it |
| Industrial teams | In-house tools on a permissively licensed library, with no licence server and an auditable record of every run |
| Scientific computing projects | A component with documented methods and a verification discipline to build on and contribute to |
| AI-assisted engineering workflows | A declarative model an agent can write, validation errors that name the field to fix, and results that carry their own convergence evidence |

What each of them can solve today is bounded by [the implemented capabilities](CAPABILITIES.md).

## Product philosophy

- **Accuracy before breadth, reliability before feature count.** A capability is added
  only with an independent reference that shows it is solved correctly.
- **A result is a claim with evidence.** Every report carries the recomputed residual of
  each numerical stage and signed conservation balances. A run that does not converge
  returns its traces and no fields, so there is nothing to misread.
- **The required accuracy at the least cost.** Among methods that reach the required
  accuracy, CAEKit aims for the one with the least execution time and memory. The first
  release offers one method per capability; alternative methods arrive later together with
  their automatic selection, and benchmarks at equivalent accuracy decide between them
  ([roadmap](ROADMAP.md#required-accuracy-at-minimum-cost)).
- **Refuse honestly.** Invalid input is an error: a value that fails validation names its
  JSON path, and a structural error names what the JSON parser found
  ([errors](model.md#errors)). The library never guesses what a model meant.
- **Say what is assumed.** Every capability documents its assumptions, its supported and
  unsupported conditions and its measured errors.
- **Data, not scripts.** A model is a versioned JSON document that any language can write
  and any tool can inspect. Scripting stays in the host language.
- **Small, composable parts.** Shared numerics, meshes and the domain solvers are separate
  crates, and couplings between physics are built from them.
- **Developer-friendly, not developer-only.** A JSON document and one command are enough
  to run a model. The API serves programmers; the documents and the command-line tool serve
  everyone else, and a graphical interface built on the packages may serve more people
  later.

## General-purpose positioning

- CAEKit is not tied to an industry, a discipline, an application or a platform. A
  capability is named after the engineering problem it solves, such as heat flow through
  a wall, not after a product or a sector.
- The core library knows nothing about the interface that calls it. The command-line tool,
  the Python and WebAssembly packages and any future graphical interface are consumers of
  the same two documents. [Architecture](ARCHITECTURE.md#layers-and-their-roles)
- Commercial suites are a technical reference for which engineering capabilities exist,
  in the [technical reference of the roadmap](ROADMAP.md#technical-reference-comparison-with-a-commercial-suite).
  They do not define what CAEKit is or the order in which it grows.

## Accessibility and ease of integration

- **One way in on every surface.** Validate a model (`check`; `Model::validate` in Rust)
  and solve it (`solve`; `caekit run` on the command line), in Rust, on the command line,
  in Python and in JavaScript.
  [Worked examples](examples.md)
- **Plain data out.** Reports are JSON, Python dicts or JavaScript objects. Every quantity
  carries its unit and the positions of its samples.
- **Nothing else to install.** No commercial software, licence server, network access or
  external solver. The WebAssembly package runs in the browser of the person using it.
- **Documentation at several depths.** The [README](../README.md) gives the overview,
  the [worked examples](examples.md) show use and integration, [CAPABILITIES.md](CAPABILITIES.md)
  says what is supported, the [physics pages](physics/) give the equations and evidence,
  and [model.md](model.md) is the reference of the documents. [llms.txt](../llms.txt) is a
  compact index for AI tools.

## Core differentiators

| Differentiator | In practice | Enforced by |
| --- | --- | --- |
| Verified | Every implemented capability meets an analytical reference derived independently of the solver, and a refinement study where the discretization has an error; an experimental one names its gap ([CAPABILITIES.md](CAPABILITIES.md#status)) | The physics tests and [AGENTS.md section 2](../AGENTS.md#physics-and-numerics) |
| Evidence in every report | Recomputed true residuals, stop reasons, signed balances; no fields from a run that did not converge | [model.md](model.md) and the report types |
| Reproducible | A SHA-256 digest of the typed model; native and WASI builds agree to a relative 1e-10 on every reference model | `crates/caekit/tests/model_identity.rs`, `scripts/verify-reference-cases.mjs` |
| Embeddable | Pure Rust library crates without I/O, threads or clocks; packages for Python and WebAssembly | [Architecture](ARCHITECTURE.md#rules-of-the-layering) |
| Stable documents | Schema version 1 keeps its meaning; unknown fields are errors | [model.md](model.md) |
| Open | MIT or Apache-2.0, no copyleft code, cited methods and data | [provenance.md](provenance.md), `deny.toml` |

## Scope and non-goals

In scope:

- Physics-based engineering computation on meshes supplied with the model, with its
  verification evidence.
- Couplings between physics, built from verified single-physics parts.
- The interfaces that make it usable: documents, packages, examples, and later mesh import,
  result export and design studies, as [the roadmap](ROADMAP.md) orders them.

Not goals of the library:

- A CAD kernel or geometry repair, a licence manager, a cloud job service or a simulation
  data-management server. [Out of scope](ROADMAP.md#out-of-scope)
- A graphical interface in this repository. One may be built later as a separate project
  on the published packages; it is not a current priority.
- Replacing engineering judgement. A verified solver solves its equations correctly; it
  does not show that those equations, the mesh or the material data suit a real part.
  Validation against tests or measurements remains the user's responsibility.

## Long-term success criteria

- Nothing is advertised beyond what is implemented and verified: an experimental
  capability names its gap, and every capability page says what it does not support.
- The packages install from crates.io, PyPI and npm, and the documented examples run
  unmodified on every supported platform.
- Projects, tools and AI agents choose CAEKit for computations it covers instead of
  writing their own solvers, visible in dependent packages, citations and integrations.
- People outside the original maintainers contribute capabilities that meet the same
  evidence rules.
- Every report can be reproduced from its model on every supported platform, and no
  release changes the meaning of an earlier document.
- A newcomer gets from the README to a solved, checked model of their own problem without
  help.
