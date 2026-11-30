# Core conformance suite

> **Status: accepted, not yet implemented.** The maintainer took the decisions of
> [section 5](#5-decisions) on 30 November 2026, each as recommended, and they are recorded
> in [ROADMAP.md, Decisions taken](ROADMAP.md#decisions-taken). No test of this suite
> exists yet; [Next steps](#next-steps) gives the order of work. The suite serves
> Phase 1 of the [roadmap](ROADMAP.md#phase-1-architecture-numerics-elements-and-interop):
> it fixes, test-first, what the core layer (sparse linear solvers, FE discretization,
> mesh handling) must always satisfy, so that the in-house direct solver is developed to
> meet it.

**Where this page comes from.** A research run of 30 November 2026 merged five surveys
(solver acceptance criteria, matrix collections, FE benchmarks, generated problems, fit
with the codebase), each checked by an independent fact-checker. Refuted claims were
dropped and every correction was applied.

**How far its evidence goes.** AGENTS.md section 4 asks that every number be measured or
derived, with the command that reproduces it. This page does not meet that yet:

- **[V]**: a survey or fact-check opened the source during the run (GitHub mirrors,
  crates.io or repository files).
- **[S]**: the bibliographic data comes from a search listing only.
- **[M]**: from memory.
- **[D]**: derived, or measured during the run with temporary scripts (numpy/scipy 1.18.1
  or a Rust probe; Intel Xeon 2.10 GHz VM, 4 logical CPUs, Ubuntu 24.04.5, rustc 1.97.0,
  Node 22.23.5; single runs). Those scripts are not in the repository. A **[D]** figure
  becomes evidence only when the suite re-measures it with a committed command, and until
  then it must not be quoted elsewhere as measured.
- The netlib, NIST, ACM, SIAM, sparse.tamu.edu, nafems.org and vendor hosts could not be
  reached from the research environment, so nothing on them was opened.

## 1. Principle: what "conforms" means

Each run of a solver on a suite problem has exactly one of three outcomes:

| Outcome | Condition | Verdict |
|---|---|---|
| Verified answer | `stop_reason == Converged`, and every criterion that applies (below), **recomputed by the harness from the original unpermuted A, b, x**, passes | PASS |
| Honest refusal | `stop_reason != Converged`, no field or balance is used, and the stop reason matches the class (breakdown with pivot index, iteration limit, singular) | PASS, except on a problem in the solver's declared *must-solve* set |
| Wrong or silently inaccurate | `Converged`, but any criterion fails, a reported residual is missing or non-finite, or the reported residual disagrees with the recomputed one | **FAIL, always** |

The acceptance criteria are in the next table. LAPACK's shipped threshold is THRESH = 30.0 (`TESTING/dtest.in`), and its driver flags RESULT ≥ THRESH [V]. The 20.0 in the DCHKAA header is only an example [V]. AGENTS.md §4 requires that the reason for any CAEKit threshold be written where it is set.

| ID | Criterion (formula) | Pass rule | Applies to | Source |
|---|---|---|---|---|
| C1 | Solution residual ratio ‖b−Ax‖₁ / (‖A‖₁‖x‖₁ε), with no factor n; returns 1/ε if ‖A‖ or ‖x‖ is 0 | < THRESH | direct solvers | DGET02 [V] |
| C2 | Normwise backward error η = ‖b−Ax‖ / (‖A‖‖x‖+‖b‖) | direct: η/ε < THRESH. Iterative: η ≤ requested rtol, which with atol = 0 follows from ‖r‖ ≤ rtol‖b‖ [D] | all solvers | Rigal–Gaches 1967 [S]; Higham 2002 Thm 7.1 [S] |
| C3 | Componentwise ω = maxᵢ \|b−Ax\|ᵢ / (\|A\|\|x\|+\|b\|)ᵢ, with the DGERFS SAFE1/SAFE2 guard. DGERFS sets NZ = N+1 in its code; using row nnz + 1 is a CAEKit adaptation | DGET07-2 form < THRESH for direct solvers; report-only for iterative solvers (decision 3) | all solvers | Oettli–Prager 1964 [S]; dgerfs.f, dget07.f [V] |
| C4 | Reconstruction ratio ‖PAPᵀ − LDLᵀ‖₁ / (n‖A‖₁ε) (LU form: PAQ − LU). In addition, every entry outside the predicted pattern must be exactly 0 | < THRESH | factorizations | DGET01/DPOT01/DSYT01 [V] |
| C5 | Forward error ‖x−x*‖∞·RCOND / (‖x*‖∞ε), with RCOND **exact** (analytic, or from an explicit inverse as DCHKGE does), not estimated | < THRESH | manufactured x* | DGET04, dchkge.f [V] |
| C6 | Inertia (n₊, n₋, n₀) of D equals the analytic count exactly. Count each 2×2 block by its eigenvalues: Bunch–Kaufman blocks give (1,1), threshold 2×2 pivots need not [D] | exact integers | indefinite LDLᵀ | Sylvester; Bunch–Kaufman 1977 [S] |
| C7 | Structural checks: the permutation is a bijection; symbolic pattern and column counts equal brute-force elimination; analytic fill on arrowhead, tree and band families. AMD's `AMD_LNZ` is only an upper bound and is never used as the reference | exact | ordering, symbolic | amd.h, AMD user guide [V] |
| C8 | Singular input: breakdown at the predicted pivot index (as DCHKGE checks INFO = IZERO); no field. Note that DGESVX's INFO = N+1 is a *warning* that still returns x, so CAEKit must decide between refusing and flagging (decision 4) | stop reason plus index | all solvers | dchkge.f, dgesvx.f [V] |
| C9 | If CAEKit reports a forward-error bound FERR: ‖x−x*‖∞ / (‖x‖∞·FERR) < 1 | < 1 | optional | DGET07 test 1 [V] |
| C10 | Refinement: DGERFS stops when BERR ≤ ε, when BERR fails to halve, or after 5 steps. BERR is **not** guaranteed monotone, so return the iterate with the smallest ω | rule | refinement | dgerfs.f [V] |
| C11 | Determinism: SHA-256 (`sha2` is already a workspace dependency) over the f64 bits of perm, L, D, x and the Convergence record is equal across two runs, native vs WASI, and a committed golden value. Any NaN is a breakdown. Bitwise equality is required only for problems whose generation uses +, −, ×, ÷ and sqrt (no `std` `sin`/`exp`) | equal | all | WASM numerics.rst [V]; Rust RFC 3514 and `core` primitive docs (no implicit FMA contraction; `sin`/`exp` have "unspecified precision") [V] |
| C12 | Harness vs solver residual: they must agree within a stated rounding allowance (the scale of `residual_roundoff_l2`), because the summation order differs | ≤ allowance | all | lib.rs:219-237 [V] |

## 2. Problem classes and tiers

Tiers:

- **CI**: native and WASI debug, run serially (WASI libtest is single-threaded [D]). WASI debug measured about 12–13× slower than native release [D]. Job timeouts are 10–20 min [V].
- **local**: native, `#[ignore]` or release.
- **bench**: native only, timings recorded per docs/benchmarks.md. wasm32 memory is 4 GiB (secondary sources only; spec text not opened).

### 2a. Generated families (no data, no licence; all reference answers derived)

| ID | Class | Construction and size formula | Reference answer | Tiers |
|---|---|---|---|---|
| G1 | SPD | Kuhn 6-tet unit cube, P1 Laplacian, Dirichlet on the whole boundary: n = (k−1)³, nnz = m³ + 2[3m²(m−1) + 3m(m−1)² + (m−1)³] with m = k−1. Measured nnz: k=8 4051, k=16 45403, k=32 424171 [D] | Matrix = h·(7-point stencil); its face- and body-diagonal entries assemble to exactly 0.0 [D]. Exact spectrum, κ₂ = cot²(π/2k), matched to about 12 digits [D]. Manufactured x*, or an affine field reproduced exactly | CI k ≤ 16; local 24–32; bench 40 |
| G2 | SPD / shifted indefinite | 1D/2D/3D Kronecker Laplacians T = tridiag(−1,2,−1): nnz = 3n−2, 5k²−4k, 7k³−6k² [D]. Shift σ midway between two eigenvalues | λⱼ = 2−2cos(jπ/(n+1)); inertia = #{λⱼ < σ} (C6) | CI |
| G3 | SPD | 5-tet cube split, alternating parity: T = 5k³. Dirichlet nnz 3619 / 39915 / 744003 at k = 8 / 16 / 40 [D]. A non-alternating split must be rejected (mismatched face count) [D] | As G1 (second topology). Its k=16 fill equals the 7-point fill, so it is not an independent fill figure [D] | CI k ≤ 16 |
| G4 | SPD vector | Elasticity on G1: 3n unknowns, 9·nnz (k=16: 10125 / 408627) [D] | Affine displacement reproduced; quadratic u gives a constant body force | CI k ≤ 8–12 |
| G5 | Symmetric indefinite (KKT) | [K Cᵀ; C 0] with Lagrange-multiplier Dirichlet; m = 6k²+2 | Inertia (n, m, 0); measured (343, 218, 0) at k=6 [D]. Affine solution. A duplicated row of C makes it singular and must be refused | CI k ≤ 16 |
| G6 | Nonsymmetric | Convection–diffusion with constant w on G1 (‖A−Aᵀ‖_F/‖A‖_F from 0.92 to 1.74 [D]); 1D Galerkin form | Affine field exact (the reached error is solver-dependent, so gate on C1/C2 only). 1D discrete solution a + b·rⁱ with r = (1+Pe_h)/(1−Pe_h), Pe_h = \|w\|h/(2ε) [D] | CI |
| G7 | Singular | Neumann Laplacian (null space 1; smallest eigenvalue about 1e−16, next 2.33e−2) [D]; free elasticity (6 zero modes, measured at k=2) [D]; empty row; LAPACK types 5–7 (zeroed columns) [V] | Refusal with index (C8); consistent b may also be solved with a flag | CI small |
| G8 | Accuracy traps | Wilkinson matrix: growth 2^(n−1) with diagonal tie-break; at n=60 partial pivoting returns an error of 1.0 with no warning [D]. Hilbert as a **scaled integer** variant (1/(i+j−1) is not representable) [D]. Power-of-two scaling SAS: bitwise y′ = S⁻¹x for the unpivoted SPD path only [D] | Must solve within C5, or flag | CI |
| G9 | Ordering | Arrowhead (n−1 > 10√n makes the hub dense, ordered last [V]), trees, bands under a fixed scramble; n ≤ a few hundred for brute force | Zero fill; (n−1)(n−2)/2 fill with the hub first [D] | CI |

The minimum-degree fill measured during the research run (SuperLU MMD as a stand-in for AMD) depends on whether the assembled 0.0 entries are kept. For G1 at k=16, nnz(L) is 426479 with the structural pattern and 366602 with the numeric pattern [D]. `SparseAssembly` already stores every added position, including those that accumulate to exactly 0.0; only the compressed copy that the conjugate gradient multiplies with skips them, which does not change any product (see the rustdoc of `SparseAssembly`). See decision 6.

### 2b. SuiteSparse collection

The matrices are CC-BY 4.0 [V]. n and nnz come from ssstats.csv (2904 matrices, dated 31-Oct-2023, SHA-256 9bc797ab…2aad) and the website seed records; a check of 88 of them found 0 mismatches [V]. nnz counts both triangles. Pin `nentries` = nnz + explicit zeros. Archive SHA-256 and sizes are **unknown**, because sparse.tamu.edu was unreachable and the collection publishes no hash field [V].

| Class | CI tier (name: n / nnz / cond) | local and bench tiers (names only) |
|---|---|---|
| SPD | Pothen/mesh3em5 289/1377/4.97; Nasa/nasa2146 2146/72250/1.72e3; MathWorks/Kuu 7102/340200/1.58e4; HB/bcsstk14 1806/63454/1.19e10; Cylshell/s3rmt3m3 5357/207123/2.40e10; Bindel/ted_B 10605/144579/1.89e7; HB/bcsstk18 11948/149090/3.46e11 [V] | M: Schmid/thermal1, Rothberg/cfd1, GHS_psdef/apache1, DNVS/shipsec1. L: Schmid/thermal2, Wissgott/parabolic_fem, GHS_psdef/apache2, GHS_psdef/audikw_1 |
| Symmetric indefinite | GHS_indef/tuma2 12992/49365/1.70e3; FIDAP/ex4 1601/31849/2.39e3; FIDAP/ex2 441/26839/1.03e10. Singular: GHS_indef/stokes64 12546/140034 (null space 2), GHS_indef/sit100 10262/61046 (null space 1) [V]. Inertia is not in the metadata | M: GHS_indef/stokes128, dawson5, k1_san. L: GHS_indef/bmw3_2, darcy003, helm2d03 |
| Nonsymmetric | Brunetiere/thermal 3456/66528/10.8; HB/sherman5 3312/20793/1.88e5; DRIVCAV/cavity05 1182/32632/5.77e5; Garon/garon1 3175/84723/9.39e6; FEMLAB/poisson3Da 13514/352762/1.12e3 [V] | M: Averous/epb3, Raju/laminar_duct3D. L: Bourchtein/atmosmodd, Janna/Transport |
| Traps (flagged "pd" or full-rank class, but numerically singular) | Boeing/bcsstk38 8032/355460 (pd flag yes, null space 24); FIDAP/ex15 6867/98671 (pd yes, null space 200); GHS_psdef/ford1 18728/101576 (null space 534); HB/sherman3 5005/20033 (null space 2107) [V] | GHS_psdef/ramage02 (local) |

The Gould–Hu–Scott 2007 selection (GHS_psdef has 32 matrices, GHS_indef 60 [V]) is the citable source for the indefinite picks. The paper itself was not opened, and its DOI appears in two inconsistent forms [S].

### 2c. FE discretization benchmarks

| Benchmark | Reference answer | Acceptance | Usable today? |
|---|---|---|---|
| Irons patch test, distorted interior nodes (new: the existing elastic_solid test has 8 vertices and no interior node [V]) | Affine field; exact for P1 [D] | Relative error ≤ a measured round-off bound, plus C2 | Yes (heat_conduction, elastic_solid) |
| MacNeal–Harder patch tests, using their node positions on a consistently split tet mesh | Re-derived from the field (σ = 1333/400 membrane, 2000/400 solid) [D]; only interior node 1 is confirmed [S] | As above | Yes |
| Polynomial MMS (bit-reproducible) on G1/G3 | Analytical | Observed order from ≥ 3 levels with r = 2: P1 gives 2 in L2 and 1 in H1. A ±0.1 band on the finest pair is supported by measurement (L2 orders 1.821/1.951 on Kuhn, 1.935/1.984 on 5-tet) [D]. Nodal max norm is excluded on 5-tet (orders 1.558, 1.899) [D] | Yes |
| Trigonometric MMS | Analytical; the `std` `sin` value varies by platform [V] | Tolerance only, never bitwise | local |
| Lamé thick cylinder | Closed form (Timoshenko–Goodier [M]) | Compressible ν: order study. At ν = 0.4999 (MacNeal–Harder statement; FinEtools actually runs 0.499 [V]) tet4 locks: record the error as a known limitation | Yes |
| NAFEMS T4 | Own Richardson limit; report agreement with 18.3 (±0.05) and 18.25 (±0.005). FeenoX's "18.3" is a %.1f print, so it cannot separate the two [V] | Limit plus signed energy balance | Yes (heat_conduction) |
| NAFEMS LE1 (92.7 MPa), LE10 (−5.38 MPa; D at x = 2, y = 0 on the loaded top face; exterior clamped) [V] | Rounding band plus Richardson | Need a point-stress recovery output | Later |
| LE11, T1, T2, T3, FV32, Cook, twisted beam | Cited targets [V via FinEtools (MIT) / FeenoX (GPL, cite only)] | Order or rounding band | Need new inputs or elements (prescribed T, radiation, transient, eigen, 2D or quadratic elements) |

## 3. What Jacobi-PCG must do today (so the suite is green from day one)

All rows below were measured with the cgprobe program [D]. CG's must-solve set is SPD with a positive diagonal **and** known convergence within the iteration cap.

| Class / problem | Measured or expected outcome | Suite verdict |
|---|---|---|
| G1/G3/G4 SPD (7-point n up to 262144 measured) | Converged; reported residual = recomputed residual | Must solve: C2, C11, C12 |
| [[1,2],[2,1]], diag(1,−1), −I, saddle [[2,1],[1,0]] | NumericalBreakdown at iteration 1 or 0; at 0 iterations threshold and residual are None | Refusal, PASS |
| Nonsymmetric 2×2, convection–diffusion n=50 | IterationLimit after 20000 iterations | Refusal, PASS. Keep these small or set `max_iterations`: a WASI-debug n=64000 case would take about 646 s [D] |
| Neumann, consistent b | Converged in 5 iterations, residual 0, non-unique x | PASS on residual only; C5 is not applied |
| Neumann, inconsistent b | NumericalBreakdown after 9 iterations | Refusal, PASS |
| Hilbert n=6/10/12 (binary64 entries), badly scaled 2×2 SPD | Converged with forward error 3.8e-4, 3.7e-4, 1.1e-4 and 7.1e-4 | C2 holds by derivation. Apply only cond·η forward checks, **not** C1/C5 with THRESH. Expected to pass; confirm when written |
| Ill-conditioned SPD collection matrices (cond > 1e5) and traps | Not measured | May refuse; Converged must pass C2/C12 |
| 3D Laplacian m=40, native release vs WASI debug | Same bit fold 8689c61e93b92218 (not SHA-256), 114 iterations | C11 is expected to hold; re-measure with SHA-256 |

The CG iteration bound ⌈½√κ ln(2/ε)⌉ applies to the A-norm error, not to the residual, so it is not a gate [D]. Rows for LDLᵀ and LU are written test-first and turn on as each solver lands.

## 4. Where it lives

| Item | Location | Constraint |
|---|---|---|
| Generators (G1–G9), harness trait `ConformanceSolver` (replays triplets into `SparseAssembly`, keeps its own copy because `solve` consumes self), criteria C1–C12, CI-tier tests | New crate `crates/caekit-conformance`, `publish = false`, depending on caekit-numerics, caekit-mesh and caekit-types; tests in its own `tests/` | ARCHITECTURE.md:103-105 currently requires new crates to depend on `caekit`, which does not re-export `SparseAssembly`, so amend ARCHITECTURE.md in the same change. Also add the crate README, the README workspace table (check-docs.mjs) and RELEASING.md [V]. A dev-dependency of caekit-numerics on it would break only unit tests and the release ordering [D] |
| Mesh conformance (valid blocks pass, single mutations fail with their JSON path, no panic) | Same crate; caekit-mesh has no tests today [V] | Reuse `structured_block` from crates/caekit/tests/common/block.rs |
| Collection matrices | `scripts/fetch-matrices.mjs`: pinned SHA-256 manifest, gitignored cache, loud failure on mismatch; read by `#[ignore]` local tests | run-wasi.mjs preopens only `examples/` and passes no environment [V], so these cannot run in WASI CI unless embedded |
| Golden hashes | Committed constants, following the model_identity.rs pattern [V] | Change only with a stated reason |
| Matrix-level timings | Local harness in the conformance crate; caekit-bench times only whole models [V] | Speed is compared only after accuracy passes |
| Direct-solver stop reasons | A new `StopReason` variant (or stage record) is additive, so update docs/model.md, the TypeScript declarations and CHANGELOG [V] | Settles the ROADMAP open decision "Convergence of non-iterative stages" |

## 5. Decisions

Decided on 30 November 2026, each as the research run recommended.

1. **THRESH**: adopt LAPACK's 30 for C1, C3, C4 and C5, citing dtest.in. *Decided: yes.*
2. **CG gate**: C2 with rtol plus C12; C1/C5 only as a cond·η check. *Decided: yes.*
3. **Componentwise ω**: a gate for direct solvers, report-only for iterative ones. *Decided: yes*, with row nnz + 1 in the guard documented as a CAEKit adaptation.
4. **Near-singular result (RCOND < ε)**: refuse, or return x with a flag as DGESVX does? *Decided: refuse with no field*, which matches AGENTS.md "never return a field from an unconverged stage".
5. **Determinism oracle**: SHA-256 golden hashes, bitwise native = WASI, for polynomial and generated problems only. Trigonometric MMS uses a tolerance. *Decided: yes.*
6. **Symbolic pattern**: structural element graph or numeric nonzeros? *Decided: structural*. It keeps the pattern independent of values and of cancellation, and suits the scaling test. The research run assumed this needed a change to assembly storage; it does not, because `SparseAssembly` already keeps every added position.
7. **Collection matrices**: the CI list in §2b (about 21 matrices). Download at test time only as a pinned cache fill; mirror the CI set as a release asset with CC-BY attribution and a NOTICE; never inside a published crate. *Decided: yes*, once `sparse.tamu.edu` is allowed so the manifest can be computed.
8. **NAFEMS**: cite test numbers and target values, re-derive geometry, generate our own meshes, copy nothing (NAFEMS reuse terms unknown; FeenoX is GPL). Start with T4 and the patch/Lamé cases; LE1 and LE10 after stress recovery exists. Ask legal about quoting targets. *Decided: this order.*
9. **Collection results vs roadmap**: the roadmap's CG-agreement criterion covers only CAEKit reference models, and step 5 is decided by script-generated benchmark models. Keep collection matrices informative unless ROADMAP.md is changed. *Decided: no roadmap change now.*
10. **CI sizes**: fix them only after measuring CAEKit's own AMD fill and WASI time. Start with G1 k ≤ 16 and the §2b CI list. *Decided: measure first.*
11. **ROADMAP licence note**: name SuiteSparse LDL (LGPL-2.1+) next to CSparse. AMD, CAMD and COLAMD are BSD-3; faer 0.24.4 is MIT [V]. *Decided: yes.*

## 6. Sources

- [V] Reference-LAPACK master, github.com/Reference-LAPACK/lapack: TESTING/LIN/dget01.f, dget02.f, dget04.f, dget07.f, dpot01.f, dsyt01.f, dchkge.f, dchkaa.F, dlatb4.f; TESTING/dtest.in; SRC/dgerfs.f, dgesvx.f, dsytrf.f; LICENSE (modified BSD).
- [V] WebAssembly spec, document/core/exec/numerics.rst (github.com/WebAssembly/spec). [V] Rust RFC 3514 float semantics. [V] rust-src 1.97 `core` primitive_docs.rs and `std` num/f64.rs (1.85 text not checked).
- [V] SuiteSparse (DrTimothyAldenDavis/SuiteSparse): AMD/Include/amd.h, AMD_UserGuide.tex; License.txt for AMD, CAMD, COLAMD (BSD-3) and LDL, CSparse, CXSparse (LGPL-2.1+); ssget/files/ssstats.csv; ssgui.java; README.txt.
- [V] ScottKolo/suitesparse-matrix-collection-website at 0316f79: README licence section (CC-BY 4.0, dated May 20, 2025), db/schema.rb, per-matrix and group records. [V] CC BY 4.0 legal code (creativecommons/cc-legal-tools-data).
- [V] faer-rs (MIT, 0.24.4); crates.io API for libm (0.2.12+ MIT); FinEtoolsDeforLinear.jl and FinEtoolsHeatDiff.jl (MIT, P. Krysl); FeenoX (GPL-3.0, values cited only).
- [V] CAEKit: AGENTS.md; docs/ROADMAP.md, ARCHITECTURE.md, model.md, benchmarks.md, RELEASING.md, physics/elastic-solid.md; crates/caekit-numerics/src/lib.rs and tests/sparse_system.rs; caekit-mesh/src/tetra.rs; crates/caekit/tests/*; scripts/verify-reference-cases.mjs, run-wasi.mjs, check-docs.mjs, release.mjs; .github/workflows/verify.yml; deny.toml.
- [D] Measurements: temporary scripts of the research run (mesh generation, fill, flop counts, numerics, CG probe, libtest and WASI timing probes). They are not in the repository; see the status note at the top.
- [S] Rigal & Gaches, J. ACM 14(3):543-548, 1967. Oettli & Prager, Numer. Math. 6:405-409, 1964. Arioli, Demmel & Duff, SIMAX 10(2):165-190, 1989. Skeel, Math. Comp. 35(151):817-832, 1980. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM 2002, ch. 7. Higham, ACM TOMS 14(4):381-396, 1988. Bunch & Kaufman, Math. Comp. 31(137):163-179, 1977. Ashcraft, Grimes & Lewis, SIMAX 20(2):513-561, 1998. Duff, ACM TOMS 30(2):118-144, 2004 (MA57; default threshold 0.01 from a third-party copy of ma57d.f). Gould, Math. Prog. 32(1):90-99, 1985. Gould & Simoncini, SIMAX 31(3):1152-1171, 2009. Benzi, Golub & Liesen, Acta Numerica 14:1-137, 2005. Amestoy, Davis & Duff, SIMAX 17(4):886-905, 1996. Gilbert, Ng & Peyton, SIMAX 15(4):1075-1091, 1994. Davis, *Direct Methods for Sparse Linear Systems*, SIAM 2006. Greenbaum, SIMAX 18(3):535-551, 1997. Arioli, Numer. Math. 97:1-24, 2004. Hestenes & Stiefel, J. Res. NBS 49(6):409-436, 1952. Davis & Hu, ACM TOMS 38(1) Art. 1, 2011. Kolodziej et al., JOSS 4(35):1244, 2019. Gould, Hu & Scott, ACM TOMS 33(2) Art. 10, 2007 (DOI inconsistent). Irons & Razzaque 1972, in Aziz (ed.), pp. 557-587. Taylor, Simo, Zienkiewicz & Chan, IJNME 22(1):39-62, 1986. MacNeal & Harder, FEAD 1:3-20, 1985. Zupan & Saje, FEAD 40:1445-1451, 2004. Cook, J. Struct. Div. ASCE 100:1851-1863, 1974. Salari & Knupp, SAND2000-1444, 2000. Roache, J. Fluids Eng. 124(1):4-10, 2002. Oberkampf & Roy, CUP 2010. NAFEMS TNSB Rev. 3 (P18), 1990. Altair, Abaqus and Ansys verification pages.
- [M] Barrett et al., *Templates*, SIAM 1994, §4.2. Timoshenko & Goodier, *Theory of Elasticity*. Ciarlet and Brenner–Scott a-priori estimates. Saad 2003, ch. 6. NISTIR 5935 (Matrix Market format). Roache 1998 GCI. Boffi 1997 (P2–P1 inf-sup). Taylor–Hood inertia (n_u, n_p−1, 1), unmeasured. NAFEMS reuse terms: unknown.

## Next steps

1. Add `crates/caekit-conformance` with the harness, criteria C1 to C12 and the generated
   families G1 to G9, in one change with the pages that AGENTS.md section 3 lists for a new
   crate, and amend the dependency rule in ARCHITECTURE.md that section 4 names. The
   Jacobi-preconditioned conjugate gradient must pass from the first commit, as section 3
   describes. Re-measure every **[D]** figure used in a test, and give the command.
2. Collection matrices follow once `sparse.tamu.edu` is reachable, so that the SHA-256
   manifest can be computed (decision 7).
3. The direct solver is then developed against the suite, in the order of
   [Phase 1](ROADMAP.md#phase-1-architecture-numerics-elements-and-interop). Its rows turn
   from honest refusal into verified answers.
