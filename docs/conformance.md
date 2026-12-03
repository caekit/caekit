# Core conformance suite

> **Status: accepted; the generated tier is implemented for the conjugate gradient, for the
> ordering and symbolic analysis of the direct solver ([3b](#3b-ordering-and-symbolic-analysis)),
> its simplicial LDLᵀ ([3c](#3c-simplicial-ldl-factorization)), its regularized
> quasidefinite LDLᵀ ([3d](#3d-regularized-quasidefinite-ldl-factorization)) and its sparse LU
> ([3e](#3e-sparse-lu-factorization)).** The
> maintainer took the decisions of [section 5](#5-decisions) on 30 November 2026, each as
> recommended, and they are recorded in
> [ROADMAP.md, Decisions taken](ROADMAP.md#decisions-taken). The crate
> `crates/caekit-conformance` holds the criteria, the harness and the generated families
> G1 to G9, and its tests judge the Jacobi-preconditioned conjugate gradient natively and
> under WASI ([section 3](#3-what-jacobi-pcg-does-today)). The collection matrices and the
> rows of the direct solver are still to come ([Next steps](#next-steps)). The suite serves
> priority 1 of the [roadmap](ROADMAP.md#1-numerical-core-maturation):
> it fixes, test-first, what the core layer (sparse linear solvers, FE discretization,
> mesh handling) must always satisfy, so that the in-house direct solver is developed to
> meet it.

**Where this page comes from.** A research run of 30 November 2026 merged five surveys
(solver acceptance criteria, matrix collections, FE benchmarks, generated problems, fit
with the codebase), each checked by an independent fact-checker. The suite was then
implemented, and its tests re-measured the research run's figures; where a figure was
wrong, this page now gives the measured one.

**How far its evidence goes.** AGENTS.md section 4 asks that every number be measured or
derived, with the command that reproduces it. Each figure carries a mark:

- **[T]**: asserted by a committed test of `crates/caekit-conformance`, derived in the
  rustdoc or comment next to the assertion. The command is
  `cargo test --locked -p caekit-conformance --test <file>`, with the file named in the
  row; the local tier adds `--release` and `-- --ignored`. A test of another crate is named
  with its own command where it is cited. A figure marked **[T, read]** was read from a print
  of that test, temporary unless the test prints it, and is gated there by a bound, not
  asserted exactly.
- **[V]**: a survey or fact-check opened the source (GitHub mirrors, crates.io or repository
  files). The LAPACK routines behind the criteria were opened again for the implementation.
- **[S]**: the bibliographic data comes from a search listing only.
- **[M]**: from memory.
- **[D]**: measured during the research run with temporary scripts that are not in the
  repository (numpy/scipy 1.18.1 or a Rust probe; Intel Xeon 2.10 GHz VM, 4 logical CPUs,
  Ubuntu 24.04.5, rustc 1.97.0; single runs). Not yet re-measured; it must not be quoted
  elsewhere as measured.
- The netlib, NIST, ACM, SIAM, sparse.tamu.edu, nafems.org and vendor hosts could not be
  reached from the research environment, so nothing on them was opened.

## 1. Principle: what "conforms" means

Each run of a solver on a suite problem has exactly one of three outcomes:

| Outcome | Condition | Verdict |
|---|---|---|
| Verified answer | `stop_reason == Converged`, and every criterion that applies (below), **recomputed by the harness from the original unpermuted A, b, x**, passes | PASS |
| Honest refusal | `stop_reason != Converged`, no field or balance is used, and, for a direct solver on a problem with a predicted singular pivot, a breakdown at that pivot (C8). Each test also asserts the stop reason it expects | PASS, except on a problem in the solver's declared *must-solve* set |
| Wrong or silently inaccurate | `Converged`, but any criterion fails, a reported residual is missing or non-finite, or the reported residual disagrees with the recomputed one | **FAIL, always** |

The acceptance criteria are in the next table. LAPACK's shipped threshold is THRESH = 30.0 (`TESTING/dtest.in`), and its driver flags RESULT ≥ THRESH [V]. The 20.0 in the DCHKAA header is only an example [V]. AGENTS.md §4 requires that the reason for any CAEKit threshold be written where it is set.

In C1 to C5, C9 and C10, ε is LAPACK's `DLAMCH('Epsilon')` = 2⁻⁵³ (`criteria::LAPACK_EPS`), the unit LAPACK's tests divide by, not Rust's `f64::EPSILON` = 2⁻⁵². With 2⁻⁵² every ratio would be half as large, and THRESH = 30 would be as lax as 60 in LAPACK's units [T]. The rounding bounds of C12 and the forward error bound keep `f64::EPSILON`. A test pins THRESH and ε, and fake direct solvers whose ratios are derived in closed form bracket THRESH between 27.7 and 29.9 [T, `harness`].

| ID | Criterion (formula) | Pass rule | Applies to | Source |
|---|---|---|---|---|
| C1 | Solution residual ratio ‖b−Ax‖₁ / (‖A‖₁‖x‖₁ε), with no factor n; 0 for n = 0 and 1/ε if ‖A‖ or ‖x‖ is 0, as DGET02. CAEKit adds: 0 when the recomputed residual is exactly 0, so that an exact zero answer (b = 0) is not judged wrong | < THRESH | direct solvers | DGET02 [V] |
| C2 | Normwise backward error η = ‖b−Ax‖ / (‖A‖‖x‖+‖b‖) | direct: η/ε < THRESH, with ∞-norms. Iterative: the recomputed ‖b−Ax‖₂ ≤ max(atol, rtol‖b‖₂) plus the C12 allowance, at the suite's required rtol = 1e-10 and atol = 0, whatever the solver declares. The reported ∞-norm η of an iterative answer is then at most √n·rtol, because ‖r‖∞ ≤ ‖r‖₂ and ‖b‖₂ ≤ √n‖b‖∞ | all solvers | Rigal–Gaches 1967 [S]; Higham 2002 Thm 7.1 [S] |
| C3 | Sparse backward error ω = max(ω₁, ω₂) of Arioli, Demmel and Duff (1989): ω₁ = maxᵢ \|b−Ax\|ᵢ / (\|A\|\|x\|+\|b\|)ᵢ, the componentwise error, over the rows whose denominator exceeds τᵢ = 1000 n ε (‖Aᵢ‖∞‖x‖∞ + \|bᵢ\|) ; ω₂ = maxᵢ \|b−Ax\|ᵢ / ((\|A\|\|x\|)ᵢ + ‖Aᵢ‖∞‖x‖∞) over the others (decided on 2 December 2026, [ROADMAP](ROADMAP.md#decisions-taken)). τᵢ is formed with its small factor first, so that it overflows only when its exact value does; a denominator that overflows is replaced by `f64::MAX`, which understates it, so the ratio stays an upper bound (3 December 2026). With the DGERFS SAFE1/SAFE2 guard. DGERFS sets NZ = N+1 in its code; using row nnz + 1 is a CAEKit adaptation. A second one: a row whose residual is exactly 0 gives 0, where DGERFS's guard gives 1 for a zero denominator | DGET07-2 form < THRESH for direct solvers, with the largest row count + 1 in place of N + 1 for the same reason, and AXBI taken over the nonzero entries of \|A\|\|x\|+\|b\|; report-only for iterative solvers (decision 3) | all solvers | Oettli–Prager 1964 [S]; dgerfs.f, dget07.f [V] |
| C4 | Reconstruction ratio ‖PAPᵀ − LDLᵀ‖₁ / (n‖A‖₁ε) (LU form: PAQ − LU). In addition, every entry outside the predicted pattern must be exactly 0. Factors with a value that is not finite are malformed, and a NaN in A gives a NaN ratio, which fails | < THRESH | factorizations | DGET01/DPOT01/DSYT01 [V] |
| C5 | Forward error ‖x−x*‖∞·RCOND / (‖x*‖∞ε), with RCOND **exact** (analytic, or from an explicit inverse as DCHKGE does), not estimated | < THRESH | manufactured x* | DGET04, dchkge.f [V] |
| C6 | Inertia (n₊, n₋, n₀) of D equals the analytic count exactly. Count each 2×2 block by its eigenvalues, with the sign of its determinant ac − b² decided exactly from the mantissas and exponents: a rounded determinant can have the wrong sign, for example 0 instead of −2⁻⁵⁴ for [[3, 1], [1, fl(1/3)]] [T]. Bunch–Kaufman blocks give (1,1), threshold 2×2 pivots need not. A pivot that is not finite is a malformed factor | exact integers | indefinite LDLᵀ | Sylvester; Bunch–Kaufman 1977 [S] |
| C7 | Structural checks: the permutation is a bijection; symbolic pattern and column counts equal brute-force elimination; analytic fill on arrowhead, tree and band families. AMD's `AMD_LNZ` is only an upper bound and is never used as the reference | exact | ordering, symbolic | amd.h, AMD user guide [V] |
| C8 | Singular input: breakdown at the predicted pivot index (as DCHKGE checks INFO = IZERO); no field. A problem carries the predicted index (`Problem::singular_pivot`), and the harness judges a direct solver's refusal wrong unless it is a NumericalBreakdown at that pivot [T]. DGESVX's INFO = N+1 is a *warning* that still returns x; CAEKit refuses instead (decision 4) | stop reason plus index | direct solvers | dchkge.f, dgesvx.f [V] |
| C9 | If CAEKit reports a forward-error bound FERR: ‖x−x*‖∞ / (‖x‖∞·FERR) < 1 | < 1 | optional | DGET07 test 1 [V] |
| C10 | Refinement: DGERFS stops when BERR ≤ ε = 2⁻⁵³, when 2·BERR exceeds the previous BERR, or after 5 steps. BERR is **not** guaranteed monotone, so return the iterate with the smallest ω | rule | refinement | dgerfs.f [V] |
| C11 | Determinism: SHA-256 (`sha2` is already a workspace dependency) over the f64 bits of perm, L, D, x and the Convergence record is equal across two runs, native vs WASI, and a committed golden value. Any NaN is a breakdown. Bitwise equality is required only for problems whose generation uses +, −, ×, ÷ and sqrt (no `std` `sin`, `exp`, `powi`, `powf` or `hypot`). `f64::hypot` was the cause of the first measured failure: `hypot(0.1, 0.2)` is `0x3fcc9f25c5bfedda` with glibc 2.39 and `…edd9` with wasi-libc, and both `caekit_numerics::norm` and the mesh edge lengths used it. They now use a power-of-two scaling and a square root, and every golden run digest of the suite is bitwise equal natively and under WASI [T] | equal | all | WASM numerics.rst [V]; Rust RFC 3514 and `core` primitive docs (no implicit FMA contraction; `sin`/`exp` have "unspecified precision") [V] |
| C12 | Harness vs solver residual: they must agree within twice the 2-norm of the per-row rounding bounds (2kᵢ+1)ε(\|bᵢ\| + Σ\|aᵢⱼxⱼ\|) + (kᵢ+1)·2⁻¹⁰⁷⁴, the scale of `residual_roundoff_l2` plus a term for gradual underflow, plus nε of the larger norm for forming the norms, because the summation order may differ | ≤ allowance | all | `criteria::residual_agreement`; Higham 2002 §§2.1, 3.1 [S] |

## 2. Problem classes and tiers

Tiers:

- **CI**: native and WASI debug. Each test file is kept to about 3 s natively, because WASI
  debug is slower: the CI tier of the crate measured 5.8 s for `cube` and 9.1 s for
  `elasticity` under WASI debug against 1.3 s and 1.9 s natively (libtest's own times, debug,
  4 threads natively; Intel Xeon 2.30 GHz VM, 4 logical CPUs, rustc 1.97.0, Node.js from
  this environment). The research run's 12–13× is WASI debug against native *release* [D].
  Job timeouts are 10–20 min [V].
- **local**: native, `#[ignore = "local tier: …"]`, normally with `--release`.
- **bench**: native only, timings recorded per docs/benchmarks.md. wasm32 memory is 4 GiB (secondary sources only; spec text not opened).

### 2a. Generated families (no data, no licence; all reference answers derived)

Every family is a module of `crates/caekit-conformance/src/generate/` and is tested in the
file named in the last column. The meshes are `generate::mesh::unit_cube`, assembled through
`TetraMesh::check` as the `heat_conduction` solver does.

| ID | Class | Construction and size formula | Reference answer | Test file and tiers |
|---|---|---|---|---|
| G1 | SPD | Kuhn 6-tet unit cube, P1 Laplacian, Dirichlet on the whole boundary: n = (k−1)³, stored entries m³ + 2[3m²(m−1) + 3m(m−1)² + (m−1)³] with m = k−1, so 4051 at k = 8, 45403 at k = 16 and 424171 at k = 32 [T]. The 2(m−1)²(4m−1) face- and body-diagonal entries are exactly 0.0 and stay stored [T] | h times the 7-point stencil within 4ε per entry [T, read], gated at 16ε. The extreme sine modes are eigenpairs of A at every CI size, and κ₂ = cot²(π/2k) to about 14 digits [T, read]. λ_min(A) ≥ 12h sin²(π/2k) − ‖A−S‖∞ by Weyl's inequality gives ‖A⁻¹‖∞ ≤ √n/λ_min. Manufactured integer x* and the affine patch field | `cube`: CI k ≤ 12 and 16; local 13–15, 24, 32, 40 |
| G2 | SPD / shifted indefinite | 1D/2D/3D Kronecker Laplacians of T = tridiag(−1,2,−1): stored entries 3k−2, 5k²−4k, 7k³−6k² [T]. Shift σ midway between λ_p and λ_{p+1} | λⱼ = 2−2cos(jπ/(k+1)), computed with + − × ÷ only from a Taylor series with a derived error ≤ 256ε. ‖T⁻¹‖∞ = ⌊(k+1)/2⌋⌈(k+1)/2⌉/2 exactly from the explicit inverse, and the same bound for 2D and 3D by an M-matrix argument. Inertia (k−p, p, 0), confirmed by the Sturm count of an unpivoted LDLᵀ (C6), whose C4 ratio is 0.024 to 0.155 [T, read]. RCOND of 1D T and the inverse bound of the shifted case are checked exactly [T]. The manufactured integer field does not excite every sine mode in 1D for k ≡ 0 (mod 11) and k ≡ 10 (mod 11, k ≥ 21): at k = 32, 11 modes are missing and CG takes 21 = 32 − 11 iterations [T] | `kronecker`: CI; local 2D k = 128, 3D k = 32 |
| G3 | SPD | Alternating 5-tet split, T = 5k³; stored entries = G1's − 2(m−1)³: 3619, 39915 and 744003 at k = 8, 16 and 40 [T]. No stored zero. A non-alternating split is rejected by the mesh check, as disconnected [T] | Stencil 4h or 6h on the diagonal (even or odd vertex), −2h/3 on axis neighbours, −h/6 on odd face diagonals, within 4ε [T, read], gated at 16ε. λ_min ≥ π²h³/5 from Friedrichs' inequality and the element mass matrix, 13.5 to 14.9 times below a Rayleigh quotient of A [T]. Its k = 16 fill equals the 7-point fill, so it is not an independent fill figure [D] | `cube`: CI k ≤ 8 and 16 |
| G4 | SPD vector | Isotropic elasticity on G1 (μ = 1 Pa, λ = 1.5 Pa): 3n unknowns and exactly 9 × G1's stored entries, 10125 / 408627 at k = 16 [T] | Affine displacement reproduced; quadratic and cubic fields are exact at the vertices of the Kuhn cube, checked at k = 4 and 8 [T], so the nodal order study uses a quartic field: orders 2.004 (k = 4/8) and 2.0007 (k = 8/16, local) [T, read], gated at \|order − 2\| ≤ 0.1. λ_min ≥ μ(12/k)(s − s³/6)², s = 1.5/k, with + − × ÷ only | `elasticity`: CI k ≤ 12; local k = 16 |
| G5 | Symmetric indefinite (KKT) | [K Cᵀ; C 0] with the full Neumann G1 matrix K and C selecting the m = 6k²+2 boundary vertices: 561 unknowns and 4487 stored entries at k = 6 [T] | Inertia (n_I + m, m, 0) by Haynsworth's and Sylvester's laws; (343, 218, 0) at k = 6, confirmed by a dense block LDLᵀ [T]. A duplicated row of C gives inertia (n_I + m, m, 1) and a zero Schur pivot [T] | `kkt`: CI k ≤ 3 for C4; local k = 6 |
| G6 | Nonsymmetric | 1D Galerkin convection–diffusion, rows (−ε/h − w/2, 2ε/h, −ε/h + w/2) with w > 0 towards x = 1; 3D on G1 with w = s(1, 1/2, 1/4) | 1D: u_i = a + b rⁱ with r = (1+Pe)/(1−Pe), signed Pe = wh/(2ε), checked against the exact integer solution for six Pe [T]. 3D: the convection matrix is skew on interior vertices, so ‖A−Aᵀ‖_F/‖A‖_F = 2t/√(1+t²); the research run's 0.92 to 1.74 is k = 4 with s from about 47 to 160 [T, read]. A converged 3D run is held to a forward error bound from √n/λ_min((A+Aᵀ)/2) [T] | `convection` |
| G7 | Singular | Neumann Laplacian of a path and of G1 (null space = constants); free elasticity (null space = the 6 rigid-body modes, exactly 6 on a face-connected mesh); an empty row and column; zeroed columns after LAPACK types 5–7, kept as stored 0.0 | K·1 = 0 and K·r = 0 within derived rounding bounds; a uniform extension is not in the null space [T]. Predicted C8 indices j, 0, n−1 and ⌊n/2⌋ confirmed by elimination without pivoting [T] | `singular`, `elasticity` |
| G8 | Accuracy traps | Wilkinson matrix; scaled integer Hilbert H′ = lcm(1..2n−1)·H, exact for n ≤ 20; power-of-two scaling SAS; the 2×2 matrices of section 3 | Wilkinson: growth exactly 2^(n−1) with LAPACK's first-max tie-break, and with x* = ones partial pivoting returns an error of exactly 1.0 for every n ≥ 55, with every pivot nonzero, so nothing warns [T]. Hilbert: exact ‖H′⁻¹‖∞ from the closed-form inverse, verified in i128 for n ≤ 18, and RCOND for n ≤ 20 [T]. The badly scaled 2×2 has an exact inverse, and its forward check fails when its ‖A⁻¹‖∞ is understated by 1 % [T]. SAS: Jacobi-PCG iterates are bitwise S⁻¹x up to the first restart [T] | `traps` |
| G10 | Saddle point (Stokes analogue) | 1D: m interior velocities with K = tridiag(−1, 2, −1), and pressures on the cells with the divergence B, (Bu)_c = u_c − u_(c−1); `enclosed` keeps all m + 1 pressures, `pinned` removes the last. Integer entries and answer | Bᵀ1 = 0 and B of full column rank, so the enclosed null space is exactly (0, 1) and its inertia (m, m, 1); pinned, B′ is unit lower bidiagonal and the inertia (m, m, 0), by Haynsworth's additivity [derived in the generator] | `quasidefinite` |
| G11 | Saddle point with convection (Oseen analogue) | G10 with the velocity block `K + γ tridiag(−1, 0, 1)`, nonsymmetric for γ ≠ 0, integer entries and answer; `oseen_pinned` and `oseen_enclosed` | The symmetric part of the velocity block is K, positive definite, so pinned is nonsingular and enclosed has the null space (0, 1) [derived in the generator] | `lu` |
| G9 | Ordering | Arrowhead, path, complete binary tree and band patterns, diagonally dominant, under a fixed scramble i ↦ (a·i + c) mod n | Zero fill with the hub last, (n−1)(n−2)/2 with the hub first; zero fill for trees eliminated leaves first; L equal to the band for a band in natural order; the scramble undone recovers zero fill [T] | `symbolic`, `harness` |

The minimum-degree fill measured during the research run (SuperLU MMD as a stand-in for
AMD) depends on whether the assembled 0.0 entries are kept. For G1 at k=16, nnz(L) is
426479 with the structural pattern and 366602 with the numeric pattern [D]. CAEKit's own
approximate minimum degree ordering of the structural pattern gives 404731 entries of L
below the diagonal, 408106 with the diagonal [T, `ordering`]; the research run did not
record whether its figure counts the diagonal.
`SparseAssembly` already stores every added position, including those that accumulate to
exactly 0.0; only the compressed copy that the conjugate gradient multiplies with skips
them, which does not change any product (see the rustdoc of `SparseAssembly`). See
decision 6.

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
| Irons patch test, distorted interior nodes (new: the existing elastic_solid test has 8 vertices and no interior node [V]) | Affine field; exact for P1 | Relative error ≤ a derived or measured round-off bound, plus C2 | On the regular G1, G3 and G4 meshes: implemented (`cube`, `elasticity`) [T]. Distorted interior nodes: to do |
| MacNeal–Harder patch tests, using their node positions on a consistently split tet mesh | Re-derived from the field (σ = 1333/400 membrane, 2000/400 solid) [D]; only interior node 1 is confirmed [S] | As above | Yes |
| Polynomial MMS (bit-reproducible) on G1/G3/G4 | Analytical | Observed order from ≥ 3 levels with r = 2: P1 gives 2 in L2 and 1 in H1. A ±0.1 band on the finest pair is supported by measurement (L2 orders 1.821/1.951 on Kuhn, 1.935/1.984 on 5-tet) [D]. Nodal max norm is excluded on 5-tet (orders 1.558, 1.899) [D]. On the Kuhn cube, quadratic and cubic displacements are exact at the vertices, so a nodal study needs degree 4 | G4 quartic nodal study implemented, orders 2.004 and 2.0007 (`elasticity`) [T, read], gated at \|order − 2\| ≤ 0.1; the L2 and H1 studies are to do |
| Trigonometric MMS | Analytical; the `std` `sin` value varies by platform [V] | Tolerance only, never bitwise | local |
| Lamé thick cylinder | Closed form (Timoshenko–Goodier [M]) | Compressible ν: order study. At ν = 0.4999 (MacNeal–Harder statement; FinEtools actually runs 0.499 [V]) tet4 locks: record the error as a known limitation | Yes |
| NAFEMS T4 | Own Richardson limit; report agreement with 18.3 (±0.05) and 18.25 (±0.005). FeenoX's "18.3" is a %.1f print, so it cannot separate the two [V] | Limit plus signed energy balance | Yes (heat_conduction) |
| NAFEMS LE1 (92.7 MPa), LE10 (−5.38 MPa; D at x = 2, y = 0 on the loaded top face; exterior clamped) [V] | Rounding band plus Richardson | Need a point-stress recovery output | Later |
| LE11, T1, T2, T3, FV32, Cook, twisted beam | Cited targets [V via FinEtools (MIT) / FeenoX (GPL, cite only)] | Order or rounding band | Need new inputs or elements (prescribed T, radiation, transient, eigen, 2D or quadratic elements) |

## 3. What Jacobi-PCG does today

Every row is a test that runs `harness::assess` with `JacobiPcg` at the default settings
(rtol 1e-10, atol 0, 20000 iterations) unless it says otherwise, and asserts the verdict,
the stop reason and the iteration count. No test accepts a wrong answer. CG's must-solve
set is SPD with a positive diagonal **and** known convergence within the iteration cap.

| Class / problem | Measured outcome | Suite verdict | Test file |
|---|---|---|---|
| G1 and G3, manufactured x*ᵢ = (7i mod 11) − 5, b = fl(Ax*) | Converged in 7, 32, 57 (G1) and 10, 27, 50 (G3) iterations at k = 4, 8, 16; 88, 75, 79 and 80, 70, 71 at k = 24, 32, 40 (local). Forward error at k = 16: 5.6e-9 against a bound of 3.6e-6 (G1) [T] | Verified answer, with C2, C12, the forward error bound and C11 | `cube` |
| G1 and G3 affine patch test | Interior error at most 1.7e-10 (G1) and 2.3e-10 (G3) for k ≤ 16, limited by rtol [T, read] | Verified answer | `cube` |
| G2 SPD | Converged in 8 (1D k = 8), 21 (1D k = 32), 55 (2D k = 16) and 37 (3D k = 8) iterations [T] | Verified answer with the forward error bound | `kronecker` |
| G2 shifted indefinite | NumericalBreakdown after 4, 13, 3, 1 and 9 iterations for (k, p) = (8,1), (16,1), (16,4), (16,7), (32,5) [T] | Refusal | `kronecker` |
| G4 manufactured | Converged in 28, 53 and 89 iterations at k = 4, 8, 12 [T] | Verified answer | `elasticity` |
| G5 KKT | NumericalBreakdown at iteration 0 with no threshold: the zero diagonal fails the Jacobi requirement [T] | Refusal | `kkt` |
| G7 Neumann, consistent b = Kx* (integer x*, 1ᵀb = 0 exactly) | Path: Converged in 3, 5, 4 and 15 iterations at k = 4, 6, 8, 16; Kuhn: 16 and 34 at k = 2, 4. The research run's "5 iterations, residual 0" holds only for its own construction [T] | Verified answer on the residual; the forward error is gated only orthogonal to the constants | `singular` |
| G7 Neumann, inconsistent b = Kx* + 1 | Path: NumericalBreakdown after 5 (k = 4) and 17 (k = 6) iterations; IterationLimit at k = 8 with diverging iterates. Kuhn k = 2: NumericalBreakdown after 2842 iterations by the stagnation test [T] | Refusal | `singular` |
| G7 free elasticity | Consistent b: Converged in 32 (k = 2) and 58 (k = 4) iterations. Net force: NumericalBreakdown after 65 and 44 iterations [T] | Verified answer on the residual; refusal | `elasticity` |
| G7 empty row, zeroed columns | NumericalBreakdown at iteration 0 with no threshold [T] | Refusal | `singular` |
| [[1,2],[2,1]] | Depends on b: (1, 2) gives NumericalBreakdown after 1 iteration; (−1, 1), an eigenvector of −1, after 0; (3, 3), an eigenvector of 3, converges in 1 iteration to the exact answer [T] | Refusal, or a verified answer | `traps` |
| diag(1,−1), −I, saddle [[2,1],[1,0]] | NumericalBreakdown at iteration 0 with no threshold, no history and no final residual [T] | Refusal | `traps` |
| Nonsymmetric [[2,1],[−1,2]], x* = (1,1); 1D convection–diffusion n = 50, Pe = 1/2 | IterationLimit after 20000 iterations, with the residual growing to 4844.8 and 1007.8 [T, read] | Refusal | `traps`, `convection` |
| G6 3D, k = 4 | Converged in 21 iterations at s = 1; IterationLimit at s = 10 and 100 [T]. The asymmetry at s = 1 is 0.022 [T, read]. CG can converge on a mildly nonsymmetric matrix, and the harness then verifies the answer from A, b and x | Verified answer; refusal | `convection` |
| Scaled integer Hilbert n = 6, 10, 12, x* = ones, b exact | Converged in 7, 8 and 11 iterations with forward errors 6.4e-4, 6.0e-4 and 1.6e-4 [T]. The research run's 3.8e-4, 3.7e-4 and 1.1e-4 were for binary64 Hilbert entries, a different matrix | Verified answer under C2 and the forward error bound with the exact ‖H′⁻¹‖∞; C1 and C5 are not applied to CG (decision 2) | `traps` |
| Badly scaled 2×2 SPD [[2⁴⁰, 1], [1, 2⁻³⁰]] | Converged in 2 iterations with forward error 0 [T]. The research run's 7.1e-4 was for an unrecorded matrix | Verified answer | `traps` |
| G9 patterns | Converged in 3 (arrowheads) to 31 (scrambled band) iterations [T] | Verified answer | `harness` |
| Ill-conditioned SPD collection matrices (cond > 1e5) and traps | Not measured; they need the collection ([Next steps](#next-steps)) | May refuse; Converged must pass C2/C12 | — |
| C11 across platforms | The golden SHA-256 of the problem, of the solution and of the whole run (solution and convergence record) of every must-solve run above is bitwise equal natively and under wasm32-wasip1 [T] | Equal | every file |

The CG iteration bound ⌈½√κ ln(2/ε)⌉ applies to the A-norm error, not to the residual, so it
is not a gate. The rows of LDLᵀ are in [3c](#3c-simplicial-ldl-factorization); those of LU turn on when it
lands. The criteria they need (C1, C3, C4, C5, C6, C8, C9 and C10) are implemented and tested on
hand-derived values in `criteria`, and the harness judges a direct solver with
`SolverKind::Direct` (`harness`).

## 3b. Ordering and symbolic analysis

The first stage of the direct solver, `approximate_minimum_degree` and
`SymbolicFactorization` of `caekit-numerics`, is checked by C7 and C11 in
`tests/ordering.rs`. The pattern comes from `SparseAssembly::pattern`, so it is the
structural pattern of decision 6. The reference is `symbolic::eliminate`, which the
`symbolic` tests check against a dense elimination and the derived fill of G9.

| Problem | Measured outcome | Test file |
|---|---|---|
| G9 arrowhead with the hub first, in the middle and last; path; complete binary tree; each plain and scrambled, n = 1, 7, 64, 200 | The ordering is a bijection; fill 0 and n − 1 entries of L; column counts, elimination tree and fill equal brute-force elimination in the same order [T] | `ordering` |
| G9 band, w = 2, 3, 10, scrambled | Equal to brute-force elimination in natural and in the computed order; the computed order fills no more than the scrambled natural one. The unscrambled band has no fill, which minimum degree need not reach [T] | `ordering` |
| G1 and G3 at k = 3, 4, 8; G2 2D k = 16 and 3D k = 6; G4 free stiffness k = 3; G5 KKT k = 3 | Equal to brute-force elimination in both orders; fewer entries of L than the natural order [T] | `ordering` |
| C11 golden values | Rows, edges, entries of L below the diagonal in natural order and with the ordering, and the SHA-256 of the ordering and column counts, equal natively and under wasm32-wasip1: G1 k = 8: 343, 1854, 16758, 10980; G1 k = 16: 3375, 21014, 759150, 404731; G3 k = 16: 3375, 18270, 734160, 211246; G2 3D k = 16: 4096, 11520, 986895, 285515 [T] | `ordering` |

The file takes 2.0 s natively and 6.9 s under WASI, debug (libtest's own times; Intel Xeon
2.10 GHz VM, 4 logical CPUs, rustc 1.97.0, Node.js from this environment), within the CI tier of
[section 2](#2-problem-classes-and-tiers). Its timings and those of larger matrices are in
[benchmarks.md](benchmarks.md#direct-solver).

## 3c. Simplicial LDL factorization

`SparseAssembly::solve_direct` of `caekit-numerics` factors `P A Pᵀ = L D Lᵀ` without
pivoting, in the approximate minimum degree order, refines the answer by the rule of C10,
estimates RCOND and accepts the answer only when its componentwise ratio (C3) is below
THRESH. Otherwise it refuses with `NumericalBreakdown`, a diagnostic and no field. The
harness runs it as `harness::Ldlt` in two orders: the approximate minimum degree order that
models will use, and the natural order, in which a zero pivot appears where elimination
without pivoting meets it, the index that `Problem::singular_pivot` predicts (C8). The tests
are in `tests/ldlt.rs`.

| Problem | Measured outcome | Suite verdict |
|---|---|---|
| G1 and G3 at k = 4, 8; G2 1D k = 8, 32, 2D k = 16, 3D k = 8; G4 k = 4; G9 arrowhead, path, binary tree and scrambled band at n = 7, 64, 200; scaled Hilbert n = 4, 6, 8, 10, 12; badly scaled 2×2; each in both orders | Converged; C1, C2, C3, C12, and C5 where RCOND is exact, by the harness; C10 on the backward errors of the refinement; C4 below THRESH wherever the reference product costs at most 2·10⁵ (Σ (cⱼ+1)² over the columns of L) [T]. Componentwise ratios from 0 to 0.29, with at most 2 refinement steps [T, read] | Verified answer |
| G1 and G3 at k = 16, G4 at k = 8, both orders, C4 on every factor | As above; 47 s in release (`--ignored`) [T, local] | Verified answer |
| G2 shifted, (k, p) = (8, 1), (16, 4), (32, 5) | Negative pivot at rows 4, 2 and 4 in both orders [T] | Refusal |
| G5 KKT k = 3, also with a duplicated constraint | The minimum degree order eliminates the multiplier row 64 first and meets its zero diagonal. The natural order reaches it after the 64 vertex rows, whose block is the singular Neumann Laplacian: the last vertex pivot is a positive rounding residue, and the multiplier pivot is about −8.19e14, an artifact of rounding rather than a property of the problem [T; value T, read] | Refusal |
| 2×2 indefinite, diagonal indefinite, −I, saddle | Negative pivot at rows 1, 1, 0 and 1 [T] | Refusal |
| G7 path Neumann k = 4, 8, consistent and inconsistent b | Pivot exactly 0 at row k − 1: the entries are integers [T] | Refusal |
| G7 Kuhn Neumann k = 4 | Every pivot positive, the last a rounding residue; RCOND estimate 2.1e-17 (minimum degree) and 7.0e-18 (natural) < 2⁻⁵³ [T; values T, read] | Refusal |
| Scaled Hilbert n = 10, 12, 14 on both sides of the condition threshold | n = 10: estimate above 100 · 2⁻⁵³, verified. n = 12, the boundary case: estimate in [2⁻⁵³, 1.01 · 2⁻⁵³), 1.111e-16 against 1.110e-16, verified. n = 14: every pivot positive, estimate below 2⁻⁵³ (9.0e-19), refused [T; values T, read] | Verified answer; refusal |
| Scaled Hilbert n = 14, 16, 18 | Refused by a nonpositive pivot or an RCOND estimate below 2⁻⁵³ [T] | Refusal |
| The threshold itself | `rcond = 2⁻⁵³` is accepted, the next smaller double and NaN are refused; `D [[1, c], [c, 1]] D` with `D = diag(2^s, 2^−s)`, s = 0 and 20, is accepted at c = 1 − 2⁻⁴⁸ (RCOND ≈ 2⁻⁴⁹, estimated within 1e-12 of the exact (1 − c)/(1 + c)) and refused by the estimate at c = 1 − 2⁻⁵³ (RCOND ≈ 2⁻⁵⁴) whatever the scaling [T, unit tests of `caekit-numerics`] | Verified answer; refusal |
| Agreement with the conjugate gradient, the 27 must-solve problems with a known ‖A⁻¹‖∞ | `‖x_ldlt − x_cg‖∞ ≤ ‖A⁻¹‖∞ (‖r_ldlt‖∞ + ‖r_cg‖∞)` with each residual widened by its rounding bound, an exact consequence of `A (x_cg − x_ldlt) = r_ldlt − r_cg`; it holds on all 27 [T] | Agree |
| Agreement with the conjugate gradient on the reference models, the 9 systems that they solve with it | The same bound, with ‖A⁻¹‖∞ bounded from above as below; it holds on all 9 ([below](#agreement-on-the-reference-models)) [T] | Agree |
| Nonsymmetric 2×2 [[2, 1], [−1, 2]] | The factorization reads the lower triangle, so it factors [[2, −1], [−1, 2]]; ω = 0.45 against the whole matrix refuses the answer [T; value T, read] | Refusal |
| Nonsymmetric 3×3 with a decoupled row of zero load, from the independent review | Before the fix, the zero row of \|A\|\|x\|+\|b\| pinned ω at 1 and made the acceptance unit about 1, so the answer to the lower triangle came back converged and the harness judged it wrong. Now the row counts as exact, and refinement against the whole matrix reaches the true answer; no run is judged wrong [T] | Verified answer or refusal |
| C8 in natural order: empty row and column (4 cases), zeroed columns First, Last and FromMiddle on G2 1D k = 8 and 3D k = 3, singular [[1, 1], [1, 1]] | Breakdown at the predicted pivot, checked by the harness [T] | Refusal at the right pivot |
| C11 | Golden run digests of G1 k = 8, G2 2D k = 16, G4 k = 4 and Hilbert n = 10 in the minimum degree order, bitwise equal natively and under wasm32-wasip1 [T] | Equal |

### Agreement on the reference models

`crates/caekit/tests/direct_agreement.rs` solves every reference model and records each
system that a stage hands to the conjugate gradient, through `capture` of `caekit-numerics`
(feature `system-capture`, enabled only for the tests of `caekit`; it never changes a result).
It then solves the same system with `SparseAssembly::solve_direct`. The check:

```text
difference = max |x_cg − x_direct|
bound      = upper_bound(‖A⁻¹‖∞) · (residual_bound(x_cg) + residual_bound(x_direct)) · (1 + 4ε)
require difference ≤ bound
```

It is the bound of the solver-level row above. Here no exact ‖A⁻¹‖∞ is known, so
`SparseMatrix::inverse_norm_inf_upper_bound` bounds it from above with refined LDLᵀ solves
X of the unit vectors: with R = I − A X, ‖A⁻¹‖∞ ≤ ‖X‖∞ / (1 − ‖R‖∞), the test requiring
‖R‖∞ < 1/2. The test also pins the list of systems and the SHA-256 of the direct answers,
bitwise equal natively and under WASI. Measured with
`cargo test -p caekit --test direct_agreement --locked -- --nocapture` [T, read]:

| Model / stage | Unknowns | ‖x‖∞ | ‖x_cg − x_direct‖∞ | Bound |
|---|---|---|---|---|
| axial_bar / elastic_equilibrium | 5 | 5.000e-5 | 1.355e-20 | 1.007e-17 |
| cooling_channel / unit_gradient_axial_momentum | 32 | 1.250e-2 | 1.214e-17 | 2.101e-14 |
| elastic_solid / solid_elastic_equilibrium | 12 | 1.000e-4 | 6.776e-20 | 5.846e-17 |
| heat_conduction / solid_heat_conduction | 1 | 5.000e1 | 0 | 1.332e-13 |
| laminar_channel / unit_gradient_axial_momentum | 32 | 1.250e-2 | 1.214e-17 | 2.101e-14 |
| multimaterial_heat_conduction / solid_heat_conduction | 4 | 1.000e0 | 1.110e-16 | 1.641e-14 |
| multimaterial_heat_conduction / solid_interface_equilibration | 1 | 3.553e-15 | 0 | 9.466e-30 |
| thermoelastic_solid / solid_heat_conduction | 4 | 0 | 0 | 9.881e-320 |
| thermoelastic_solid / solid_elastic_equilibrium | 8 | 7.800e-6 | 3.388e-21 | 5.646e-19 |

The largest difference is 0.7 % of its bound. The evidence is limited: the systems are small,
three are trivial (two of one unknown; the thermal stage of `thermoelastic_solid` has a zero
right-hand side), and the two momentum systems are the same system. The coupled energy stage
of `cooling_channel` is a partitioned Gauss-Seidel iteration, not a conjugate gradient, and is
not compared.

- **RCOND of the equilibrated matrix, acceptance on the original system.** Decision 4
  refuses a solve with RCOND < ε. Only the condition estimate uses the equilibrated matrix;
  the refinement, the backward error and the residual threshold use the original A and b,
  and the tests assert that the reported ω equals the harness's own, recomputed from them. The
  estimate (Hager 1984, Higham 1988) is taken for `S A S` with `S = diag(1/√aᵢᵢ)`, as LAPACK
  DPOSVX reports it after equilibration. Measured reason: the badly scaled 2×2 has the unscaled
  RCOND 1023/(2⁴⁰ + 1)² ≈ 8.5e-22, which would refuse it, but its equilibrated estimate is
  0.94, and the factorization solves it with ω = 0 and passes C5 with that exact RCOND [T; values
  T, read].
- **Independent review.** A review of the solver and the ordering, with 57,000 fuzzed cases
  (random sparse SPD, scaled SPD from 2⁻⁴⁰ to 2⁴⁰, indefinite, singular, nonsymmetric,
  NaN and infinite entries, random elimination orders), 3,000 dense SPD matrices up to
  κ = 1e16 and a mutation run, found no panic, no nondeterminism, no wrong ordering and no
  SPD refusal below an equilibrated κ₁ of 1e10. It found the decoupled-row defect above;
  an overflow of \|A\|\|x\|+\|b\| that made ω 0 (now ω is NaN and the solve is refused); a
  condition estimator that skipped the unit vector of Higham's first pass (now as LAPACK
  DLACN2: a 4×4 case estimated 5 times low before); and untested details (the refinement
  step limit, the degree cap of the ordering, the underflow guard), which now have tests
  that fail when they are changed. Its scripts are not committed.
- **The acceptance also applies C1 and C2.** Besides the componentwise ratio and the residual
  threshold, the solve requires the normwise ratios of DGET02 and Rigal–Gaches below THRESH,
  as the harness does, so a converged run cannot fail the harness's normwise gates.
- **The estimate is not a strict bound.** In exact arithmetic the estimate of the norm of the
  inverse is a lower bound. Computed from rounded factors it can fall on either side near
  2⁻⁵³: for the scaled Hilbert matrix n = 12 the reported RCOND is 1.1113e-16 [T, read], against
  1.1252e-16 from a dense computation of the independent review, which is not committed.
- **C8 depends on the order.** `singular_pivot` is the first zero pivot of elimination in the
  natural order, so C8 is checked in that order. In the minimum degree order the record still
  names the row of the system whose pivot failed, in the numbering of the system.
- **Time.** The CI tier of the file takes 1.0 s natively and 2.6 s under WASI, debug
  (libtest's own times; Intel Xeon 2.10 GHz VM, 4 logical CPUs, rustc 1.97.0, Node.js from
  this environment).

## 3d. Regularized quasidefinite LDL factorization

`SparseAssembly::solve_quasidefinite` solves a symmetric indefinite system whose unknowns the
caller declares positive or negative ([decided](ROADMAP.md#decisions-taken)). It equilibrates
`Â = S A S` with `S = diag(1/√maxⱼ|aᵢⱼ|)`, factors `Â + δ diag(±1)`, δ = 2⁻²⁶, without pivoting
in the minimum degree order, and refines against the original A, at most 10 steps. It accepts
the answer as the simplicial solve does, from the original A and b, then tests for singularity
by inverse iteration with the regularized matrix, and estimates RCOND of Â from solves that
are themselves refined against Â. The harness runs it as
`harness::QuasidefiniteLdlt` with the signs of each problem; the tests are in
`tests/quasidefinite.rs`.

| Problem | Measured outcome | Suite verdict |
|---|---|---|
| G10 pinned, m = 1, 2, 5, 20, 100 | Converged, C1 to C3 and C12 by the harness, forward error below 1e-9 against the integer answer, at most 3 refinement steps [T; steps T, read] | Verified answer |
| G5 KKT k = 2, 3, multipliers negative | Converged. Some constraint rows `x_v = 0` have a zero componentwise denominator at the exact answer; with DGERFS's ω they gave ω = 1 and the harness judged the converged run wrong, which led to the decision on the sparse backward error [T] | Verified answer |
| G10 enclosed, m = 1, 5, 20, 100, consistent b | The answer itself converges, to the pressure level the regularization picks; the stage is refused as singular [T] | Refusal |
| G10 enclosed with an inconsistent b | Refused by the componentwise backward error of the answer [T] | Refusal |
| G5 with a duplicated constraint | Refused as singular [T] | Refusal |
| Singular systems whose null vector `(1, 1, −1, −1)` on four unknowns is orthogonal to every vector of the condition estimate: 11 unknowns with four dependent constraints, and `diag(2) ⊕ (4I − z zᵀ)` declared positive, both with a consistent b; from the second independent review | Accepted as converged before the singularity test existed; now refused by its inverse iteration [T] | Refusal |
| `[[1, s], [s, 0]]`, signs (+, −) | s = 20δ: verified in 6 refinement steps, more than DGERFS's 5. s from 3δ to 15δ: refused, the refined solves of the condition estimate not reaching working precision in 10 steps [T at 20δ and 2δ; the scan read]. s = 2δ: refused [T] | Verified answer; refusal |
| A well-conditioned 7 × 7 saddle point from the review's fuzzer (‖Â⁻¹‖₁ ≈ 7.0e2) | Refused before the refinement also continued on a halved residual; now verified [T] | Verified answer |
| G5 declared positive throughout; G1 declared negative | Refused at the first pivot whose sign differs from the declared one, in a vertex row of G5 [T] | Refusal |
| G1 k = 8 declared positive | Verified answer, as by the simplicial solve [T] | Verified answer |
| C11 | Golden run digests of G10 pinned m = 20 and G5 k = 3, bitwise equal natively and under wasm32-wasip1 [T] | Equal |

- **The signs of D are not the inertia of A.** They are those of `Â + δ diag(±1)` by
  construction, and the record does not report them. C6, the inertia of A, applies to the
  general indefinite solve that follows after 0.1.0.
- **Singularity is not hidden.** The regularized matrix `K = Â + δ diag(±1)` is nonsingular
  even when Â is not, and the refinement of a consistent b can then converge to one of many
  solutions. The first version tested only the refined solves of the condition estimate, whose
  vectors are structured (constant, sign and unit vectors, Higham's alternating vector); the
  second independent review found singular systems whose null vector is orthogonal to all of
  them, and they were accepted. The stage now runs 8 steps of inverse iteration with K from a
  fixed vector, `frac((i + 1)² φ) − 1/2`, and refuses when the growth `‖K⁻¹w‖₂/‖w‖₂` exceeds
  `1/(2δ)`. By Weyl's inequality a singular Â gives K an eigenvalue of magnitude at most δ, so
  `‖K⁻¹‖₂ ≥ 1/δ`, while an Â whose eigenvalues are all at least 3δ in magnitude gives
  `‖K⁻¹‖₂ ≤ 1/(2δ)` and cannot be refused by the test. Inverse iteration converges to the
  smallest eigenvalue at the ratio of the two smallest per step, and the rounding of each solve
  adds a component along the null space that the next steps amplify, so it does not depend on
  the start vector being exactly not orthogonal to it; that the iteration has converged after 8
  steps is not proven, and is what the tests and the fuzzing measure.
- **The RCOND threshold is kept.** Decision 4 refuses RCOND < ε, and the stage still applies
  it. The singularity test and the refined solves of the estimate refuse every matrix that
  would fail it first (a refinement step contracts by about `δ ‖Â⁻¹‖`, so convergence implies
  `‖Â⁻¹‖` below about `1/δ ≈ 6.7e7`), so a mutation that removes the threshold passes the
  tests.
- **Limit.** For the same reason, a nonsingular Â with `‖Â⁻¹‖` beyond about 10⁶ is refused,
  not solved: the regularization is too large for it. The second independent review's
  fuzzer, rerun on the fixed solver with 36,000 generated saddle point systems (seeds 1, 7,
  11 to 14; integer entries and answers; rank checked exactly), solved every nonsingular
  system with correct signs and `‖Â⁻¹‖₁` below 10⁶ (5,980 systems), 201 of 217 between 10⁶
  and 10⁷, and none above, found no singular system accepted and no converged answer that
  the harness judges wrong. The fuzzer is not committed; the cases it found are, as tests.
  G10 pinned at m = 10000 converges in 3 steps ([benchmarks.md](benchmarks.md#direct-solver)).
- **Pressure level.** A Stokes system without a boundary that fixes the pressure is singular
  and refused. The physics kind fixes the level itself, by a pinned pressure or a mean-pressure
  constraint ([ROADMAP, laminar flow](ROADMAP.md#laminar-flow)).
- **Time.** The file takes 0.2 s natively and 0.6 s under WASI, debug (libtest's own times,
  same machine as above).

## 3e. Sparse LU factorization

`SparseAssembly::solve_lu` of `caekit-numerics` solves a square, possibly nonsymmetric
system ([decided](ROADMAP.md#decisions-taken)). It equilibrates `Â = R A C` with powers of
two, orders the columns by approximate minimum degree on the pattern of `AᵀA`, factors
`P Â Q = L U` left-looking (Gilbert and Peierls 1988) with threshold partial pivoting by
rows, τ = 2⁻³ with preference for the original diagonal and ties to the smallest row, and
refines against the original A by the DGERFS rule. It accepts the answer on the original A
and b (sparse backward error, residual threshold, C1, C2), then applies a singularity test
and RCOND ≥ ε. The harness runs it as `harness::Lu` in that order and in the natural order;
the tests are in `tests/lu.rs`.

| Problem | Measured outcome | Suite verdict |
|---|---|---|
| G1 and G3 k = 4, 8; G2 1D k = 8, 2D k = 16, 3D k = 8; G4 k = 4; G6 1D (cells 50, 200; w up to 1000) and 3D k = 4 (s = 1, 10, 100); G9 at n = 7, 64; scaled Hilbert n = 4 to 10; all six 2×2 of G8, the indefinite, saddle and nonsymmetric ones included; G5 KKT k = 2, 3; G10 pinned and G11 pinned (γ = 1, 5) at m = 5, 20, 100; Wilkinson n = 20; each in both orders | Converged; C1, C2, C3, C12 and C5 where RCOND is exact, by the harness; C4 in the LU form of DGET01 on `R A C` below THRESH wherever its reference product costs at most 4·10⁵ products; C10 on the refinement; ω equal to the harness's own [T] | Verified answer |
| G7 path Neumann k = 4, 8 | A column without a pivot, k − 1, in both orders [T] | Refusal |
| G7 Kuhn Neumann k = 4 | Every column pivoted, refused by the singularity test [T] | Refusal |
| G10 and G11 enclosed, m = 5, 20, 100, consistent and inconsistent b; G5 with a duplicated constraint | Refused, by a column without a pivot or by the singularity test [T] | Refusal |
| Scaled Hilbert n = 12, 14; Wilkinson n = 54, 55, 60 | Refused by the singularity test [T]. The simplicial LDLᵀ solves Hilbert n = 12, whose RCOND is 1.11e-16: the LU's test is more cautious there. Wilkinson's growth `2^(n−1)` makes β exceed the smallest singular value of the factors | Refusal |
| The 5 × 5 positive semidefinite block of the 2.3 review | Refused [T] | Refusal |
| C8 in natural order: the G7 empty rows, zeroed columns and singular 2×2 of section 3c | The first column without a pivot is the predicted index [T] | Refusal at the right column |
| The singularity test at its boundary: block-diagonal matrices of `[[1, 1], [1, 1 + j·2⁻⁵²]]`, whose smallest singular value σ and whose β are known in closed form, from σ = β/4 to 25β | β equals its derived value `γ₂ (2 + ε_max)`; σ ≤ β is refused and σ > 3β accepted; between β and 3β the verdict follows σ̂ ≤ 2β, and the cases σ ≈ 1.5β and 2.5β fall on either side. After the 8 steps, `σ̂/σ` is 1 to five digits when the two smallest singular values differ by 1.5 times or more (1.0000118 at exactly 1.5), and 1.0079, 1.0146 and 1.0215 for clusters 1 %, 2 % and 10 % apart [T; every ratio pinned to nine decimals in the test] | Verified answer; refusal |
| Agreement with the simplicial LDLᵀ on the symmetric positive definite must-solve problems with a known ‖A⁻¹‖∞ | Within the exact bound of section 3c on all of them [T] | Agree |
| C11 | Golden run digests of G6 3D k = 4 s = 10, G11 pinned m = 20 γ = 5 and G5 KKT k = 3, bitwise equal natively and under wasm32-wasip1 [T] | Equal |

- **The singularity test.** The computed factors are exact for `P Â Q + E` with `|E| ≤ γₘ
  |L||U|`, adapted from Higham 2002, theorem 9.3 (`γₙ`), with m the largest number of entries
  in a row of L, its unit diagonal included: entry (i, j) of `L U` is a sum of at most `min(i,
  j)` products, one per entry of row i of L that pairs with an entry of column j of U, so at
  most m terms, and the proof of the theorem (its lemma 8.4) holds for any order of the sums.
  Hence `‖E‖₂ ≤ β = γₘ √(‖|L||U|‖₁ ‖|L||U|‖∞)`, under the assumption of Higham's model that no
  product underflows. If A is singular, so is `R A C`, and Â differs from it only in entries
  below the normal range, by less than 2⁻¹⁰⁷⁴ each, so `σ_min(L U) ≤ β + √nnz(A) · 2⁻¹⁰⁷⁴`; the
  band 2β absorbs the second term unless β itself is near the underflow range. The estimate σ̂
  comes from 8 steps of inverse iteration with `(LU)⁻ᵀ(LU)⁻¹` from a fixed vector. With solves
  in exact arithmetic it is at least `σ_min(L U)`, so a matrix with `σ_min(Â) > 3β` is not
  refused (σ̂ > 2β), and a singular matrix is refused once the iteration has converged. Neither
  condition is proven for the computed iteration: its solves are rounded, by an amount that
  this derivation does not bound, and its convergence after 8 steps depends on the start
  vector, whose component along the smallest singular vector could be much smaller than in
  these cases. The boundary cases above measure both. The maintainer approved the band 2β on
  the condition that it is measured, not presented as proven.
- **Gates that decide nothing in the suite.** A factorization that completes on a singular
  matrix does so because rounding left a small pivot, so the matrix is numerically nonsingular,
  the refined answer is large and its backward error small: the sparse backward error and C1,
  C2 accept it, and the singularity test refuses it. A mutation that removes the backward
  error gate passes the tests. The gates are kept, as the acceptance on the original system
  that every direct solve applies, and the RCOND threshold of decision 4 likewise.
- **C8 for LU.** With the natural column order, a column without a pivot is the first column
  of A that is linearly dependent on the columns before it, in exact arithmetic when every
  operation is exact; it is reported in `pivot_breakdown_column`. For the G7 problems it is
  the predicted index. Where rounding leaves a small pivot instead, the singularity test
  refuses without an index.
- **Limits.** The fill depends on the values through the pivots; the approximate minimum
  degree order of `AᵀA` does not see them. The factorization takes 13.7 times as long as the
  simplicial LDLᵀ on the same symmetric positive definite matrix, G1 at k = 16
  ([benchmarks.md](benchmarks.md#direct-solver)), so the symmetric capabilities keep the
  LDLᵀ. τ = 2⁻³ allows a growth of up to 9 per step; large growth is refused, not solved, as
  Wilkinson's matrix shows. The singularity test refuses some nonsingular systems near
  `σ_min(Â) ≈ β`, such as the scaled Hilbert matrix n = 12. One dense row makes the pattern
  of `AᵀA` dense, so its ordering costs O(n²) memory and time; no dense-row detection exists
  yet. Where `|A||x| + |b|` or `‖Aᵢ‖∞‖x‖∞` overflows, the backward-error denominator is
  replaced by `f64::MAX`: ω is then an upper bound, larger than the exact one, so such a
  system can be refused although its answer is accurate. With scales near `2^±1000`, from
  rows or columns whose entries are near the ends of the range, an intermediate of the
  triangular solves can overflow although the answer is representable; the solve is then
  refused with a NaN backward error. In the 32 000 random matrices of the independent review
  of 3 December 2026 (four seeds of 8 000, n ≤ 60, with extreme values), this was the one
  refusal of a well-conditioned system left after its fixes; none of them accepted a wrong
  answer.
- **Time.** The file takes 1.6 s natively and 4.0 s under WASI, debug (libtest's own times,
  same machine as above).

## 4. Where it lives

| Item | Location | Constraint |
|---|---|---|
| Criteria C1–C12, the harness (`ConformanceSolver`, `JacobiPcg`, `assess`), the generators G1–G9 and the CI-tier tests | `crates/caekit-conformance` (`publish = false`), depending on caekit-mesh, caekit-numerics and caekit-types, an exception that [ARCHITECTURE.md](ARCHITECTURE.md#where-a-change-belongs) records. The harness keeps its own copy of the matrix and replays it into `SparseAssembly`, because `solve` consumes the assembly | Pure computation like the library crates, so its tests run under WASI |
| Mesh conformance (valid blocks pass, single faults fail with the JSON path of the field, no panic) | `tests/mesh_conformance.rs`, the first tests of caekit-mesh. They found that region errors did not name the field, which is fixed. The cell volumes of the valid blocks sum to 1 within a bound derived per mesh (at most 104ε for k ≤ 4; worst measured error 26ε) [T] | Uses `generate::mesh::unit_cube` |
| Collection matrices | `scripts/fetch-matrices.mjs`: pinned SHA-256 manifest, gitignored cache, loud failure on mismatch; read by `#[ignore]` local tests | run-wasi.mjs preopens only `examples/` and passes no environment [V], so these cannot run in WASI CI unless embedded |
| Golden hashes | Committed constants next to the test that checks them, each with the rule that it changes only with a stated reason | Bitwise equal natively and under WASI |
| Agreement on the reference models | `crates/caekit/tests/direct_agreement.rs`, a dev-dependency of `caekit` on this crate and on the feature `system-capture` of caekit-numerics, which records the systems the conjugate gradient solves ([3c](#agreement-on-the-reference-models)) | The feature is off by default and in every build without the tests of `caekit`, such as `cargo build -p caekit-cli` and the published packages. Cargo unifies features within one invocation, so a workspace build that includes those tests (`cargo test --workspace`) compiles it into every crate, inactive outside `capture`; it never changes a result |
| Matrix-level timings | `caekit-bench --direct` times every stage of the direct solver on generated matrices of this crate ([benchmarks.md](benchmarks.md#direct-solver)) | Speed is compared only after accuracy passes |
| Direct-solver stop reasons | `NumericalBreakdown`, with the optional record fields `pivot_breakdown_row`, `reciprocal_condition_estimate` and `componentwise_backward_error` ([model.md](model.md#numerical-stages)). `harness::Ldlt` passes the pivot row to `harness::Run` for C8 | Follows the ROADMAP decision on [stage verification records](ROADMAP.md#decisions-taken), which settled the open decision "Convergence of non-iterative stages" |

## 5. Decisions

Decided on 30 November 2026, each as the research run recommended.

1. **THRESH**: adopt LAPACK's 30 for C1, C3, C4 and C5, citing dtest.in. *Decided: yes.*
2. **CG gate**: C2 with rtol plus C12; C1/C5 only as a cond·η check. *Decided: yes.*
3. **Componentwise ω**: a gate for direct solvers, report-only for iterative ones. *Decided: yes*, with row nnz + 1 in the guard documented as a CAEKit adaptation. On 2 December 2026 the maintainer replaced it by the sparse backward error of Arioli, Demmel and Duff (1989), ω = max(ω₁, ω₂), for the reason that row C3 gives; the golden run digests of the simplicial LDLᵀ moved once with the record field `backward_error_omega2`, and with that field removed they are reproduced bitwise.
4. **Near-singular result (RCOND < ε)**: refuse, or return x with a flag as DGESVX does? *Decided: refuse with no field*, which matches AGENTS.md "never return a field from an unconverged stage". RCOND is that of the equilibrated matrix ([3c](#3c-simplicial-ldl-factorization)).
5. **Determinism oracle**: SHA-256 golden hashes, bitwise native = WASI, for polynomial and generated problems only. Trigonometric MMS uses a tolerance. *Decided: yes.*
6. **Symbolic pattern**: structural element graph or numeric nonzeros? *Decided: structural*. It keeps the pattern independent of values and of cancellation, and suits the scaling test. The research run assumed this needed a change to assembly storage; it does not, because `SparseAssembly` already keeps every added position.
7. **Collection matrices**: the CI list in §2b (about 21 matrices). Download at test time only as a pinned cache fill; mirror the CI set as a release asset with CC-BY attribution and a NOTICE; never inside a published crate. *Decided: yes*, once `sparse.tamu.edu` is allowed so the manifest can be computed.
8. **NAFEMS**: cite test numbers and target values, re-derive geometry, generate our own meshes, copy nothing (NAFEMS reuse terms unknown; FeenoX is GPL). Start with T4 and the patch/Lamé cases; LE1 and LE10 after stress recovery exists. Ask legal about quoting targets. *Decided: this order.*
9. **Collection results vs roadmap**: the roadmap's CG-agreement criterion covers only CAEKit reference models, and step 5 is decided by script-generated benchmark models. Keep collection matrices informative unless ROADMAP.md is changed. *Decided: no roadmap change now.*
10. **CI sizes**: fix them only after measuring CAEKit's own AMD fill and WASI time. Start with G1 k ≤ 16 and the §2b CI list. *Decided: measure first.* The AMD fill and the WASI time of the ordering at k ≤ 16 are measured ([3b](#3b-ordering-and-symbolic-analysis)). The factorization keeps the CI tier at k ≤ 8 and moves k = 16 to the local tier, because its natural-order run and C4 at k = 16 take minutes in debug ([3c](#3c-simplicial-ldl-factorization)).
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

1. Collection matrices follow once `sparse.tamu.edu` is reachable, so that the SHA-256
   manifest can be computed (decision 7).
2. The direct solver is developed against the suite, in the order of
   [priority 1](ROADMAP.md#1-numerical-core-maturation). The ordering and the symbolic
   analysis pass C7 ([3b](#3b-ordering-and-symbolic-analysis)), and simplicial LDLᵀ passes C1
   to C5, C8, C10 and C11 ([3c](#3c-simplicial-ldl-factorization)), and the regularized
   quasidefinite LDLᵀ passes C1 to C3 and C11 on saddle point systems
   ([3d](#3d-regularized-quasidefinite-ldl-factorization)), and the sparse LU passes C1 to C4,
   C8, C10 and C11 ([3e](#3e-sparse-lu-factorization)). The supernodal stage waits for the
   benchmarks. C6 runs on the factors of the general indefinite solve with pivoting after 0.1.0.
3. The FE benchmarks of [section 2c](#2c-fe-discretization-benchmarks) beyond the patch
   tests and the G4 nodal order study, and the remaining **[D]** figures (the research
   run's minimum-degree fill and timings), are re-measured when the suite first needs them.
