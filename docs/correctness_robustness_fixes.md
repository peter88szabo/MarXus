# Correctness and robustness fixes

## 1. Scope

This report summarizes the code changes made in response to Section 2 of the
[full inspection report](../INSPECTION_REPORT.md), followed by an independent
review of the edited numerical paths.

The work distinguishes **numerical correctness and robustness** from
**scientific validation**. The test suite was run after the changes, but no new
MESS or MESMER simulations were performed and the scientific validation claims
in the original inspection were not re-derived.

## 2. Problems found and fixes applied

### 2.1 Integration and linear solvers

| Problem | Fix |
|---|---|
| Rosenbrock error norms could hide NaN through `f64::max`, allowing a failed step to be accepted. Infinite tolerances and non-finite states or step sizes were not consistently rejected. | Added finite-value checks for states, right-hand sides, stages, trial steps, tolerances, error norms, and step sizes. Error norms are scaled, and invalid values return errors instead of being committed. |
| Naive vector norms could overflow or underflow. A tiny RHS could appear converged at `x = 0`, while a huge RHS could overflow before iteration. | Added shared scaling-safe norms in `src/numeric/norm.rs`. RHS vectors are normalized by their largest magnitude before iteration and the solution scale is restored afterward. Non-finite restored solutions remain errors; they are not clamped. |
| Banded solvers could silently discard mismatched bands, index short bands out of bounds, or write outside the dense fallback matrix. Zero-RHS early returns could bypass validation. | Added a shared band validator requiring equal band counts, exactly `n-d` entries per band, compatible RHS dimensions, and finite diagonal/RHS/band entries. It runs before zero-RHS returns in BiCGSTAB, Gauss–Seidel, Cholesky, and the dense fallback. |
| Cholesky and iterative solvers could return non-finite factors, iterates, or solutions. Dense inversion could unwrap a failed NaN pivot comparison. | Added finite checks on factors, forward/back substitutions, iterates, residuals, and final solutions. Dense inversion now uses `total_cmp` pivot selection and validates inputs and outputs. |
| Inverse iteration used scale-sensitive naive norms and unchecked Rayleigh quotients. | Start vectors are normalized before deflation, stable norms are used, and non-finite projections, eigenvalues, iterates, and convergence measures are rejected. Eigenvector normalization accepts either overall sign but rejects zero or non-finite totals. |

### 2.2 Sources, time grids, fragments, and deck input

| Problem | Fix |
|---|---|
| Infinite or badly scaled source totals could normalize finite inputs to zero or NaN. Thermal constructors did not consistently require positive, finite grain widths and `kT`. | Source normalization now scales before summation. Thermal constructors validate grid/temperature parameters, log weights, and final normalization. Thermal entrance source construction calls basic `network.validate()`; it does not require an exit, so closed networks remain valid. |
| Logarithmic time grids could omit the exact requested endpoint or allocate effectively unbounded output. | Added `checked_log_spaced_times`, with exact `t_max`, finite strictly increasing outputs, and a 1,000,000-point budget. Integration entry points reject invalid grids. |
| Fragment partitioning could round a cell above the available energy, map invalid masses to grain zero, overflow grid-index arithmetic, or silently zero-pad short partner densities. | Prior cells use `floor`, normalization is scaled and fallible, grid placement uses checked `i128` arithmetic, and partner densities, cell widths, convolution results, and modified-prior reference temperatures are validated. |
| Duplicate bimolecular names could overwrite earlier definitions; duplicate `Dummy` entries were also accepted. | Regular and `Dummy` bimolecular names are checked before parsing or insertion, and duplicates return a deck error. |
| Grain offsets used unchecked `isize` addition/subtraction, which could panic in debug builds or wrap in release builds. | Grain arithmetic now uses `i128`; alignment converts to `usize` only after a checked range test. Basic network validation rejects non-finite absolute grain energies. |

### 2.3 Eckart tunneling, collision kernels, and operator assembly

| Problem | Fix |
|---|---|
| Short Eckart/Simpson grids could panic or index outside the slice. Huge or non-finite grids could allocate without bound or undergo unsafe float-to-integer conversion. | `eckart` now returns `Result`, handles small grids explicitly, validates grid parameters, and caps integration at 10,000,000 intervals. All in-repository call sites were updated. |
| Density ratios and activating sums could overflow. Incident contributions could produce outgoing probability above one and a negative elastic probability. | Exponential-down normalization uses log-domain constants and log-sum-exp accumulation. Stepladder probabilities use stable logistic forms. Completed kernels are checked for finite probabilities and normalized rows; invalid rows are rejected rather than clamped or renormalized. |
| Infinite or huge cutoffs could overflow band arithmetic and allocation sizes. Non-finite operator weights or rates could propagate. Zero-rate channels could create spurious equilibrium-cycle edges. | Bands are capped before arithmetic and storage is budgeted before allocation. Operator entries, Boltzmann weights, and stabilization rates are checked for finite values. Zero-rate channels no longer create equilibrium-weight cycle edges. |

### 2.4 Eigensystems and chemically significant eigenvalues (CSE)

| Problem | Fix |
|---|---|
| Symmetrization indexed rows and transformation weights before validating their dimensions, so a malformed public operator could panic. CSE and time integration shared this risk. | `symmetrize` is now fallible. It validates dimensions, finite values, column bounds, and strictly increasing unique columns before indexing or scaling. Every caller propagates the error. Steady-state validation also occurs for a zero source. |
| Eigenvalue sorting and division could unwrap NaN comparisons or divide by null/near-null modes. Returned eigenpairs were not consistently checked. | Full decompositions validate matrix dimensions, finite and ascending eigenpairs, and vector dimensions. Exact zero modes use the analytical factor `t`; unresolved near-null nonzero modes return an error. |
| CSE partitioning could grow combinatorially without a CPU/stack budget. Projection and eigenvalue counting could index invalid spectra or silently truncate on NaN. | Partition depth and visit counts are bounded. Projection and eigenvalue counting are fallible and validate dimensions, finiteness, ordering, thresholds, and denominators. |
| Closed networks were sometimes confused with networks for which thermal/CSE decay rates are defined. | Operator assembly, conservation tests, time integration, and closed-network eigenvector populations remain valid without exits. Thermal/CSE decay calculations separately require a positive-rate path to an exit from every component. |
| Positive-rate policy checks were mixed with numerical denominator checks, causing an existing invalid-regime reporting fixture to fail as though it were a NaN robustness error. | CSE loss/net/yield denominators now require finite, nonzero values. Negative physical loss rates produce an explicit invalid-regime warning. Positive eigenvalues, partition functions, capture rates, and association fluxes retain their physically required checks. |

### 2.5 Command-line output and high-pressure TST

| Problem | Fix |
|---|---|
| Per-condition failures were printed but the deck executable could still exit with status 0, leaving automation with partial or empty output. | Collected failures now produce a final process error. Partial-output markers are written to the report, standard output, main CSV, and tables CSV. Thermal-fate and CSE reporting errors are propagated or explicitly marked. |
| Prepared laser, Gaussian, tabulated, or mixed sources could be reported as thermal-reactant capture rates and `k_inf Phi_X` coefficients. | Prepared-source output retains yields and clearly labeled effective `k_ca`/`k_tot`, while omitting or suppressing thermal capture/return/net tables and explicit thermal bimolecular CSV blocks. |
| High-pressure TST accepted inconsistent `reactant_b` and molecularity combinations and could place volume/time units in fields named `_s_inv`. | Added unit-specific unimolecular and bimolecular result types. Invalid species/molecularity combinations are rejected before thermochemistry mutates any species. |

## 3. Behavior deliberately preserved

- Closed networks remain valid for operator assembly, conservation tests, time integration, and stationary-state analysis.
- Exit reachability is required only for thermal/CSE decay-rate calculations.
- Invalid stepladder rows are rejected, not clamped or silently renormalized.
- Tiny negative prompt rates caused by roundoff are not subjected to a new blanket nonnegative-rate rule.
- A pure `Distribution ThermalEntrance` preparation remains conservatively treated as a prepared source unless thermal equivalence is established.
- Non-finite restored linear solutions are errors; they are never clipped to a finite value to make a test pass.

## 4. Verification

All builds and tests were limited to **4 CPU cores and 8 GiB RAM** using a
`systemd-run` user scope with `MemoryMax=8G` and `CPUQuota=400%`, `taskset -c 0-3`,
four Cargo jobs, one OpenBLAS/OMP thread, and four Rayon threads.

The final command was:

```bash
cargo test --release --all-targets -j 4 -- --test-threads=4
```

under those constraints. It completed with exit status 0:

| Target | Result |
|---|---:|
| Library tests | 426 passed, 0 failed |
| `src/main.rs` tests | 76 passed, 0 failed |
| `chemical_activation_from_deck` example | 2 passed, 0 failed |
| Other example targets | Built and ran successfully; 0 tests each |
| **Total** | **504 passed, 0 failed** |

The library suite finished in 329.41 s. Focused regressions cover NaN and
infinity injection, tiny and huge RHS values, zero RHS, malformed bands,
short and huge Eckart grids, invalid collision rows and cutoffs, null modes,
closed versus exit-less thermal networks, duplicate deck names, invalid
fragment inputs, and extreme grain offsets.

The previously failing CSE reporting test also passed separately in release
mode, including its explicit negative-loss-warning assertion.

`git diff --check` passes. Repository-wide `cargo fmt --all -- --check` remains
non-clean because of extensive pre-existing formatting differences; unrelated
files were not reformatted as part of this fix.

## 5. Remaining work not claimed as fixed

- Reservoir construction close to or above the lowest reaction threshold needs
  a scientific policy decision and model-matched validation.
- Whether every negative CSE rate/yield should be rejected remains a scientific
  policy question. The current change guarantees numerical denominator checks
  and explicit invalid-regime warnings.
- Broader parser allocation limits, malformed-block/frequency-unit redesign,
  general public-API panic elimination, atomic CSV writes, and path containment
  remain open.
- Dense CSE eigensolves and ILT convolution retain their existing time/memory
  scaling limitations.
- The scientific validation issues documented in the original inspection report
  were not revalidated by this robustness fix.

## 6. Main files changed

- New shared numerical helpers: `src/numeric/norm.rs`.
- Numerical solvers and eigensystems: `src/numeric/` and
  `src/masterequation/chemical_activation_eigen.rs`.
- CSE and reporting: `src/masterequation/chemically_significant_eigenvalues.rs`,
  `src/masterequation/report_sections.rs`, and
  `examples/chemical_activation_from_deck.rs`.
- Sources, kernels, networks, fragments, and time integration:
  `src/masterequation/`.
- Eckart tunneling and high-pressure limits: `src/tunneling/tunneling.rs` and
  `src/masterequation/high_pressure_limit.rs`.

The complete problem assessment, including scientific and reference-comparison
findings that are outside this fix's scope, remains in
[`INSPECTION_REPORT.md`](../INSPECTION_REPORT.md).
