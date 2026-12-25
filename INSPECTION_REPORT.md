# MarXus code and scientific inspection

## Inspection metadata

| Item | Detail |
|---|---|
| Repository | `/home/peter/DevCode/MarXus` |
| Inspected revision | `d268e44237cb` (`d268e44 init flux`) |
| Mode | Inspection and review; no MarXus source code was changed |
| External references | Local MESS source under `/home/peter/Dropbox/Research_Leuven/MESS_kinetics` and MESMER source under `/home/peter/Programs/Mesmer7.1-source` |
| Resource envelope | At most 4 CPU cores and 8 GiB RAM for builds, tests, and runs |
| Report location | `INSPECTION_REPORT.md`, next to `README.md` |

## Executive assessment

MarXus is a **substantial and ambitious research code**, not a small prototype. It combines thermochemistry, state counting, RRKM, tunneling, capture models, several master-equation solvers, prepared/non-thermal experiments, MESS-deck input, diagnostics, and external comparisons.

| Aspect | Assessment |
|---|---|
| **Features** | Strong and unusually broad for a research implementation |
| **Numerical engineering** | Many good practices, but several important fail-open edge cases |
| **Scientific novelty** | Mainly implementation and integration; most individual methods are published |
| **Potential impact** | Potentially high as a research and cross-checking platform |
| **User friendliness** | Powerful library/CLI, but confusing entry points, documentation, and output contracts |
| **Validation** | Useful stored evidence, but several headline claims are contradicted by the stored CSVs |
| **Publication readiness** | **Not yet**: correct the claims, fail closed on invalid numerics, and add independent physical convergence studies |

The most valuable near-term work is **not more internal solver identities**. It is independent physical validation, explicit invalid-regime detection, reproducible validation, and numerical fail-closed behavior.

## 1. What is already strong

Worth preserving:

- RRHO/quasi-RRHO thermochemistry and equilibrium constants.
- Fine-cell state counting and RRKM.
- Exact **one-dimensional separable Eckart** transmission and MESS-compatible Eckart treatment.
- ILT and phase-space/capture models.
- Four master-equation routes:
  - final steady state;
  - absorbing-barrier/intermediate steady state;
  - chemically significant eigenvalues;
  - direct time integration.
- Prepared sources, bath histories, fragment wells, lumped reactant states, and photoionization-related functionality.
- MESS-deck input, human-readable reports, CSV output, condition parallelism, and stored MESS/MESMER comparisons.
- Good numerical tests for detailed balance, column losses, reservoir behavior, closed-fragment conservation, and cross-method consistency.
- Log-sum-exp source construction, iterative refinement against the original equation, residual/mass-balance checks, and independent exponential-down back-substitution tests.
- LAPACK dimension/workspace/`info` checks. The only three `unsafe` blocks found are localized in `src/numeric/lapack_interface.rs`.

The completed constrained test run was:

```text
390 passed; 0 failed; 0 ignored
finished in 274.78 s
```

This was `cargo test --release --lib`, limited with `taskset` to four CPUs, `CPUQuota=400%`, `MemoryMax=8G`, four build/test threads, and single-threaded BLAS/OpenMP. Passing tests do not cover all the extreme cases below.

## 2. Highest-priority correctness and robustness findings

These are primarily **static code findings**; not every extreme case was dynamically reproduced.

### 2.1 Rosenbrock integration can accept NaN as converged

In `src/numeric/integrators/rosenbrock.rs:253-284`:

```rust
let error = (error_sum / n as f64).sqrt().max(1.0e-10);
```

If `error_sum` is NaN, Rust's `f64::max` can select the non-NaN operand, producing `1e-10`. The step can then be accepted and NaN values committed into the new state. Infinite absolute tolerance also passes the check around lines 325-326.

**Impact:** a failed integration can appear successful and contaminate subsequent results.

**Recommendation:** reject non-finite states, error norms, tolerances, and step sizes before acceptance. Add NaN-injection and `atol = INFINITY` tests.

### 2.2 The deck executable can exit successfully when conditions fail

Per-condition errors are collected and printed rather than propagated in the steady-state, CSE, thermal, and time-integration paths. The executable eventually returns `Ok(())`; see, for example:

- `examples/chemical_activation_from_deck.rs:734-741`
- `examples/chemical_activation_from_deck.rs:1326-1390`

**Impact:** every condition could fail while automation still sees exit status 0 and partial or empty output.

**Recommendation:** return a nonzero status if any requested condition fails, clearly mark partial output, and provide an explicit `--allow-partial` option if desired.

### 2.3 Prepared non-thermal sources can be reported as thermal rate coefficients

With a `Preparation` block, the steady-state calculation replaces the thermal entrance with a fixed prepared distribution at `examples/chemical_activation_from_deck.rs:714-718`. Nevertheless, the thermal reactant and `k_inf` are still passed into the reporting path around lines 766-815.

Consequently, outputs such as

\[
k(R\rightarrow X)=k_\infty\Phi_X
\]

can be emitted for laser, Gaussian, tabulated, or mixed prepared sources.

**Impact:** prepared-distribution yields can be mislabeled as bimolecular thermal-reactant rate coefficients and “capture” rates.

**Recommendation:** separate:

- yields per unit prepared distribution;
- thermal-reactant rate coefficients;
- capture/return quantities with a well-defined thermal meaning.

Suppress or explicitly relabel the latter when the source is non-thermal.

### 2.4 Collision kernels and cutoffs lack stochastic and allocation safeguards

Relevant locations:

- `src/masterequation/collision_kernels.rs:109-135,195-205`
- `src/masterequation/chemical_activation_operator.rs:163-168,468-480`

Issues include:

- Direct density ratios can overflow; extreme values can produce infinite ratios and NaN probabilities.
- Incident contributions can make total outgoing probability greater than one, giving negative elastic probability.
- Infinite or huge exponential-down cutoffs reach band-size arithmetic and allocation sizes.
- Band arithmetic and allocations are not consistently checked.

**Recommendation:** require finite, nonnegative densities; verify normalized transition probabilities and `0 <= p <= 1`; cap bands to `n-1` before arithmetic; use checked addition/multiplication and explicit work/memory budgets.

### 2.5 Short Eckart integrations can panic; huge ones can allocate without bound

- `src/masterequation/high_pressure_limit.rs:221-244` checks positivity but not practical grid size.
- `src/tunneling/tunneling.rs:74-81` allocates using `(emax/de) as usize`.
- `simpson_integrate` at lines 84-107 can underflow indices or access outside the slice for very small grids.

**Recommendation:** handle small grids explicitly, reject NaN/infinity and unsafe float-to-integer conversions, and impose an allocation budget. Test `emax/de` around `0.5, 1, 2, 3`, plus NaN and infinity.

### 2.6 Source normalization and norms can produce false success

In `src/masterequation/chemical_activation_steady_state.rs:55-86,110-113`:

- An infinite total source passes `total > 0`.
- Finite entries can then normalize to zero.
- A zero population with zero residual can be returned as a successful solution.

Naive norms in `chemical_activation_steady_state.rs:281-283` and `src/numeric/krylov.rs` can overflow or underflow. A tiny RHS can consequently appear converged at `x = 0`.

**Recommendation:** use max-scaled sums and norms, finite projected-mass checks, and explicit nonzero-source/solution validation.

### 2.7 Degenerate eigensystems and CSE partitioning need guards

- `src/masterequation/chemical_activation_eigen.rs:355-373` divides by eigenvalues without consistently handling the required zero-eigenvalue limit; eigenvalue sorting can unwrap a failed `partial_cmp` on NaN.
- CSE divides by unchecked eigenvalues in `chemically_significant_eigenvalues.rs:457-475,564-605`.
- CSE well partitioning at lines 128-177 recursively enumerates partitions with combinatorial growth and no CPU/stack budget.
- Closed networks are assemble-able even though some solver assumptions require an exit from every connected component.

**Recommendation:** handle null modes explicitly, reject invalid spectra, check graph reachability, and bound or replace exhaustive partition enumeration.

### 2.8 High-pressure TST accepts inconsistent molecularity and misleading units

`src/masterequation/high_pressure_limit.rs:48-60,184-209` independently accepts `reactant_b` and `molecularity`.

Examples:

- Bimolecular with no B omits B's free energy but still applies the volume factor.
- Unimolecular with B present creates the reverse inconsistency.
- A bimolecular factor with volume/time units is placed in fields named `_s_inv`.

**Recommendation:** validate molecularity and species together and use unit-specific result types.

### 2.9 Additional robustness and usability issues

- `log_spaced_times` can omit the requested exact `t_max` and permits effectively unbounded grids.
- Fragment partitioning has rounding and normalization edge cases that can place mass above the intended energy bound or map invalid totals to grain zero/NaN.
- Duplicate bimolecular names can be silently overwritten; some malformed blocks and frequency-unit tags are not rejected cleanly.
- Several public library APIs can panic instead of returning structured errors.
- Dense CSE eigensolves scale as \(O(n^3)\) time and \(O(n^2)\) memory; condition parallelism multiplies memory use.
- ILT convolution is explicitly \(O(n^2)\), and some tests use `n = 20000`.
- Duplicate `#[test]` attributes occur at `chemical_activation_eigen.rs:503` and `:521`, making coverage counting ambiguous.

## 3. Validation claims that should be corrected

These findings come directly from the stored CSVs, logs, and scripts.

| Current claim | What the stored evidence shows |
|---|---|
| **MarXus reproduces MESMER partition functions within 0.001% or exactly** | The 0.001% figures in `exact_reference.csv` are primarily **MESMER qtot versus closed forms**. MarXus rows include q(Int1), 298 K: **−0.1487805%**; q(TS1), 298 K: **−0.3413615%**; q(TS1), 250 K: **−0.3795952%**. |
| **Double-double rates span −2.1% to +1.4% relative to MESMER double-double** | Resolved QA double-double deviations are **−2.14645% to −0.201336%**. Int1 loss is **−29.3615%** and unresolved. The **+1.42235%** value comes from the example **double-precision** run, whose Int1 loss is **−68.8187%**. |
| **“Seven printed digits” agreement** | `compare_with_mess.py:260-265` uses **`%.6g`**, i.e. six-significant-digit formatting. Zero rounded deviations do not establish seven-digit or full-precision agreement. |
| **Summary maxima demonstrate method consistency** | `method_comparison.py:451-458` excludes every identity row below the precision floor, not only identities directly involving \(\lambda_1\). Examples removed from summary maxima include pulse conservation **0.000703**, CSE loss balance **2.265074**, and \(\lambda_1=k_{\rm uni}\) deviation **1.739×10¹⁰**. The rows remain in the CSV, so this is selective summary reporting rather than concealed data. |
| **References are MESMER 7.1** | Stored logs identify **MESMER 6.0, 6.1, and 7.1** in different comparisons. |
| **Every electronic-level rate change is equal in MESS and MarXus** | Stored net-rate changes include **+8.97155% versus +9.47324%**, a **0.50169-percentage-point** difference. Other rows have undefined changes and direct deviations of roughly **3.88–5.59%**. |

Additional provenance limitations:

- Stored MarXus outputs do not embed the inspected `/home/peter/DevCode/MarXus` path or a current source revision.
- Some timing information is inferred from file mtimes rather than measured runtimes.
- One validation README explicitly describes results from an uncommitted working tree.
- `Cargo.lock` is ignored despite the repository containing executables, and there is no visible pinned Rust toolchain or CI configuration.

The best ZZ-allyl agreement is also **model-matched**, not default predictive validation: the deck was changed to `TSTLevel E`; the unmodified default EJ capture is documented as **10.6% low**. Default exact Eckart product shares are **12–18% above MESS**, while the MESS tunneling model is **0.34–0.55% below**. This is disclosed, but the distinction must remain prominent.

## 4. Scientific assessment of the methods and papers

I directly extracted and inspected the key papers by Georgievskii et al. 2013, Miller & Klippenstein 2006, González-García & Olzmann 2010, Miller 1979, Davies/Green/Pilling 1986, and Georgievskii & Klippenstein 2005, plus initial sections of several related papers. I did **not** read all 252 bundled paper files cover to cover.

### 4.1 The combined CSE spectral identity is plausible

Georgievskii et al. 2013:

- eq. 21 sums **relaxational eigenstates** for the relevant bimolecular-to-bimolecular contribution;
- eqs. 27, 28, and 30 use **chemical eigenstates**.

Therefore, the README's combined direct-plus-well-mediated spectral identity should **not** be rejected merely because CSE normally assumes time-scale separation.

However, Miller & Klippenstein 2006 correctly emphasizes that chemical/relaxational separation is essential for a useful phenomenological description. MarXus should detect and report when that separation fails rather than always emitting apparently valid rate tables.

### 4.2 The reservoir “unbiased \(k_{\rm uni}\)” claim is too strong

`docs/methods/steady_state_olzmann.md:106` argues that preserving the complete thermal population means \(k_{\rm uni}\) is not biased.

Preserving total Boltzmann weight is necessary but not sufficient. Lumping also changes:

- the collision operator \(J\);
- its eigenvectors;
- its eigenvalues;
- relaxation and reaction fluxes.

Cross-method identities that reuse the same modified \(J\) demonstrate algebraic consistency, not independent validation of the physical lumping approximation.

**Needed evidence:** grain-width, grid-top, cutoff, and reservoir-size convergence; comparison against an unlumped or independent nonnegative-kernel reference, especially for \(\lambda_2\), CSE rates, and low-temperature branching.

### 4.3 Grain Boltzmann weights need closer scrutiny

`src/masterequation/energy_graining.rs` cell-averages \(\rho\), while `chemical_activation_operator.rs:444-455` uses approximately

\[
\rho_g e^{-E_g/kT}
\]

at an assigned grain center rather than summed fine-cell Boltzmann weights.

A more consistent weight would be based on

\[
W_g(T)=\sum_{i\in g}\rho_i e^{-E_i/kT},
\]

with the appropriate cell-width convention. Even-sized grains also introduce a half-cell convention; the acetyl validation README independently discusses a related classical-rotor effect.

Any change must be made consistently in the kernel and operator so detailed balance is preserved.

### 4.4 CSE needs invalid-regime gating, not only warnings

The documentation describes a **7.2–13.9% detailed-balance departure** as “not an error” and permits negative entries in some circumstances. Stored ZZ-allyl output records direct escape of **−1.25…−0.61%** of eventual net reaction.

Also, return rate is assigned as

```text
capture − all_other_rates
```

around `chemically_significant_eigenvalues.rs:551-577`. Capture balance is therefore enforced by construction rather than independently tested.

**Recommendation:**

- mark invalid mechanisms/rates explicitly instead of presenting them as usable results;
- reject negative rates/yields and invalid denominators;
- calculate spectral return independently and compare it with the capture residual;
- estimate conditioning/forward error for \(M^{-1}\) and the absorbing chain;
- require direct time-dependent agreement for observables of interest.

### 4.5 Consecutive activation is narrower than the README implies

`src/masterequation/consecutive_activation.rs`:

- selects one user-selected well;
- propagates a normalized source **shape**, not the first step's absolute sink-flux amplitude;
- does not check equal grids or consistent energy zeros between networks;
- does not automatically provide multiwell flux weighting and absolute overall yields.

Either document these restrictions prominently or calculate sink-flux-weighted distributions/amplitudes and validate against a directly coupled time-dependent system.

### 4.6 PST, ILT, and Eckart labels should match what is solved

- **PST:** the implementation contains effective cumulative \(N(E)\) and \(Q(T)\), without an angular-momentum dimension. “EJ” is effectively a J-averaged one-dimensional state count, not an \(E,J\)-resolved master equation. A temperature-dependent canonical variational dividing surface is folded into a temperature-independent \(N(E)\). Canonical capture agreement alone does not validate pressure-dependent \(k(E)\).
- **ILT:** round trips are algebraic checks, not independent physical validation. The implemented domain excludes important cases such as negative-activation-energy barrierless fits. Test fit-range/grid sensitivity, thresholds, nonnegativity, monotonicity, and independent capture data.
- **Eckart:** “exact” should mean **exact 1D separable Eckart transmission**, not exact multidimensional tunneling. Miller 1979 explicitly warns that separability can be poor when tunneling is substantial. Fixed Simpson quadrature and cell-rounded cutoffs need deep-tunneling and near-threshold convergence tests; the stored **12–20% product-share sensitivity** shows that this matters.

The absorbing-barrier method likewise solves a **truncated artificial-boundary problem**, not literally the same untruncated equation as every other method. Its \(10\,k_BT\) barrier is a heuristic with documented high-temperature failure.

## 5. Comparison with local MESS and MESMER

I inspected the local MESS and MESMER sources and stored outputs; I did not activate the conda environment or run new reference simulations.

| Topic | Comparison |
|---|---|
| **Published algorithms** | CSE, steady-state theory, Rosenbrock integration, Eckart, ILT, and PST are not new theoretical contributions of MarXus. |
| **Higher precision** | MESMER already contains `DOUBLE_DOUBLE`/`dd_real` and `QUAD_DOUBLE`/`qd_real` paths; MESS also has double-double/mpack-related source. MarXus higher precision is therefore **parity work, not a novel capability**. |
| **Reservoir** | MESMER exposes an optional, user-sized reservoir through `me:reservoirSize`, tied to the lowest barrier. MarXus automatically forms one when exponential-down normalization fails. These are different triggering rules and should not be documented as equivalent. |
| **Potential distinguishing combination** | Rust implementation, MESS-deck workflow, fine 1 cm⁻¹ counting, four numerical routes over a shared operator, prepared/non-thermal experiments, fragment/lumped states, and cross-solver diagnostics. |
| **Predictive validation** | Stored comparisons are valuable, but mixed MESMER versions, model matching, shared input parsers, and missing current-commit provenance limit their strength. |

One attribution issue needs audit: the local MESS root has an Apache-2.0 `LICENSE`, but `src/libmess/model.cc` identifies **LGPL-2.0-or-later**, while MarXus's `mess_eckart_tunneling.rs` describes the mirrored file as Apache-2.0. This is a factual license/NOTICE mismatch to investigate, not a legal conclusion.

## 6. User friendliness and feature exposure

The real deck interface is approximately:

```bash
cargo run --release --example chemical_activation_from_deck -- \
  deck.inp REACTANT \
  --method steady-state-olzmann \
  --ncore 4 --csv out.csv > out.report
```

However, plain `cargo run` executes a hardcoded RRKM/water demonstration in `src/main.rs` and writes `microcanonical_rates_new.dat`. Its logo advertises features that the README marks unfinished.

Other usability problems:

- The README does not consistently distinguish **library capabilities** from features exposed through the deck application. For example, stepladder and BiCGSTAB exist through lower-level APIs, while the deck builder selects exponential-down and the example selects banded Cholesky.
- The no-OpenBLAS documentation says everything works except explicit `--eigen-solver lapack`. In fact, CSE defaults to `FullDecompositionLapack`, which returns an error without the feature.
- `CompareWithCse` hard-codes the LAPACK solver instead of honoring the selected eigensolver.
- Bath histories combined with steady-state/CSE and `ThermalEntrance` can construct the source using the first bath temperature while the operator uses another deck temperature. This combination needs a coherent definition or rejection.
- Many cited `reports/` files are absent and `reports/` is ignored; other module and validation documentation is stale.
- Output is accumulated in memory and written sequentially, so failures can leave partial or mismatched output.

I would make the real deck CLI the default binary, publish a feature/entry-point matrix, and make solver and output behavior independent of which documented entry point the user chooses.

## 7. Novelty and likely impact

The credible novelty is **the integrated implementation and workflow**, not the underlying equations:

- a broad Rust master-equation platform;
- MESS-compatible deck handling;
- fine-grained state counting;
- multiple solution methods over shared operators;
- prepared/non-thermal experiments;
- fragment and lumped-state support;
- extensive internal consistency diagnostics;
- an automatic normalization-failure reservoir rule that may be useful if independently validated.

The impact is potentially strongest as a **research, teaching, and cross-checking platform**. Predictive impact is currently limited by:

- PES/RRHO input accuracy;
- collision-kernel uncertainty;
- one-dimensional tunneling approximations;
- isotropic/effective capture treatments;
- validation overclaims;
- fail-open numerical edge cases.

## 8. Prioritized recommendations

### Priority 0 — correctness and trust

1. **Fail closed on non-finite numerics.** Centralize finite checks; use scaled norms/sums; checked integer conversions and arithmetic; explicit allocation/work budgets.
2. **Fix process and output semantics.** Nonzero exit on failed conditions; separate prepared yields from thermal rate coefficients; correct high-pressure molecularity and units.
3. **Add focused regression tests** for NaN injection, infinite tolerances, extreme density ratios, probabilities above one, tiny Eckart grids, huge cutoffs, zero eigenvalues, infinite source totals, and all-conditions-failed CLI runs.
4. **Correct the validation claims** using the stored CSVs, identify MESMER versions per comparison, and stop excluding large failures from headline summary statistics without an equally prominent unfiltered table.

### Priority 1 — scientific credibility

5. Perform independent physical validation with matched models and code versions: unlumped/finer-grid references, grid-top/cutoff/grain/integration convergence, and direct time-dependent observables.
6. Revisit reservoir and grain-weight approximations, and add hard invalid-regime detection for CSE.
7. Clarify or extend consecutive activation, PST/EJ, ILT, Eckart, and absorbing-barrier scope labels.

### Priority 1 — usability and performance

8. Make the real CLI the default, honor solver selections, define unsupported prepared/bath combinations, and provide consistent errors and atomic output.
9. Add memory-aware condition scheduling, CSE partition budgets, and validated faster convolution methods where appropriate.

### Priority 2 — project hygiene

10. Add CI, a pinned toolchain, lockfile policy for executables, source revision in every output, and citation metadata.
11. Audit third-party licenses/NOTICE files. Consider replacing the approximately **0.44 GiB of 252 tracked paper files**, including commercial books, with DOIs/bibliographic metadata or only legally redistributable copies.

## 9. Verification scope and limitations

- The authoritative test result is the completed constrained release run: **390 passed, 0 failed, 274.78 s**. An earlier debug-test invocation hit the direct tool's 300 s timeout while tests were still running; it was not counted as either a pass or a failure.
- Except for the test suite and stored-output checks, the extreme edge cases above are static code findings. I did not dynamically exploit every one with a malicious or extreme deck.
- Internal algebraic consistency was distinguished from independent physical validation throughout this review.
- Stored MESS/MESMER outputs are historical evidence; their presence does not establish reproducibility from the currently inspected source tree.
- No new MESS or MESMER simulation was run, and no conda environment was activated.
- Key papers were directly extracted and inspected, but the approximately 252 bundled paper files were not all read cover to cover.
- At the end of the inspection, before this report was added, `git status --short` and `git diff --stat` were empty. No tracked source files were changed. Build artifacts were limited to ignored `Cargo.lock` and `target/` paths.

## Bottom line

**MarXus has real research value and a strong feature foundation, but its current validation presentation is more confident than the evidence supports. Correcting that gap would substantially increase both its scientific credibility and its potential impact.**
