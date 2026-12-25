# CSE validity and numerical diagnostics: Stage-2 fixes

[← README](../README.md) · [CSE method](methods/chemically_significant_eigenvalues.md) · [CSE validity in time](features/cse_validity_in_time.md) · [Earlier correctness/robustness fixes](correctness_robustness_fixes.md)

## 1. Scope and endorsement policy

This report records the Stage-2 correctness and robustness work on chemically significant eigenvalues (CSE), reactant yields, dense-inverse diagnostics, CSE-versus-time-integration comparisons, and their reports. It is a record of numerical and software checks, **not a new validation against MESS or MESMER**.

The result statuses have distinct meanings:

- `Accepted` (0): the stated checks passed and the result is endorsed within those checks.
- `InvalidRegime` (1): values may have been computed, but they are not endorsed as physical results.
- `NotEvaluated` (2): required information or a converged reference is unavailable.
- Numerical failures, malformed dimensions, and nonfinite inputs return `Err`; they are not converted into an endorsable status.

Invalid values are not clamped, sign-flipped, or silently renormalized. A computed `InvalidRegime` chain can retain values for diagnosis. If only its eventual-net normalization is unresolved, prompt branching, well fates, inverse/spectral diagnostics, and reachability are retained, while `direct`, `via_wells`, and `total` remain empty. `NotEvaluated` and uncomputed invalid chains have empty normalized arrays.

## 2. Problems found and fixes implemented

### 2.1 Independent spectral-return checks

**Problem.** The own-row return was assigned by capture closure, so comparing it with another value derived from the same closure was tautological. Cross-channel products could also overflow or underflow before a representable final rate was formed.

**Fix.**

- Prompt return is evaluated independently over `first_relaxation..values.len()`; eventual return uses the complete spectrum `0..values.len()`.
- Positive spectral sums are evaluated in the log domain. Positive results that underflow, and results that overflow, are errors.
- Cross-channel sums use signed log-sum-exp scaling with compensated summation. Exact pairwise cancellation can produce zero; other zero or severe cancellation is rejected.
- A nonzero rounding residual is rejected when `sum(abs(scaled terms))/abs(result) > 10¹²`. A regression with three approximately one-third terms and one negative unit term formerly left a residual of about `−5.55×10⁻¹⁷` with cancellation ratio `3.6×10¹⁶`; it now returns an error instead of a physical rate.
- Free-well/unassigned-population cases are `NotEvaluated`, with missing spectral fields represented as missing report cells rather than numeric `NaN` values.

### 2.2 Net-reaction resolution and units

**Problem.** A tiny positive net remainder could be normalized into branching fractions even when its magnitude was below the declared resolution; only nonpositive values were rejected. Well rates in `s⁻¹` were compared with a tolerance derived from capture in `cm³/s`.

**Fix.**

- Prompt and eventual net reactions must be positive **and above** the capture-scaled resolution. Tiny positive and tiny negative remainders are both unendorsed.
- Outgoing well-rate sign checks use `CSE_WELL_RATE_RELATIVE_TOLERANCE × abs(stored diagonal loss)` in the same row, so both sides have units `s⁻¹`.
- Unresolved negative well rates produce explicit warnings and remain unclamped. A regression varies only capture and verifies that the well-rate classification does not change.
- Capture is validated before early `NotEvaluated` or zero-well returns. Separate regressions cover NaN capture with `n > 0`/`NotEvaluated` and infinite capture with `n == 0`/`Accepted`.

### 2.3 Absorbing-chain and yield diagnostics

**Problem.** The chain loss was recomputed from the same outgoing rates used to construct the chain, hiding an independent mismatch. The rewrite also needed to avoid panics on empty `NotEvaluated` arrays and to avoid reporting an unevaluated Boolean as `false`.

**Fix.**

- The stored diagonal `well_to_well_s_inv[i][i]` is the loss `k_i`; it is not replaced by an outgoing-rate sum.
- The row-source chain uses `Q_ij = k_(i→j)/k_i` and `A_iν = k_(i→ν)/k_i`.
- Stored-diagonal/outgoing loss balance is checked independently.
- Fundamental-matrix condition and left/right residuals, positive-edge absorption reachability, fundamental/fate signs, fate mass, and chain-versus-spectral return/net are recorded.
- `positive_edge_absorption_reachable` is `Option<bool>`: `None` means not evaluated and produces an empty report cell; `Some(false)` is a computed negative result.
- A nonpositive stored diagonal is an invalid regime, not a reason to change its sign or substitute another loss. No chain is computed in that case.
- Finite-input validation precedes early status returns, so nonfinite rates or capture cannot be hidden by `InvalidRegime` or `NotEvaluated`.

### 2.4 CSE-versus-time-integration reference validity

**Problem.** Absolute and relative acceptance could be applied inconsistently, the direct raw absolute tolerance was compared directly with a normalized CSE tolerance, and zero-injection or malformed references could produce false acceptance or panics. Injected-amount metadata could be edited to improve a comparison artificially.

**Fix.**

- Both normalized absolute and relative criteria must pass at an output time.
- The direct relative tolerance must be strictly tighter than the relative acceptance criterion.
- At every output, the raw direct absolute tolerance must satisfy `direct_atol / N_in(t) < cse_absolute_atol`. The report gives the required raw scale at the smallest positive injected amount.
- Zero-injection outputs are `NotEvaluated`, with no accepted row and no zero-error agreement. An all-zero comparison has no agreement time.
- Empty/nonincreasing grids, short population/exit/injected arrays, nonfinite values, and CSE/direct output-count mismatches return descriptive errors.
- Direct channel names/order, bath segment, and every channel's `injected_until(t)` value must match the preparation. Thus editing only the direct result's `N_in` metadata cannot reduce its deviation or improve its reference status.
- Per-time rows say `CriteriaMet`, `CriteriaNotMet`, or `NotEvaluated`. These labels do not imply overall endorsement; overall `Accepted` additionally requires an accepted reference and CSE regime.

### 2.5 Dense inverses and reports

**Problem.** Residual documentation/tests did not independently pin down the induced infinity norm, and report schemas could emit `NaN` for missing diagnostics or index empty yield arrays.

**Fix.**

- Dense-inverse condition and left/right residuals use induced infinity norms (maximum row sums), not maximum absolute entries.
- A test with `[[1, 2], [3, 5]]` checks independently tabulated, distinct nonzero left/right residuals, rejecting an implementation that always returns zero.
- Reports include numerical status, eigen residuals, orthogonality, cancellation, independent return values, raw chain diagnostics, actual integration tolerances, and per-time joint criteria.
- Missing spectral/deviation cells and unavailable/nonfinite yield cells are empty in CSV output. Report lookups use safe accessors for empty `NotEvaluated` arrays.
- Tests cover the expanded capture/return schema, free-well `NotEvaluated` output in grouped CSV and human-readable views, and computed-invalid versus uncomputed report cells.

## 3. Verification

All compilation and tests were limited to **4 CPU cores and 8 GiB RAM**. The final command was:

```bash
systemd-run --user --scope --unit=marxus-stage2-full5 \
  -p MemoryMax=8G -p CPUQuota=400% \
  /usr/bin/taskset -c 0-3 \
  /usr/bin/env CARGO_BUILD_JOBS=4 CARGO_INCREMENTAL=0 \
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=4 \
  /home/peter/.cargo/bin/cargo test --release \
  --manifest-path /home/peter/DevCode/MarXus/Cargo.toml \
  --all-targets -j 4 -- --test-threads=4
```

Final result for this working tree:

| target | passed | failed | time |
|---|---:|---:|---:|
| library | 460 | 0 | 309.22 s |
| `src/main.rs` | 79 | 0 | 1.79 s |
| deck example | 2 | 0 | 0.00 s |
| other example targets | 0 tests each | 0 | — |
| **total with tests** | **541** | **0** | — |

Focused groups also passed before the final run: 31 CSE/yield tests, 7 time-comparison tests, the merged-species report tests, the `NotEvaluated` report test, and the long-time driver identity test. Four independent read-only review rounds were used to challenge the implementation and regressions; the final review reported no high-confidence issue remaining in the reviewed fixes.

## 4. Remaining limitations

- CSE still requires a full spectrum for the implemented all-mode prompt/return/κ identities. A lowest-mode sparse eigensolver is not a universal replacement.
- Dense decomposition remains approximately O(n³) time and O(n²) memory. The independent all-pairs orthogonality check adds another O(n³) path; debug tests can be substantially slower than release tests.
- The tolerances are explicit double-precision screening rules, not rigorous forward-error bounds or proof of physical validity.
- These tests do not by themselves validate collision models, energy grids, thermochemistry, or agreement with MESS/MESMER. Validation claims and their exclusions require separate model-matched evidence.
- Exact preparation-metadata checks prevent mismatched direct references. Output code-revision/dirty-tree, toolchain, input-hash, and effective-setting provenance is addressed separately in `docs/validation_provenance_fixes.md`; its runtime-capture limitation still applies.
- Sparse spectral data with tail bounds, adaptive grids, memory-aware scheduling, collision-model extensions, and uncertainty quantification remain roadmap items.
