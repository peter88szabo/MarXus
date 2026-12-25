# Stage 4B: checked linear FFT convolution for the ILT

[← README](../README.md) · [Stage 4A solver/CLI/output fixes](stage4_solver_cli_output_fixes.md)

## 1. Scope

This change accelerates only the private grain-integrated convolution in `src/barrierless/ilt/ilt_barrierless.rs`. Other convolution implementations and their normalization are unchanged. Public ILT function signatures are unchanged. This is numerical/software verification, **not a new predictive validation against MESS or MESMER**.

All compilation, tests, and benchmarks used at most **4 CPU cores and 8 GiB RAM**. Default/OpenBLAS and no-default-feature legs were run sequentially.

## 2. Problems and fixes

### 2.1 Quadratic direct convolution dominated long ILT grids

The former private core evaluated every output as a direct sum, requiring O(n²) products for an n-point prefix. The replacement retains a direct path for small workloads and adds a `rustfft` linear-convolution path for larger ones:

- The direct/FFT choice uses the **exact number of products in the requested prefix**, with a direct-work threshold of 4096. A short prefix can therefore remain direct even when the full inputs are long.
- Direct index bounds are valid for unequal input lengths and for every prefix of the full linear convolution.
- FFT inputs are zero-padded to `next_power_of_two(a.len() + b.len() - 1)`, so the transform length is at least the full linear-convolution length and circular-wrap aliases are excluded.
- Two forward transforms and one inverse transform are used. RustFFT's inverse is unnormalized, so extraction divides by the transform length **exactly once**.
- `rustfft 6.4.1` and its dependency chain are recorded in `Cargo.lock`; existing Rayon versions were not changed.

The integrated-kernel scale and weight formula is preserved. The `nu = 0` delta kernel returns the density exactly, avoiding unnecessary FFT roundoff. Kernel scale, weights, inputs, complex outputs, and real outputs are checked for finiteness.

### 2.2 FFT roundoff is not hidden by clamping

The ILT inputs are finite and nonnegative, so their exact convolution is nonnegative. FFT evaluation can nevertheless produce small negative artifacts:

- A negative value beyond a conservative log-domain global roundoff scale returns a **significant-negative error**.
- A tiny negative artifact within that scale is recomputed with the direct entry formula. It is not clamped or silently renormalized.
- Nonfinite complex/real outputs and direct-output overflow return errors.

Positive FFT results are not bitwise identical to direct sums; direct-reference tests bound their differences instead of hiding them.

### 2.3 Public ILT scaling could return nonfinite values after a valid convolution

Independent review found that the subsequent prefactor multiplication could overflow even when convolution outputs were finite. Infinite reference temperature or reduced mass also passed the former scalar checks.

The public boundary now:

- requires finite positive reference temperature and reduced mass, finite nonnegative activation energy, and finite positive grain width;
- requires a finite positive `beta_ref` and a finite positive prefactor;
- applies the prefactor through a checked helper that rejects every nonfinite or negative final scaled output;
- rejects nonfinite temperature exponents before inversion.

Normal-value equations and public signatures are unchanged. Public regressions cover final-product overflow, prefactor overflow and underflow, infinite reference temperature/reduced mass, and ordinary scaling.

## 3. Verification

### 3.1 Focused numerical and scientific tests

The final focused ILT leg passed **12/12 tests in each feature configuration**, plus one explicitly enabled ignored benchmark. Coverage includes:

- empty output, short prefixes, full output, unequal lengths, and one-element inputs;
- forced FFT calls on small cases, so edge tests do not accidentally exercise only the direct path;
- automatic larger full/prefix outputs against direct references;
- transform length at least the full linear length;
- delta-kernel behavior and the simple full convolution `[1,2,3] * [4,5] = [4,13,22,15]`, pinning linearity and once-only inverse normalization;
- invalid lengths, empty inputs, NaN/infinite/negative inputs, and direct/FFT overflow;
- tiny-negative direct recovery versus significant-negative rejection;
- public prefactor/final-product failures and normal scaling;
- the original `n = 0`, `n = 1`, fractional-exponent dissociation, and association inversion tests, including the two 20,000-grain scientific cases.

- Default log: `/tmp/marxus-fft-focused-default2.log` — 12 passed, 0 failed, 0.03 s.
- No-default log: `/tmp/marxus-fft-focused-nodefault2.log` — 12 passed, 0 failed, 0.04 s.

### 3.2 Controlled direct-versus-FFT benchmark

The ignored test `benchmark_direct_and_fft_convolution_at_ilt_size` compares the same 20,000-point prefix with both implementations and checks the FFT result against the direct result before printing timings. It is run explicitly rather than included in routine test timing:

```bash
cargo test --release --locked --offline --lib \
  benchmark_direct_and_fft_convolution_at_ilt_size -- \
  --ignored --nocapture --test-threads=1
```

Measured on this host under the constrained scope (`/tmp/marxus-fft-benchmark-default.log`):

| n-point prefix | direct | FFT | measured speedup |
|---|---:|---:|---:|
| 20,000 | 490.445528 ms | 25.070749 ms | **19.6×** |

This is a host- and input-specific measurement, not a universal speedup guarantee. FFT planning, padding, and memory make the direct path preferable for small workloads.

### 3.3 Full constrained suites

Both final suites used `--release --locked --offline --all-targets`, at most **4 CPU cores and 8 GiB RAM**, with a 1800 s timeout. The default command was:

```bash
systemd-run --user --scope --unit=marxus-fft-full-default1 \
  -p MemoryMax=8G -p CPUQuota=400% \
  /usr/bin/taskset -c 0-3 \
  /usr/bin/env CARGO_BUILD_JOBS=4 CARGO_INCREMENTAL=0 \
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=4 \
  /usr/bin/timeout 1800 /home/peter/.cargo/bin/cargo test --release --locked --offline \
  --manifest-path /home/peter/DevCode/MarXus/Cargo.toml \
  --all-targets -j 4 -- --test-threads=4
```

The no-default command was identical except for unit `marxus-fft-full-nodefault1` and `--no-default-features`. Logs are `/tmp/marxus-fft-full-default1.log` and `/tmp/marxus-fft-full-nodefault1.log`.

| feature leg | target | passed | failed | ignored | time |
|---|---|---:|---:|---:|---:|
| default/OpenBLAS | library | 488 | 0 | 1 | 408.30 s |
| default/OpenBLAS | `marxus-legacy-demo` | 84 | 0 | 0 | 3.04 s |
| **default/OpenBLAS** | **total** | **572** | **0** | **1** | — |
| no default features | library | 486 | 0 | 1 | 407.49 s |
| no default features | `marxus-legacy-demo` | 82 | 0 | 0 | 78.88 s |
| **no default features** | **total** | **568** | **0** | **1** | — |

The ignored test in each library leg is the explicitly enabled performance benchmark, not a skipped correctness test. Other targets built and ran with zero tests each. An unrelated high-CPU host process made these full-suite times longer than earlier suites; it was not touched, and the feature legs remained sequential. Two read-only review rounds found no remaining high-confidence FFT issue after the public-scaling fix.

The rebuilt normal default executable also ran the Stage-4A prepared-comparison deck. Its stdout, main CSV, and tables CSV were byte-identical to the pre-FFT Stage-4A baseline, and the comparison remained `Accepted` (`/tmp/marxus-fft-final-smoke/`). This is a shared-driver regression check, not an ILT deck validation.

`PYTHONDONTWRITEBYTECODE=1 python3 validation/check_validation_evidence.py` passed for the selected historical evidence and stamped-table reader. `git diff --check` passed, and no temporary output files were left in the repository.

## 4. Remaining numerical limitations

- FFT convolution uses O(L) padded storage and has roundoff different from direct summation. The direct threshold is a heuristic, not an accuracy proof for every input distribution.
- Tiny **positive** artifacts at mathematically zero outputs are accepted; only negative artifacts receive the explicit recovery/significance treatment. Direct-reference tests cover the tested distributions, not every possible spectrum.
- Kernel scale and weights are still formed in the linear domain. Extreme finite exponents can overflow or underflow intermediates even when a log-domain representation might be representable; such invalid scales are rejected rather than rescued silently.
- The benchmark measures one periodic nonnegative input pair on one host. Other lengths, sparsity patterns, CPU features, and memory pressure can change performance.
- No other convolution was migrated, and no new external-kinetics validation was performed.
