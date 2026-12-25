# Stage 4A: solver selection, bath sources, shared CLI, and output finalization

[← README](../README.md) · [Validation/provenance fixes](validation_provenance_fixes.md) · [Prepared experiments](features/prepared_experiments.md) · [Bath history](features/bath_history.md)

## 1. Scope

This report records the Stage-4A software and numerical-robustness changes in the shared master-equation deck driver. It is **not a new predictive validation against MESS or MESMER**. The real runs below exercise solver selection, prepared-source construction, output compatibility, and failure handling on small temporary decks; they do not establish physical accuracy or grid convergence.

All builds, tests, and simulations were limited to **4 CPU cores and 8 GiB RAM**. Default/OpenBLAS and no-default-feature legs were run sequentially. No repository deck or collision parameter was changed to bypass a validity guard.

## 2. Problems found and fixes implemented

### 2.1 `CompareWithCse` could execute a different solver from the selected/provenanced one

**Problem.** The time-integration comparison did not consistently honor the merged deck/CLI eigensolver. Its default also needed to be a full decomposition because the CSE comparison requires all eigenpairs; inverse iteration cannot supply them. Provenance could therefore omit or misstate the numerical choice actually used.

**Fix.**

- The shared driver selects `settings.eigen_solver.unwrap_or(EigenSolver::FullDecompositionLapack)` and passes that same value to comparison execution and provenance.
- `CompareWithCse` with `InverseIteration` is rejected with an explicit requirement to select LAPACK or full decomposition.
- `CompareWithCse` without a `Preparation` block is also rejected before condition execution. Default, explicit-full, and LAPACK selections cannot silently skip the requested comparison; inverse iteration retains its separate full-spectrum error.
- `EigenSolver` counts as used for the methods that actually consume it, including time integration with `CompareWithCse`; unrelated unused-setting behavior is unchanged.
- The public `TimeIntegrationPlan` fields and existing preparation/comparison APIs were not changed.
- A no-default build can explicitly select `--eigen-solver full`. Its default LAPACK selection fails explicitly when LAPACK is unavailable; it does not silently substitute another solver.

### 2.2 Prepared steady-state/CSE sources could use bath-history conditions instead of deck conditions

**Problem.** Steady-state and CSE prepared sources must be constructed at the constant deck `(T, p)`. Time integration with a bath history is different: it retains the segments and projects fixed source distributions onto each segment. Using one path for both could construct a thermal entrance source at the wrong temperature.

**Fix.**

- An additive `preparation_from_deck_in_constant_bath` helper clones the specification, removes only the cloned bath history, and calls the original parser/path. The input specification is not mutated.
- Steady-state and CSE call sites use the constant-deck path; time integration alone retains bath history.
- Reports state the actual `ThermalEntrance` source-construction temperature and explain that later bath segments project the fixed distributions rather than rebuilding the source at a new temperature.
- Display rounding is isolated in the temperature label; scientific calculations retain the original unrounded `kt_cm1`.

A regression uses 100 K/10 Torr and 1500 K/20 Torr history segments but 500 K/760 Torr deck conditions. It checks the constant source against direct construction at 500 K, the history source against direct construction at 100 K, retention of both history segments, and non-mutation of the input.

### 2.3 The default executable and the deck example had separate driver implementations

**Problem.** The established deck example contained the maintained driver while the default binary was a hard-coded demonstration. This made the usual `cargo run --release -- ...` entry point surprising and created a risk of solver/output fixes reaching only one entry point.

**Fix.**

- `src/deck_cli.rs` now contains one shared library driver.
- The default `MarXus` binary and `examples/chemical_activation_from_deck.rs` are thin wrappers around it.
- The former hard-coded demonstration remains available explicitly as `marxus-legacy-demo` (`src/main.rs`).
- Cargo declares `default-run = "MarXus"` and explicit binary targets. Existing validation-script invocation through the example remains supported.

### 2.4 Output was accumulated and finalized through inconsistent exit paths

**Problem.** Machine output and all quantity groups were accumulated in memory until the end. Early errors could bypass common finalization, and two direct `std::fs::write` calls did not define a clear two-file failure contract. Partial markers and table assembly were tied to the legacy final block.

**Fix.**

- `OutputBundle` routes main CSV bytes and quantity-group bodies to writers during the run. `write_group_csv` is an additive single-group writer; the existing slice wrapper retains its representation and public behavior.
- `run` returns calculation results to one consuming `OutputBundle::finish` path. Condition diagnostics are recorded directly in the bundle as they occur, so a later fatal error returns both the fatal and previously collected diagnostics. Final markers, flushing, tables assembly, commitment, and final error rejection are no longer duplicated in the method body.
- CSV destinations use unique sibling temporary files created with `create_new`. Fatal calculation or write/flush/assembly errors preserve existing destinations. Finalization explicitly attempts every remaining temporary removal and reports any failure; `Drop` is only a best-effort fallback for panics or a retry.
- Collected per-condition failures retain successful rows, add exactly one appropriate `PARTIAL OUTPUT` marker to the report/main/tables outputs, commit the partial files after successful finalization, and then return a nonzero error. A subsequent fatal path still does not commit the CSV destinations.
- Final tables are assembled as provenance header, optional partial marker, then streamed group body. Successful output has no partial marker and exactly one provenance header per file.
- Prepared outcomes are consumed by value during report writing so each large transient result is released before the next outcome is written. This does **not** yet bound all compute-side condition results.
- Commitment is tables first and main second. Ownership of each temporary path is retained until its rename succeeds, so a failed rename can still be cleaned up.

**Explicit limitation.** Two independent renames are not atomic. If the main rename fails after the tables rename, the destinations can be mixed. The error states this and no successful pair is claimed; the implementation does not claim transactional pair replacement.

## 3. Verification

### 3.1 Focused regressions

A final read-only review identified an unprepared-comparison gap, possible loss of earlier diagnostics after a fatal error, and overly strong cleanup wording. Those findings were fixed before the definitive runs. The final focused `deck_cli::tests` leg passed **13/13** in both feature configurations. These tests cover:

- effective solver provenance and explicit full-solver selection;
- rejection of unprepared `CompareWithCse` for default, explicit-full, and LAPACK choices, plus the separate inverse-iteration error;
- collected condition-error formatting and preservation when a later fatal error occurs;
- prepared steady-state output filtering;
- byte-exact successful main/tables golden output and one provenance header;
- partial-file commitment, marker count/order, retained successful rows, and final nonzero error;
- early-fatal preservation of old destinations;
- flush and tables-assembly failure cleanup;
- first-rename failure with main uncommitted;
- second-rename failure with an explicit mixed-state/non-atomic diagnostic;
- explicit temporary-cleanup failure reporting without hiding the original fatal error, and cleanup in the injected success/failure cases.

`single_group_csv_writer_matches_the_slice_wrapper` also passed in both feature configurations. Earlier focused regressions for constant-bath source construction and CSE solver validation passed in both legs.

### 3.2 Real output compatibility

The actual executables were rebuilt with `cargo build`; test harnesses were not used as substitutes. The default `MarXus` binary ran these temporary decks with one worker:

- `/tmp/marxus-stage4a-comparison-small.inp` (21 cm⁻¹ grains, prepared time integration with `CompareWithCse`);
- `/tmp/marxus-stage4a-bath-history-small.inp` (300 K source construction and a later 1000 K bath segment).

For **both decks**, stdout, main CSV, and tables CSV were byte-identical (`cmp`) to the saved pre-output-refactor baseline in `/tmp/marxus-stage4a-pre-output-refactor`: **6/6 files identical**. The comparison remained `Accepted`, the direct reference remained `Accepted`, and the history report retained the source-construction/fixed-projection explanation.

The compatibility example and an actual `cargo run --release --locked -- ...` invocation each produced another **3/3 byte-identical files** relative to the default binary. Cargo's own stderr confirmed that the default run selected `target/release/MarXus`.

A rebuilt no-default binary ran the comparison deck with `--eigen-solver full`. It completed with comparison and direct reference `Accepted`; `FullDecomposition` and one provenance header were present in stdout and both CSVs. Its main and tables CSVs were **byte-identical to the earlier no-default full-solver CSVs**.

Three real runs used an otherwise valid temporary deck with only its top-level `Preparation` block removed. Default/LAPACK and explicit-full selections both exited **1** with the new `requires a Preparation block` diagnostic; inverse iteration exited **1** with its full-decomposition diagnostic. In all three cases, pre-existing main/tables CSVs remained byte-for-byte unchanged and no temporary files remained.

Two further negative real runs passed their intended contracts:

- Omitting the solver flag in the no-default build exited **1**, retained the successful direct integration, and wrote exactly one partial marker to stdout and each CSV while reporting the unavailable LAPACK comparison.
- A missing input deck exited **1**, preserved pre-existing main/tables contents byte-for-byte, and left no temporary files.

### 3.3 Full constrained suites

Both final suites used the same unchanged source tree, `--release --locked --all-targets`, at most **4 CPU cores and 8 GiB RAM**, with a 1800 s timeout. The default command was:

```bash
systemd-run --user --scope --unit=marxus-stage4a-final2-default \
  -p MemoryMax=8G -p CPUQuota=400% \
  /usr/bin/taskset -c 0-3 \
  /usr/bin/env CARGO_BUILD_JOBS=4 CARGO_INCREMENTAL=0 \
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=4 \
  /usr/bin/timeout 1800 /home/peter/.cargo/bin/cargo test --release --locked \
  --manifest-path /home/peter/DevCode/MarXus/Cargo.toml \
  --all-targets -j 4 -- --test-threads=4
```

The no-default command was identical except for unit `marxus-stage4a-final2-nodefault` and the added `--no-default-features` option. Logs are `/tmp/marxus-stage4a-final2-default.log` and `/tmp/marxus-stage4a-final2-nodefault.log`.

| feature leg | target | passed | failed | time |
|---|---|---:|---:|---:|
| default/OpenBLAS | library | 482 | 0 | 213.52 s |
| default/OpenBLAS | `marxus-legacy-demo` | 84 | 0 | 1.07 s |
| **default/OpenBLAS** | **total with tests** | **566** | **0** | — |
| no default features | library | 480 | 0 | 290.30 s |
| no default features | `marxus-legacy-demo` | 82 | 0 | 65.25 s |
| **no default features** | **total with tests** | **562** | **0** | — |

The thin default-binary and deck-example wrappers and the other example targets built and ran with zero tests each. Feature-gated test counts differ between legs. A follow-up read-only review confirmed that all three review findings were addressed and found no high-confidence remaining correctness issue in those fixes.

`PYTHONDONTWRITEBYTECODE=1 python3 validation/check_validation_evidence.py` also passed; it rechecked selected historical evidence and the stamped-table reader, not a new simulation. `git diff --check` passed, and no temporary output files were left in the repository.

## 4. Remaining limitations and next work

- Method-local condition results and the prepared outcome vector can still retain large arrays during computation. Byte-aware scheduling, pressure/chunk streaming, and justified temperature-context reuse remain Stage-4C work; the output change alone is not a whole-run memory bound.
- The two destination files are not replaced atomically as a pair. Callers requiring pair consistency should use a fresh output directory or discard both after any finalization error.
- `finish` reports temporary-removal failures, but the subsequent `Drop` retry is best-effort; a persistent operating-system failure can still leave a temporary path. Cleanup-failure injection covers the early-fatal path, not every post-commit permutation.
- The local no-default leg is feature-disabled on a host that still has OpenBLAS installed; it is not clean-machine proof.
- These runs are software/regression evidence, not new MESS/MESMER validation or scientific convergence evidence.
- FFT convolution, sparse spectral diagnostics, adaptive grids, collision-model generalizations, and uncertainty quantification remain separate roadmap items.
- No commit or push was made for this roadmap work.
