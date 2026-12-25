# Stage 4C checkpoint: condition-result memory streaming

[← README](../README.md) · [Stage 4A solver/CLI/output fixes](stage4_solver_cli_output_fixes.md) · [Stage 4B FFT convolution](stage4_fft_convolution.md)

> **Status: checkpoint, not completion.** This report records the work and evidence present at the requested 2026-12-25 stop. Stage 4C still has remaining work listed in Section 6; Stages 5 and 6 have not been started. No full-suite or predictive-validation claim is made for this checkpoint.

## 1. Scope

The changes in this checkpoint address retention of large per-condition results in the deck driver while preserving the existing public compatibility wrapper and successful output bytes:

- `src/masterequation/parallel_conditions.rs` adds byte-planned, completion-order consumption for large results. The original grid-order method and `ConditionPool::map_conditions` remain available.
- `src/deck_cli.rs` formats prepared and direct transient outcomes into per-condition report/machine spools, releases the large numerical result, and replays output in temperature-outer/pressure-inner grid order.
- Direct integration retains only `TimeIntegrationSummary` values (conditions, exit names, and the last output point), not every `TimeEvolution` and its full time series/final grain state.
- `src/masterequation/prepared_time_integration.rs` adds an incremental effective-coefficient accumulator. The prepared human and machine writers use it instead of retaining several time-by-channel matrices.
- `src/masterequation/report_sections.rs` provides the additive summary-form report path and the lower-allocation transient writer.

No master-equation operator, collision model, reservoir rule, integrator, or scientific acceptance criterion was changed in this checkpoint.

## 2. Problems found and fixes

### 2.1 Batch collection delayed release of large prepared results

Collecting a whole batch before calling the consumer allowed all of its large prepared outcomes to coexist. The new completion-order API sends each indexed result to the caller as producers finish it. The deck formats that result into a private spool and drops it immediately; only small metadata and the spool paths remain until ordered replay.

The byte planner still rejects an individually oversize condition before starting work and plans every batch before the first calculation. A batch is limited by both worker count and estimated result bytes.

### 2.2 Independent review found a pool-worker deadlock schedule

The first completion-order implementation blocked a Rayon pool worker in `recv()`. With two workers, a producer could wait for a result stranded in the blocked owner's queue. The implementation was replaced before this checkpoint:

- reception runs on the **calling thread**, not on a pool worker;
- a coordinator waits for at most `self.threads() - 1` producers;
- producer plus formatter CPU concurrency therefore remains within `self.threads()`;
- one-worker pools and one-condition batches use the inline path.

Regressions cover a full two-worker batch and a deterministic case where a later result must be consumed before an earlier producer can finish. Producer panics propagate and take precedence over a simultaneous consumer error, matching the documented panic behavior.

### 2.3 Saturating batch arithmetic could hide an over-budget sum

Two estimates near `usize::MAX` could saturate their sum to the budget and remain in one batch. Planning now compares each estimate with `max_in_flight_bytes - batch_bytes`, preserving the invariant without overflow. A regression uses two `usize::MAX` estimates and requires separate batches.

### 2.4 Prepared formatting allocated additional full time series

The prepared writers constructed separate rate, per-channel effective-coefficient, and row-major effective-coefficient matrices. The new accumulator retains one integral per channel and evaluates rows incrementally with the original operation order. The public `effective_coefficient` signature and calculation remain unchanged.

Other table formatters can still allocate rows for one table/group. The budget is therefore **not** a hard process-RSS limit; see Section 5.

### 2.5 Streaming had to preserve partial-output layout and diagnostics

Prepared outcomes are sorted by their original grid index before replay. Direct integration deliberately retains its different established layout: all machine-readable errors precede successful machine blocks, and report errors precede detailed successful tables. Condition diagnostics are recorded even when a later spool/write fails. Spool files are closed before retention, reopened for replay, and cleaned up explicitly; `Drop` is only a fallback.

## 3. Verification evidence

All builds, tests, and runs used at most **4 CPU cores and 8 GiB RAM**. Feature legs were sequential.

| Check | Result | Evidence |
|---|---|---|
| Summary/report compatibility | 1 passed; per-condition detailed writes concatenate byte-identically and summary groups equal full-evolution groups | `/tmp/marxus-memory-summary-default2.log` |
| Effective-coefficient original vs incremental | 2 passed, including bitwise equality and NaN propagation | `/tmp/marxus-memory-effective-default1.log` |
| Latest condition-pool tests | **10 passed, 0 failed**, including two-worker/full-batch and overflow regressions | `/tmp/marxus-memory-pool-offpool-default1.log` |
| Focused deck and transient tests | 14 deck tests and 1 transient-table test passed | `/tmp/marxus-memory-focused-default2.log` |
| All-target compile of the spool/direct refactor | Passed; the later pool-only deadlock fix was separately compiled by the 10-test pool leg | `/tmp/marxus-memory-spool-check2.log` |
| Focused no-default tests | **10 pool + 14 deck + 2 effective-coefficient + 1 transient-table tests passed, 0 failed** | `/tmp/marxus-memory-focused-nodefault1.log` |

### 3.1 Final no-default status

The focused no-default leg completed successfully before the stop: **10 pool tests, 14 deck tests, 2 effective-coefficient tests, and 1 transient-table test passed; 0 failed**. This is focused evidence, not a full no-default `--all-targets` suite.

### 3.2 Real old-versus-new output comparison

The actual Stage-4B executable and the rebuilt current `MarXus` executable were run sequentially on four-condition prepared and direct decks (`--ncore 3`; current runs also used `--condition-result-mib 1`). Both old runs and both new runs exited 0.

For **both prepared and direct** runs, all of the following were byte-identical after removing only lines beginning `# setting.condition-result-budget-`:

- stdout and stderr;
- main CSV;
- tables CSV;
- exit status.

Evidence: `/tmp/marxus-memory-old-new2.log`; outputs are in `/tmp/marxus-memory-old/` and `/tmp/marxus-memory-new/`. This checks formatting, ordering, and numerical output preservation for these decks; it is not a universal proof for every possible input or a new MESS/MESMER validation.

## 4. Earlier work included in this repository checkpoint

The same uncommitted repository checkpoint also contains the previously reported Stage 2/3 and Stage 4A/4B work. Their detailed reports are:

- `docs/cse_validity_fixes.md`
- `docs/validation_provenance_fixes.md`
- `docs/validation_status.md`
- `docs/methods/energy_graining_and_reservoirs.md`
- `docs/stage4_solver_cli_output_fixes.md`
- `docs/stage4_fft_convolution.md`

Their historical test results are documented in those files. They were not rerun as full suites for this stop checkpoint.

## 5. Memory and output semantics

`--condition-result-mib` controls **estimated in-flight result bytes**, not total process memory. Solver workspaces are bounded separately by producer/worker count. Retained report groups, final-point summaries, diagnostics, formatter rows, and paths are not converted into a hard RSS guarantee.

Ordered replay uses temporary disk space proportional to the formatted output rather than retaining every full transient in RAM. Temporary files are normally removed on success and on handled error paths. A user-supplied small budget can reject a condition whose estimated result alone exceeds the budget; raising the budget or reducing the output/grid size is then required.

Using one calling thread for consumption and at most `N-1` producers can reduce solver parallelism during formatting by one worker. This is intentional to keep solver plus formatter CPU concurrency within the requested core count.

## 6. Remaining work — not claimed complete

1. Steady-state, thermal-rate, well-fate, and CSE deck paths still have retaining `map_conditions` call sites; they need conversion or an explicitly reviewed compatibility decision.
2. Safe temperature-only context reuse has not been implemented or verified. No whole operator may be reused across pressures.
3. The latest changes still need complete default and no-default `--all-targets` suites, plus any further mixed-success/partial-output regression deemed necessary after review.
4. Stage 5 (spectral completeness/sparse methods/adaptive grids) and Stage 6 (collision generalizations/uncertainty quantification) have not been started.
5. No new predictive validation against MESS or MESMER was performed for this checkpoint.
