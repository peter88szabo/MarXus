[← README](../README.md) · [Validation evidence and status](validation_status.md) · [CSE numerical fixes](cse_validity_fixes.md) · [Evidence checker](../validation/check_validation_evidence.py)

## 1. Scope and evidence policy

This report records the Stage-3 work on validation claims, output provenance, public-API compatibility, and build/CI reproducibility. It is a software and stored-evidence audit, **not a new predictive validation against MESS or MESMER**. No new MESS, MESMER, or MarXus reference simulation was run for this report.

Historical outputs without a provenance marker retain `unknown` revision, dirty-tree, and toolchain state. Dates and the current checkout are not used to backfill them. The evidence checker recomputes selected stored values and tests the output-table reader; it does not check every number in every historical README and does not turn old outputs into new validation evidence.

## 2. Problems found and fixes implemented

### 2.1 Validation claims and exclusions

The initial audit found mixed reference versions, model mismatches, overstated precision, and summary ranges that did not match the stored CSV data. The corrected claims and exact contexts are collected in [validation_status.md](validation_status.md). In particular:

- Stored MESMER references identify **7.1** for the example/reservoir cases, **6.1** for QA double-double, and **6.0** for the tunnelling cases. They are not presented as one uniform reference version.
- Unresolved Int1-loss entries remain excluded rather than being included in agreement ranges. MESMER `qtot` versus closed forms and MarXus cell-counted partition functions versus exact values are kept as different comparisons.
- The stored Case-2 MESS log uses `TST level: E`; current-source EJ defaults and exact versus semiclassical Eckart transmission are treated as different model choices.
- The C₂H₃ comparison records **60 below-floor identity exclusions** in `method_comparison_exclusions.csv`. They are reported as exclusions, not passes. The comparison script now writes exclusion files and prints their counts and maxima.
- `%.6g` is documented as **six significant digits**, not seven.

Two further review rounds found additional range errors, which are now corrected and guarded by numerical regressions:

- For C₂H₄ + HO₂ with the MESS Eckart model, the absolute high-pressure deviations span **0.017182–0.388658%**, not 0.07–0.39%. The minimum and maximum both occur for P1 → W2, at 2000 K and 300 K respectively. The model-matched net-rate deviations span **+0.102938 … +0.538348%**.
- For Case 2, the model-matched signed high-pressure ranges are:

| channel | stored signed deviation range |
|---|---:|
| B12 | **+0.244052 … +0.295389%** |
| B23 | **+0.664656 … +1.70858%** |
| B24 | **+0.829721 … +1.58007%** |
| B34 | **−0.128491 … +0.840106%** |
| B36 | **−0.234662 … +0.158853%** |
| B4P1 | **+0.541317 … +0.580540%** |
| B4P5 | **+1.12809 … +1.15252%** |
| B6P7 | **+0.610633 … +0.702917%** |

The global signed range is **−0.234662 … +1.70858%**, and the largest absolute deviation is **1.70858% (B23)**. Thus the former strict 1.7% bound and the B4P5 “within 1.1%” statement were incorrect. The evidence checker now recomputes every channel, row count, global extremum, capture range, and P5-share range.

### 2.2 Standard-library evidence checks and stamped-table parsing

`validation/check_validation_evidence.py` now checks the selected MESMER versions and ranges, Case-2 model/range claims, C₂H₄ rotor/high-pressure/net/electronic/equilibrium values, C₂H₃ exclusions, precision wording, and the output-table parser. Its coverage is explicitly described as selected evidence, not exhaustive validation of every historical statement.

The new `validation/output_tables.py` is shared by the comparison readers. A table title is recognized only when immediately followed by the documented `T[K],P[Torr],...` header. Consequently:

- provenance and run-comment lines no longer become spurious empty tables;
- partial-output notices and blank lines are handled as non-data;
- empty and `***` cells remain missing values;
- both original return shapes are preserved: lists of row dictionaries and `(T, p)`-keyed rows;
- malformed headers and row widths return descriptive errors instead of being silently truncated.

The checker builds a stamped temporary `*_tables.csv` and tests metadata exclusion, both reader shapes, missing cells, and malformed widths. Representative historical files from every validation system and the new stamped smoke outputs were also parsed successfully.

### 2.3 Output provenance and effective settings

The deck example writes one `# marxus-provenance: 1` header to stdout, `--csv FILE`, and `FILE_tables.csv`. On a successful run, the default binary writes the schema to stdout and `microcanonical_rates_new.dat`. The package version now comes from Cargo rather than a hard-coded logo version/date.

The header records best-effort package, execution-toolchain, source revision/dirty state, effective model/grid/method/condition/thread settings, and input hashes. Missing commands or malformed command output produce explicit `unknown` fields without rejecting the calculation.

Important fixes are:

- The top-level deck is read once, parsed from that string, and hashed from the **same bytes**.
- External prepared distribution/profile files are hashed from the same text that is parsed. Paths and hashes are recorded through nested mixtures and profile trains, with a prepared-input count and per-file fields.
- SHA-256 is computed by sending bytes to `sha256sum` over stdin, avoiding a second path read and the former parse/hash race. Standard `abc` and empty-input vectors are tested when the command is available.
- Fixed numerical choices are shared by execution and metadata: `BandedCholesky`, relative tolerance `1e-8`, and the CSE-comparison eigensolver. This prevents the header from omitting or drifting from the solver actually used.
- Independent raw-CSV examples were not silently given comment rows. Their output contracts remain unchanged.

The capture mode is explicitly **`runtime-execution-tree-and-toolchain`**. It describes the tree and toolchain visible at execution, not proof of the tree or compiler that produced an older binary. Clean pinned CI provides the stronger build/execution match.

### 2.4 Public-API compatibility

Review found that the first provenance implementation had broken two public APIs. The final implementation preserves the originals and adds separate provenance-aware paths:

- `print_rrkm_rates` again accepts its original six arguments and writes the original no-header table. `print_rrkm_rates_with_provenance` is the new stamped variant used by the default binary. A regression calls the original signature and checks both output contracts.
- `PreparationSpec` again has exactly its original `initial`, `sources`, and `bath` fields, so exhaustive downstream struct literals compile and derived equality retains its original meaning. Original `parse_preparation` and `parse_preparation_in` signatures return only the spec.
- New `parse_preparation_with_provenance` and `parse_preparation_in_with_provenance` functions return `(spec, input_files)` separately. The deck driver keeps that metadata separately. An exhaustive original struct literal and the original parser are compile-tested, while nested external files verify the new return channel.
- `InputFileProvenance` lives in `preparation_input.rs`, rather than causing a new unused-type warning in the default binary's duplicate utility modules.

### 2.5 Toolchain, lockfile, and CI

- `rust-toolchain.toml` pins **rustc/cargo 1.98.0** with the minimal profile.
- `Cargo.lock` must be included in commits. Builds and tests use `--locked`; CI checks both index membership and that testing does not modify the lockfile.
- `.github/workflows/ci.yml` has default/OpenBLAS and clean no-OpenBLAS legs in Ubuntu 24.04 containers, with **4 CPUs, 8 GiB RAM, and no additional swap**. Cargo jobs, test threads, Rayon, OpenBLAS, and OMP thread settings are explicit.
- Both legs run the standard-library evidence checker and all-target release tests. The clean leg fails if OpenBLAS is already present; a feature-disabled host build is not treated as equivalent.
- System packages and Git are installed **before** `actions/checkout`, because the minimal container does not initially provide Git to the checkout action.
- Repository-wide formatting is not a CI blocker: the existing formatting diff is large and predominantly pre-existing. No repository-wide reformat was performed.

## 3. Verification

### 3.1 Focused checks and real outputs

After the final API changes, all targets passed `cargo check --release --locked --all-targets`. Focused regressions passed for:

- byte hashing and provenance headers in both library and binary;
- the original six-argument RRKM writer and the new stamped writer;
- the original exhaustive `PreparationSpec` literal and original parser;
- nested external distribution/profile files and their exact hashes;
- fixed solver metadata and the no-OpenBLAS default-CSE error versus explicit native full decomposition.

Real post-compatibility runs completed for a steady-state deck, a one-condition prepared deck with two external files, and the default binary. Direct inspection asserted exactly one provenance header in each of these eight outputs:

1. steady stdout, main CSV, and `_tables.csv`;
2. prepared stdout, main CSV, and `_tables.csv`;
3. default-binary stdout and `microcanonical_rates_new.dat`.

The checks independently recomputed deck/dist/rate hashes with Python `hashlib`, verified fixed solver fields and default-binary completion, and parsed 8 steady and 2 prepared numerical tables without metadata pseudo-tables. All steady/prepared stderr files were empty.

The original 70 cm⁻¹ C₂H₃ smoke deck was rejected by the intended Stage-1 one-grain-reservoir guard. For output testing only, a temporary 21 cm⁻¹ copy with a valid four-grain reservoir was used; no repository deck or collision parameter was changed to hide that rejection.

Finally, this command passed after all wording changes:

```bash
PYTHONDONTWRITEBYTECODE=1 python3 validation/check_validation_evidence.py
```

It recomputes stored evidence only; it is not a new simulation.

### 3.2 Definitive constrained suites

Both final suites used the same unchanged tree, `--release --locked --all-targets`, at most **4 CPU cores and 8 GiB RAM**, with a 1800 s timeout. The default command was:

```bash
systemd-run --user --scope --unit=marxus-stage3-definitive-default1 \
  -p MemoryMax=8G -p CPUQuota=400% \
  /usr/bin/taskset -c 0-3 \
  /usr/bin/env CARGO_BUILD_JOBS=4 CARGO_INCREMENTAL=0 \
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=4 \
  /usr/bin/timeout 1800 /home/peter/.cargo/bin/cargo test --release --locked \
  --manifest-path /home/peter/DevCode/MarXus/Cargo.toml \
  --all-targets -j 4 -- --test-threads=4
```

The no-default command was identical except for unit `marxus-stage3-definitive-nodefault1` and the added `--no-default-features` Cargo option.

| feature leg | target | passed | failed | time |
|---|---|---:|---:|---:|
| default/OpenBLAS | library | 466 | 0 | 293.01 s |
| default/OpenBLAS | `src/main.rs` | 84 | 0 | 1.69 s |
| default/OpenBLAS | deck example | 3 | 0 | 0.00 s |
| **default/OpenBLAS** | **total with tests** | **553** | **0** | — |
| no default features | library | 464 | 0 | 240.79 s |
| no default features | `src/main.rs` | 82 | 0 | 18.92 s |
| no default features | deck example | 3 | 0 | 0.00 s |
| **no default features** | **total with tests** | **549** | **0** | — |

Other example targets built and ran with zero tests each. Feature-gated test counts differ between legs. `git diff --check` also passed.

Four scoped independent review rounds were used. The last review reported **no high-confidence remaining issue in the scoped fixes**; this is not a claim that the whole scientific code is free of defects.

## 4. Remaining limitations

- Historical comparisons remain historical. Reference executable versions, OpenBLAS/package versions, model matching, and grid/tolerance/eigensolver convergence evidence are still required for a new predictive-validation claim.
- Runtime provenance does not prove which tree built an older binary. Missing metadata remains `unknown`; independent raw-CSV formats remain unchanged.
- The local no-default run was feature-disabled on a host that still has OpenBLAS installed. It is not clean-machine proof. The clean-image requirement exists in CI, but the GitHub workflow has **not been run remotely** during this work.
- `Cargo.lock` is present locally but remains untracked until included in a commit. The CI `git ls-files --error-unmatch Cargo.lock` check requires that eventual commit; no commit or push was made for this roadmap.
- CSE without OpenBLAS requires explicit `FullDecomposition` / `--eigen-solver full`. `CompareWithCse` still selects LAPACK internally and therefore remains a no-default limitation for Stage 4.
- The default binary's hard-coded demonstration/CLI migration, accumulated/partial output handling, FFT convolution, and memory-aware scheduling remain Stage-4 work. Sparse spectral methods, adaptive grids, collision extensions, and uncertainty quantification remain later roadmap items.
