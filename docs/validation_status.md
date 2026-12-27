# Validation evidence and provenance status

[← README](../README.md) · [Evidence checker](../validation/check_validation_evidence.py) · [CSE numerical fixes](cse_validity_fixes.md)

## 1. What “validated” means here

The repository contains three different kinds of evidence, which must not be conflated:

1. **Current implementation tests:** unit and regression tests run on the stated working tree.
2. **Historical external comparisons:** stored MESS/MESMER outputs and comparison CSVs. Unless their metadata say otherwise, the MarXus commit, dirty-tree state, and toolchain are **`unknown`**. Dates in a README do not identify a code revision.
3. **Current predictive validation:** a new model-matched run with recorded code/reference versions, decks, numerical settings, convergence evidence, and exclusions. No new MESS or MESMER simulation was run for this Stage-3 audit, so this document does not promote the historical comparisons to current predictive validation.

References to `reports/*.md` in the historical audit are untracked. The `reports/` directory is gitignored. The tracked validation READMEs and CSV files are the evidence used below. Missing historical provenance is left `unknown`; it is not backfilled from filenames or dates.

## 2. Acetyl + O₂ against stored MESMER results

Evidence: [`validation/acetyl_o2_mesmer/README.md`](../validation/acetyl_o2_mesmer/README.md), `comparison_table.csv`, and `exact_reference.csv` in that directory.

### 2.1 Reference versions are not uniform

The stored log headers identify the actual executor versions:

| stored reference | log version | precision / role |
|---|---|---|
| `example_AcetylO2/` | MESMER **7.1** | double-precision example |
| `qa_double_double/` | MESMER **6.1** | double-double QA reference |
| `tunnelling_zpe_eckart/` | MESMER **6.0** | double-precision tunnelling examples |
| `reservoir_sink/` | MESMER **7.1** | double-precision reservoir example |

Thus this is not a single-MESMER-7.1 benchmark. Model input equivalence and executor-version equivalence are separate checks.

### 2.2 Rate-coefficient ranges and exclusions

- For the **QA double-double** reference, the 20 compared entries other than the unresolved Int1 loss span **−2.14645% to −0.201336%**.
- **Int1 loss is excluded as unresolved:** its QA double-double deviation is **−29.3615%**, and the stored eigenvalue/precision-floor diagnostics explain why.
- The **+1.42235%** value belongs to Int1 → Int2 in the separate **double-precision example** reference. It is not an upper bound for the QA double-double comparison. In that same example reference, Int1 loss is **−68.8187%** and is also unresolved.
- Other decks and reference precisions have their own ranges and exclusions; they must not be merged into one blanket “−2.1 … +1.4% wherever resolved” claim.

### 2.3 Partition functions are different comparisons

- MESMER `qtot` versus the closed forms at 200/300 K has maximum absolute deviation **0.0006433121%** (below 0.001%). This is the comparison that supports the approximate 0.001% statement.
- MarXus cell-counted partition functions versus those closed forms at 250/298 K span **−0.3795952% to +0.002656707%**. Examples are Int1 **−0.1487805%** at 298 K and TS1 **−0.3413615%** at 298 K and **−0.3795952%** at 250 K.
- Therefore “MarXus reproduces MESMER's partition functions within 0.001%” is incorrect. The 0.001% statement concerns selected MESMER `qtot` values versus closed forms, not general MarXus/MESMER or MarXus/exact agreement.

## 3. ZZ-allyl + O₂ Case 2: model matching matters

**Which model to compare.** The evidence in this section refers to the historical September four-well calculation. The Workbench uses the April 2026 Case 1 and November 2025 Case 2 five-well inputs. See the [five-well comparison](../validation/ZZAllyl+O2_Gamma_five_wells/README.md) for the original MESS records, the separate G13 replays, the distinction between spreadsheet branching and net reaction, and the direct integration and grid checks. The CSE projection fails its validity criteria on both baseline grids. The comparison of overall product yields uses the full-grain final steady state.

Evidence: [`validation/ZZAllyl+O2_Gamma_Case2/README.md`](../validation/ZZAllyl+O2_Gamma_Case2/README.md) and its tracked comparison CSVs.

- The stored 2025 MESS log states **`TST level: E`**. The comparison deck therefore uses `TSTLevel E`; the current MESS source default EJ is a different model choice.
- With the deck left at EJ, the documented capture coefficient is **10.6% below** that E-level reference. This is a model mismatch, not by itself an implementation error.
- With the default exact Eckart transmission, the IEPOX + OH product shares are **12–18% above** MESS.
- With the model-matched `TSTLevel E` deck, Neufeld collision integral, and MESS semiclassical Eckart model, the best documented IEPOX + OH share agreement is **0.34–0.55% below MESS** (stored signed range **−0.546846 … −0.336964%**).
- In that same model-matched comparison, B4P5 k∞ is **+1.12809 … +1.15252%**, so “within 1.1%” is not a valid upper bound.
- Across every channel and direction, the signed high-pressure deviations span **−0.234662 … +1.70858%**. The largest absolute deviation is **1.70858% (B23)**, so a strict 1.7% bound is false; the per-channel extrema are listed in the validation README and recomputed by the evidence checker.
- These are model-specific historical comparisons, not a universal accuracy bound. Tiny/negative CSE entries and poor-separation conditions require their own exclusions.

## 4. C₂H₄ + HO₂ hindered rotors and electronic levels

Evidence: [`validation/c2h4_ho2_hindered_rotors/README.md`](../validation/c2h4_ho2_hindered_rotors/README.md), `rotor_comparison.csv`, `high_pressure_comparison.csv`, `rate_comparison.csv`, `electronic_levels_comparison.csv`, and `equilibrium_constants_comparison.csv`.

- The largest absolute difference in the **lowest nine rotor levels** is **5×10⁻⁶ kcal/mol**. Ground levels agree at the printed precision; this is not a claim of exact mathematical equality.
- With the MESS Eckart model, the documented absolute high-pressure deviations span **0.017182–0.388658%**. Individual CSE coefficients can deviate by about **3.2%** at poor eigenvalue separation; `WellCutoff` and kernel differences also affect λ₂.
- The electronic levels are **test levels, not physical parameters**. For the net P1 → P2 rate-coefficient *change* caused by those levels, the largest absolute MESS/MarXus difference is **0.50169 percentage point**, at 1000 K and 10 bar: MESS **8.97155%**, MarXus **9.47324%**. “The change of every rate coefficient is equal” is therefore too strong.
- For the equilibrium-constant *change* caused by the levels, the largest absolute difference is **0.001400579 percentage point**, at 2000 K: MESS **68.715449%**, MarXus **68.714049%**. “Identical” should be read only as agreement at the displayed precision, not exact equality.

## 5. C₂H₃ identities and below-floor exclusions

Evidence: [`validation/c2h3_mess_example/README.md`](../validation/c2h3_mess_example/README.md), `method_comparison.csv`, and `method_comparison_exclusions.csv`.

The resolved identity maxima apply at **750–2000 K**, where λ₁ is resolved. The stored C₂H₃ comparison marks **60 identity rows** below the double-precision floor and excludes them from the summary maxima. They are not passes. Important maxima among those excluded rows are:

| check | maximum absolute stored relative deviation | example condition |
|---|---:|---|
| I5 pulse conservation | **0.000703** (fraction, i.e. 0.0703%) | 300 K, 7600 Torr |
| I6 CSE loss balance | **2.265074** | 500 K, 2280 Torr |
| I7 `lambda_1 = k_uni` sum rule | **1.739×10¹⁰** | 300 K, 7600 Torr |
| E: inverse iteration versus LAPACK `k_uni` | **1.8645917×10⁻⁴** | 300 K, 76 Torr |
| I3: one-well CSE `k(W→P) = k_uni` | **1.8642441×10⁻⁴** | 300 K, 76 Torr |

The CSE capture-balance rows are also excluded by the same below-floor policy even where their stored deviation is zero. Exclusion is a statement about unresolved numerics, not a successful identity check. Higher precision, a better-conditioned formulation, or grid/model convergence evidence is required before using these conditions for validation.

## 6. Printed precision

`%.6g` means **six significant digits**, not seven. Several historical “7 printed digits” statements attached to such CSV data have been corrected to six. A zero deviation between two values rounded to six significant digits does not establish agreement to seven digits or exact equality.

## 7. Requirements for a new validation claim

A new external comparison should record:

- MarXus commit and dirty-tree state, package version, Rust toolchain, and OpenBLAS/package versions;
- reference executable version/revision and precision;
- input-deck hashes and all model choices (TST level, tunneling, collision integral/kernel, energy grid, reservoirs, solver);
- output provenance and machine-readable numerical settings;
- grid/tolerance/eigensolver convergence evidence;
- every excluded or unresolved quantity and the reason;
- the exact quantity, units, and whether a deviation is a relative fraction or percentage points.

The deck example's versioned output header automates part of this record: package and execution-toolchain versions, execution-tree revision/dirty state, effective numerical settings, and hashes of the deck and external prepared inputs. Each input hash covers the same bytes that are parsed. Its `runtime-execution-tree-and-toolchain` capture mode does not prove which tree built an older binary, and it does not replace the reference-executable version, OpenBLAS/package version, or convergence study. Clean pinned CI provides the stronger build/execution-tree match. See [Output provenance](../README.md#output-provenance).

[`validation/check_validation_evidence.py`](../validation/check_validation_evidence.py) uses only the Python standard library to recompute the values enumerated in its check functions and to test the stamped-table reader. It does not check every number in every historical README, and it does not turn historical outputs into a new validation run.
