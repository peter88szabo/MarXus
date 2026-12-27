# Workbench examples

Press **Alt+0**, choose an example, then press **Run example** to calculate or **Load example** to edit it first. F6 checks the loaded copy and F5 runs it. **View results** opens the stored calculation without changing the current document. The 16 runnable entries include 22 input and output pairs when the Gamma scans and CSE calculations are counted separately. The library also offers 11 original validation inputs and four PES-only entries.

These teaching calculations exercise four master-equation methods. A successful calculation checks the workflow. Assess graining, input data, physical assumptions and method validity separately before using a rate in a mechanism.

## Multiwell potential energy surfaces

Open **Start → Multiwell examples** or press **Alt+0 → Multiwell**. The first two entries are the full Z,Z-OH-allyl radical (C₅H₉O₃) + O₂ networks. Both connect G2, G3, G4, G6 and G13 to R, P1, P5 and P7. Search accepts `ZZ`, `Z,Z-OH-radical+O2`, `G13` and `B6P7`.

Click the diagram or **View full PES**. Use the system picker at the top to switch examples. **All channels** shows the entire network. Hover over a label to trace its links. Select a barrier to isolate one reaction. **Show all channels** restores the whole graph. **Connections** lists both endpoints and the barrier model even when a saddle energy is unavailable. These actions leave the active input, its results and saved systems untouched.

| System | Wells | Fragment channels | Connections | Fixed E + ZPE levels | Available as |
| --- | ---: | ---: | ---: | ---: | --- |
| Z,Z-OH-allyl + O₂, Case 1 | 5 | 4 | 9 | 17 | April 2026 model, product yields, barrier scan and CSE rates |
| Z,Z-OH-allyl + O₂, Case 2 | 5 | 4 | 9 | 16 | November 2025 model with G13, product yields, barrier scan and CSE rates |
| Acetyl + O₂ at 298 K | 2 | 3 | 4 | 6 | MESMER-derived inputs with two dummy exits, runnable variant |
| [Vinyl + O₂](surfaces/c2h3o2.json) | 8 | 9 | 19 | 33 | PES only |
| [C₃H₃ isomers](surfaces/c3h3.json) | 6 | 4 | 16 | 20 | PES only |
| [Nitromethane](surfaces/ch3no2.json) | 4 | 5 | 10 | 14 | PES only |
| [Ethyl + O₂](surfaces/c2h5o2.json) | 2 | 5 | 7 | 10 | PES only |

**Reading the diagram.** The ordinate is the input zero-point-corrected energy minus the selected reference, multiplied by 4.184 for kJ/mol. For example, with R as zero, the Case 1 values for G2, B23 and P5 are −16.40, +3.10 and −28.90 kcal/mol. None of these levels receives a second ZPE correction. Horizontal placement reduces overlap and has no physical scale. Splines and straight lines represent connectivity. Only a horizontal bar represents an assigned energy. A crossing of two curves does not create another state.

**Channel models.** B12 connects R and G2 without a unique tight saddle. B6P7 connects **G4 and P7** in Case 1, but **G6 and P7** in Case 2. The plot follows the supplied endpoints. In Case 2 B6P7 is also a phase-space channel. Dashed links identify connections without a single fixed tight saddle. Escape rates are listed in s⁻¹. Dummy exits are identified by name in the key without assigning them a zero energy.

**Provenance.** The four additional MESS surfaces contain energies and connectivity only. The original inputs use external Rotd files, variational paths or other models outside the supported MarXus kinetics input. Each JSON file records its source filename, SHA-256, E + ZPE values in kcal/mol, the explicit barrier endpoints and the type of connection. A null value means no unique fixed energy was assigned. In particular a tabulated-core offset is not a transition-state energy. To check the records against the corresponding MESS examples, set `EX` to this directory and `MESS_EXAMPLES` to the directory containing the four original example subdirectories, then run the following command from a calculation directory.

```sh
python3 "$EX/surfaces/extract.py" "$MESS_EXAMPLES" --out "$EX/surfaces" --check
```

## Five-well Gamma calculations

Use **Start → Case 1** or **Case 2** and press **Run example**. Press **Load example** to work on a copy or **View results** to inspect the stored numbers immediately. Each family has one entry. Select **CSE rates · diagnostic** in **Examples** for a separate, slower eigensolve. The original, unchanged input is available under **Original MESS input**.

The two networks include R and the channels P1, P5 (IEPOX + OH), P7 (hemiacetal + HO₂) and G4 escape. The table gives percentages of eventual net reaction at 300 K and 760 Torr. The MESS columns use independently reconstructed eventual yields from the signed species tables.

| Five-well network | MarXus P5 (%) | MESS P5 (%) | MarXus P7 (%) | MESS P7 (%) |
| --- | ---: | ---: | ---: | ---: |
| [Case 1](zz_case1_steady.inp) · 19 April 2026 | 0.2564607 | 0.2561045 | 0.2213815 | 0.2214225 |
| [Case 2](zz_case2_steady.inp) · 5 November 2025 | 2.463773 | 2.469749 | 0.001529937 | 0.001533841 |

**Compare the same quantity.** Choose **Overlay MESS** for a matching input. The original Case 1 output covers all 21 baths. The November Case 2 output has exactly one bath. Its separate **MESS replay** uses the five-well model on all 21 baths. No graph substitutes data from the earlier four-well calculation. Each source retains its actual sample grid. A match requires the input digest and model settings in both MarXus CSVs.

- **Product yields · overall** integrates the R source through all wells. Remove return to R from the final denominator and count escape in that denominator.
- **Direct rates** in [Case 1 CSE](zz_case1_cse.inp) or [Case 2 CSE](zz_case2_cse.inp) select k(R → P) in cm³ molecule⁻¹ s⁻¹. A direct coefficient omits subsequent reaction through stabilized wells.
- **Spreadsheet %** uses 100 k(R → P) divided by the sum of rates from R into the five wells and P1, P5 and P7. It excludes escape, R itself, capture and loss. This differs from the solver's prompt normalization. The original spreadsheets tabulate P5. P7 follows the same convention using the MESS output column.
- **Long-time %** reconstructs the projected CSE fates. The CSE status is invalid at all 21 baths in each baseline. Signed coefficients, cancellation and poor resolution affect this projection. Preserve these values as diagnostics. Use the independent final steady state for the default comparison.

**Model choices.** The inputs keep the original geometries, level energies, frequencies, degeneracies, tunneling parameters and connections. The adapters request the MESS exponential kernel, the MESS Eckart convention and the logged PST level E explicitly. They omit legacy requests for hot-state distributions, eigenvectors and time-history files. In Case 1, `ThermalFates Off` omits extra Boltzmann-source solves because the independent G3 source fails the residual check. Every well remains in the R calculation. No residual tolerance was relaxed.

**What to check in the source.** The Case 1 B6P7 record names G4 even though its mnemonic and its 14.7 kcal/mol Eckart depth suggest G6. Its height above G4 is 16.1 kcal/mol. B4P5 retains the two supplied depths, 17.0 and 23.0 kcal/mol, as the saddle changes. The 11.5 kcal/mol saddle lies 18.0 and 24.0 kcal/mol above the respective E + ZPE endpoints. Confirm the intended connectivity and depth convention before altering either. Classical Eckart depths need not equal zero-point energy differences.

The `references` folder contains byte-preserved original inputs with a `.mess` extension and compact CSVs of signed and derived MESS values. See the [product curves](results/P5-P7.png), [pressure scan](results/P5-P7-pressure.png) and [barrier scan](results/B4P5-scan.png). Run `python3 "$EX/results/plot_products.py" --root "$EX" --output .` in a calculation directory to regenerate the PNGs with Matplotlib.

## Six comparisons

| Study | Inputs | Checkpoint from the bundled run |
| --- | --- | --- |
| Barrier sensitivity | [Baseline](../workbench_branches.inp) and [raised TS1](raised_ts1.inp) | For this fictitious reaction, raising TS1 from 2.50 to 3.50 kcal/mol changes the P1 fraction from 50.01456% to 34.14545% at 800 K and 1 atm. The denominator is eventual net reaction of R. |
| Initial preparation | [Cold](cold.inp), [bath-temperature control](equilibrium.inp), [entrance flux](entrance.inp) | At 1 ns the cumulative returns to H + C₂H₂ are 1.337293 × 10⁻¹¹, 3.513068 × 10⁻⁵ and 0.9205622 units. These are amounts out of one initial unit. |
| Barrier transmission | [Thermal grid](thermal_grid.inp) and [Eckart](eckart.inp) | At 1000 K and 1 atm the thermal decay rate changes from 14,507.61 to 16,144.62 s⁻¹. The two grids use identical molecular data apart from the tunneling block. |
| Electronic state counting | [Hindered rotors](hindered_rotors.inp) and [added levels](electronic_levels.inp) | At 1000 K and 1 atm the thermal decay rate changes from 1.450208 × 10⁸ to 1.377133 × 10⁸ s⁻¹. The extra electronic levels are artificial tests. |
| Case 1 · B4P5 | [10.5](zz_case1_low_steady.inp), [11.5](zz_case1_steady.inp), [12.5](zz_case1_high_steady.inp) kcal/mol above G2 | At 300 K and 760 Torr P5 decreases from 0.77645% to 0.25646% to 0.08166%. |
| Case 2 · B4P5 | [11.7](zz_case2_low_steady.inp), [12.7](zz_case2_steady.inp), [13.7](zz_case2_high_steady.inp) kcal/mol above G2 | At 300 K and 760 Torr P5 decreases from 6.11593% to 2.46377% to 0.84620%. Both off-center G13 inputs are new sensitivity calculations. |

For the preparation study, each input has a unit initial population of W1 and no continuous source. The bath is 1000 K and 1 atm throughout. The two Boltzmann inputs populate energy grains at 300 and 1000 K respectively. The entrance distribution weights the 1000 K grain populations by the grain-specific dissociation rates before normalizing. This preferentially populates reactive grains. Select **Log Y** to separate the two Boltzmann traces at early times. Very small numerical values require a tolerance study before quantitative interpretation.

## Five more starting points

| Input | What to try |
| --- | --- |
| [Thermal dissociation](../workbench_c2h3.inp) | Inspect the Olzmann steady state at 1000 K and 1 atm. Compare the thermal rate `k_uni` with the steady-state loss coefficient `k_tot`. |
| [Pressure scan](pressure.inp) | Follow the same rate from 0.01 to 100 atm using nine pressures. |
| [Stabilization](absorbing.inp) | The intermediate steady state uses a boundary 10 kBT below the lowest threshold. About 6.01% of formed adducts stabilize. |
| [Pulse, feed and bath jump](pulse_feed.inp) | At 1 ms, initial amount + impulse + feed gives 1 + 0.5 + 1 = 2.5. Compare this with the sum of population and cumulative exits. The 1 ns pulse is instantaneous in time and Gaussian in energy. |
| [Acetyl + O₂](acetyl.inp) | Follow two wells at 298 K in He. At 200.72 Torr about 57.35% of adducts reach the Int1 stabilization boundary. |


## Source and limitations

- The C₂H₃ inputs use the molecular data and illustrative collision parameters of `examples/c2h3_chemical_activation.inp`. The two Start inputs are one directory above this file. The Eckart parameters come from `validation/c2h3_mess_example/input/c2h3_tight_short.inp`. The pulse and feed case adapts `examples/c2h3_prepared_experiment.inp`, uses a 15 cm⁻¹ grain and samples eight times per decade. Its explicit bath segments supersede the static condition list.
- The C₂H₄ + HO₂ inputs derive from `validation/c2h4_ho2_hindered_rotors/input/`. Both omit tunneling. W2 has two exits, so total thermal loss cannot by itself determine the reverse entrance rate. The Workbench flags and omits the ambiguous association series.
- The acetyl input derives from `validation/acetyl_o2_mesmer/input/acetyl_o2.inp`. It keeps the inverse Laplace transform (ILT) entrance, omits the interconversion tunneling block and uses a 12 cm⁻¹ grain with an absorbing boundary. It illustrates the model and does not reproduce the original MESMER calculation.
- **Archived comparison** in the relevant original inputs shows the checked-in MESS and MESMER tables independently of the teaching decks.
- Removing tunneling changes the physical model. These illustrative variants avoid reactive grains in a thermal reservoir without relaxing the solver checks. The unmodified sources are available under **Original inputs**.

## Reproduce the results

The GUI embeds both the inputs and the two CSV files per runnable calculation in [results](results/). The input stem identifies the pair. The files retain the solver's numeric values, method settings and input SHA-256. Input paths in provenance were reduced to filenames. Editing an input in the Workbench leaves its stored baseline unchanged.

From a calculation directory, set `EX` to this folder and use the release binary. The standard library Python script checks exact input hashes and comparison checkpoints. The optional replay creates a unique subdirectory under the current working directory, runs each selected deck sequentially with two cores and compares every printed CSV row, including column names. A different numerical backend can change the last digits. Inspect any discrepancy in the saved replay folder.

```sh
EX=/usr/share/doc/marxus/examples/workbench
python3 "$EX/verify.py"
python3 "$EX/verify.py" --solver "$(command -v marxus)" --case thermal_grid --case eckart
python3 "$EX/verify.py" --solver "$(command -v marxus)"
```

With a source checkout, set `EX` to its `examples/workbench` directory and pass the path to `target/release/marxus` as the solver. The two branching inputs use the full LAPACK decomposition in the default OpenBLAS build. The GUI selects the native full solver for editable copies on builds without OpenBLAS.
