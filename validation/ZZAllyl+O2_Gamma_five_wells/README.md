# Five-well Gamma comparison

This audit connects the two Z,Z-OH-allyl + O₂ examples to the original MESS output, the direct branching spreadsheets and the integrated master equation. The editable examples are in `examples/workbench`. The two entries each contain five wells, R, P1, P5, P7, nine connections and a constant G4 escape. No reduced network is used as an example or as a substitute overlay.

## Inputs and comparison

Case 1 uses the paired 19 April 2026 inputs and outputs, with B4P5 at 10.5, 11.5 and 12.5 kcal/mol above G2. The central 11.5 run matches the archived P5 workbook. The 2 December 2025 output is empty. The Case 1 B6P7 endpoints are G4 and P7 even though the label suggests G6. Keep these records as written.

Case 2 uses the 5 November 2025 five-ring input. The original 12.7 output contains one temperature and pressure, 300 K and 760 Torr. Three new MESS calculations with G13 cover the full grid of 270–330 K at 500, 600 and 760 Torr. The 11.7 and 13.7 variants change only the saddle energy within the molecular model. The earlier September output serves as a historical control in the audit. Every historical curve in the GUI uses the corresponding five-well source.

At 300 K and 760 Torr the overall percentages of eventual net reaction are

| Network | Product | Reconstructed from original MESS | MarXus, 21 baths | Relative difference |
| --- | --- | ---: | ---: | ---: |
| 1 | P5 | 0.2561045 | 0.2564607 | +0.1391% |
| 1 | P7 | 0.2214225 | 0.2213815 | −0.0185% |
| 2 | P5 | 2.469749 | 2.463773 | −0.2419% |
| 2 | P7 | 0.001533841 | 0.001529937 | −0.2545% |

Across both networks, three barrier settings and 21 baths each, the largest absolute relative difference in P5 or P7 was 0.65635% or less. This comparison uses the original April records for Case 1 and the new five-well replays for Case 2. The single original November result is an additional check. This is a regression comparison between models at specific discretizations. The last printed digits are provided for reproducibility.

## Definitions

1. Direct rates are signed MESS or CSE species-to-species coefficients in cm³ molecule⁻¹ s⁻¹. A well source instead has rates in s⁻¹. Retain the distinct escape column even where MESS labels it as a second G4.
2. Spreadsheet branching is 100 times the directed R → product coefficient divided by the sum of rates from R into the wells and P1, P5, P7. The workbook P5 columns from April and September agree with this definition over all 42 rows. P7 percentages use the same formula on the printed P7 rates. No P7 values were copied from P5.
3. For eventual MESS yields, solve the transient well system with all exits including return to R. Add well-mediated and direct rates before dividing by the total into P1, P5, P7 and G4 escape. The implementation and row scaling are in `originals.py`. This follows the earlier `validation/ZZAllyl+O2_Gamma_Case2/compare_with_mess.py` convention.
4. The primary MarXus result comes from the full steady-state grain equations for R. All 168 percentages for the four exits at the two central grids matched an independently integrated pulse at printed precision. The pulse uses Rodas4 with a unit entrance distribution and runs out to 10⁴ s. It shares the same grain model and molecular inputs.
5. The CSE results fail the projection diagnostics at all 21 baths per central network. Inspect the signs and warnings before considering interpretation. The Case 1 thermal G3 solve independently fails its residual tolerance. `ThermalFates Off` omits those additional thermal-source problems without deleting any well or relaxing the R-source check. The R products are identical with that option enabled or disabled.

## Resolution and provenance

At 300 K and 760 Torr the full temperature list selects 38 cm⁻¹ grains. Changing only that effective width to 9 cm⁻¹ moves the P5 and P7 yields by less than 0.50% relative. The last step from 14 to 9 cm⁻¹ changes both yields by less than 0.043% relative in either model. Increasing the upper excess from 44 to 54 kT at the reference width leaves the printed values unchanged. These local tests do not establish convergence at the extremes of the grid.

See `provenance.json` for the working-tree fingerprints, compiler and reference build used for this comparison. Historical executable revisions that cannot be established from the original output remain unknown. The reported agreement concerns the selected products and conventions. It does not validate all signed CSE coefficients or predict experimental uncertainties.

## Independent reproduction

Keep the original MESS files read-only. The checkout already includes the four byte-preserved inputs and seven compact reference tables in `examples/workbench/references`. With only Python 3.10+ and the local package, check all embedded calculations including the directed products and their reference grids. Pass `--solver` to repeat every example as well.

```bash
cd /home/peter/RunQuantumChem/MarXus
export SRC=/home/peter/DevCode/MarXus
export SOLVER="$SRC/target/release/marxus"
python3 "$SRC/examples/workbench/verify.py"
```

For the full local audit, use Python with NumPy and Matplotlib, an unmodified 2020 Argon MESS build, the Gamma folders including the archived workbooks and a fresh output directory. Set `MESS` to an existing compatible executable to skip the build. The optional helper uses local GCC, CMake, OpenBLAS and the indicated MESS environment. Run the jobs sequentially under the four-core and 8 GB budget. The MESS replays request three OpenMP workers and the solver runs request at most two.

```bash
export PY=/home/peter/.venvs/science/bin/python
export GAMMA=/home/peter/Dropbox/Research_Leuven/MESS_kinetics/Gamma_channel_2025
export G="$(mktemp -d "$PWD/gamma-check-XXXXXXXX")"
export MESS_SOURCE="$(dirname "$GAMMA")/Source_from_Argon_2020/MESS"
export MESS_DEPS=/home/peter/miniforge3/envs/MESSenv
export MESS="$G/zz-mess-build/mess"
V="$SRC/validation/ZZAllyl+O2_Gamma_five_wells"
bash "$V/build-reference.sh"
bash "$V/replay.sh"
```

- `sources.csv` records the SHA-256 values and output completeness of the archived inputs. `originals.csv` contains 240 condition records from 13 nonempty outputs.
- `model` and `extended` hold generated input adapters. The script compares the eight distributed inputs byte for byte. Additional controls are written only under the calculation directory.
- `mess20` holds the new MESS runs. The 2020 reader requires species before barriers. The adapter moves complete blocks and checks that every line is present. Auxiliary file, hot-state and time-history requests are omitted. Source model records, including signs, are retained.
- `comparison/comparison.csv` contains four exits per matched condition. Filter by network, original or replay, B4P5, temperature, pressure and product. `Nov_single` uses the one-bath MarXus grid. `Sep` identifies historical controls only. `Case1` and `Case2` are the full Workbench examples.
- `comparison/channels_kcal_mol.csv` records endpoint energy gaps, the supplied depths and the differences. Classical Eckart depths need not equal E + ZPE gaps. Confirm B6P7 connectivity, B313, B4P1 and B4P5 depths in Case 1 and B36 depths in Case 2 before refitting.
- `comparison/pulse_check.csv` checks all final exit percentages. `pulse_300K_760Torr.csv` records amounts per unit pulse. `P5-P7-pulse.png` scales each product to its own final value, so the plot compares formation times.
- `comparison/resolution.csv` changes the grain width at fixed upper limit and the upper limit at fixed grain width. The 300 K inputs keep the original kinetic model intact.
