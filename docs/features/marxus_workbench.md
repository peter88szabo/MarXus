# MarXus Workbench

The native Rust/egui Workbench opens an input, lets you inspect the network and launches the MarXus command line on a copy. Default builds include the `gui` feature. The Workbench and the solver share one executable, `marxus`.

```sh
marxus                                     # Start with no open file
marxus --gui path/to/experiment.inp         # Open for editing
marxus --gui path/to/project.marxus.json    # Restore a project
marxus --input path/to/experiment.inp       # Run directly in the terminal
```

Opening an input in the Workbench never starts a calculation. A build with `--no-default-features` is CLI-only.

## Example library

Choose **Run example** or press **F5** on Start or in **Examples**. Every example includes the molecular data and calculation settings needed for a fresh master-equation run. The Workbench checks the selected input and starts the solver in a new run folder. **Load example** opens the same input for editing. The unsaved-changes prompt protects the current document.

Open the offline library with **Alt+0**, **File → Examples** or **Browse all examples**. Use **Ctrl+F** to search by formula, well, barrier or filename. For example, `C2H3` also finds C₂H₃. An exact filename selects the corresponding calculation, including a specific barrier height.

- **All** lists 16 entries covering 22 calculations. The two five-well systems group their barrier scans and CSE calculations in the same row.
- **Multiwell** shows the two five-well Z,Z-OH-allyl + O₂ networks and the two-well acetyl + O₂ model at 298 K.
- **View full PES** opens an interactive diagram of the exact input selected for **Run example**. Click the preview to open the same view. Hover over a label to follow its connections. Choose a channel under **All channels** to isolate it. **Show all channels** restores the whole graph. Dashed links represent connections without a single tight saddle. The legend names dummy exits without placing them on the energy axis.
- **View results** opens the stored output in the interactive plot editor. **Compare runs** overlays two or three members of a study. These views leave your working document and run history unchanged.
- **Comparisons** groups six studies by the physical input that changes. Select an individual variant by name. When several curves come from different inputs, use **Load or run…** to choose which one to run.

### Z,Z-OH-allyl + O₂

Each family occupies one row in the library. **Product yields** opens the five-well steady-state calculation. **CSE rates · diagnostic** gives the signed rate matrix from the same five wells. The two versions preserve the supplied B6P7 endpoints, G4 in Case 1 and G6 in Case 2. Choose a height under **B4P5 above G2 (kcal/mol)** to select a yield calculation. **Preview MarXus input** shows the exact input used by the diagram and solver. Case 1 uses the April 2026 model at 11.5 kcal/mol above G2. Case 2 uses the November 2025 G13 model at 12.7 kcal/mol above G2.

**View results** and a fresh run both select P5 and P7 at 760 Torr. Case 2 starts on Log Y so the smaller yield remains visible. Click **P5 + P7** to restore the pair. Select the bath above the graph to read both values. **Values at** aligns the numbers across runs. Change the pressure checkboxes or switch to **Pressure** for isotherms. The readout only offers conditions actually shown. Use **Overlay MESS** to add the matching original reference. The original G13 record is one point at 300 K and 760 Torr. Its separate replay covers the full grid.

**Spreadsheet %** under CSE uses direct transitions from R to other molecular species including wells, with the separate escape column omitted. The final steady-state yields include subsequent reactions and normalize after excluding return to R. Projected CSE coefficients fail numerical or physical validity checks in these cases. Inspect the warnings before interpreting the reported values.

**Compare 3 runs** shows the B4P5 scan. The April inputs give three original heights. For Case 2 the additional heights are new sensitivity calculations using the same five wells and fixed Eckart depths. Use the editable copy and **Systems & runs** for another parameter set.

### Change B4P5 from the Case 2 plot

1. Choose **Edit barriers** above the plot. Select **B4P5** in the list or type `B45` in the filter. The input name remains `B4P5`. **Edit species** shows the full list and **Edit input** opens the input text.
2. Change **ZeroEnergy [kcal/mol]** from `12.7` to `11.7`. In Case 2 the input zero is G2 and G4 lies at −3.1 kcal/mol. This edit lowers the saddle from 15.8 to 14.8 kcal/mol above G4. Both Eckart well depths stay fixed, as in the bundled sensitivity scan.
3. Use **Apply & run** (F5) to validate the input and calculate a new set of results. To review the change first, choose **Apply changes** and **Input text**. Use **Back to plots** to revisit the earlier curves or **Save** to keep an editable input file. Each run has its own folder.

When viewing stored results, these controls open a working copy of the plotted input. An archived run supplies its physical settings and auxiliary files. The copy uses the current workbench solver, core count and output folder. For comparisons choose **Edit plotted input…** and select the run or example to edit. Opening a different input prompts you about unsaved changes.

The sidebar always leads to the current working input. If the editor is empty and the plot has a single source, **Species & barriers** and **Source editor** open that input for you. After **Back to plots**, reopening the same input retains your edits. The curves still represent the original calculation until you run again.

To compare a modification with a stored baseline, open a copy, change a parameter and press F5. In **Results → Plots & export**, choose **Overlay examples…**, select one or more references and choose **Done**. Reference curves carry a **Stored** prefix. The data CSV identifies them by input filename and the label **Stored example**. Check the species identities, units, bath and normalization before comparing. The plotted samples stay on their original grids. Use **Clear** in the overlay menu to remove the references. **This run only** clears them too.

The [input catalog and checkpoints](../../examples/workbench/README.md) include all runnable filenames, data sources and instructions for independent replay. The packaged copy is under `/usr/share/doc/marxus/examples/workbench/` on Debian systems.

## A first calculation

1. For an immediate result choose **Start → Run thermal example**. To inspect the input first, choose **Examples → Thermal dissociation → Load example**. This creates a fresh, editable copy of the [vinyl radical example](../../examples/workbench_c2h3.inp). It has one well, one barrier and one dissociation channel. All molecular data are included.
2. Select **B1** in the network or on the energy diagram. Compare its energy with **W1** and **P1**. **Open form** shows the molecular input. **Show source** highlights its declaration.
3. In **Conditions**, inspect the 1000 K bath, 1 atm pressure and effective 40 cm⁻¹ grain. In **Calculation** the selected method comes from the input. Leave the defaults for this first run.
4. Use **Check** (F6) to assemble the model. Check the reactant, energy grid, background calculation settings and output folder. **Run** (F5) performs a fresh check and launches the solver.
5. In **Results → Overview**, inspect the thermal rate `k_uni`. **Tables** shows the values for the selected channels. Choose **All solver tables** to open the full output. **Log & files** shows the run folder and solver log.

For a sweep, choose **Start → Pressure scan → Run example**. The first graph shows the thermal loss rate over nine pressures at 1000 K. Select a single condition for its other observables. These two inputs use illustrative collision parameters and omit tunneling. The **Barrier transmission** comparison includes an Eckart model. Check molecular parameters and convergence before using any rate in a mechanism.

## Compare two parameter sets

A **system** is an editable project. Each **run** is a separate record of the input, auxiliary files, settings, log and output at the time of execution. A single system can have many runs. You can compare completed runs without reopening any input.

Choose **Start → Barrier sensitivity** to explore the stored comparison. To repeat it using your own systems, follow these steps.

1. Choose **Examples → Branching study → Load example**. This [illustrative network](../../examples/workbench_branches.inp) has a common entrance R, the well Adduct, and two competing exits to P1 and P2. Its spectra and energies are fictitious.
2. Open **Systems & runs** (Alt+9). Enter `Baseline` and choose **Save as system**. Run with F5. The example uses five temperatures from 600 to 1000 K and three pressures of 0.1, 1 and 10 atm.
3. Return to **Systems & runs**. Beside Baseline choose **Duplicate…**, name it `Raised TS1` and choose **Create copy**. To branch from an exact past calculation, use **Duplicate…** in Run history instead.
4. In **Species & barriers** choose TS1. Change its zero energy from 2.50 to 3.50 kcal/mol. Choose **Apply changes**, save with Ctrl+S and run again. A single energy edit in this deck changes only the numeric token. You can give each calculation a **Run label** before execution.
5. Check both completed runs in **Run history**. Choose **Plot selected** and **Compare energies**. TS1 rises by 1.00 kcal/mol. Measured from Adduct, the barrier increases from 26.50 to 27.50 kcal/mol. Measured from P1, it increases from 8.50 to 9.50 kcal/mol. Select **Show unchanged** to see the other levels.
6. In **Plots & export**, select **Yields · CSE long-time total**, **Temperature**, both R → P1 and R → P2, and only **1 atm**. Four curves should appear. Use **Bars** and select 800 K to compare a single bath.

| 800 K and 1 atm | P1 | P2 |
| --- | ---: | ---: |
| Baseline | 50.01456% | 49.98544% |
| Raised TS1 | 34.14545% | 65.85455% |

These CSE fractions use the eventual net reaction of R as their denominator. The P1 share falls by about 15.87 percentage points. Change the observable to **Capture, return & net rates** and inspect R capture. Changing the exit saddle leaves the entrance capture curve coincident in this example. Hover over a marker to see both runs.

**Open** loads a system for editing. **View** reads a past result and leaves the active input intact. Changing a system later leaves earlier snapshots unchanged. **Refresh** discovers runs written by other windows. **Change folder…** changes the catalog and the destination for new runs. Previous files stay in place. The same path is editable under **Calculation → Execution**.

## Compare initial populations

For an immediate overlay, choose **Start → Initial preparation**. To repeat the calculations yourself, use **Run example** on the **300 K preparation** or **Entrance preparation** card on **Start**. **Results → Overview** offers the other input. Open it and press F5 again. **Compare starts** opens automatically after both runs. Choose **Open 1000 K control** and run once more to separate the effects of preparation temperature and flux weighting.

Each calculation places one unit in W1 at time zero. No further source feeds the well. All use the same bath at 1000 K and 1 atm. The cold and warm starts populate the well according to Boltzmann distributions at 300 K and 1000 K. The thermal entrance weights each bath-temperature probability by its reverse rate to P1 before normalization. The individual labels and result folders identify the source of each curve.

| Display | How to read it |
| --- | --- |
| Y at 1 ns | Cumulative fraction returned to H + C₂H₂ by the same time in all runs. The table shows percentages. Values below the relative signal floor are marked. |
| Agreement t* | First observation where the direct and reduced populations and cumulative exits satisfy the solver's criteria for every remaining observation. This depends on the output grid and horizon. |
| Y at t* | Fraction returned by each run's own agreement time. A late agreement can follow considerable prompt redissociation. |
| First 100 ns and Log Y | Limit the plotted time interval or reveal small returns. Nonpositive samples are omitted on logarithmic axes. The table still records the original sampled comparison. |

The plots use the sampled direct trajectories in the current window. The comparison accepts the unedited built-in inputs and standard run settings, with a choice of output directory. Checked, complete results must share the same 289 observation times. Editing a deck or using other physical settings leaves individual results available through normal runs. Closing the window clears the guided comparison. Each completed run stays on disk.

To compare saved traces after a restart, open **Systems & runs**, check the three calculations and select **Plot selected**. Choose **Cumulative yields over time**, **Time** and **W1 → P1**. The first graph uses the actual amount returned from the initial unit. Multiply by 100 for the percentages above. **Log Y** separates the two Boltzmann starts at early times. The linear view makes the magnitude of the return easier to see. With these examples, **Export data CSV…** writes all 867 points.

The [CSE agreement test](cse_validity_in_time.md) describes the solver criterion. For the input syntax see [prepared experiments](prepared_experiments.md), [energy distributions](preparation_distributions.md) and [time profiles](source_time_profiles.md).

## Build or edit a network

**Open…** accepts an input or a Workbench project. You can also drop a file, paste its local path, paste source text into a blank input or choose **New model**. An input with a syntax error opens in **Source editor**, where the parser message and original text stay available. **Refresh preview** parses the current text. Leaving the page also refreshes it.

### Potential energy surface

**Network & PES** draws the applied E + ZPE levels. A well or tight transition state uses its corrected `ZeroEnergy`. A bimolecular channel uses the corrected `GroundEnergy` of the pair. The input conventions below determine whether a zero-point correction has already been included. A display change never adds a second correction.

- In **Reference** choose a species or saddle from the scrollable list. **Automatic** uses the declared printed reference, otherwise the reactant pair if available, otherwise the input zero. **Input zero** retains the original origin. The plotted value is the level minus the chosen zero, in kcal/mol or kJ/mol. One thermochemical kcal/mol equals 4.184 kJ/mol. The shift leaves the deck and kinetic reactant unchanged.
- Names appear below wells and pairs and above transition states. Each energy appears on the outer side of the name. Drag either line to move a card. Right-click for separate name and energy placement, font settings and energy precision. The horizontal level stays at the calculated value. Light dashed leaders point to displaced cards.
- Choose **Splines** or **Straight lines**. The links show connectivity. Neither their shapes nor horizontal spacings represent path lengths, barrier widths or tunneling. Colors associate the two sides of each reaction. For long links the program adjusts the curvature to avoid unrelated levels where possible. A crossing is only a crossing.
- Missing ground energies and kinetic channels without a fixed saddle are identified explicitly. Dashed reaction links join known endpoints when there is no tight saddle. Use **Connections** for the full topology. Isolate a channel in the selector or search for a species below the diagram. On wide networks **Fit** and **Full size** affect the preview only.
- Click a level to inspect it. Use **Edit** or **Open form** to change molecular data, or **Show source** to jump to its declaration. Right-click a title or axis to format the figure. See [Edit and export a figure](#edit-and-export-a-figure).

**Species & barriers** and **Conditions** share one set of edits. This lets you add a well, connect it and set its conditions in a single transaction. **Apply changes** builds the candidate text, parses it and constructs a replacement editor. Success changes the in-memory input. **Save** writes it to disk. **Apply & run** (F5) on either form applies both sets of edits before checking and launching. A failed edit leaves the previous input intact and the draft available for correction. **Discard** restores both forms to the last applied state. While edits are pending, the preview and results describe the applied input. Source editing, Save and Check remain locked.

### Conditions and numerical resolution

Enter temperatures in K and pressures in the displayed unit. Lists accept spaces or commas. Under **Generate temperature and pressure ranges** choose linear or logarithmic spacing with a point count, or a fixed step dividing the range exactly. The preview includes both endpoints. Choose **Use temperature list** or **Use pressure list**, then **Apply changes**. The preview alone leaves the applied conditions unchanged. A sweep combines every temperature and pressure. A prepared experiment can instead describe an explicit [bath history](bath_history.md). The pressure selector converts values, so editing 1 atm as 760 Torr leaves the physical pressure unchanged.

The code uses fine counting cells and wider master-equation grains. For the standard 1 cm⁻¹ cells, the nominal width in cm⁻¹ is `EnergyStepOverTemperature × 0.69503476 × min(T in K)`. The builder rounds the width to whole cells. Changing the lowest temperature can change the grid. Enter a desired width in cm⁻¹ and select **Use width** to calculate the ratio. **Apply changes** is still required. The model energy limit and excess-energy settings control the upper end separately.

**Check & run → Test other widths** tries assembly on copies, leaving your input intact. Hover over a failed row for its reason. **Use** changes only the ratio in the open input. Check again and compare the actual quantity of interest on multiple grids. Assembly alone cannot establish convergence. The memory estimate covers one dense double-precision matrix. Additional workspaces, queued results and parallel conditions cost extra memory.

Conditions also include exponential-down and stepladder relaxation, Lennard-Jones parameters, the kinetic **Reactant**, the printed energy reference and display units. A printed reference shifts energy labels. The active reactant determines the incoming channel for a thermal entrance. Existing `Preparation` blocks are protected in the forms. Use **Show preparation** or **Source editor** for explicit populations, sources and time profiles.

### Molecular inputs

Use **+ Add** for a well, bimolecular species or a tight, phase-space-theory (PST) or inverse-Laplace-transform (ILT) barrier. Connect the barrier to two endpoints. New names are editable. Existing names stay fixed because other input sections may refer to them. Deletion checks barriers, reactant and energy references, preparation distributions, fragment-well and excess-fragment relationships, and the project's reactant override.

- Choose either geometry with manual entry or standard/headerless XYZ import, or one or three rotational constants with mass. Unit selectors convert the displayed quantities.
- Enter raw frequencies separated by commas, semicolons, whitespace or newlines. The model applies `FrequencyScalingFactor` once. **Set all** is an explicit bulk action.
- Set symmetry, chirality and ground-state electronic degeneracy separately. Energy displays support cm⁻¹, kcal/mol, kJ/mol, Hartree and K. The written deck uses units accepted by the parser.
- **E + ZPE** uses the entered value directly. **Electronic only** adds harmonic zero-point energy (ZPE) when you choose **Apply changes**. The correction uses unscaled frequencies by default. You can also choose scaled frequencies. A bimolecular bare energy includes both fragments' corrections. Internal rotors preclude an automatic harmonic ZPE conversion.
- A well can have an energy-independent pseudo-first-order escape sink in s⁻¹.
- A tight transition state accepts an imaginary frequency, optional Eckart tunneling, two positive well depths and an implementation override. Wigner, Bell and Skodje–Truhlar are unavailable in this path.
- PST accepts the two fragment geometries, symmetry, potential parameters, TST level and conserved modes. ILT supports direction, preexponential, temperature exponent, reference temperature, activation energy and zero energy. Changing direction clears the incompatible preexponential.

Click a level on the PES to select it. Press **Edit** beside its name or **Open form** in the inspector. In **Species & barriers** you can change the energy, geometry, symmetry, frequencies and model parameters supported by that species. Comments and blank lines in an input no longer lock the form. When changing a value, the editor preserves the surrounding text where it can identify the original field. Structural changes, such as adding tunneling, can reformat the edited block while retaining its comments.

For species with extra physics, **Edit parameters** displays the numerical values in their original units. For example, P5 in Case 2 has two electronic levels in its OH fragment. Its pair ground energy, OH vibrational frequency and both levels can be changed here. A hindered rotor also exposes the samples of its periodic potential. Keep the atom order, number of levels and array lengths fixed. **Apply changes** verifies the candidate input. **Discard** restores the last applied values. Use **Show source** to change the structure of an advanced model or reach an unsupported field. Duplicate global settings, ambiguous collision sections and misplaced top-level instructions can prevent a form from loading.

## Select a calculation

The highlighted card uses the input's method unless you explicitly select another one. **Use input method** clears a method override. **Reset overrides** clears physical and method overrides while preserving the program, run root, core count and result buffer. A missing method needs an explicit choice.

| Method | Question | Inspect |
| --- | --- | --- |
| Thermal rates | How fast is thermal loss in the final steady-state treatment? | Olzmann steady state and slow thermal eigenvector. Compare `k_tot` and `k_uni` separately. |
| Stabilization | How much reaches an absorbing boundary? | Intermediate steady state and absorbing-barrier location in kT. Check sensitivity to the boundary. |
| Reduced kinetics | Which phenomenological rates follow from the slow subspace? | CSE rate matrix and diagnostics, including any warnings on the selected regime. |
| Populations over time | How do individual wells and cumulative exit amounts evolve? | Direct time integration, initial population, source delivery, tolerances, output grid and optional CSE comparison. |

**Method options** shows the relevant overrides and preserves existing values across method changes. Check any **unused settings** notice. For time integration, enter both output limits in seconds or leave both blank. Samples per decade control the output grid. Integration tolerance controls the time stepper. The CSE comparison tolerance is separate and requires an explicit `Preparation` block.

**Reactant and physical models** contains optional reactant, tunneling, collision integral and rotor overrides. **Execution** selects 1–4 solver cores and a new run's parent folder. **Executable and result buffer** lets you select a compatible solver binary and set the budget for queued condition results. This budget does not cap total solver memory.

The standard solver name `marxus` selects the Workbench build that checked the input, including when you reopen a project with that name. On Linux, calculations keep using the running build even if the executable is replaced during an update. Restart the Workbench to switch to the new build. The execution preview and the run's `command.txt` identify the selected executable.

An explicit solver path or the `MARXUS_BINARY` default for new projects can select a different build. If the external solver rejects a keyword such as `EckartModel` after the Workbench accepted it, choose **Retry with this Workbench** in Results. This changes the project's solver and rechecks the input before starting a new run. The failed run stays in its folder. To switch solvers without starting a run, choose **Calculation → Execution → Executable and result buffer → Use this Workbench**.

## Assess the output

Check conservation, diagnostics and numerical convergence even when the solver reports success.

- Check **Overview** for the selected condition, units and any warnings. Hover over the curve for an actual sample. By default solid curves denote direct trajectories and dashed curves the corresponding reduced quantities when available. Up to six series appear together. The original columns remain in the tables.
- **Check the molecular input** appears on the PES and in preflight for two known risks. If the scalar ground degeneracy disagrees with the zero-energy row in **ElectronicLevels**, put the ground level first. Check multiple zero rows and use their combined statistical weight in a single ground row. For a tight saddle below a linked pair, verify the energy support of the outgoing flux against the fragment ground energy. A submerged saddle can be real. Counting products at energies below their separated threshold is a different issue. The display checks leave all energies, inputs and rates intact.
- A newly read result with warnings is marked **Completed with issues** in **Systems & runs**. **Balance failed** permits **View** for diagnosis and excludes the result from comparison. When reading older results, the Workbench repeats the checks on their own saved input and CSVs. A successful process or a clean display cannot establish physical validity.
- For CSE calculations, read **Review diagnostics**. The Workbench checks the reduction, return and eventual-yield statuses in the accompanying table file. A missing, nonfinite or nonzero entry in a status column warrants review. The warning gives the affected row count and first bath condition. Some quantities at other conditions may still be useful.
- For a prepared experiment, `balance` is the difference of present and injected amounts divided by the injected amount when positive. If no amount has been injected, it is the present amount. For a steady state, `mass_balance` is a sum of fates with target one. The Workbench flags nonfinite balances and deviations above 10⁻⁶. This screening threshold is independent of the integrator tolerances. An invalid balance suppresses the headline result. Inspect the raw output to diagnose the failure. A narrow Gaussian source can be missed even when two solution methods agree.
- `k_uni` is the thermal loss rate from the normalized slow eigenvector. `k_tot` is the loss rate for a populated steady state. A single-channel association coefficient is shown only when the reverse loss can be identified unambiguously from the available thermal table. Multiple exits or sinks require a channel-specific analysis.
- **Tables → All solver tables** lets you choose either output file and a titled table, filter it, sort by a header or restore input order, and browse 100 rows per page. **Export filtered CSV** includes all matching rows in the selected order. The scatter preview uses at most 50,000 matching rows. Arbitrary columns are plotted as individual points to avoid connecting unrelated conditions. Log axes omit nonpositive values.
- **Log & files** gives the run directory and paths for the numerical files. A separate folder survives even when a run stops, fails, or becomes stale. Review the report and diagnostics before transferring a value to another calculation.

### Find the results of a particular method

**Plots & export** and **Tables → Plotted data** share the same selection. Choose the observable, wells or exit channels and bath conditions once. Switch between the figure and its values without losing the selection. **Export data CSV** writes the measured values at full recorded precision with run, channel, temperature in K, pressure in Torr and time in seconds. A dash in the table or a blank CSV cell indicates an unavailable value. The table uses the recorded grid without interpolating across missing points.

The shortcuts above the plot and table follow the solver output, including a method selected in **Calculation** that overrides the input. The **Observable** selector contains the full set of quantities with finite samples. For mixed-method comparisons it lists their union. A warning identifies runs that lack a selected quantity.

| Calculation | Quantities to inspect |
| --- | --- |
| **Populations over time** | Well amounts N(t), cumulative exits Y(t), instantaneous exit flux q(t), supplied amount, instantaneous loss rate and balance. Prepared experiments can also provide energies, tails, flux coefficients, relaxation and comparisons with a reduced model. |
| **Stabilization** | Competing exits and stabilization, steady well fractions, mean energies, total loss rate, mass balance and the linear solve residual. |
| **Thermal rates** | Olzmann steady and thermal quantities, thermal branching and well fractions, fate probabilities, the sum rule, mode separation and the precision floor. |
| **Reduced kinetics** | CSE well and bimolecular rates, prompt and eventual yields, chemical and relaxation eigenvalues, mode projections, separation and numerical checks. The eigenvalues have the precision recorded in the matrix header. Mode numbers follow the solver order at each bath and may change after a merger. |

#### Follow an entrance pulse or continuous feed

Choose **Calculation → Populations over time** and run with F5. The initial result shows the sampled well populations against **Time**. Use **Cumulative exits** for the material that has already left the wells, including any return to the entrance. **Exit flux** shows the instantaneous derivative of each cumulative exit in amount per second. It is evaluated from the grain populations and exit rates at the output times. **Loss rate** divides the total exit flux by the surviving population. It is undefined when that population is zero.

A unit pulse supplies one unit at the start. Ordinary continuous formation starts at zero and supplies one unit per second. For prepared experiments check the actual preparation and source labels. The amount scale comes from the source. Absolute concentrations require a physical concentration scale. The terminal percentages for ordinary time integration use the total supplied through the last observation time.

For Case 2, the initial plot contains five wells at 300 K and 760 Torr. **Tables** shows the sampled seconds and one column per selected series. The default 14-decade window has 57 samples. Select another bath to follow it, or switch to **Temperature** or **Pressure** and select a recorded time. The end-of-window quantities are separate entries in **Observable**.

Older runs still show their original measurements. If a saved result lacks instantaneous flux, rerun it with the updated solver to calculate that quantity. **Tables → All solver tables → Time histories** opens the original time tables. Solver status codes and any unsupported fields remain available in **All solver tables**.

### Plot products, rates and pressure or temperature dependence

**Results → Plots & export** works with the active result or with saved runs. Open **Runs to plot** to add and remove curves from other calculations. **This run only** returns to the current result. The application loads the tables without launching another calculation.

1. Choose an **Observable**. The list depends on the selected outputs. Its description explains the physical quantity and denominator. For example, CSE prompt yields use capture minus prompt return. CSE long-time yields use the eventual net reaction. For a time trace, a cumulative yield is the amount through the indicated exit. It equals a fraction only for a suitable normalization of the preparation.
2. Select any combination of **Products & channels** by their complete source and destination names. **Find species** narrows a long list and preserves the ticks. Well-source phenomenological rates use s⁻¹. Bimolecular coefficients, including capture and return, use cm³ molecule⁻¹ s⁻¹. These have separate choices. Steady-state and slow thermal well fractions also have different definitions.
3. Choose **Temperature** and tick only the desired pressures. Choose **Pressure** and tick temperatures for the converse. Use **Time** to compare prepared histories. For temperature or pressure slices of a transient, pick an actual output time. A segmented bath has its own time history. **Bars** compares individual channel and condition combinations.
4. Type lower or upper temperature and pressure limits to restrict the data to an inclusive interval. Equal limits select one bath value. Pressure filters convert between atm, Torr and bar. **Full range** clears the two ranges and leaves the individual selections intact. These filters operate on calculated samples. Return to **Conditions** to compute a different grid.
5. Toggle **Log X**, **Log Y** or **Lines**. Use **Focus on figure** to hide the selectors. Hover over a calculated point for values and conditions. When curves coincide the readout lists contributing runs. The legend distinguishes products, conditions and runs. For a single channel at one fixed set of conditions the colors distinguish runs. Otherwise the same channel and bath use a common color across runs, with different dashes and markers. An empty column, an unmatched time or a quantity absent from one run never becomes an invented zero. Lines stop at missing and excluded values. Each run keeps its own sampling grid.
6. **Export data CSV…** writes all selected samples, including physical time, temperature in K, pressure in Torr, channel, run identifier, quantity, unit and the number of input or solver warnings for that run (`run_warnings`). Values precede log transformation and graphical cropping. Missing cells remain blank. For densely sampled connected curves the drawing retains local extrema, first and last points. The export preserves the complete selected data.

A failed balance check excludes that run from the quantitative comparison. Input and solver warnings appear with the affected figures. Open **Review diagnostics** before exporting a result, particularly for CSE rates and yields close to an unresolved net reaction. Verify that same-named products in different mechanisms really represent the same species.

### Edit and export a figure

These controls apply to the PES, **Overview**, **Plots & export**, **Compare starts** and the scatter preview in **All solver tables**. The screen preview, raster exports and PDF use the same drawing. Pointer highlights and the blue outline of a selected level are temporary.

Choose **Figure size** above the preview. The dimensions include axes, headings and legend. Window resizing and **Focus on figure** change the preview magnification while preserving the printed size. Select **Custom size** for another width and height in inches. **Fit window width** restores the free layout used by older saved layouts. For a narrow window, expand **Plot settings** to change the data selection.

| Figure size | Width × height | PNG or JPEG at 600 dpi |
| --- | --- | --- |
| Single column, default for data plots | 3.5 × 3 in | 2100 × 1800 px |
| Square | 3.5 × 3.5 in | 2100 × 2100 px |
| Double column, default for energy diagrams | 7 × 5 in | 4200 × 3000 px |

If labels are too small on a dense figure, choose a larger sheet, select fewer channels or plot a single pathway. To omit internal run information for a manuscript, choose **Axes & labels → Hide caption** and give the conditions in the manuscript caption.

On short, evenly spaced temperature scans the initial tick labels follow the sampled baths. When the logarithmic Y range spans three to seven whole decades, the automatic ticks use powers of ten. Editing the tick counts or setting explicit limits takes precedence. **Reset axis** restores automatic placement.

| To change | Action |
| --- | --- |
| Axis title, numbers or stroke | Right-click the corresponding axis, number or title. Enter a title and limits, edit sizes or line width and choose a swatch or any RGB color. Blank values restore the automatic title or range. Choose **Done**, the close button or Escape. |
| Ticks and grid | **Ticks** counts major positions including endpoints. **Numbers** controls how many are labelled. Zero hides them. **Minor** sets extra marks per interval. **Grid** 0 hides lines, 1 draws major lines, 2 adds a midpoint line. Try decimal or scientific notation and adjust precision. Axis bounds are physical quantities even on log scales. |
| Label positions | Drag a title, number group or legend. Numeric labels move perpendicular to the corresponding axis to keep their alignment with real values. The PES reaction coordinate has no numeric calibration. Bar charts preserve category indices. |
| Legend and labels | Click the legend to edit text size and color, frame, visibility or one entry per row. The line samples keep the curve colors. Right-click a species card to style its name and energy independently. **Axes & labels** controls common sizes, line width and marker radius. **Plot height** is available in **Fit window width** mode. Individual settings take precedence until reset. |
| Individual curves | Click a line sample or label in the legend. In **Curve style** choose its color, pattern and marker shape. **Reset curve** restores automatic styling. Bars have a color control. **Lines** and the marker size are global. Connected curves automatically space crowded markers. **Axes & labels → Every marker** shows a symbol at every point kept for drawing. Turn off **Lines** to show every original sample in range. The legend follows this choice. In **Plots & export** an individual choice stays with the same run, channel and fixed bath. |
| Annotations | Click empty plot space or choose **+ Annotation**. Type one or more lines, pick the size and color, and turn **Frame**, **White background** and **Bold** on or off. Drag to move. Click an existing note to edit or delete it. Closing an empty note removes it. |
| Overlap | **Layout** opens hidden legend controls, lists notes and can lock or reset positions. **Reset position** inside an editor affects the selected element or related pair. |
| Reuse | Choose **Layout → Save layout…**. To restore it, display the matching quantity, axes and units, then **Layout → Load layout…**. A PES also needs the same reference. Files end in `.marxus-layout.json`. They contain styling, placement, notes and axis limits. Choose runs, channels, scales and connection options separately. Always review handwritten text if the data have changed. |

For long time scans with endpoints at powers of ten, the first log view favors whole decades for major and minor ticks when they fit. Hover and CSV use the original samples even when markers overlap.

The plots remember separate layouts for different observables and axes during use. Save the layout explicitly for another session. Input and project saves are independent of presentation changes.

Under the figure choose **PNG**, **JPEG** (.jpg or .jpeg) or **PDF**, then **Save figure…**. Raster output defaults to 600 dpi. You can also choose 300 or 1200 dpi. A 120-megapixel guard limits peak memory. Choose a smaller sheet, lower resolution or PDF for larger diagrams. PDF keeps vector paths, searchable text and the selected physical dimensions. It needs no raster resolution. The embedded font supports the chemistry examples, Greek letters and common superscripts and subscripts. An unsupported character is reported before writing the file.

### Save a deck or a project

A deck is plain input. A `.marxus.json` project stores a copy of the input text and the Workbench settings. The two destinations have independent save states. **Save** targets the project if one is open, otherwise the deck. Use **File** for separate Save As actions. Saving text alone leaves any unsaved calculation overrides in memory. An asterisk and the bottom status line indicate unfinished edits. The program prompts before closing or replacing modified input.

A named system lives in `Systems/<name>/project.marxus.json` under the run folder. **Save as system** and **Duplicate…** copy referenced preparation data beside the new project. For a standalone **Save project as…**, external profiles and distributions remain separate files. Keep paths valid relative to the deck (or the project directory when opening a project on its own). After moving a document, check file references before launching another run.

### Run isolation

Every calculation creates a new directory below the selected output folder. The default is `~/MarXus_Workbench/runs`. The execution copy includes the following files as applicable.

```text
input.inp               Execution deck with local references
project.marxus.json     Same text and selected settings
command.txt             Argument record, for inspection
workbench.json          System name, run label, method, bath and status
snapshot-inputs.txt     Original references and local destinations
marxus_inputs/          Exact bytes of auxiliary preparation data
report.txt              Solver output
console.log             Solver diagnostics
results.csv             Primary numerical tables
results_tables.csv      Tables extracted from the report
```

Preflight parses a private copy of the deck with captured auxiliary files. Execution receives those same bytes. An edit during an active run leaves its snapshot unchanged. Late results do not replace the results of newer input. Use **Stop run** to cancel. On Unix the solver runs in a separate process group and the controller waits for it to exit.

## Keyboard shortcuts

| Keys | Action |
| --- | --- |
| F1 | Help and typeface license |
| Ctrl+N | New model |
| Ctrl+O / Ctrl+Shift+O | Open deck / open project |
| Ctrl+L | Enter a local path |
| Ctrl+S / Ctrl+Shift+S | Save current document / save project |
| Alt+1 through Alt+9 | Start, Network & PES, Species, Conditions, Calculation, Check, Results, Source, Systems & runs |
| Alt+0 | Browse examples and stored studies |
| Ctrl+F in Examples | Focus the search field |
| Ctrl+F in Source editor | Find literal text. Use Previous or Find next to cycle through matches. |
| F6 / F5 | Check only / check and run |
| Ctrl++ / Ctrl+− | Zoom in / out |

## Scope

The Workbench exposes the four methods supported by the command-line deck interface. Additional Rust library APIs, including ME1→ME2 coupling, remain library features. The comparison reader accepts up to four million samples across selected runs, including gaps and separate observables. The desktop table reader limits each file to 64 MiB and 1,000,000 data rows. The MarXus titled CSV format uses literal commas. Display labels replace commas with semicolons, so two identifiers differing only by those characters may display alike. The internal chemistry still uses the original identifiers. The complete numerical files stay in the run folder.
