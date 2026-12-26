# MarXus Workbench

The native Rust/egui Workbench is available in builds with the default `gui` feature. The unified executable has two primary modes:

```text
marxus --input deck.inp [options]   # CLI calculation
marxus                              # graphical Workbench
```

`MarXus` is an uppercase compatibility alias. A CLI-only (`--no-default-features`) build rejects no-argument startup and directs the user to `--input`.

## Prepare and run a calculation

1. Start `marxus` without arguments and open a MESS/MarXus deck or a `.marxus.json` Workbench project. A deck can also be typed into the **Deck** tab. For a new calculation, open **Global** or **Species** and choose **Create starter deck**.
2. Use **Global** for the energy grid, temperature/pressure lists, collision model and parameters, display energy units, the single kinetic **Reactant**, and the independent printed **EnergyReference**. Use **Species** to add and connect wells, bimolecular species, and tight or loose transition states. **Channels** retains the parsed summary and schematic energy profile.
3. Apply the form drafts. They are checked by the real deck parser and reloaded before the project changes. Pending or externally conflicting drafts block Save, Validate, and Run; **Discard / Reload** resolves them without auto-merging raw-deck edits. The older condition-list editor in **Conditions** and the Global forms lock each other while either has pending drafts.
4. In **Conditions**, choose solver overrides, the MarXus executable, and run root. The Workbench accepts 1–4 cores per calculation. Empty optional overrides are omitted from the command line; Method is required and is never silently selected by the GUI.
5. Choose **Validate deck / network** or **Validate & run** in **Validate & Run**. Validation calls the same parser, model builder, reservoir checks, and shared `CompareWithCse` preflight rule as the CLI.
6. Watch the live report/console log in **Results**. **Stop** cancels the run. Completed titled-CSV files can be filtered, sorted, exported, and plotted.

## Global and Species form editors

The forms edit drafts, not a second serialized molecular model. Apply uses targeted source-span edits against the exact base deck, parses the candidate with `parse_mess_input`, and constructs the next editor before assigning the candidate to the project. A failed candidate leaves the project untouched. A byte-identical candidate only clears the pending state; it does not clear valid results or mark an active run stale.

**Global** includes:

- `EnergyStepOverTemperature`, excess energy, model energy limit, temperature list, and pressure list.
- Exponential-down or stepladder energy relaxation, with Factor, Power, and (for exponential-down) ExponentCutoff.
- The Lennard-Jones epsilon, sigma, and mass pairs. Duplicate or out-of-section global/collision definitions are rejected rather than silently using the last value.
- One active kinetic **Reactant**. This is not a set of simultaneous source reactants; `Preparation` sources remain separate and advanced.
- A separate **EnergyReference** for the printed energy zero. It does not shift absolute deck energies or the calculation.

**Species** provides a scrollable **+** menu for wells, bimolecular species, tight RRHO barriers, phase-space-theory (PST) barriers, and inverse-Laplace-transform (ILT) barriers. Existing names are read-only; new names are editable. Barrier endpoints define connectivity, and bimolecular reactant/product role follows the active Reactant and those connections. Deletion checks barriers, Reactant, EnergyReference, Preparation distributions, fragment-well/excess-fragment relationships, and the Run Settings reactant override.

Molecular forms support:

- Manual geometry or validating standard/headerless XYZ import, **or** one/three rotational constants with the required mass. Geometry and rotational constants are mutually exclusive. Rotational-unit and pressure-unit selectors are display conveniences; canonical deck output remains in the parser-supported units, and a display-only no-op preserves deck bytes.
- Raw frequencies separated by commas, semicolons, whitespace, or newlines. `FrequencyScalingFactor` is stored separately and applied exactly once by the counting model. The bulk scale button is an explicit **Set all** command; editing its buffer alone does nothing.
- Independent symmetry and chirality numbers, ground electronic degeneracy, and a global display energy-unit choice (`cm-1`, `kcal/mol`, `kJ/mol`, Hartree/au, or K). Hartree/K display values are emitted as `cm-1` where required; `ModelEnergyLimit` remains `kcal/mol`.
- `UseGiven` energy (the supplied value already includes ZPE) or `BareElectronic` (add harmonic ZPE). Each species chooses scaled or unscaled frequencies for that ZPE, defaulting to **Unscaled** to match the existing validation decks. Bimolecular bare energies sum both fragments' harmonic ZPE. Automatic conversion is refused for internal rotors because their ZPE is not harmonic.
- An optional well escape sink as `Escape Constant -> PseudoFirstOrderRateConstant[1/sec]`, in `s-1` and independent of energy.
- Tight-TS imaginary frequency and no tunneling, exact Eckart, or MESS Eckart, including the two positive well depths and an optional per-barrier implementation override. Wigner, Bell, and Skodje–Truhlar are labeled unavailable in this master-equation path rather than silently accepted.
- Loose-TS model parameters: two PST fragment geometries, symmetry, potential prefactor/exponent, TST level, and conserved modes; or ILT direction, direction-correct preexponential units, temperature exponent, reference temperature, activation energy, and ZeroEnergy. Changing ILT direction clears the incompatible preexponential so it must be reentered explicitly.

### Source-preservation limits

The raw **Deck** tab remains the escape hatch for the full format. Existing advanced constructions—internal rotors, excited electronic levels, well-specific collision overrides, fragment-energy models, unsupported tunneling, and `Preparation` blocks—are read-only in the forms and are not regenerated. Unrecognized direct source content such as `Stoichiometry`, and comments inside an editable source span, also make that span read-only rather than risking data loss. Bytes outside edited spans, including CRLF and comments, are preserved. Editable global headers placed directly inside `Model`, and duplicate direct collision sections, are rejected when loading the forms so a new top-level value cannot be shadowed.

Existing text fields use stable entity/field egui IDs; existing species use their immutable names, so deleting another species cannot transfer focus or undo history to a survivor. New drafts receive session-unique identities.

Deck and project destinations have independent saved checkpoints: saving one does not falsely mark the other as current. Saves and table exports use a temporary file in the destination directory followed by rename, so a failed write does not truncate the previous file. Closing with unsaved changes or an active calculation requires an explicit choice. Confirmed **Discard & close** and stop-and-close requests are consumed as confirmed events rather than being reopened as fresh unsaved-changes prompts; stop-and-close waits for process termination.

## Execution and result isolation

Every run receives a fresh directory below the selected run root containing:

```text
input.inp                 exact rewritten execution deck
project.marxus.json       the same deck text and effective GUI overrides
command.txt               argument-boundary record (metadata, not a shell script)
report.txt                stdout
console.log               stderr
snapshot-inputs.txt       original -> run-local auxiliary-file manifest
marxus_inputs/            captured Preparation inputs, when present
results.csv               main machine-readable output
results_tables.csv        report-table output
```

Before preflight, external `File` references in `Preparation` are captured as bytes and rewritten to run-local paths. Preflight materializes and parses that exact snapshot in a private temporary directory. The runner writes the same stored bytes; later source-file edits cannot change a validated run. The original editor deck is not rewritten.

The child is spawned directly, without a shell. On Unix it receives a new process group; Stop/Drop uses TERM, a short grace period, then KILL for the group, and waits for exit. Event delivery is bounded. CSV parsing runs off the UI thread and rejects files over 64 MiB or documents over 1,000,000 data rows.

Opening another input is blocked during an active calculation. Applied deck, settings, or condition edits invalidate old results. Merely editing an unapplied form draft does not alter execution input or mark a valid active run stale, but it blocks Save and new validation until Apply or Discard. If an actual input edit occurs during a run, its late CSVs are not loaded into the newer project; the run folder remains available as an explicitly historical snapshot.

MarXus titled CSV is a literal-comma format, not RFC 4180 quoted CSV. Dynamic display labels use the established comma-to-semicolon sanitization so identifiers such as `W,1` cannot shift columns. This display mapping is lossy (`A,B` and `A;B` can alias); internal species identifiers are unchanged.

## Verification

The final constrained all-target suites ran sequentially with at most four cores and 8 GiB. The default/OpenBLAS leg passed **687 tests** (602 library and 85 legacy-demo), and the `--no-default-features` leg passed **613 tests** (530 library and 83 legacy-demo). Both had zero failures and one ignored performance benchmark in the library leg.

An editor-generated C₂H₃ chemical-activation deck with a 21 cm⁻¹ grain width completed independently through the CLI at 1000 K and 760 Torr with `mass_balance = 1.000000000000` and `residual = 3.862e-12`. The live software-rendered `glow` Workbench workflow verified the Species Add menu and tight-TS controls, pending-draft Save/Validate locks, transactional Apply without a false conflict, and full network preflight (7,237 grains). Its isolated 1001 K/760 Torr run completed with `mass_balance = 0.999999999999` and `residual = 4.056e-12`; the execution snapshot differed from the generated deck only in the applied temperature edit, and the command and CSV outputs were inspected.

The confirmed-close regression test passed. Repeating the applied-but-unsaved scenario in the live GUI and choosing **Discard & close** after a direct `WM_DELETE_WINDOW` request exited with status 0, left no MarXus/Xephyr processes, and preserved the source deck.

## Scope and limitations

- The Workbench is deck-centric. The new Global/Species forms cover the common RRHO, bimolecular, tight/PST/ILT, unit, ZPE, sink, and collision inputs, but not every advanced molecular-property form in the Python MESMER GUI; those remain raw-deck/read-only inputs as detailed above.
- It exposes the four established deck/CLI methods. Steady and transient ME1→ME2 product coupling currently exist as Rust library APIs, but have no deck/CLI interface, so the GUI does not present them as runnable methods.
- The four-core control is a Workbench run-setting limit, not a new global CLI policy or a total process-memory limit. BLAS/OpenMP worker counts are restricted for GUI-launched children; large solver workspaces still depend on the selected model and method.
- Result-table display is capped for interactively visible rows; filtering and export operate on the loaded table. The 64 MiB/1,000,000-row input limits are defensive GUI limits, not changes to CLI output.
