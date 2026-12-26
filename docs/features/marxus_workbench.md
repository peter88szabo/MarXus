# MarXus Workbench

The native Rust/egui Workbench is available in builds with the default `gui` feature. The unified executable has two primary modes:

```text
marxus --input deck.inp [options]   # CLI calculation
marxus                              # graphical Workbench
```

`MarXus` is an uppercase compatibility alias. A CLI-only (`--no-default-features`) build rejects no-argument startup and directs the user to `--input`.

## Prepare and run a calculation

1. Start `marxus` without arguments and open a MESS/MarXus deck or a `.marxus.json` Workbench project. A deck can also be typed into the **Deck** tab.
2. Edit the deck as text. Advanced model blocks are preserved rather than serialized through a lossy subset of molecular forms. **Species** and **Channels** show parsed summaries and a schematic energy profile.
3. In **Conditions**, edit temperature/pressure lists and choose **Apply condition lists to deck**. Unapplied condition edits are marked dirty and block Save, Validate, and Run. Solver overrides left empty follow the deck or established CLI default; in particular, Method is required and is never silently selected by the GUI.
4. Choose the MarXus executable and run root. The Workbench accepts 1–4 cores per calculation. Empty optional overrides are omitted from the command line.
5. Choose **Validate deck / network** or **Validate & run** in **Validate & Run**. Validation calls the same parser, model builder, reservoir checks, and shared `CompareWithCse` preflight rule as the CLI.
6. Watch the live report/console log in **Results**. **Stop** cancels the run. Completed titled-CSV files can be filtered, sorted, exported, and plotted.

Deck and project destinations have independent saved checkpoints: saving one does not falsely mark the other as current. Saves and table exports use a temporary file in the destination directory followed by rename, so a failed write does not truncate the previous file. Closing with unsaved changes or an active calculation requires an explicit choice; stop-and-close waits for process termination.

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

Opening another input is blocked during an active calculation. Deck, settings, or condition edits invalidate old results. If an edit occurs during a run, its late CSVs are not loaded into the newer project; the run folder remains available as an explicitly historical snapshot.

MarXus titled CSV is a literal-comma format, not RFC 4180 quoted CSV. Dynamic display labels use the established comma-to-semicolon sanitization so identifiers such as `W,1` cannot shift columns. This display mapping is lossy (`A,B` and `A;B` can alias); internal species identifiers are unchanged.

## Scope and limitations

- The Workbench is deck-centric. It does not yet replace every molecular-property form in the Python MESMER GUI.
- It exposes the four established deck/CLI methods. Steady and transient ME1→ME2 product coupling currently exist as Rust library APIs, but have no deck/CLI interface, so the GUI does not present them as runnable methods.
- The four-core control is a Workbench run-setting limit, not a new global CLI policy or a total process-memory limit. BLAS/OpenMP worker counts are restricted for GUI-launched children; large solver workspaces still depend on the selected model and method.
- Result-table display is capped for interactively visible rows; filtering and export operate on the loaded table. The 64 MiB/1,000,000-row input limits are defensive GUI limits, not changes to CLI output.
