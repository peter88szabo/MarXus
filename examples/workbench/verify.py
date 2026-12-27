"""Verify the bundled example inputs and optional release-solver replay.

Run from a calculation directory. By default this script checks only the
saved tables against the deck hashes and the documented checkpoints. With
--solver, it also runs each chosen input once and compares every printed
table cell in the same order. No repository files are changed.
"""

import argparse
import csv
import hashlib
from pathlib import Path
import subprocess
import tempfile


HERE = Path(__file__).resolve().parent


def inputs():
    """Collect runnable inputs, including the two original Start page cases."""
    paths = [HERE.parent / "workbench_c2h3.inp", HERE.parent / "workbench_branches.inp"]
    return {p.stem: p for p in paths + sorted(HERE.glob("*.inp"))}


def read_pair(deck, primary, tables):
    """Check exact input bytes and return both texts in table order.

    The solver hashes input bytes before parsing. Check both documents so
    a table from a different preparation cannot silently change an overlay.
    """
    digest = hashlib.sha256(deck.read_bytes()).hexdigest()
    docs = []
    for path in (primary, tables):
        text = path.read_text(encoding="utf-8")
        hashes = [line.split(": ", 1)[-1] for line in text.splitlines()
                  if line.startswith("# setting.deck-sha256:")]
        if hashes != [digest]:
            raise ValueError(f"{path} does not match {deck.name}")
        if not any(line and not line.startswith("#") for line in text.splitlines()):
            raise ValueError(f"No data in {path}")
        docs.append(text)
    return docs


def rows(text):
    """Yield every non-comment CSV row, including solver column names."""
    return csv.reader(line for line in text.splitlines() if line and not line.startswith("#"))


def checkpoint(name, docs):
    """Check one reported value from each member of the five comparisons.

    Pressure is in Torr, temperature in K and time in seconds. Long-time
    yields are percentages of net reaction. The initial-preparation traces
    are cumulative amounts. Thermal rates are in s^-1 and capture rates
    are in cm^3 molecule^-1 s^-1. Comparisons use solver-printed precision.
    """
    # Index, table title fragment, column name, abscissa tuple, expected value.
    checks = {
        "workbench_branches": (1, "Long-time yields, total", "R->P1", (800, 760), 50.01456),
        "raised_ts1": (1, "Long-time yields, total", "R->P1", (800, 760), 34.14545),
        "cold": (0, "prepared time integration", "Y(W1->P1)", (1e-9,), 1.337293e-11),
        "equilibrium": (0, "prepared time integration", "Y(W1->P1)", (1e-9,), 3.513068e-5),
        "entrance": (0, "prepared time integration", "Y(W1->P1)", (1e-9,), 9.205622e-1),
        "thermal_grid": (1, "Thermal rate coefficients (1/s)", "k_uni", (1000, 760), 1.450761e4),
        "eckart": (1, "Thermal rate coefficients (1/s)", "k_uni", (1000, 760), 1.614462e4),
        "hindered_rotors": (1, "Thermal rate coefficients (1/s)", "k_uni", (1000, 760), 1.450208e8),
        "electronic_levels": (1, "Thermal rate coefficients (1/s)", "k_uni", (1000, 760), 1.377133e8),
        "zz_pst": (1, "Capture, return and net", "capture", (300, 760), 3.442556e-11),
        "zz_ilt": (1, "Capture, return and net", "capture", (300, 760), 3.433429e-11),
    }
    if name not in checks:
        return
    index, title, column, point, expected = checks[name]
    matches = []
    for block in docs[index].split("\n\n"):
        if title not in block:
            continue
        data = rows(block)
        header = next(data, [])
        if column in header:
            for row in data:
                if tuple(map(float, row[:len(point)])) == point:
                    matches.append(float(row[header.index(column)]))
    if matches != [expected]:
        raise ValueError(f"{name}, {column} at {point} gave {matches}, expected {expected}")


def replay(solver, deck, reference, folder):
    """Run one static input in the caller's working directory.

    Use two cores as in the stored tables. Preserve the new outputs for
    inspection. Exact CSV equality is a reproducibility check only. Small
    last-digit differences can arise with a different numerical library.
    """
    folder.mkdir()
    output = folder / "results.csv"
    log = folder / "solver.log"
    command = [solver, "--input", deck, "--ncore", "2", "--csv", output]
    with log.open("wb") as stream:
        completed = subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, check=False)
    if completed.returncode:
        raise RuntimeError(f"{deck.name} failed, see {log}")
    fresh = read_pair(deck, output, folder / "results_tables.csv")
    checkpoint(deck.stem, fresh)
    for table, (saved, actual) in enumerate(zip(reference, fresh), 1):
        a, b = list(rows(saved)), list(rows(actual))
        if a != b:
            first = next((i for i, pair in enumerate(zip(a, b), 1)
                          if pair[0] != pair[1]), min(len(a), len(b)) + 1)
            raise ValueError(f"{deck.name}, CSV {table} differs at data row {first}. See {folder}")


def main():
    """Verify all 17 cases or the requested subset. Return nonzero on drift."""
    cases = inputs()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solver", type=Path, help="release executable for a fresh replay")
    parser.add_argument("--case", action="append", choices=sorted(cases), help="repeat to select cases")
    args = parser.parse_args()
    output = None
    if args.solver:
        solver = args.solver.resolve(strict=True)
        output = Path(tempfile.mkdtemp(prefix="marxus-examples-", dir=Path.cwd()))
        print(f"Replay directory   {output}", flush=True)
    total = 0
    for name in args.case or cases:
        deck = cases[name]
        ref = read_pair(deck, HERE / "results" / (name + ".csv"),
                        HERE / "results" / (name + "_tables.csv"))
        checkpoint(name, ref)
        if output:
            replay(solver, deck, ref, output / name)
        count = sum(1 for doc in ref for _ in rows(doc))
        total += count
        print(f"OK   {name:23s} {count:5d} CSV rows", flush=True)
    print(f"Checked {total} rows including column names.")


if __name__ == "__main__":
    main()
