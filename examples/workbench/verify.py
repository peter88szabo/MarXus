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


def verify_gamma(name, docs):
    """Check P5 and P7 together by destination, never by column position.

    All studies contain 21 real temperatures and pressures. A missing
    channel, a swapped column or a shortened network must fail loudly.
    The steady-state rows are percent of eventual net reaction. The two
    CSE checks are signed direct rate coefficients in cm^3 molecule^-1
    s^-1 and must preserve the corresponding diagnostic warnings.
    """
    pairs = {
        "zz_case1_steady": (0.2564607, 0.2213815),
        "zz_case1_low_steady": (0.7764468, 0.2177484),
        "zz_case1_high_steady": (0.08165535, 0.2228154),
        "zz_case2_steady": (2.463773, 0.001529937),
        "zz_case2_low_steady": (6.115927, 0.001527528),
        "zz_case2_high_steady": (0.8461952, 0.001531551),
        "zz_case1_cse": (6.150556e-14, 5.305310e-14),
        "zz_case2_cse": (1.964711e-13, 5.949848e-18),
    }
    if name not in pairs:
        return
    cse = name.endswith("_cse")
    title = ("CSE: Bimolecular-to-bimolecular rate coefficients" if cse else
             "final steady state: Bimolecular-to-bimolecular yields, overall")
    block, = [block for block in docs[1].split("\n\n") if title in block]
    data = rows(block)
    header = next(data)
    if set(header[2:]) != {"R->P1", "R->P5", "R->P7", "R->escape(G4)"} or len(header) != 6:
        raise ValueError(f"{name} has missing or repeated products")
    by_bath = {}
    for row in data:
        bath = tuple(map(float, row[:2]))
        if bath in by_bath:
            raise ValueError(f"{name} repeats {bath}")
        by_bath[bath] = tuple(float(row[header.index(c)]) for c in ("R->P5", "R->P7"))
        if not cse and abs(sum(map(float, row[2:])) - 100.) > 0.00002:
            raise ValueError(f"{name} product balance at {bath}")
    if set(by_bath) != {(t, p) for t in range(270, 331, 10) for p in (500, 600, 760)}:
        raise ValueError(f"{name} has an unexpected grid")
    if by_bath[300, 760] != pairs[name]:
        raise ValueError(f"{name} P5 and P7 at 300 K and 760 Torr gave {by_bath[300,760]}")
    if cse and "InvalidRegime" not in docs[0] + docs[1]:
        raise ValueError(f"{name} CSE validity warning missing")


def verify_source(deck):
    """Compare the complete kinetic model against the embedded MESS input.

    Original MESS input bytes have their own digest. Whitespace at line
    ends and the explicit spelling of two MESS defaults are immaterial.
    No well, barrier, transfer parameter or tunnel depth may disappear.
    Only the new Case 2 sensitivity runs change a single ZeroEnergy.
    """
    if not deck.stem.startswith("zz_case"):
        return
    content = deck.read_text(encoding="utf-8")
    initial = content.splitlines()
    ref = deck.stem.rsplit("_", 1)[0]
    if ref.startswith("zz_case2"):
        ref = "zz_case2"
    source = HERE / "references" / (ref + ".mess")
    if hashlib.sha256(source.read_bytes()).hexdigest() != initial[2].split()[-1]:
        raise ValueError(f"Original MESS input mismatch for {deck.name}")
    original = source.read_text(encoding="utf-8")
    # Retain the MESS discretization and chemical-eigenvalue settings. Only
    # the November extension replaces the first two lines (bath selection).
    settings = original.split("MicroRateOutput", 1)[0].splitlines()
    if ref == "zz_case2":
        base = (HERE / "references/zz_case1.mess").read_text(encoding="utf-8")
        settings[:2] = base.splitlines()[:2]
    settings = [s.split() for s in settings if s.strip()] + [["Reactant", "R"]]
    active = [s.split() for s in content.split("\nMarXus\n", 1)[0].splitlines()
              if s.strip() and not s.startswith("!")]
    if settings != active:
        raise ValueError(f"{deck.name} changes the MESS settings")
    if "  EckartModel Mess\n" not in content or "ignore-tunneling" in content.lower():
        raise ValueError(f"Incorrect Eckart model in {deck.name}")

    def body(text):
        return [s.rstrip() for s in text.split("\nModel\n", 1)[1].rstrip().splitlines()]
    expected = body(original)
    if deck.stem in ("zz_case2_low_steady", "zz_case2_high_steady"):
        match, = [i for i, line in enumerate(expected) if line.split() == ["ZeroEnergy[kcal/mol]", "12.7"]]
        expected[match] = expected[match].replace("12.7", "11.7" if "_low_" in deck.stem else "13.7")
    actual = [s.replace("MessExponential", "Exponential") for s in body(content) if s.strip() != "TSTLevel E"]
    if expected != actual:
        raise ValueError(f"Complete MESS model differs from {deck.name}")
    if content.count("TSTLevel E\n") != (1 if ref.startswith("zz_case1") else 2) or content.count("MessExponential") != 1:
        raise ValueError(f"{deck.name} lacks an explicit MESS transfer or PST choice")


def verify_overlays(name, docs):
    """Check all plotted P5 and P7 values against a named MESS table.

    The archive has a single G13 condition, with a separate 21-point MESS
    replay. A change larger than 0.7% relative in any overall P5 or P7
    value warrants review. This fixture threshold bounds drift from the
    measured comparison. It is not a physical uncertainty estimate.
    """
    if not name.startswith("zz_case") or not name.endswith("_steady"):
        return
    title = "final steady state: Bimolecular-to-bimolecular yields, overall"

    def products(text):
        """Read both destinations on each unique bath, in percent."""
        block, = [b for b in text.split("\n\n") if title in b]
        data = rows(block)
        header = next(data)
        values = {}
        for row in data:
            tp = tuple(map(float, row[:2]))
            if tp in values:
                raise ValueError(f"Repeated MESS bath {tp} for {name}")
            values[tp] = tuple(float(row[header.index(c)]) for c in ("R->P5", "R->P7"))
        return values

    actual = products(docs[1])
    stem = name.removesuffix("_steady")
    for key in [stem] + (["zz_case2_scan"] if stem == "zz_case2" else []):
        text = (HERE / "references" / (key + ".csv")).read_text(encoding="utf-8")
        original = key == "zz_case2" or key.startswith("zz_case1")
        if original:
            raw = (HERE / "references" / (key + ".mess")).read_bytes()
            if "# source-input-sha256: " + hashlib.sha256(raw).hexdigest() not in text:
                raise ValueError(f"Incorrect original MESS input for {key}")
        origin = "Original MESS output" if original else "New five-well MESS calculation"
        if not text.startswith("# source: " + origin + "\n"):
            raise ValueError(f"Incorrect source label for {key}")
        expected = products(text)
        if set(expected) != ({(300, 760)} if key == "zz_case2" else set(actual)):
            raise ValueError(f"Unexpected MESS grid for {key}")
        for tp, values in expected.items():
            for channel, y, ref in zip(("P5", "P7"), actual[tp], values):
                if not (ref > 0 and abs(y / ref - 1.) <= 0.007):
                    raise ValueError(f"{key} {channel} at {tp} gave {y}% vs MESS {ref}%")


def checkpoint(name, docs):
    """Check reported values from all six comparisons.

    Pressure is in Torr, temperature in K and time in seconds. Long-time
    yields are percentages of net reaction. The initial-preparation traces
    are cumulative amounts. Thermal rates are in s^-1 and capture rates
    are in cm^3 molecule^-1 s^-1. Comparisons use solver-printed precision.
    """
    verify_gamma(name, docs)
    verify_overlays(name, docs)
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
    """Verify all bundled cases or the requested subset. Return nonzero on drift."""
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
        verify_source(deck)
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
