#!/usr/bin/env python3
"""Extract four reviewed MESS example surfaces for the Workbench gallery.

Run from a calculation directory with the path to the MESS example collection
containing c2h3o2/c2h3o2.inp etc. Only this small, checked set of inputs is
supported. No MESS kinetics are parsed or simulated here. Output contains
stationary-point energies in kcal/mol, connectivity and source checksums.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path
import re

# Expected counts of wells, bimolecular endpoints (including dummy species),
# channels and tight saddles. Keep the special channels explicit so a new
# variational model cannot quietly become a tight saddle.
MODELS = {
    "c2h3o2": ((8, 9, 19, 16), {"B1": "Rotd", "B2": "Variational", "B9": "Rotd"}),
    "c3h3": ((6, 4, 16, 10), {"B8": "Rotd", "B12": "Variational",
        "B13": "Variational", "B14": "Rotd", "B15": "Variational", "B16": "Variational"}),
    "ch3no2": ((4, 5, 10, 5), {"B1": "Rotd", "B2": "Rotd", "BRoam": "Rotd",
        "B5": "Phase-space theory", "B7": "Phase-space theory"}),
    "c2h5o2": ((2, 5, 7, 5), {"B1": "Rotd", "B6": "Variational"}),
}


def energy(lines, key):
    """Read exactly one explicit, finite, already ZPE-corrected level.

    The zero of either isolated fragment is not the ground energy of its
    pair. Reject unknown units instead of silently rescaling or guessing.
    """
    values = [tokens for tokens in lines if tokens[0].startswith(key + "[")]
    if len(values) != 1 or values[0][0] != key + "[kcal/mol]":
        raise ValueError(f"{lines[0]} requires one {key}[kcal/mol]")
    value = float(values[0][1])
    if not math.isfinite(value):
        raise ValueError(f"Nonfinite {key} for {lines[0]}")
    return value


def extract(root, name):
    """Return a display-only record. A loose core offset or a series of
    variational dividing surfaces does not define a unique tight saddle.
    Such channels retain both endpoint IDs and a null saddle energy.
    """
    expected, loose = MODELS[name]
    rel = f"{name}/{name}.inp"
    data = (root / rel).read_bytes()
    lines = [re.split(r"[#!]", s, 1)[0].split() for s in data.decode().splitlines()]
    lines = [tokens for tokens in lines if tokens]
    starts = [i for i, t in enumerate(lines) if t[0] in ("Well", "Bimolecular", "Barrier")]
    starts.append(len(lines))
    wells, pairs, channels = [], [], []
    special = {}
    for i, end in zip(starts, starts[1:]):
        block = lines[i:end]
        kind, identifier, *ends = block[0]
        if kind == "Well":
            wells.append([identifier, energy(block, "ZeroEnergy")])
        elif kind == "Bimolecular":
            dummy = ["Dummy"] in block
            fragments = [t[1] for t in block if t[0] == "Fragment"]
            if len(fragments) != (0 if dummy else 2):
                raise ValueError(f"Unexpected fragments in {identifier}")
            value = None if dummy else energy(block, "GroundEnergy")
            pairs.append([identifier, " + ".join(fragments), value])
        else:
            if len(ends) != 2:
                raise ValueError(f"Unexpected barrier header {block[0]}")
            if ["Variational"] in block:
                special[identifier] = "Variational"
            elif ["Core", "Rotd"] in block:
                special[identifier] = "Rotd"
            elif ["Core", "PhaseSpaceTheory"] in block:
                special[identifier] = "Phase-space theory"
            model = special.get(identifier, "Tight RRHO")
            value = None if identifier in special else energy(block, "ZeroEnergy")
            channels.append([identifier, *ends, model, value])
    count = len(wells), len(pairs), len(channels), len(channels) - len(special)
    if count != expected or loose != special:
        raise ValueError(f"Unreviewed topology for {name} with counts {count} and {special}")
    species = {entry[0] for entry in wells + pairs}
    if len(species) != len(wells) + len(pairs):
        raise ValueError(f"Repeated species identifier in {name}")
    if any(a not in species or b not in species for _, a, b, _, _ in channels):
        raise ValueError(f"Unknown endpoint in {name}")
    # R denotes the reactant pair in these two oxygen addition examples.
    # Otherwise preserve the input zero without assigning a reactant.
    return dict(source=rel, sha256=hashlib.sha256(data).hexdigest(),
                reference="R" if "R" in species else None, units="kcal/mol",
                wells=wells, pairs=pairs, channels=channels)


def main():
    """Generate compact JSON or verify it against the original inputs."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mess_examples", type=Path)
    parser.add_argument("--out", type=Path, default=Path.cwd())
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    for name in MODELS:
        record = extract(args.mess_examples, name)
        out = args.out / (name + ".json")
        if args.check:
            if json.loads(out.read_text()) != record:
                raise ValueError(f"{out} differs from its MESS input")
        else:
            out.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
        print(name, "verified", len(record["wells"]), "wells,", len(record["channels"]), "channels")


if __name__ == "__main__":
    main()
