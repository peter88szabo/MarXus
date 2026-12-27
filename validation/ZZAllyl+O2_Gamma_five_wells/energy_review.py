"""Audit the Gamma energies against the exact, unmodified MESS records.

This reader is specific to these files. It does not interpret general MESS
syntax. A declared well depth can be a classical barrier whereas the plotted
energies include zero-point corrections. A difference is a question for the
model author, never an instruction to rewrite the input.
"""
from pathlib import Path
import os
import re

from originals import write_csv

REFS = Path(os.environ["SRC"]) / "examples/workbench/references"
OUT = Path(os.environ["G"]) / "comparison"


def read_case(stem):
    """Select one outer record per printed species or barrier.

    Use GroundEnergy of the *pair*, not the zero of either fragment. For
    PST record the supplied core offset separately, with no saddle value.
    Energies and depths are in kcal/mol, relative to G2 unless shifted.
    """
    text = (REFS / (stem + ".mess")).read_text().split("\nModel\n", 1)[1]
    text = re.sub(r"[!#].*", "", text)
    blocks = re.split(r"(?m)(?=^[ \t]*(?:Barrier|Bimolecular|Well)\s+)", text)[1:]
    energies, edges = {}, {}
    for block in blocks:
        kind, name, *ends = block.lstrip().splitlines()[0].split()
        key = "GroundEnergy" if kind == "Bimolecular" else "ZeroEnergy"
        height, = re.findall(rf"(?m)^\s*{key}\[kcal/mol\]\s+(\S+)", block)
        assert name not in energies and name not in edges
        if kind == "Barrier":
            start, end = ends
            pst = "PhaseSpaceTheory" in block
            depths = [float(d) for d in re.findall(r"WellDepth\[kcal/mol\]\s+(\S+)", block)]
            assert len(depths) == (0 if pst else 2)
            edges[name] = (start, end, float(height), depths)
        else:
            energies[name] = float(height)
    assert set(energies) == {"G2","G3","G4","G6","G13","R","P1","P5","P7"}
    assert len(edges) == 9 and energies["G2"] == 0.
    assert edges["B6P7"][0] == ("G6" if stem == "zz_case2" else "G4")
    return energies, edges


def review():
    """Collect all directed endpoints and the two depth comparisons.

    The two gaps are E_TS - E_endpoint. Associate
    depth records with the written order of the endpoints for review.
    """
    levels, barriers = [], []
    for stem in ("zz_case1_low", "zz_case1", "zz_case1_high", "zz_case2"):
        energies, edges = read_case(stem)
        for name, value in energies.items():
            levels.append(dict(source=stem, species=name, E_G2=value,
                               E_R=round(value-energies["R"], 5)))
        for name, (left,right,height,depths) in edges.items():
            row = dict(source=stem, channel=name, start=left, end=right,
                       kind="Eckart" if depths else "PST",
                       TS_G2=height if depths else "",
                       TS_R=round(height-energies["R"], 5) if depths else "",
                       PST_offset_G2="" if depths else height)
            for i, endpoint in enumerate((left,right)):
                gap = round(height - energies[endpoint], 5)
                row[f"gap_{i+1}"] = gap if depths else ""
                row[f"depth_{i+1}"] = depths[i] if depths else ""
                row[f"depth_minus_gap_{i+1}"] = round(depths[i]-gap, 5) if depths else ""
            barriers.append(row)
    OUT.mkdir(exist_ok=True)
    write_csv(OUT / "levels_kcal_mol.csv", levels)
    write_csv(OUT / "channels_kcal_mol.csv", barriers)
    print("Read",len(levels),"levels and",len(barriers),"channel records.")


if __name__ == "__main__":
    review()
