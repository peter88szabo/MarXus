"""Test the discretization independently of the five-well reference decks.

The original 270–330 K grid sets the requested grain from 270 K and the
upper bound from 330 K. For a single 300 K calculation we rescale those
two dimensionless factors so 0.18 and 44 recover the same grid. Changing
one at a time separates width sensitivity from extra energy range.
Physical data and receiver channels stay exactly as supplied.
"""
import os
from pathlib import Path
import subprocess
import re
from compare import block, LAB, EXAMPLES, OUT
from originals import write_csv, POINT


def calculate(case, step, excess, engine):
    """Solve the R-source problem at fixed bath and physical input.

    The solver receives the energy step and the excess above the highest
    asymptote in kT at 300 K. Save the actual width in inverse centimeters,
    since MarXus rounds the request to whole one-wavenumber cells. Give a
    separate file to each trial and never silently accept an incomplete run.
    """
    base = EXAMPLES / f"zz_case{case}_steady.inp"
    text = base.read_text()
    for prefix,value in [("TemperatureList[K]",300), ("PressureList[torr]",760),
                         ("EnergyStepOverTemperature", step), ("ExcessEnergyOverTemperature", excess)]:
        text, changes = re.subn("(?m)^"+re.escape(prefix)+r"[ \t]+.*$",f"{prefix} {value}",text)
        assert changes == 1
    assert text.split("\nModel\n")[1] == base.read_text().split("\nModel\n")[1]
    folder = LAB / "resolution"
    folder.mkdir(exist_ok=True)
    tag = f"case{case}_step{step}_excess{excess}"
    deck = folder / (tag + ".inp")
    output = folder / (tag + ".csv")
    tables = folder / (tag + "_tables.csv")
    deck.write_text(text)
    with (folder / (tag + ".log")).open('w') as stream:
        subprocess.run([engine,'--input',deck,'--thermal-fates','off','--ncore','1',
                        '--csv',output],stdout=stream,stderr=subprocess.STDOUT,check=True)
    grain, = [float(l.split()[-1]) for l in output.read_text().splitlines()
               if l.startswith('# setting.grain-width-cm1:')]
    heading = "final steady state: Bimolecular-to-bimolecular yields, overall"
    values = block(tables,heading)
    assert list(values) == [POINT] and abs(sum(values[POINT].values())-100) < 2.e-5
    control = block(EXAMPLES / "results" / (base.stem+"_tables.csv"),heading)[POINT]
    if (step,excess) == (.18,44):
        assert values[POINT] == control and grain == 38., (values[POINT],control)
    row = dict(case=case,T_K=300,p_Torr=760,step_over_kT=step,excess_over_kT=excess,grain_cm1=grain)
    for product in ("P1","P5","P7","escape(G4)"):
        label = "R->" + product
        y = values[POINT][label]
        assert y > 0.
        row[product+"_pct"] = y
        row[product+"_relative_change_pct"] = 100. * (y / control[label] - 1.)
    print(case,grain,excess, "P5 and P7 (% relative to the GUI grid)",
          *[round(row[p+"_relative_change_pct"],5) for p in ("P5","P7")],flush=True)
    return row


if __name__ == "__main__":
    cases = [(.18,44),(.36,44),(.27,44),(.135,44),(.09,44),(.0675,44),(.045,44),(.18,34),(.18,54)]
    results = [calculate(case,step,top,Path(os.environ["SOLVER"]))
               for case in (1,2) for step,top in cases]
    write_csv(OUT / "resolution.csv", results)
