"""Plot the cumulative fraction of each product formed by a given time.

Usage: python plot_pulse.py DIRECTORY, where DIRECTORY contains the two
300 K, 760 Torr traces assembled by verify_pulse.py. Input is absolute
population per single capture. Normalize each series to its own value at
10,000 s. This compares formation times only. A 100% plateau does not mean
all adducts end in that exit. Requires matplotlib.
"""
import argparse
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, LogFormatterMathtext

BLUE, RUST, INK, SLATE = "#1261ad", "#bd5013", "#173454", "#48647c"


def traces(path):
    """Sort times in seconds and check the positive final amounts."""
    out = {1: [], 2: []}
    with path.open() as stream:
        for record in csv.DictReader(stream):
            out[int(record["case"])].append(tuple(float(record[x]) for x in ("time_s", "P5", "P7")))
    for case, values in out.items():
        values.sort()
        assert values[0][0] == 1.e-12 and values[-1][0] == 1.e4
        assert min(values[-1]) > 0.
        assert len({v[0] for v in values}) == len(values)
    return out


def draw(folder):
    """Plot solver samples without interpolation of threshold-crossing times."""
    data = traces(folder / "pulse_300K_760Torr.csv")
    fig, panels = plt.subplots(1, 2, figsize=(11, 5.2), sharey=True)
    fig.subplots_adjust(left=.085, right=.97, top=.70, bottom=.23, wspace=.12)
    fig.text(.05,.902, "Time needed to form P5 and P7", color=INK, fontsize=18, weight="bold")
    fig.text(.05,.817, "300 K    /    760 Torr      ·      Single capture pulse. Each curve approaches its own eventual amount.",
             color=SLATE, fontsize=11)
    for case, ax in enumerate(panels, 1):
        times, p5, p7 = zip(*data[case])
        ax.set_title("Case "+str(case), color=INK, loc="left", fontsize=13, weight="bold", pad=10)
        ax.set_xscale("log")
        ax.set_xlim(1.e-12, 1.e1)
        ax.set_ylim(-3., 104.)
        ax.xaxis.set_major_locator(FixedLocator([10.**x for x in range(-12,1,2)]))
        ax.xaxis.set_major_formatter(LogFormatterMathtext())
        ax.tick_params(colors=SLATE)
        ax.set_xlabel("Time after capture (s)", labelpad=5, color=INK)
        ax.spines[["top","right"]].set_visible(False)
        ax.spines[["left","bottom"]].set_color("#adc3d0")
        ax.grid(axis="y", color="#dce8f2", linewidth=.9)
        for label, series, color, marker, style in (
                ("P5    IEPOX + OH", p5, BLUE, "o", "-"),
                ("P7    hemiacetal + HO₂", p7, RUST, "s", "--")):
            fractions = [100. * value / series[-1] for value in series]
            ax.plot(times,fractions,color=color,marker=marker,ms=4,markevery=2,linestyle=style,
                    linewidth=2,markerfacecolor="white",label=label)
            print("Case",case,label,"fraction formed at 1 µs",fractions[times.index(1.e-6)] / 100.)
    panels[0].set_ylabel("Fraction of eventual product (%)", color=INK, labelpad=6)
    fig.legend(*panels[0].get_legend_handles_labels(), loc="lower center",
               ncol=2, frameon=False, bbox_to_anchor=(.5,.018), labelcolor=INK, handlelength=3.)
    fig.savefig(folder / "P5-P7-pulse.png",dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    draw(parser.parse_args().folder)
