#!/usr/bin/env python3
"""Reproduce the gallery energy figures with the MarXus native renderer.

Run from the MarXus calculation directory. By default Rust renders one
figure per example with PNG, JPEG and vector PDF encoders. With --exports,
reuse previously rendered figures from the same test. Only the corresponding
PNG files are copied to the report and its bundled example results.
"""

import argparse
from pathlib import Path
import os
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
CASES = ("ZZ-Case1", "ZZ-Case2", "acetyl-O2", "vinyl-O2", "C3H3", "CH3NO2", "ethyl-O2")
TEST = "gui::workbench::network::pes::tests::multiwell_figures_keep_the_full_network_on_export"


def render(source, dest):
    """Call the same scene builder exercised by the interactive PES.

    The test uses supplied E + ZPE in kcal/mol, the deck's automatic energy
    reference and the full topology. Dashed links have no tight TS ordinate.
    No coordinates or energies are read from screenshots.
    """
    # Cargo normally runs a test from the package root. The narrow runner
    # preserves the user's designated working directory for each test.
    runner = dest / "run_from_calc.sh"
    runner.write_text('#!/bin/sh\ncd "$CALC_DIR" || exit 1\nexec "$@"\n')
    env = dict(os.environ, MARXUS_FIGURE_TEST_DIR=str(dest), CALC_DIR=str(Path.cwd()),
               CARGO_TARGET_X86_64_UNKNOWN_LINUX_GNU_RUNNER=f"sh {runner}",
               OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               CARGO_BUILD_JOBS="4", RAYON_NUM_THREADS="4")
    subprocess.run(["cargo", "test", "--manifest-path", str(source/"Cargo.toml"),
                    "--release", "--lib", "--locked", "--offline", "-j", "4", TEST,
                    "--", "--exact", "--test-threads=1"], env=env, check=True)


def publish(folder):
    """Check all three file signatures before copying the PNGs."""
    # The source-tree version lives next to the example tables. A copy
    # at the top level of the guide also updates its embedded results.
    roots = [HERE]
    results = HERE / "examples/workbench/results"
    if results.is_dir():
        roots.append(results)
    for case in CASES:
        stem = "PES-" + case
        for ext, magic in [("png", b"\x89PNG"), ("jpg", b"\xff\xd8"), ("pdf", b"%PDF-")]:
            with (folder / f"{stem}.{ext}").open("rb") as stream:
                if stream.read(len(magic)) != magic:
                    raise ValueError(f"Incorrect {ext} signature for {case}")
        for root in roots:
            shutil.copyfile(folder/(stem + ".png"), root/(stem + ".png"))
        print("Verified", stem)


def main():
    """Render from a checkout or publish existing native export samples."""
    p = argparse.ArgumentParser(description=__doc__)
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--source", type=Path, help="Path to the MarXus source checkout")
    source.add_argument("--exports", type=Path, help="Directory holding all native sample exports")
    args = p.parse_args()
    if args.exports:
        publish(args.exports)
    else:
        with tempfile.TemporaryDirectory(dir=Path.cwd(), prefix="pes-render-") as work:
            render(args.source.resolve(), Path(work))
            publish(Path(work))


if __name__ == "__main__":
    main()
