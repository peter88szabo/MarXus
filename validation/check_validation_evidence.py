#!/usr/bin/env python3
"""Check selected stored validation evidence cited in docs/validation_status.md.

Standard library only. This guards the historical values and wording enumerated in
its check functions; it does not check every number in every historical README. It
does not run MESS, MESMER, or MarXus and does not create current predictive validation.

Usage:
    python3 validation/check_validation_evidence.py
    python3 validation/check_validation_evidence.py --write-exclusions
"""

from __future__ import annotations

import csv
import math
from pathlib import Path
import re
import sys
import tempfile

try:
    from .output_tables import read_tables as read_output_tables
except ImportError:  # Direct execution: python3 validation/check_validation_evidence.py
    from output_tables import read_tables as read_output_tables

ROOT = Path(__file__).resolve().parents[1]
VALIDATION = ROOT / "validation"
SYSTEM_DIRS = [VALIDATION / "c2h3_mess_example", VALIDATION / "ZZAllyl+O2_Gamma_Case2"]


class EvidenceError(RuntimeError):
    pass


def require(condition: bool, message: str) -> None:
    if not condition:
        raise EvidenceError(message)


def close(actual: float, expected: float, label: str, relative: float = 1.0e-10) -> None:
    require(
        math.isclose(actual, expected, rel_tol=relative, abs_tol=relative * max(1.0, abs(expected))),
        f"{label}: got {actual:.17g}, expected {expected:.17g}",
    )


def bounds(rows: list[dict[str, str]], field: str) -> tuple[float, float]:
    values = [float(row[field]) for row in rows]
    require(values, f"no values for {field}")
    return min(values), max(values)


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def finite(row: dict[str, str], field: str = "relative_deviation") -> bool:
    try:
        return math.isfinite(float(row[field]))
    except (ValueError, TypeError):
        return False


def exclusion_reason(row: dict[str, str]) -> str | None:
    if row.get("kind") != "identity":
        return None
    reasons = []
    if row.get("lambda_1_below_floor") == "yes":
        reasons.append("lambda_1 below double-precision floor; excluded from identity maximum")
    if not finite(row):
        reasons.append("non-finite relative deviation; excluded from identity maximum")
    return "; ".join(reasons) if reasons else None


def exclusions(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    result = []
    for row in rows:
        reason = exclusion_reason(row)
        if reason is not None:
            result.append({**row, "exclusion_reason": reason})
    return result


def write_exclusion_files() -> None:
    for directory in SYSTEM_DIRS:
        source = directory / "method_comparison.csv"
        rows = read_csv(source)
        fields = list(rows[0].keys()) + ["exclusion_reason"]
        target = directory / "method_comparison_exclusions.csv"
        with target.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
            writer.writeheader()
            writer.writerows(exclusions(rows))
        print(f"wrote {target.relative_to(ROOT)} ({len(exclusions(rows))} rows)")


def check_exclusion_files() -> None:
    for directory in SYSTEM_DIRS:
        rows = read_csv(directory / "method_comparison.csv")
        expected = exclusions(rows)
        target = directory / "method_comparison_exclusions.csv"
        require(target.is_file(), f"missing {target.relative_to(ROOT)}; run --write-exclusions")
        actual = read_csv(target)
        require(len(actual) == len(expected), f"{target}: wrong exclusion count")
        original_fields = list(rows[0].keys())
        for index, (got, want) in enumerate(zip(actual, expected)):
            for field in original_fields + ["exclusion_reason"]:
                require(got.get(field) == want.get(field), f"{target}: row {index + 2}, field {field}")


def check_mesmer_versions() -> None:
    base = VALIDATION / "acetyl_o2_mesmer" / "reference_mesmer"
    expected = {
        "example_AcetylO2/mesmer.log": "7.1",
        "qa_double_double/mesmer.log": "6.1",
        "tunnelling_zpe_eckart/Acetyl_O2_associationEx1.log": "6.0",
        "tunnelling_zpe_eckart/Acetyl_O2_associationEx2.log": "6.0",
        "reservoir_sink/mesmer.log": "7.1",
    }
    for relative, version in expected.items():
        text = (base / relative).read_text(encoding="utf-8", errors="replace")
        match = re.search(r"Mesmer v([0-9]+\.[0-9]+)", text)
        require(match is not None, f"no MESMER version in {relative}")
        require(match.group(1) == version, f"{relative}: got {match.group(1)}, expected {version}")
    print("MESMER reference versions: 7.1 example/reservoir, 6.1 QA double-double, 6.0 tunnelling")


def check_acetyl() -> None:
    base = VALIDATION / "acetyl_o2_mesmer"
    rows = read_csv(base / "comparison_table.csv")
    qa = [row for row in rows if "QA run, double-double" in row["reference"] and row["quantity"] != "Int1 loss"]
    require(len(qa) == 20, f"QA double-double resolved count: {len(qa)}, expected 20")
    deviations = [float(row["deviation_percent"]) for row in qa]
    close(min(deviations), -2.14645, "QA double-double minimum")
    close(max(deviations), -0.201336, "QA double-double maximum")

    def deviation(reference_part: str, quantity: str) -> float:
        matches = [row for row in rows if reference_part in row["reference"] and row["quantity"] == quantity]
        require(len(matches) == 1, f"expected one {reference_part}/{quantity} row")
        return float(matches[0]["deviation_percent"])

    close(deviation("QA run, double-double", "Int1 loss"), -29.3615, "QA Int1 loss exclusion")
    close(deviation("example run, double", "Int1 loss"), -68.8187, "example Int1 loss exclusion")
    close(deviation("example run, double", "Int1 -> Int2"), 1.42235, "example Int1->Int2 context")

    exact = read_csv(base / "exact_reference.csv")
    partitions = [row for row in exact if row["quantity"].startswith("q(")]
    mesmer = [float(row["mesmer_vs_exact_percent"]) for row in partitions if row["mesmer_vs_exact_percent"] != "nan"]
    marxus = [float(row["marxus_vs_exact_percent"]) for row in partitions if row["marxus_vs_exact_percent"] != "nan"]
    close(max(abs(value) for value in mesmer), 0.0006433121, "MESMER qtot maximum")
    require(max(abs(value) for value in mesmer) < 0.001, "MESMER qtot 0.001% bound")
    close(min(marxus), -0.3795952, "MarXus partition minimum")
    close(max(marxus), 0.002656707, "MarXus partition maximum")

    def exact_deviation(quantity: str, temperature: str) -> float:
        matches = [row for row in partitions if row["quantity"] == quantity and row["T_K"] == temperature]
        require(len(matches) == 1, f"expected one exact-reference row for {quantity} at {temperature}")
        return float(matches[0]["marxus_vs_exact_percent"])

    close(exact_deviation("q(Int1)", "298"), -0.1487805, "Int1 partition at 298 K")
    close(exact_deviation("q(TS1)", "298"), -0.3413615, "TS1 partition at 298 K")
    close(exact_deviation("q(TS1)", "250"), -0.3795952, "TS1 partition at 250 K")
    print("acetyl+O2: reference contexts, unresolved losses, and partition-function ranges verified")


def check_c2h4() -> None:
    base = VALIDATION / "c2h4_ho2_hindered_rotors"
    rotors = read_csv(base / "rotor_comparison.csv")
    close(max(float(row["lowest9_max_abs_diff_kcal"]) for row in rotors), 5.0e-6, "rotor level maximum")

    high = read_csv(base / "high_pressure_comparison.csv")
    require(len(high) == 6, f"high-pressure temperature count: {len(high)}, expected 6")
    fields = [field for field in high[0] if field.endswith("_mess_eckart_dev_percent")]
    require(len(fields) == 3, f"model-matched high-pressure fields: {fields}")
    deviations = [abs(float(row[field])) for row in high for field in fields]
    close(min(deviations), 0.017182, "model-matched high-pressure absolute minimum")
    close(max(deviations), 0.388658, "model-matched high-pressure absolute maximum")
    require(
        any(row["T_K"] == "2000" and float(row["P1->W2_mess_eckart_dev_percent"]) == -0.017182 for row in high),
        "high-pressure minimum condition",
    )
    require(
        any(row["T_K"] == "300" and float(row["P1->W2_mess_eckart_dev_percent"]) == -0.388658 for row in high),
        "high-pressure maximum condition",
    )
    rates = read_csv(base / "rate_comparison.csv")
    net_rates = [
        row for row in rates if row["variant"] == "mess_eckart" and row["quantity"] == "net P1->P2"
    ]
    close(bounds(net_rates, "dev_percent")[0], 0.102938, "net-rate minimum")
    close(bounds(net_rates, "dev_percent")[1], 0.538348, "net-rate maximum")

    electronic = read_csv(base / "electronic_levels_comparison.csv")
    net = [row for row in electronic if row["quantity"].strip() == "net P1->P2"]
    require(net, "no electronic-level net-rate rows")
    worst = max(net, key=lambda row: abs(float(row["mess_change_percent"]) - float(row["marxus_change_percent"])))
    difference = abs(float(worst["mess_change_percent"]) - float(worst["marxus_change_percent"]))
    close(difference, 0.50169, "electronic-level net-change maximum")
    require((worst["T_K"], worst["p_bar"]) == ("1000", "10"), "electronic-level maximum condition")
    close(float(worst["mess_change_percent"]), 8.97155, "MESS electronic-level change")
    close(float(worst["marxus_change_percent"]), 9.47324, "MarXus electronic-level change")

    equilibrium = read_csv(base / "equilibrium_constants_comparison.csv")
    worst = max(
        equilibrium,
        key=lambda row: abs(float(row["change_by_levels_mess_percent"]) - float(row["change_by_levels_marxus_percent"])),
    )
    difference = abs(float(worst["change_by_levels_mess_percent"]) - float(worst["change_by_levels_marxus_percent"]))
    close(difference, 0.0014005792947813234, "equilibrium-change maximum", relative=1.0e-12)
    close(float(worst["T_K"]), 2000.0, "equilibrium maximum temperature")

    for path in [ROOT / "README.md", ROOT / "docs" / "validation_status.md", base / "README.md"]:
        text = path.read_text(encoding="utf-8")
        require("0.07–0.39%" not in text, f"outdated high-pressure range in {path.relative_to(ROOT)}")
        require("0.017182–0.388658%" in text, f"verified high-pressure range missing in {path.relative_to(ROOT)}")
    print("C2H4+HO2: rotor, high-pressure/net-rate ranges, electronic-level, and equilibrium maxima verified")


def check_case2() -> None:
    base = VALIDATION / "ZZAllyl+O2_Gamma_Case2"
    log = base / "Gamma-Case2_from_ZZ_allyl+O2_Gamma4-Escape_CCSDT_version-1_2025_09_29_12.7kcal.log"
    require("TST level: E" in log.read_text(encoding="utf-8", errors="replace"), "stored MESS TST level is not E")

    capture = read_csv(base / "capture_comparison.csv")
    require(len(capture) == 7, f"Case-2 capture temperature count: {len(capture)}")
    close(bounds(capture, "dev_E_percent")[0], 0.436356, "Case-2 E-level capture minimum")
    close(bounds(capture, "dev_E_percent")[1], 0.533922, "Case-2 E-level capture maximum")
    close(bounds(capture, "dev_EJ_percent")[0], -10.723, "Case-2 EJ capture minimum")
    close(bounds(capture, "dev_EJ_percent")[1], -10.6363, "Case-2 EJ capture maximum")

    yields = read_csv(base / "net_yields_comparison.csv")
    require(len(yields) == 21, f"Case-2 yield condition count: {len(yields)}")
    close(bounds(yields, "dev_P5_percent")[0], 12.0156, "Case-2 exact-Eckart P5 minimum")
    close(bounds(yields, "dev_P5_percent")[1], 17.8238, "Case-2 exact-Eckart P5 maximum")
    close(bounds(yields, "dev_mess_eckart_P5_percent")[0], -0.546846, "Case-2 matched P5 minimum")
    close(bounds(yields, "dev_mess_eckart_P5_percent")[1], -0.336964, "Case-2 matched P5 maximum")

    high = read_csv(base / "high_pressure_comparison.csv")
    expected = {
        "B12": (0.244052, 0.295389, 7),
        "B23": (0.664656, 1.70858, 14),
        "B24": (0.829721, 1.58007, 14),
        "B34": (-0.128491, 0.840106, 14),
        "B36": (-0.234662, 0.158853, 14),
        "B4P1": (0.541317, 0.580540, 7),
        "B4P5": (1.12809, 1.15252, 7),
        "B6P7": (0.610633, 0.702917, 7),
    }
    for channel, (minimum, maximum, count) in expected.items():
        rows = [row for row in high if row["channel"] == channel]
        require(len(rows) == count, f"Case-2 {channel} row count: {len(rows)}, expected {count}")
        close(bounds(rows, "dev_mess_eckart_percent")[0], minimum, f"Case-2 {channel} minimum")
        close(bounds(rows, "dev_mess_eckart_percent")[1], maximum, f"Case-2 {channel} maximum")
    close(bounds(high, "dev_mess_eckart_percent")[0], -0.234662, "Case-2 global minimum")
    close(bounds(high, "dev_mess_eckart_percent")[1], 1.70858, "Case-2 global maximum")
    largest = max(high, key=lambda row: abs(float(row["dev_mess_eckart_percent"])))
    require(largest["channel"] == "B23", "Case-2 largest absolute deviation is not B23")
    close(abs(float(largest["dev_mess_eckart_percent"])), 1.70858, "Case-2 largest absolute deviation")

    for path in [ROOT / "README.md", ROOT / "docs" / "validation_status.md", base / "README.md"]:
        text = path.read_text(encoding="utf-8")
        for outdated in [
            "B4P5 k∞ within 1.1%",
            "B4P5 +1.1%",
            "B4P5's k∞ agrees within 1.1%",
            "High-pressure rate coefficients of every channel agree within 1.7%",
            "every high-pressure rate coefficient of that network agrees with MESS within 1.7%",
            "B23 +1.2 … +1.7%",
            "B24 +0.8 … +1.2%",
            "B34 and B36 within ±0.2%",
        ]:
            require(outdated not in text, f"outdated Case-2 wording {outdated!r} in {path.relative_to(ROOT)}")
        require("+1.12809 … +1.15252%" in text, f"verified B4P5 range missing in {path.relative_to(ROOT)}")
        require("1.70858%" in text, f"verified global Case-2 maximum missing in {path.relative_to(ROOT)}")
    summary = (base / "README.md").read_text(encoding="utf-8")
    for verified in [
        "+0.244052 … +0.295389%",
        "+0.664656 … +1.70858%",
        "+0.829721 … +1.58007%",
        "−0.128491 … +0.840106%",
        "−0.234662 … +0.158853%",
        "+0.541317 … +0.580540%",
        "+0.610633 … +0.702917%",
    ]:
        require(verified in summary, f"verified per-channel range missing: {verified}")
    print("Case 2: TST level, capture, P5-share, and every high-pressure channel range verified")


def check_c2h3() -> None:
    rows = read_csv(VALIDATION / "c2h3_mess_example" / "method_comparison.csv")
    excluded = exclusions(rows)
    require(len(excluded) == 60, f"C2H3 excluded identity count: {len(excluded)}, expected 60")
    expected = {
        "I5 pulse conservation": 0.000703,
        "I6 CSE loss balance (G13 eq. 29)": 2.265074,
        "I7 sum rule lambda_1 = k_uni": 1.739e10,
        "E eigen-solvers: k_uni inverse iteration vs LAPACK": 0.00018645917,
        "I3 one well: CSE k(W->P) = k_uni": 0.00018642441,
        "I6 CSE capture balance (G13 eq. 22)": 0.0,
    }
    for check, value in expected.items():
        matching = [row for row in excluded if row["check"] == check and finite(row)]
        require(matching, f"no excluded rows for {check}")
        actual = max(abs(float(row["relative_deviation"])) for row in matching)
        close(actual, value, f"excluded maximum: {check}")
    print("C2H3: 60 below-floor identity exclusions and their maxima verified")


def check_precision_wording() -> None:
    targets = [
        ROOT / "README.md",
        ROOT / "docs" / "methods" / "direct_time_integration.md",
        VALIDATION / "ZZAllyl+O2_Gamma_Case2" / "README.md",
        VALIDATION / "ZZAllyl+O2_Gamma_Case2" / "compare_with_mess.py",
        VALIDATION / "method_comparison.py",
    ]
    old_phrases = ["to the 7 printed digits", "all 7 printed digits", "precision of 7 printed digits", "(7 significant digits)"]
    for path in targets:
        text = path.read_text(encoding="utf-8")
        for phrase in old_phrases:
            require(phrase not in text, f"outdated precision claim {phrase!r} in {path.relative_to(ROOT)}")
    status = (ROOT / "docs" / "validation_status.md").read_text(encoding="utf-8")
    require("six significant digits" in status, "validation status must state the %.6g precision")
    print("printed-precision wording: six significant digits for %.6g")


def check_output_table_parser() -> None:
    stamped = """# marxus-provenance: 1
# capture-mode: runtime-execution-tree-and-toolchain
# package-version: 0.1.0
# source-revision: unknown
# source-dirty: unknown
# execution-toolchain: unknown
# setting.method: CSE
# setting.solver: BandedCholesky
# PARTIAL OUTPUT: example comment, not a table

# species: Partition functions Q
T[K],P[Torr],Q(W1),Q(B1)
1000,76,1.5,
1000,760,2.5,***

# CSE: Capture, return and net reaction of R
T[K],P[Torr],capture,net
1000,76,3.0,0.25
"""
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "stamped_tables.csv"
        path.write_text(stamped, encoding="utf-8")
        blocks = read_output_tables(path)
        require(list(blocks) == ["species: Partition functions Q", "CSE: Capture, return and net reaction of R"], f"metadata became tables: {list(blocks)}")
        rows = blocks["species: Partition functions Q"]
        require(len(rows) == 2 and rows[0]["Q(W1)"] == 1.5, "stamped table rows were not read")
        require(math.isnan(rows[0]["Q(B1)"]) and math.isnan(rows[1]["Q(B1)"]), "missing-cell policy changed")
        keyed = read_output_tables(path, keyed=True)
        require(set(keyed["species: Partition functions Q"]) == {(1000.0, 76.0), (1000.0, 760.0)}, "condition-keyed reader changed")
        require(keyed["CSE: Capture, return and net reaction of R"][(1000.0, 76.0)]["net"] == 0.25, "keyed value mismatch")

        malformed = Path(directory) / "malformed_tables.csv"
        malformed.write_text("# title\nT[K],P[Torr],Q\n1000,76\n", encoding="utf-8")
        try:
            read_output_tables(malformed)
        except ValueError:
            pass
        else:
            raise EvidenceError("malformed row width was silently accepted")
    print("output-table parser: stamped metadata excluded; keyed rows and malformed widths checked")


def run_checks() -> None:
    check_mesmer_versions()
    check_acetyl()
    check_case2()
    check_c2h4()
    check_c2h3()
    check_exclusion_files()
    check_precision_wording()
    check_output_table_parser()
    print("selected validation evidence checks passed (historical evidence, not a new simulation)")


if __name__ == "__main__":
    if sys.argv[1:] == ["--write-exclusions"]:
        write_exclusion_files()
    elif sys.argv[1:]:
        raise SystemExit(f"usage: {Path(sys.argv[0]).name} [--write-exclusions]")
    else:
        try:
            run_checks()
        except (EvidenceError, OSError, ValueError, KeyError) as error:
            raise SystemExit(f"validation evidence FAIL: {error}") from error
