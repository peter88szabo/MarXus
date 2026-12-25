"""Read MarXus ``*_tables.csv`` files using only the Python standard library.

A table title is a ``# ...`` comment immediately followed by the documented
``T[K],P[Torr],...`` header. Other comments, including the versioned provenance
preamble and partial-output notices, are metadata rather than empty tables.
"""

from __future__ import annotations

import math
from pathlib import Path


def _is_header(line: str) -> bool:
    return line == "T[K],P[Torr]" or line.startswith("T[K],P[Torr],")


def read_tables(path: str | Path, *, keyed: bool = False):
    """Return ``{title: [row, ...]}``, or condition-keyed rows when ``keyed``.

    Every row maps column names to floats. Empty and ``***`` cells are NaN.
    Malformed headers and row widths are errors instead of being silently
    truncated by ``zip``.
    """

    path = Path(path)
    lines = path.read_text(encoding="utf-8-sig").splitlines()
    blocks: dict[str, list[dict[str, float]]] = {}
    title: str | None = None
    header: list[str] | None = None

    for index, line in enumerate(lines):
        line_number = index + 1
        if line.startswith("#"):
            if line.startswith("# ") and index + 1 < len(lines) and _is_header(lines[index + 1]):
                title = line[2:]
                header = None
                blocks[title] = []
            else:
                # Provenance, run comments, and partial-output notices end any
                # preceding block; they never create a numerical table.
                title = None
                header = None
            continue
        if not line.strip():
            title = None
            header = None
            continue
        if title is None:
            continue
        if header is None:
            if not _is_header(line):
                raise ValueError(f"{path}:{line_number}: expected T[K],P[Torr],... header")
            header = line.split(",")
            continue

        fields = line.split(",")
        if len(fields) != len(header):
            raise ValueError(
                f"{path}:{line_number}: row has {len(fields)} fields, expected {len(header)}"
            )
        row = {
            name: (math.nan if value in ("", "***") else float(value))
            for name, value in zip(header, fields)
        }
        blocks[title].append(row)

    if not keyed:
        return blocks
    return {
        title: {(row["T[K]"], row["P[Torr]"]): row for row in rows}
        for title, rows in blocks.items()
    }
