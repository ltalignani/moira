"""Tab-separated result tables: one number format, reading, writing and
concatenating the per-chromosome or per-pair parts of a table."""
from __future__ import annotations

import csv
import math
from pathlib import Path
from typing import Iterable


def fmt(x) -> str:
    """A table cell: text and booleans as they are, integers in full, other
    numbers with 10 significant digits, and an empty cell for None, NaN or inf."""
    if x is None:
        return ""
    if isinstance(x, str):
        return x
    kind = getattr(getattr(x, "dtype", None), "kind", "")  # numpy scalars
    if isinstance(x, bool) or kind == "b":
        return str(bool(x))
    if isinstance(x, int) or kind in ("i", "u"):
        return str(int(x))
    x = float(x)
    return format(x, ".10g") if math.isfinite(x) else ""


def read_tsv(path: Path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, cols: list[str], rows: Iterable[dict]) -> None:
    """Write `rows` (dicts holding at least `cols`), every value through fmt."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(fmt(r[c]) for c in cols) + "\n")


def concat_tsv(parts: list[Path], out: Path) -> None:
    """Concatenate tables sharing one header (the header written once)."""
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w") as fh:
        for i, p in enumerate(parts):
            lines = Path(p).read_text().splitlines()
            for line in lines if i == 0 else lines[1:]:
                fh.write(line + "\n")
