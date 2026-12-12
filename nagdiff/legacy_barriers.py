"""Inspect older MOESM tables without granting them publisher provenance."""
from __future__ import annotations

import csv
import hashlib
import io
import math
import re
import zipfile
from pathlib import Path
from xml.etree import ElementTree

from .barrier_workbooks import NUMBER, PJ, WorkbookError, _address, _workbook_cells, normalize_to_pj

# The fixed CSV layout and the keyword scan share the same source assignments.
TARGETS = {
    "skyrmion_antiskyrmion_merge_to_hopfion": ("MOESM13", 2, ("skyrmion", "antiskyrmion", "merge", "hopfion")),
    "hopfion_collapse": ("MOESM13", 3, ("hopfion", "collapse")),
    "hopfion_escape": ("MOESM16", 2, ("hopfion", "escape")),
}
HEADER = re.compile(r"(?i:value|barrier|energy)(?:\s*(?:\(([^()]+)\)|\[([^\[\]]+)\]))?")


def _energy(cell: str, header: str):
    """Use the cell or its column label. An unrelated column supplies no energy."""
    text = cell.strip()
    number = NUMBER.match(text)
    if not number:
        return None
    inline_unit = text[number.end():].strip()
    header = header.strip()
    if header in PJ:
        column_unit = header
    elif header:
        label = HEADER.fullmatch(header)
        if not label:
            return None
        column_unit = (label[1] or label[2] or "").strip()
    else:
        column_unit = ""

    if inline_unit and column_unit and inline_unit != column_unit:
        raise WorkbookError(f"Conflicting energy units in {cell!r} and {header!r}")
    unit = inline_unit or column_unit
    if not unit:
        raise WorkbookError(f"Missing energy unit for {cell!r}")
    value = normalize_to_pj(number.group(), unit)
    converted = float(value)
    if not math.isfinite(converted) or (value != 0 and converted == 0):
        raise WorkbookError("Energy outside representable pJ range")
    return value, unit


def _tables(path: Path, data: bytes):
    if path.suffix == ".csv":
        reader = csv.reader(io.StringIO(data.decode("utf-8-sig"), newline=""))
        yield path.stem, {i: dict(enumerate(row, 1)) for i, row in enumerate(reader, 1)}
        return

    try:
        sheets = _workbook_cells(data, required_sheets=None)
    except (zipfile.BadZipFile, ElementTree.ParseError, KeyError, IndexError) as exc:
        raise WorkbookError(f"Invalid legacy workbook {path.name}: {exc}") from exc
    for name, cells in sheets.items():
        rows = {}
        for address, (kind, raw) in cells.items():
            if kind in {"text", "n"}:
                _, row, column = _address(address)
                rows.setdefault(row, {})[column] = raw
        yield name, rows


def _transition(label: str) -> str | None:
    text = label.casefold()
    matches = [state for state, (_, _, words) in TARGETS.items() if all(word in text for word in words)]
    if len(matches) > 1:
        raise WorkbookError(f"Ambiguous transition label: {label!r}")
    return matches[0] if matches else None


def _locations(rows, state, strict):
    if strict:
        fixed_row = TARGETS[state][1]
        row = rows.get(fixed_row, {})
        if 2 in row and _transition(row.get(1, "")) in (None, state):
            yield fixed_row, 2
        return
    for index, row in sorted(rows.items()):
        columns = sorted(row)
        for pos, column in enumerate(columns):
            if _transition(row[column]) == state:
                for candidate in columns[pos + 1:pos + 6]:
                    yield index, candidate


def _source_files(root: Path, strict: bool):
    for group in ("MOESM13", "MOESM16"):
        patterns = [f"{group}.csv"] if strict else [
            f"{group}*.csv", f"{group}/*.csv", f"{group}*.xlsx", f"{group}/*.xlsx",
        ]
        for pattern in patterns:
            for path in sorted(root.glob(pattern)):
                if path.is_file():
                    yield group, path


def _candidate(rows, state, strict):
    headers = rows.get(1, {})
    if any(_transition(text) for text in headers.values()):
        headers = {}  # First row is a transition with an inline unit.
    for row, col in _locations(rows, state, strict):
        energy = _energy(rows[row][col], headers.get(col, ""))
        if energy is not None:
            value, unit = energy
            return {
                "barrier_pj": float(value), "barrier_pj_decimal": str(value),
                "unit": "pJ", "source_unit": unit, "row": row, "column": col,
            }
    return None


def _scan(root: Path, strict: bool) -> list[dict]:
    results = {}
    for group, path in _source_files(root, strict):
        data = path.read_bytes()
        digest = hashlib.sha256(data).hexdigest()
        for sheet, rows in _tables(path, data):
            for state, (source, _, _) in TARGETS.items():
                if source != group or state in results:
                    continue
                candidate = _candidate(rows, state, strict)
                if candidate is not None:
                    results[state] = {
                        **candidate, "state": state, "source_file": str(path),
                        "sha256": digest, "sheet_name": sheet,
                        "extraction_method": "strict_csv_mapping" if strict else "keyword_row_scan",
                    }
    return [results[state] for state in TARGETS if state in results]


def read_legacy_candidates(raw_dir: str | Path, mode: str = "auto") -> list[dict]:
    """Return unreviewed legacy candidates for inspection, never for scoring."""
    if mode not in ("auto", "strict", "heuristic"):
        raise ValueError(f"Unknown legacy extraction mode: {mode!r}")
    root = Path(raw_dir)
    if mode != "heuristic":
        records = _scan(root, strict=True)
        if mode == "strict" or len(records) == len(TARGETS):
            return records
    return _scan(root, strict=False)
