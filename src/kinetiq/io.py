"""Reading experimental data from CSV, TSV and Excel files.

kinetiq expects *tidy* data: one measurement per row. Column names are
matched flexibly, so all of these are understood:

=============  ==============================================================
Column         Accepted names (case-insensitive)
=============  ==============================================================
substrate      substrate, s, [s], substrate_concentration, substrate_conc
rate           rate, v, v0, velocity, initial_rate
inhibitor      inhibitor, i, [i], inhibitor_concentration, inhibitor_conc
dose           dose, concentration, conc, compound_concentration
response       response, activity, signal, inhibition, percent_activity
=============  ==============================================================

Units can be written in brackets after the name, e.g. ``substrate (uM)`` or
``rate [nmol/min/mg]``; they are stored in ``df.attrs["units"]`` and used to
label plots and reports.

Replicates can be separate rows, or separate columns named like ``rate_1``,
``rate_2`` (or ``rep1``, ``rep2``), which are converted to rows automatically.

Files as they come out of a lab are accepted where the meaning is clear: a
title above the header row, decimal commas (``0,5``), and empty or text cells
(``nd``, ``n/a``), which are left out. Everything that was changed or left
out is listed in ``df.attrs["notes"]``.
"""

from __future__ import annotations

import csv
import io as _io
import re
from pathlib import Path

import numpy as np
import pandas as pd

__all__ = ["read_data", "normalise_columns", "to_number"]

SYNONYMS = {
    "substrate": ["substrate", "s", "[s]", "substrate_concentration", "substrate_conc"],
    "rate": ["rate", "v", "v0", "velocity", "initial_rate", "initial_velocity"],
    "inhibitor": ["inhibitor", "i", "[i]", "inhibitor_concentration", "inhibitor_conc"],
    "dose": ["dose", "concentration", "conc", "compound_concentration", "x"],
    "response": ["response", "activity", "signal", "inhibition", "percent_activity", "y"],
}
_LOOKUP = {alias: canonical for canonical, aliases in SYNONYMS.items() for alias in aliases}
_UNIT_RE = re.compile(r"^(?P<name>.*?)\s*[\(\[](?P<unit>[^\)\]]*)[\)\]]\s*$")
_REPLICATE_RE = re.compile(r"^(?P<base>rate|v|velocity|response|signal|activity|rep|replicate)[ _\-]?\d+$")


def _split_unit(column: str) -> tuple[str, str | None]:
    """'substrate (uM)' -> ('substrate', 'uM'). Bare '[s]' is a name, not a unit."""
    text = str(column).strip()
    if text.lower() in _LOOKUP:
        return text, None
    m = _UNIT_RE.match(text)
    if m and m.group("name"):
        return m.group("name").strip(), (m.group("unit").strip() or None)
    return text, None


def _key(column) -> str:
    return _split_unit(column)[0].lower().replace(" ", "_")


def _is_known(column) -> bool:
    key = _key(column)
    return key in _LOOKUP or bool(_REPLICATE_RE.match(key))


_SIMPLE_RE = re.compile(r"^[-+]?(\d+([.,]\d*)?|[.,]\d+)([eE][-+]?\d+)?$")
_COMMA_GROUPS_RE = re.compile(r"^[-+]?[1-9]\d{0,2}(,\d{3})+(\.\d+)?([eE][-+]?\d+)?$")
_DOT_GROUPS_RE = re.compile(r"^[-+]?[1-9]\d{0,2}(\.\d{3})+(,\d+)?([eE][-+]?\d+)?$")


def to_number(value, decimal: str | None = None) -> float | None:
    """A cell as a number, or None if it is not one.

    ``decimal`` is the file's decimal mark: ``"."`` (then ``1,000`` is a
    thousand), ``","`` (then ``0,5`` is a half and ``1.000`` a thousand), or
    None to decide per cell (``0,5`` -> 0.5, ``1,000`` -> 1000; a number with
    both marks uses the last one as the decimal mark).
    """
    if value is None:
        return None
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        return float(value) if value == value else None  # NaN -> None
    text = str(value).strip().replace("\u2212", "-").replace(" ", "").replace("\u00a0", "")
    if not text:
        return None
    if decimal == ".":
        if "," in text:
            if not _COMMA_GROUPS_RE.match(text):
                return None
            text = text.replace(",", "")
    elif decimal == ",":
        if _DOT_GROUPS_RE.match(text):
            text = text.replace(".", "")
        text = text.replace(",", ".")
    elif "," in text and "." in text:
        mark = "," if text.rfind(",") > text.rfind(".") else "."
        text = text.replace("." if mark == "," else ",", "").replace(",", ".")
    elif _COMMA_GROUPS_RE.match(text):
        text = text.replace(",", "")
    elif _DOT_GROUPS_RE.match(text) and text.count(".") > 1:
        text = text.replace(".", "")
    elif _SIMPLE_RE.match(text):
        text = text.replace(",", ".")
    else:
        return None
    try:
        return float(text)
    except ValueError:
        return None


def _coerce(df: pd.DataFrame, columns: list, decimal: str | None):
    """Turn the given columns into numbers.

    Returns the table, the unreadable cells per column, and which separators were seen.
    """
    skipped: dict = {}
    seen = {"decimal comma": False, "thousands": False}
    for col in columns:
        values = []
        for row, cell in zip(df.index, df[col], strict=True):
            number = to_number(cell, decimal)
            if number is None and not _blank(cell):
                skipped.setdefault(col, []).append(f"row {row} '{_split_unit(col)[0]}': {str(cell).strip()!r}")
            if number is not None and isinstance(cell, str) and ("," in cell or cell.count(".") > 1):
                plain = to_number(cell.replace(",", ""), ".")
                if plain is not None and plain == number:
                    seen["thousands"] = True
                else:
                    seen["decimal comma"] = True
            values.append(np.nan if number is None else number)
        df[col] = np.asarray(values, float)
    return df, skipped, seen


def _skipped_note(cells: list[str]) -> str:
    shown = "; ".join(cells[:5]) + (f"; and {len(cells) - 5} more" if len(cells) > 5 else "")
    return (f"{len(cells)} cell{'s' if len(cells) != 1 else ''} could not be read as a number and "
            f"{'were' if len(cells) != 1 else 'was'} left out ({shown}). Cells must hold plain numbers "
            "(e.g. 0.5, not '0.5 uM'). If that was a measurement, correct it in the file.")


def _blank(cell) -> bool:
    return cell is None or (isinstance(cell, float) and cell != cell) or str(cell).strip() in ("", "nan")


def normalise_columns(df: pd.DataFrame) -> pd.DataFrame:
    """Rename columns to kinetiq's standard names, record their units, and read the numbers."""
    notes = list(df.attrs.get("notes", []))
    df = df.copy()
    units: dict[str, str] = {}
    rename: dict[str, str] = {}
    replicate_cols: list[str] = []
    replicate_unit = None
    meaning: dict[str, list[str]] = {}

    for col in df.columns:
        name, unit = _split_unit(col)
        key = name.lower().replace(" ", "_")
        if key not in _LOOKUP and _REPLICATE_RE.match(key):
            replicate_cols.append(col)
            replicate_unit = replicate_unit or unit
            continue
        canonical = _LOOKUP.get(key, key)
        rename[col] = canonical
        meaning.setdefault(canonical, []).append(str(col))
        if unit and canonical in SYNONYMS:
            units[canonical] = unit

    for canonical, cols in meaning.items():
        if canonical in SYNONYMS and len(cols) > 1:
            raise ValueError(
                f"The columns {' and '.join(repr(c) for c in cols)} both mean '{canonical}', so kinetiq cannot "
                "tell which one to use. Delete or rename one of them (for example add 'notes' to its name).")

    df = df.rename(columns=rename)
    known = [c for c in df.columns if c in SYNONYMS]
    df, skipped, seen = _coerce(df, known + replicate_cols, df.attrs.get("decimal"))
    if seen["decimal comma"]:
        notes.append("Numbers with a decimal comma (e.g. 0,5) were read as decimals (0.5).")
    if seen["thousands"]:
        notes.append("Thousands separators were removed (e.g. 1,000 was read as 1000).")

    if replicate_cols:
        # Wide -> long: one row per replicate measurement.
        target = "response" if "dose" in df.columns else "rate"
        if target in df.columns:
            raise ValueError(
                f"The file has replicate columns ({', '.join(map(str, replicate_cols))}) and also a "
                f"'{target}' column (perhaps their average). Delete the '{target}' column: kinetiq uses "
                "the replicates themselves.")
        id_cols = [c for c in df.columns if c not in replicate_cols]
        df = df.melt(id_vars=id_cols, value_vars=replicate_cols, var_name="replicate", value_name=target)
        # "rate_2 (nmol/min)" -> "2"
        df["replicate"] = df["replicate"].map(lambda c: re.sub(r"\D", "", _split_unit(c)[0]) or str(c))
        if replicate_unit:
            units[target] = replicate_unit

    df = df.dropna(how="all")
    response = "response" if "dose" in df.columns else "rate"
    if response in df.columns:
        missing = int(df[response].isna().sum())
        if missing and replicate_cols:
            df = df[df[response].notna()]  # empty replicate cells: nothing was measured there
        elif missing:
            notes.append(f"{missing} row{'s have' if missing != 1 else ' has'} no {response} value and "
                         f"{'are' if missing != 1 else 'is'} not used.")
    if "inhibitor" in df.columns and (df["inhibitor"] > 0).any() and df["inhibitor"].isna().any():
        count = int(df["inhibitor"].isna().sum())
        df["inhibitor"] = df["inhibitor"].fillna(0.0)
        skipped.pop("inhibitor", None)
        notes.append(f"{count} empty or text cell{'s' if count != 1 else ''} in the inhibitor column "
                     "(e.g. 'control' or 'none') were taken as 0, i.e. no inhibitor.")
    cells = [c for col_cells in skipped.values() for c in col_cells]
    if cells:
        notes.append(_skipped_note(cells))
    df.attrs["units"] = units
    df.attrs["notes"] = notes
    return df


#: How far down a file kinetiq looks for the row with the column names
#: (instrument exports can start with dozens of lines about the run).
HEADER_SEARCH_ROWS = 100


def _known_count(row) -> int:
    return sum(1 for c in row if not _blank(c) and _is_known(c))


def _rows_from_text(text: str, delimiter: str | None) -> list[list[str]]:
    lines = [line for line in text.splitlines() if line.strip() and not line.lstrip().startswith("#")]
    if delimiter is not None:
        return list(csv.reader(_io.StringIO("\n".join(lines)), delimiter=delimiter))
    # Choose the separator that reveals the most recognised column names, so commas in a title line
    # or in decimal numbers cannot mislead it; fall back to the csv module's guess.
    best, best_score = None, (0, 0)
    for candidate in (";", "\t", ","):
        rows = list(csv.reader(_io.StringIO("\n".join(lines)), delimiter=candidate))
        counts = [_known_count(r) for r in rows[:HEADER_SEARCH_ROWS]]
        if not counts or max(counts) == 0:
            continue
        header = counts.index(max(counts))
        width = len(rows[header])
        consistent = sum(1 for r in rows[header + 1:] if len(r) == width)
        score = (max(counts), consistent)
        if score > best_score:
            best, best_score = rows, score
    if best is not None:
        return best
    try:
        delimiter = csv.Sniffer().sniff("\n".join(lines[:50]), delimiters=";\t,").delimiter
    except csv.Error:
        delimiter = ","
    return list(csv.reader(_io.StringIO("\n".join(lines)), delimiter=delimiter))


def _decode(raw: bytes) -> str:
    """Text of a file: UTF-8 (with or without BOM), UTF-16 (BOM or many zero bytes), else Windows-1252."""
    if raw.startswith((b"\xff\xfe", b"\xfe\xff")) or (raw and raw.count(b"\x00") > len(raw) // 4):
        try:
            return raw.decode("utf-16")
        except UnicodeDecodeError:
            pass
    try:
        return raw.decode("utf-8-sig")
    except UnicodeDecodeError:
        return raw.decode("cp1252", errors="replace")


_DOT_DECIMAL_RE = re.compile(r"^[-+]?\d*\.\d+([eE][-+]?\d+)?$")
_COMMA_DECIMAL_RE = re.compile(r"^[-+]?\d*,\d+([eE][-+]?\d+)?$")


def _decimal_mark(rows: list[list], delimiter_is_comma: bool) -> str | None:
    """The decimal mark used in a text file: '.', ',' or None if it cannot be told."""
    if delimiter_is_comma:
        return "."  # a comma-separated file cannot use unquoted decimal commas; quoted 1,000 is a thousand
    dots = commas = ambiguous = 0
    for row in rows:
        for cell in row:
            text = str(cell).strip().replace(" ", "") if cell is not None else ""
            if _DOT_DECIMAL_RE.match(text) and not _DOT_GROUPS_RE.match(text):
                dots += 1
            elif _COMMA_DECIMAL_RE.match(text):
                if _COMMA_GROUPS_RE.match(text):
                    ambiguous += 1  # 1,000: a thousand, or one?
                else:
                    commas += 1
    if commas and not dots:
        return ","
    if dots and not commas:
        return "."
    if ambiguous and not dots:
        return ","  # semicolon or tab files come from places where the comma is the decimal mark
    return None


def _table(rows: list[list], notes: list[str], merged_below: list[int] | None = None) -> pd.DataFrame:
    """A table from raw rows, using the row with the most recognised column names as the header."""
    width = max((len(r) for r in rows), default=0)
    rows = [list(r) + [None] * (width - len(r)) for r in rows]
    counts = [_known_count(r) for r in rows[:HEADER_SEARCH_ROWS]]
    header = counts.index(max(counts)) if counts and max(counts) > 0 else 0
    if header:
        notes.append(f"The column names were found in row {header + 1}; the row"
                     f"{'s' if header > 1 else ''} above {'were' if header > 1 else 'was'} skipped.")
    if merged_below and any(r > header for r in merged_below):
        notes.append("Merged cells were filled in with their value on every row they span.")
    above = rows[header - 1] if header else [None] * width
    names, seen = [], set()
    for j, cell in enumerate(rows[header] if rows else []):
        name = str(cell).strip() if not _blank(cell) else f"column {j + 1}"
        if _is_known(name) and _split_unit(name)[1] is None and not _blank(above[j]):
            unit = _split_unit(str(above[j]))[1]  # e.g. "Rate (nmol/min)" spanning rep1, rep2, rep3
            if unit and _key(str(above[j])) in _LOOKUP:
                name = f"{name} ({unit})"
        if name in seen:
            if _is_known(name):
                raise ValueError(f"The column name '{name}' appears more than once. Give each column its own "
                                 "name (e.g. rep1, rep2, rep3).")
            k = 2
            while f"{name} #{k}" in seen:
                k += 1
            name = f"{name} #{k}"
        seen.add(name)
        names.append(name)
    df = pd.DataFrame(rows[header + 1:], columns=names, index=range(header + 2, len(rows) + 1), dtype=object)
    empty = [c for c in df.columns if c.startswith("column ") and all(_blank(v) for v in df[c])]
    df = df.drop(columns=empty)
    keep = [not all(_blank(v) for v in r) for r in df.itertuples(index=False)]
    return df.loc[keep] if len(df) else df


def _excel_rows(path: Path, sheet) -> tuple[list[list], list[int], list[str]]:
    """Cell values of one sheet, with merged cells filled in; also the sheet names."""
    if path.suffix.lower() == ".xls":
        book = pd.ExcelFile(path)
        raw = pd.read_excel(book, sheet_name=0 if sheet is None else sheet, header=None, dtype=object)
        return raw.where(raw.notna(), None).values.tolist(), [], book.sheet_names
    import openpyxl

    book = openpyxl.load_workbook(path, data_only=True)
    ws = book.worksheets[sheet] if isinstance(sheet, int) else book[sheet] if sheet else book.worksheets[0]
    rows = [list(r) for r in ws.iter_rows(values_only=True)]
    merged = []
    for rng in ws.merged_cells.ranges:
        value = ws.cell(rng.min_row, rng.min_col).value
        for r in range(rng.min_row - 1, min(rng.max_row, len(rows))):
            for c in range(rng.min_col - 1, min(rng.max_col, len(rows[r]))):
                rows[r][c] = value
        merged.append(rng.min_row - 1)
    return rows, merged, book.sheetnames


def read_data(path: str | Path, sheet: str | int | None = None) -> pd.DataFrame:
    """Read a data file into a tidy DataFrame with standard column names.

    Parameters
    ----------
    path
        A ``.csv``, ``.tsv``/``.txt`` or ``.xlsx``/``.xls`` file.
    sheet
        Excel sheet name or index (default: the first sheet).
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Data file not found: {path}")
    suffix = path.suffix.lower()
    notes: list[str] = []
    decimal, merged, sheets = None, [], []
    if suffix in {".xlsx", ".xlsm", ".xls"}:
        rows, merged, sheets = _excel_rows(path, sheet)
    else:
        text = _decode(path.read_bytes())
        delimiter = "\t" if suffix in {".tsv", ".tab"} else None
        rows = _rows_from_text(text, delimiter)
        comma_separated = delimiter is None and len(rows) > 0 and _split_check(text, rows)
        decimal = _decimal_mark(rows, comma_separated)
    df = _table(rows, notes, merged)
    if sheets and len(sheets) > 1 and not any(_is_known(c) for c in df.columns):
        current = sheets[0] if sheet is None else sheet
        others = ", ".join(s for s in sheets if s != current)
        notes.append(f"No kinetiq columns were found on sheet '{current}'. This file also has the sheet(s) "
                     f"{others}: choose one with --sheet NAME on the command line, or with the Sheet menu "
                     "in the app.")
    df.attrs["notes"] = notes
    df.attrs["decimal"] = decimal
    df = normalise_columns(df)
    df.attrs["source"] = str(path)
    return df


def _split_check(text: str, rows: list[list]) -> bool:
    """True if the rows were split on commas (so a comma inside a number is a thousands separator)."""
    header = max(range(min(len(rows), HEADER_SEARCH_ROWS)), key=lambda i: _known_count(rows[i]))
    line = [line for line in text.splitlines() if line.strip() and not line.lstrip().startswith("#")][header]
    return len(rows[header]) > 1 and line.count(",") >= len(rows[header]) - 1 and ";" not in line \
        and "\t" not in line
