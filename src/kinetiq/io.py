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


_NUMBER_RE = re.compile(r"^[-+]?(\d+([.,]\d*)?|[.,]\d+)([eE][-+]?\d+)?$")
_GROUPED_RE = re.compile(r"^[-+]?\d{1,3}([.,]\d{3})+([.,]\d+)?$")


def to_number(value) -> float | None:
    """A cell as a number, or None if it is not one.

    Accepts decimal points and decimal commas (``0,5``), and thousands
    separators when a number has both (``1.234,5`` or ``1,234.5``).
    """
    if value is None:
        return None
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        return float(value) if value == value else None  # NaN -> None
    text = str(value).strip().replace("\u2212", "-").replace(" ", "")
    if not text:
        return None
    if "," in text and "." in text:
        decimal = "," if text.rfind(",") > text.rfind(".") else "."
        text = text.replace("." if decimal == "," else ",", "").replace(",", ".")
    elif _NUMBER_RE.match(text):
        text = text.replace(",", ".")
    elif not _GROUPED_RE.match(text):
        return None
    try:
        return float(text)
    except ValueError:
        return None


def _coerce(df: pd.DataFrame, columns: list, notes: list[str]) -> pd.DataFrame:
    """Turn the given columns into numbers; note cells that are not numbers."""
    skipped, commas = [], False
    for col in columns:
        values = []
        for row, cell in zip(df.index, df[col], strict=True):
            number = to_number(cell)
            if number is None and not _blank(cell):
                skipped.append(f"row {row} '{_split_unit(col)[0]}': {str(cell).strip()!r}")
            if number is not None and isinstance(cell, str) and "," in cell:
                commas = True
            values.append(np.nan if number is None else number)
        df[col] = np.asarray(values, float)
    if commas:
        notes.append("Numbers with a decimal comma (e.g. 0,5) were read as decimals (0.5).")
    if skipped:
        shown = "; ".join(skipped[:5]) + (f"; and {len(skipped) - 5} more" if len(skipped) > 5 else "")
        notes.append(f"{len(skipped)} cell{'s' if len(skipped) != 1 else ''} could not be read as a number "
                     f"and {'were' if len(skipped) != 1 else 'was'} left out ({shown}). If that was a "
                     "measurement, correct it in the file.")
    return df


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
    df = _coerce(df, known + replicate_cols, notes)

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
        notes[:] = [n for n in notes if "'inhibitor'" not in n or "could not be read" not in n]
        notes.append(f"{count} empty or text cell{'s' if count != 1 else ''} in the inhibitor column "
                     "(e.g. 'control' or 'none') were taken as 0, i.e. no inhibitor.")
    df.attrs["units"] = units
    df.attrs["notes"] = notes
    return df


def _rows_from_text(text: str, delimiter: str | None) -> list[list[str]]:
    lines = [line for line in text.splitlines() if line.strip() and not line.lstrip().startswith("#")]
    if delimiter is None:
        sample = "\n".join(lines[:50])
        counts = {d: sum(line.count(d) for line in lines[:50]) for d in (";", "\t", ",")}
        try:
            delimiter = csv.Sniffer().sniff(sample, delimiters=";\t,").delimiter
        except csv.Error:
            delimiter = max(counts, key=counts.get) if any(counts.values()) else ","
    return list(csv.reader(_io.StringIO("\n".join(lines)), delimiter=delimiter))


def _decode(raw: bytes) -> str:
    for encoding in ("utf-8-sig", "utf-16", "cp1252"):
        try:
            text = raw.decode(encoding)
        except UnicodeDecodeError:
            continue
        if encoding != "utf-16" or "\x00" not in text:
            return text
    return raw.decode("latin-1")


def _table(rows: list[list], notes: list[str]) -> pd.DataFrame:
    """A table from raw rows, using the first row with recognised column names as the header."""
    width = max((len(r) for r in rows), default=0)
    rows = [list(r) + [None] * (width - len(r)) for r in rows]
    header = 0
    for i, row in enumerate(rows[:15]):
        if any(not _blank(c) and _is_known(c) for c in row):
            header = i
            break
    if header:
        notes.append(f"The column names were found in row {header + 1}; the row"
                     f"{'s' if header > 1 else ''} above {'were' if header > 1 else 'was'} skipped.")
    names, seen = [], set()
    for j, cell in enumerate(rows[header] if rows else []):
        name = str(cell).strip() if not _blank(cell) else f"column {j + 1}"
        while name in seen:
            name += " (2)"
        seen.add(name)
        names.append(name)
    df = pd.DataFrame(rows[header + 1:], columns=names, index=range(header + 2, len(rows) + 1), dtype=object)
    empty = [c for c in df.columns if c.startswith("column ") and all(_blank(v) for v in df[c])]
    df = df.drop(columns=empty)
    return df[[not all(_blank(v) for v in r) for r in df.itertuples(index=False)]]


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
    if suffix in {".xlsx", ".xlsm", ".xls"}:
        raw = pd.read_excel(path, sheet_name=0 if sheet is None else sheet, header=None, dtype=object)
        rows = raw.where(raw.notna(), None).values.tolist()
    else:
        text = _decode(path.read_bytes())
        rows = _rows_from_text(text, "\t" if suffix in {".tsv", ".tab"} else None)
    df = _table(rows, notes)
    df.attrs["notes"] = notes
    df = normalise_columns(df)
    df.attrs["source"] = str(path)
    return df
