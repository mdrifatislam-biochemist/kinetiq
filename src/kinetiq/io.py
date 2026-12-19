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
title above the header row, decimal commas (``0,5``) or thousands separators
(``1.000``, ``1,000``, ``1 000``; decided per column), merged cells, and empty
or text cells (``nd``, ``n/a``), which are left out. Everything that was
changed, guessed or left out is listed in ``df.attrs["notes"]``.
"""

from __future__ import annotations

import csv
import io as _io
import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from .formatting import pretty_unit

__all__ = ["read_data", "normalise_columns", "to_number", "sheet_names"]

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


_PLAIN_RE = re.compile(r"^[-+]?(\d+(\.\d*)?|\.\d+)([eE][-+]?\d+)?$")
_SIMPLE_RE = re.compile(r"^[-+]?(\d+([.,]\d*)?|[.,]\d+)([eE][-+]?\d+)?$")
# Thousands separators are never combined with an exponent: 1,500e-9 is 1.5e-9, not 1500e-9.
_COMMA_GROUPS_RE = re.compile(r"^[-+]?[1-9]\d{0,2}(,\d{3})+(\.\d+)?$")
_DOT_GROUPS_RE = re.compile(r"^[-+]?[1-9]\d{0,2}(\.\d{3})+(,\d+)?$")
_SPACE_GROUPS_RE = re.compile(r"^[-+]?[1-9]\d{0,2}([ \u00a0\u202f]\d{3})+([.,]\d+)?$")
_AMBIGUOUS_COMMA_RE = re.compile(r"^[-+]?[1-9]\d{0,2},\d{3}$")  # 1,000: a thousand, or one?
_AMBIGUOUS_DOT_RE = re.compile(r"^[-+]?[1-9]\d{0,2}\.\d{3}$")  # 1.000: one, or a thousand?
_ONE_COMMA_RE = re.compile(r"^[-+]?(\d+,\d*|,\d+)([eE][-+]?\d+)?$")
_ONE_DOT_RE = re.compile(r"^[-+]?(\d+\.\d*|\.\d+)([eE][-+]?\d+)?$")


def _clean_text(value) -> str | None:
    """The text of a cell with spaces between digit groups removed (1 000 -> 1000); None if a space is
    anywhere else (e.g. '1 2', which is more likely a typo than twelve)."""
    text = str(value).strip().replace("\u2212", "-")
    if any(s in text for s in (" ", "\u00a0", "\u202f")):
        if not _SPACE_GROUPS_RE.match(text):
            return None
        text = text.replace(" ", "").replace("\u00a0", "").replace("\u202f", "")
    return text


def to_number(value, decimal: str | None = None) -> float | None:
    """A cell as a finite number, or None if it is not one.

    ``decimal`` is the decimal mark: ``"."`` (then ``1,000`` is a thousand), ``","`` (then ``0,5`` is a
    half and ``1.000`` a thousand), or None to decide per cell (``0,5`` -> 0.5, ``1,000`` -> 1000; a
    number with both marks uses the last one as the decimal mark). Spaces are accepted only between
    groups of three digits (``1 000``). Text such as ``inf``, ``nan`` or ``1_2`` is not a number.
    """
    if value is None or isinstance(value, bool):
        return None
    if isinstance(value, (int, float, np.integer, np.floating)):
        number = float(value)
        return number if np.isfinite(number) else None
    text = _clean_text(value)
    if not text:
        return None
    if decimal == ".":
        if "," in text:
            if not _COMMA_GROUPS_RE.match(text):
                return None
            text = text.replace(",", "")
    elif decimal == ",":
        if "." in text:
            if not _DOT_GROUPS_RE.match(text):
                return None
            text = text.replace(".", "")
        text = text.replace(",", ".")
    elif "," in text and "." in text:
        if text.rfind(",") > text.rfind("."):
            text = text.replace(".", "").replace(",", ".") if _DOT_GROUPS_RE.match(text) else ""
        else:
            text = text.replace(",", "") if _COMMA_GROUPS_RE.match(text) else ""
    elif _COMMA_GROUPS_RE.match(text):
        text = text.replace(",", "")
    elif _DOT_GROUPS_RE.match(text) and text.count(".") > 1:
        text = text.replace(".", "")
    elif _SIMPLE_RE.match(text):
        text = text.replace(",", ".")
    else:
        return None
    if not _PLAIN_RE.match(text):
        return None
    number = float(text)
    return number if np.isfinite(number) else None


def _evidence(cell) -> str | None:
    """What a text cell says about the decimal mark: 'comma', 'dot', 'ambiguous comma', 'ambiguous dot'
    or None (no mark, or not a number)."""
    if not isinstance(cell, str):
        return None
    text = _clean_text(cell)
    if not text:
        return None
    if "," in text and "." in text:
        return "comma" if text.rfind(",") > text.rfind(".") else "dot"
    if _AMBIGUOUS_COMMA_RE.match(text):
        return "ambiguous comma"
    if _AMBIGUOUS_DOT_RE.match(text):
        return "ambiguous dot"
    if _ONE_COMMA_RE.match(text):
        return "comma"
    if _ONE_DOT_RE.match(text):
        return "dot"
    if text.count(",") > 1 and _COMMA_GROUPS_RE.match(text):
        return "dot"  # 1,000,000: commas group the thousands
    if text.count(".") > 1 and _DOT_GROUPS_RE.match(text):
        return "comma"  # 1.000.000
    return None


def _kinds(cells) -> dict[str, str]:
    """The kinds of decimal evidence in a column, each with its first example."""
    kinds: dict[str, str] = {}
    for cell in cells:
        kind = _evidence(cell)
        if kind and kind not in kinds:
            kinds[kind] = str(cell).strip()
    return kinds


def _column_decimal(kinds: dict[str, str], file_mark: str | None,
                    comma_thousands: bool) -> tuple[str | None, str | None]:
    """The decimal mark of one column, and an ambiguous example if a guess had to be made.

    A column is read with one decimal mark, decided by the cells that can only be read one way
    (0,5 or 1.000,5 -> comma; 0.5 or 1,000.5 -> dot). If every number with a mark could be read
    both ways (1,000 or 1.125), the column follows the decimal mark of the file's other columns;
    with no other columns to go by, a dot is taken as the decimal mark, and a comma as a thousands
    separator in comma-separated files and Excel sheets and as the decimal mark otherwise.
    """
    comma, dot = "comma" in kinds, "dot" in kinds
    if (comma and dot) or (not comma and not dot and "ambiguous comma" in kinds and "ambiguous dot" in kinds):
        return "mixed", None  # see _read_mixed
    # One mark settles the column; a value that could still be read the other way (1,109 next to 0.5
    # could be 1109 or a mistyped 1.109) is returned as the example, so the reader is told.
    if comma and not dot:
        return ",", kinds.get("ambiguous dot")
    if dot and not comma:
        return ".", kinds.get("ambiguous comma")
    if "ambiguous comma" in kinds:
        mark = file_mark or ("." if comma_thousands else ",")
        return mark, kinds["ambiguous comma"]
    if "ambiguous dot" in kinds:
        return file_mark or ".", kinds["ambiguous dot"]
    return ".", None


def _read_mixed(cell) -> float | None:
    """A cell of a column that uses both decimal commas and decimal points (e.g. '1,109' and '1.958'):
    a column typed both ways has no thousands separators, so a single mark is the decimal mark."""
    if not isinstance(cell, str):
        return to_number(cell)
    text = _clean_text(cell)
    if text and text.count(",") + text.count(".") == 1:
        return to_number(text.replace(",", "."), ".")
    return to_number(cell)


def _mixed_note(column: str, kinds: dict[str, str]) -> str:
    comma = kinds.get("comma") or kinds.get("ambiguous comma")
    dot = kinds.get("dot") or kinds.get("ambiguous dot")
    return (f"The '{column}' column mixes decimal commas and decimal points (e.g. '{comma}' and '{dot}'); "
            "both were read as decimal marks. Check these values, and use one decimal mark throughout.")


def _ambiguous_note(column: str, example: str, decimal: str | None) -> str:
    as_decimal = to_number(example, ",") if "," in example else to_number(example, ".")
    as_thousand = to_number(example, ".") if "," in example else to_number(example, ",")
    read = to_number(example, decimal)
    other = as_thousand if read == as_decimal else as_decimal
    return (f"Values like '{example}' in the '{column}' column could mean {_g(read)} or {_g(other)}; they were "
            f"read as {_g(read)}. If that is wrong, write the numbers without a thousands separator "
            "(e.g. 1000 or 1.5).")


def _g(x) -> str:
    return f"{x:.12g}"


def _coerce(df: pd.DataFrame, columns: list, comma_thousands: bool = True):
    """Turn the given columns into numbers, each column with its own decimal mark.

    Returns the table, the unreadable cells per column, and notes on how the numbers were read.
    """
    skipped: dict = {}
    seen: dict[str, str] = {}
    notes: list[str] = []
    kinds = {col: _kinds(df[col]) for col in columns}
    commas = any("comma" in k and "dot" not in k for k in kinds.values())
    dots = any("dot" in k and "comma" not in k for k in kinds.values())
    file_mark = "," if commas and not dots else "." if dots and not commas else None
    for col in columns:
        decimal, example = _column_decimal(kinds[col], file_mark, comma_thousands)
        name = _split_unit(col)[0]
        if decimal == "mixed":
            notes.append(_mixed_note(name, kinds[col]))
        if example is not None:
            as_decimal = to_number(example, "," if "," in example else ".")
            # Worth a note when a separator was taken as thousands, or when nothing in the file settles it.
            if to_number(example, decimal) != as_decimal or (file_mark is None and not comma_thousands):
                notes.append(_ambiguous_note(name, example, decimal))
        values = []
        for row, cell in zip(df.index, df[col], strict=True):
            number = _read_mixed(cell) if decimal == "mixed" else to_number(cell, decimal)
            if number is None and not _blank(cell):
                skipped.setdefault(col, []).append((row, name, str(cell).strip()))
            if number is not None and isinstance(cell, str):
                text = _clean_text(cell) or ""
                # How each mark was used: compare with the two possible readings of the cell.
                if "," in text and number == to_number(text, ",") and number != to_number(text, "."):
                    seen.setdefault("decimal comma", f"'{cell.strip()}' was read as {_g(number)}")
                grouped = ("," in text and number == to_number(text, ".") and number != to_number(text, ",")) or \
                    ("." in text and number == to_number(text, ",") and number != to_number(text, ".")) or \
                    text != cell.strip().replace("\u2212", "-")
                if grouped:
                    seen.setdefault("thousands", f"'{cell.strip()}' was read as {_g(number)}")
            values.append(np.nan if number is None else number)
        df[col] = np.asarray(values, float)
    if "decimal comma" in seen:
        notes.append(f"Numbers with a decimal comma were read as decimals (e.g. {seen['decimal comma']}).")
    if "thousands" in seen:
        notes.append(f"Thousands separators were removed (e.g. {seen['thousands']}).")
    return df, skipped, notes


#: Words in an inhibitor column that mean "no inhibitor" (compared in lower case). Markers that
#: often mean "missing" instead ('n/a', 'na', '-') are deliberately not here: such a row is left
#: out and named in a note, never fitted as an uninhibited control.
CONTROL_WORDS = {"control", "ctrl", "none", "no inhibitor", "no", "vehicle", "dmso", "untreated",
                 "0 (control)"}


def _skipped_note(cells: list[tuple]) -> str:
    cells = [f"row {row} '{name}': {text!r}" for row, name, text in cells]
    shown = "; ".join(cells[:5]) + (f"; and {len(cells) - 5} more" if len(cells) > 5 else "")
    return (f"{len(cells)} cell{'s' if len(cells) != 1 else ''} could not be read as a number and "
            f"{'were' if len(cells) != 1 else 'was'} left out ({shown}). Cells must hold plain numbers "
            "(e.g. 0.5, not '0.5 uM'). If that was a measurement, correct it in the file.")


def _blank(cell) -> bool:
    # Only truly empty cells. Text such as 'nan' or 'NaN' typed into the file is not blank: in the
    # inhibitor column a blank means "no inhibitor", so such text must be reported, not taken as 0.
    return cell is None or (isinstance(cell, float) and cell != cell) or str(cell).strip() == ""


def normalise_columns(df: pd.DataFrame) -> pd.DataFrame:
    """Rename columns to kinetiq's standard names, record their units, and read the numbers."""
    notes = list(df.attrs.get("notes", []))
    df = df.copy()
    units: dict[str, str] = {}
    rename: dict[str, str] = {}
    replicate_cols: list[str] = []
    replicate_unit = None
    replicate_units: dict[str, list[str]] = {}
    meaning: dict[str, list[str]] = {}

    for col in df.columns:
        name, unit = _split_unit(col)
        key = name.lower().replace(" ", "_")
        if key not in _LOOKUP and _REPLICATE_RE.match(key):
            if any(_key(c) == key for c in replicate_cols):
                raise ValueError(f"The column name '{name}' appears more than once (ignoring capitals and "
                                 "units). Give each column its own name (e.g. rep1, rep2, rep3).")
            replicate_cols.append(col)
            if unit:
                same = pretty_unit(unit.replace("\u03bc", "\u00b5").replace(" ", ""))
                replicate_units.setdefault(same, []).append(str(col))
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

    if len(replicate_units) > 1:
        listed = "; ".join(f"{', '.join(cols)} in {unit}" for unit, cols in replicate_units.items())
        raise ValueError(f"The replicate columns are in different units ({listed}). Convert them to the same "
                         "units, so that they are measurements of the same thing.")

    df = df.rename(columns=rename)
    known = [c for c in df.columns if c in SYNONYMS]
    df, skipped, read_notes = _coerce(df, known + replicate_cols, df.attrs.get("comma_thousands", True))
    notes.extend(read_notes)

    # Inhibitor cells with a word that means "no inhibitor" are 0. Any other text (e.g. '5 uM', a typo)
    # is NOT a control: that row is left out and named in the note, so it cannot pose as 0.
    controls = 0
    if "inhibitor" in df.columns:
        unreadable = []
        for cell in skipped.get("inhibitor", []):
            if cell[2].lower() in CONTROL_WORDS:
                df.loc[cell[0], "inhibitor"] = 0.0
                controls += 1
            else:
                unreadable.append(cell)
        if unreadable:
            skipped["inhibitor"] = unreadable
        else:
            skipped.pop("inhibitor", None)
        df["_unreadable_inhibitor"] = False
        df.loc[[cell[0] for cell in unreadable], "_unreadable_inhibitor"] = True

    # Counted here, before replicate columns are turned into rows (which repeats each row once per
    # replicate): a note counts the cells in the file, not their copies.
    # A row counts as measured only if it has a rate or response: rows without one are dropped below.
    values = replicate_cols or [c for c in ("rate", "response") if c in df.columns]
    measured = df[values].notna().any(axis=1) if values else pd.Series(True, index=df.index)
    empty_inhibitor = 0
    if "inhibitor" in df.columns:
        empty_inhibitor = int((df["inhibitor"].isna() & ~df["_unreadable_inhibitor"] & measured).sum())
    for column in ("substrate", "dose"):
        if column in df.columns:
            others = df.drop(columns=[column, "_unreadable_inhibitor"], errors="ignore").notna().any(axis=1)
            unreadable = df.index.isin([cell[0] for cell in skipped.get(column, [])])  # named in their own note
            no_value = int((df[column].isna() & others & ~unreadable).sum())
            if no_value > 0:
                what = "concentration" if column == "dose" else "substrate concentration"
                notes.append(f"{no_value} row{'s have' if no_value != 1 else ' has'} no {what} and "
                             f"{'are' if no_value != 1 else 'is'} not used.")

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
        # Rows whose response cell held unreadable text are named in the note about those cells.
        missing = max(0, int(df[response].isna().sum())
                      - (len(skipped.get(response, [])) if not replicate_cols else 0))
        if missing and replicate_cols:
            df = df[df[response].notna()]  # empty replicate cells: nothing was measured there
        elif missing:
            notes.append(f"{missing} row{'s have' if missing != 1 else ' has'} no {response} value and "
                         f"{'are' if missing != 1 else 'is'} not used.")
    if "inhibitor" in df.columns:
        empty = df["inhibitor"].isna() & ~df["_unreadable_inhibitor"].astype(bool)
        if (df["inhibitor"] > 0).any() and empty.any():
            df.loc[empty, "inhibitor"] = 0.0
            controls += empty_inhibitor
        df = df.drop(columns="_unreadable_inhibitor")
        if controls:
            notes.append(f"{controls} cell{'s' if controls != 1 else ''} in the inhibitor column "
                         f"{'were' if controls != 1 else 'was'} empty or said 'control' (or 'none', 'vehicle'), "
                         f"and {'were' if controls != 1 else 'was'} taken as 0, i.e. no inhibitor.")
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
    """How many different kinetiq columns a row names (a title merged over two cells counts once)."""
    keys = set()
    for cell in row:
        if not _blank(cell) and _is_known(cell):
            key = _key(cell)
            keys.add(_LOOKUP.get(key, key))
    return len(keys)


def _header_index(rows: list[list]) -> int:
    counts = [_known_count(r) for r in rows[:HEADER_SEARCH_ROWS]]
    return counts.index(max(counts)) if counts and max(counts) > 0 else 0


#: Excel error values such as #N/A or #DIV/0! start with '#', but they are data, not comment lines.
_EXCEL_ERROR = re.compile(r"#(N/A|DIV/0!|VALUE!|REF!|NAME\?|NUM!|NULL!|SPILL!|CALC!|GETTING_DATA)", re.IGNORECASE)


class _Rows(list):
    """Rows of a text file that also remember the file line each row came from (for notes)."""

    lines: list[int] | None = None


def _comment(line: str) -> bool:
    text = line.lstrip().lstrip('"')
    return text.startswith("#") and not _EXCEL_ERROR.match(text)


def _numbered(rows: list, numbers: list[int]) -> list:
    """Attach file line numbers to ``rows`` when each row is one line (no line breaks inside cells)."""
    rows = _Rows(rows)
    rows.lines = numbers if len(numbers) == len(rows) else None
    return rows


def _rows_from_text(text: str, delimiter: str | None) -> tuple[list[list[str]], str]:
    """The rows of a text file and the delimiter they were split on."""
    kept = [(i, line) for i, line in enumerate(text.splitlines(), start=1) if line.strip() and not _comment(line)]
    lines, numbers = [line for _, line in kept], [i for i, _ in kept]
    if delimiter is not None:
        return _numbered(list(csv.reader(_io.StringIO("\n".join(lines)), delimiter=delimiter)), numbers), delimiter
    # Choose the separator that reveals the most recognised column names, so commas in a title line
    # or in decimal numbers cannot mislead it; fall back to the csv module's guess.
    best, best_score, best_delimiter = None, (0, 0), ","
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
            best, best_score, best_delimiter = rows, score, candidate
    if best is not None:
        return _numbered(best, numbers), best_delimiter
    try:
        delimiter = csv.Sniffer().sniff("\n".join(lines[:50]), delimiters=";\t,").delimiter
    except csv.Error:
        delimiter = ","
    return _numbered(list(csv.reader(_io.StringIO("\n".join(lines)), delimiter=delimiter)), numbers), delimiter


def _decode(raw: bytes) -> str:
    """Text of a file: UTF-8 (with or without BOM), UTF-16 (BOM or many zero bytes), else Windows-1252."""
    encoding = None
    if raw.startswith((b"\xff\xfe", b"\xfe\xff")):
        encoding = "utf-16"
    elif raw and raw.count(b"\x00") > len(raw) // 4:
        # No byte-order mark: in UTF-16 text the zero bytes of plain characters sit at even positions
        # when the high byte comes first (big-endian) and at odd positions otherwise.
        even = raw[0::2].count(b"\x00")
        encoding = "utf-16-be" if even > raw[1::2].count(b"\x00") else "utf-16-le"
    if encoding:
        try:
            return raw.decode(encoding)
        except UnicodeDecodeError:
            pass
    try:
        return raw.decode("utf-8-sig")
    except UnicodeDecodeError:
        return raw.decode("cp1252", errors="replace")


def _table(rows: list[list], notes: list[str], header: int | None = None) -> pd.DataFrame:
    """A table from raw rows, using the row with the most recognised column names as the header."""
    lines = getattr(rows, "lines", None)  # the file's own line numbers, for a text file
    width = max((len(r) for r in rows), default=0)
    rows = [list(r) + [None] * (width - len(r)) for r in rows]
    if header is None:
        header = _header_index(rows)
    if header:
        notes.append(f"The column names were found in row {lines[header] if lines else header + 1}; the row"
                     f"{'s' if header > 1 else ''} above {'were' if header > 1 else 'was'} skipped.")
    above = rows[header - 1] if header else [None] * width
    names, seen, seen_keys = [], set(), {}
    for j, cell in enumerate(rows[header] if rows else []):
        name = str(cell).strip() if not _blank(cell) else f"column {j + 1}"
        if _is_known(name) and _split_unit(name)[1] is None and not _blank(above[j]):
            unit = _split_unit(str(above[j]))[1]  # e.g. "Rate (nmol/min)" spanning rep1, rep2, rep3
            over = _LOOKUP.get(_key(str(above[j])))
            below = _LOOKUP.get(_key(name))
            if unit and over and (over == below or (below is None and over in ("rate", "response"))):
                name = f"{name} ({unit})"
        if _is_known(name):
            if _key(name) in seen_keys:
                first = seen_keys[_key(name)]
                same = "" if first == name else f" (as '{first}' and '{name}')"
                raise ValueError(f"The column name '{name}' appears more than once{same}, ignoring capitals and "
                                 "units. "
                                 "Give each column its own name (e.g. rep1, rep2, rep3).")
            seen_keys[_key(name)] = name
        elif name in seen:
            k = 2
            while f"{name} #{k}" in seen:
                k += 1
            name = f"{name} #{k}"
        seen.add(name)
        names.append(name)
    index = lines[header + 1:] if lines else range(header + 2, len(rows) + 1)  # row numbers as in the file
    df = pd.DataFrame(rows[header + 1:], columns=names, index=index, dtype=object)
    empty = [c for c in df.columns if c.startswith("column ") and all(_blank(v) for v in df[c])]
    df = df.drop(columns=empty)
    keep = [not all(_blank(v) for v in r) for r in df.itertuples(index=False)]
    return df.loc[keep] if len(df) else df


def _fill_merged(rows: list[list], ranges: list[tuple[int, int, int, int]], notes: list[str]) -> int:
    """Fill merged cells in place and return the header row.

    Above and in the header row a merged cell's value is copied to every cell it covers (a title such
    as 'Rate (nmol/min)' over rep1, rep2, rep3). Below it, a value merged down several rows is copied
    down its first column only: a value merged across columns is one measurement, not one per column.
    """
    def fill(grid, r0, c0, r1, c1):
        value = grid[r0][c0]
        for r in range(r0, min(r1, len(grid) - 1) + 1):
            for c in range(c0, min(c1, len(grid[r]) - 1) + 1):
                grid[r][c] = value

    full = [list(r) for r in rows]
    for r0, c0, r1, c1 in ranges:
        fill(full, r0, c0, r1, c1)
    header = _header_index(full)
    down = across = False
    for r0, c0, r1, c1 in ranges:
        if r0 <= header:
            fill(rows, r0, c0, r1, c1)
        else:
            fill(rows, r0, c0, r1, c0)
            if not _blank(full[r0][c0]):
                down = down or r1 > r0
                across = across or c1 > c0
    if down:
        notes.append("Merged cells were filled in with their value on every row they span.")
    if across:
        notes.append("A value in a cell merged across several columns was used once, in the first of them.")
    return header


def _excel_rows(path: Path, sheet) -> tuple[list[list], list[tuple[int, int, int, int]], list[str], int]:
    """Cell values of one sheet, its merged ranges (0-based, inclusive), the sheet names, and how many
    formula cells have no saved result."""
    if path.suffix.lower() == ".xls":
        try:
            book = _xls_book(path)
        except Exception as exc:  # xlrd raises its own error types for damaged files
            raise ValueError(_not_excel(path)) from exc
        with book, warnings.catch_warnings():
            warnings.filterwarnings("ignore", message=".*xlrd.*deprecated")
            names = list(book.sheet_names)
            raw = pd.read_excel(book, sheet_name=_sheet_name(names, sheet), header=None, dtype=object)
        return raw.where(raw.notna(), None).values.tolist(), [], names, 0
    import zipfile

    import openpyxl
    from openpyxl.utils.exceptions import InvalidFileException

    def pick(book):
        return book[_sheet_name(book.sheetnames, sheet)]

    try:
        book = openpyxl.load_workbook(path, data_only=True)
    except (zipfile.BadZipFile, InvalidFileException, KeyError, OSError) as exc:
        raise ValueError(_not_excel(path)) from exc
    ws = pick(book)
    rows = [list(r) for r in ws.iter_rows(values_only=True)]
    ranges = [(r.min_row - 1, r.min_col - 1, r.max_row - 1, r.max_col - 1) for r in ws.merged_cells.ranges]
    uncached = 0
    if any(v is None for r in rows for v in r):
        # A formula's result is only in the file if a spreadsheet program saved it; files written by
        # scripts often have the formulas alone, which read as empty cells.
        formulas = pick(openpyxl.load_workbook(path, data_only=False))
        for i, r in enumerate(formulas.iter_rows(values_only=True)):
            for j, v in enumerate(r):
                if isinstance(v, str) and v.startswith("=") and i < len(rows) and j < len(rows[i]) \
                        and rows[i][j] is None:
                    uncached += 1
    return rows, ranges, book.sheetnames, uncached


def sheet_names(path: str | Path) -> list[str]:
    """The sheet names of an Excel file (a plain ValueError if it cannot be opened as one)."""
    path = Path(path)
    try:
        if path.suffix.lower() == ".xls":
            with _xls_book(path) as book:
                return list(book.sheet_names)
        import openpyxl

        book = openpyxl.load_workbook(path, read_only=True)
        try:
            return list(book.sheetnames)
        finally:
            book.close()
    except Exception as exc:  # zipfile, openpyxl and xlrd each raise their own error types
        raise ValueError(_not_excel(path)) from exc


def _xls_book(path: Path) -> pd.ExcelFile:
    """An old-style .xls workbook: read with calamine if it is installed, else with xlrd (whose
    deprecation notice in newer pandas is not the user's concern)."""
    import importlib.util

    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=".*xlrd.*deprecated")
        if importlib.util.find_spec("python_calamine"):
            return pd.ExcelFile(path, engine="calamine")
        return pd.ExcelFile(path)


def _not_excel(path: Path) -> str:
    return (f"'{path.name}' could not be opened as an Excel file: it may be damaged, or be another kind of file "
            "with an Excel name. Open it in Excel and save it again (or save it as CSV).")


def _sheet_name(names: list[str], sheet) -> str:
    """The sheet asked for: a name, a 0-based index (from Python), or a number counted from 1 (as typed)."""
    if sheet is None or sheet == "":
        return names[0]
    if isinstance(sheet, int) and not isinstance(sheet, bool) and 0 <= sheet < len(names):
        return names[sheet]
    if isinstance(sheet, str):
        if sheet in names:
            return sheet
        lower = {n.lower(): n for n in names}
        if sheet.strip().lower() in lower:
            return lower[sheet.strip().lower()]
        if sheet.strip().isdigit() and 1 <= int(sheet) <= len(names):
            return names[int(sheet) - 1]
    raise ValueError(f"This file has no sheet '{sheet}'. Its sheets are: {', '.join(names)}.")


def read_data(path: str | Path, sheet: str | int | None = None) -> pd.DataFrame:
    """Read a data file into a tidy DataFrame with standard column names.

    Parameters
    ----------
    path
        A ``.csv``, ``.tsv``/``.txt`` or ``.xlsx``/``.xls`` file.
    sheet
        Excel sheet: a name (capitals ignored), a 0-based ``int`` index, or a number counted from 1
        given as text (``"2"``, as typed on the command line). Default: the first sheet.

    Returns
    -------
    pandas.DataFrame
        One row per measurement, with the standard column names (``substrate``, ``rate``,
        ``inhibitor``, ``dose``, ``response``, and ``replicate`` for replicate columns).
        ``df.attrs["units"]`` holds the units found in the column names, ``df.attrs["notes"]``
        explains everything that was changed, guessed or left out while reading, and
        ``df.attrs["source"]`` is the file path.

    Raises
    ------
    FileNotFoundError
        If the file does not exist.
    ValueError
        If the file cannot be read as a table (e.g. a damaged Excel file, a missing sheet, or two
        columns with the same meaning); the message says what to change.
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Data file not found: {path}")
    suffix = path.suffix.lower()
    notes: list[str] = []
    sheets: list[str] = []
    header = None
    if suffix in {".xlsx", ".xlsm", ".xls"}:
        rows, ranges, sheets, uncached = _excel_rows(path, sheet)
        if uncached:
            what = ("cells hold formulas whose results were" if uncached != 1
                    else "cell holds a formula whose result was")
            notes.append(f"{uncached} {what} not saved in the file (common in files made by a script), so "
                         "kinetiq cannot see the values. Open the file in Excel or LibreOffice, save it, and "
                         "load it again.")
        header = _fill_merged(rows, ranges, notes) if ranges else None
        comma_thousands = True
    else:
        text = _decode(path.read_bytes())
        delimiter = "\t" if suffix in {".tsv", ".tab"} else None
        rows, used = _rows_from_text(text, delimiter)
        comma_thousands = used == ","  # commas split the cells, so a comma in a number groups thousands
    df = _table(rows, notes, header)
    if sheets and len(sheets) > 1 and not any(_is_known(c) for c in df.columns):
        current = _sheet_name(sheets, sheet)
        others = ", ".join(s for s in sheets if s != current)
        notes.append(f"No kinetiq columns were found on sheet '{current}'. This file also has the sheet(s) "
                     f"{others}: choose one with --sheet NAME on the command line, or with the Sheet menu "
                     "in the app.")
    df.attrs["notes"] = notes
    df.attrs["comma_thousands"] = comma_thousands
    df = normalise_columns(df)
    df.attrs["source"] = str(path)
    return df

