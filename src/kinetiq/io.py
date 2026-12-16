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
"""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

__all__ = ["read_data", "normalise_columns"]

SYNONYMS = {
    "substrate": ["substrate", "s", "[s]", "substrate_concentration", "substrate_conc"],
    "rate": ["rate", "v", "v0", "velocity", "initial_rate", "initial_velocity"],
    "inhibitor": ["inhibitor", "i", "[i]", "inhibitor_concentration", "inhibitor_conc"],
    "dose": ["dose", "concentration", "conc", "compound_concentration", "x"],
    "response": ["response", "activity", "signal", "inhibition", "percent_activity", "y"],
}
_LOOKUP = {alias: canonical for canonical, aliases in SYNONYMS.items() for alias in aliases}
_UNIT_RE = re.compile(r"^(?P<name>.*?)\s*[\(\[](?P<unit>[^\)\]]+)[\)\]]\s*$")
_REPLICATE_RE = re.compile(r"^(?P<base>rate|v|velocity|response|signal|activity|rep|replicate)[ _\-]?\d+$")


def _split_unit(column: str) -> tuple[str, str | None]:
    """'substrate (uM)' -> ('substrate', 'uM'). Bare '[s]' is a name, not a unit."""
    text = str(column).strip()
    if text.lower() in _LOOKUP:
        return text, None
    m = _UNIT_RE.match(text)
    if m and m.group("name"):
        return m.group("name").strip(), m.group("unit").strip()
    return text, None


def normalise_columns(df: pd.DataFrame) -> pd.DataFrame:
    """Rename columns to kinetiq's standard names and record their units."""
    df = df.copy()
    units: dict[str, str] = {}
    rename: dict[str, str] = {}
    replicate_cols: list[str] = []
    replicate_unit = None

    for col in df.columns:
        name, unit = _split_unit(col)
        key = name.lower().replace(" ", "_")
        if key not in _LOOKUP and _REPLICATE_RE.match(key):
            replicate_cols.append(col)
            replicate_unit = replicate_unit or unit
            continue
        canonical = _LOOKUP.get(key, key)
        rename[col] = canonical
        if unit and canonical in SYNONYMS:
            units[canonical] = unit

    df = df.rename(columns=rename)

    if replicate_cols:
        # Wide -> long: one row per replicate measurement.
        target = "response" if "dose" in df.columns else "rate"
        id_cols = [c for c in df.columns if c not in replicate_cols]
        df = df.melt(id_vars=id_cols, value_vars=replicate_cols, var_name="replicate", value_name=target)
        # "rate_2 (nmol/min)" -> "2"
        df["replicate"] = df["replicate"].map(lambda c: re.sub(r"\D", "", _split_unit(c)[0]) or str(c))
        if replicate_unit:
            units[target] = replicate_unit

    df = df.dropna(how="all")
    df.attrs["units"] = units
    return df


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
    if suffix in {".xlsx", ".xlsm", ".xls"}:
        df = pd.read_excel(path, sheet_name=0 if sheet is None else sheet)
    elif suffix in {".tsv", ".txt", ".tab"}:
        df = pd.read_csv(path, sep="\t", comment="#")
    else:
        df = pd.read_csv(path, sep=None, engine="python", comment="#")  # sniffs , or ;
    df = normalise_columns(df)
    df.attrs["source"] = str(path)
    return df
