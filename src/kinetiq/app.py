"""kinetiq web app: point-and-click enzyme kinetics in the browser.

Start it with ``kinetiq app`` (needs ``pip install "kinetiq[app]"``), or online
through Streamlit Community Cloud (see ``app/streamlit_app.py``).

The app is a thin layer over the same functions as the command-line tool
(:func:`kinetiq.read_data`, :func:`kinetiq.fit`, :func:`kinetiq.compare_models`,
:func:`kinetiq.write_report`), so results are identical to ``kinetiq fit``.
"""

from __future__ import annotations

import hashlib
import html
import io
import re
import tempfile
import zipfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import streamlit as st

from . import __version__
from .citation import AUTHOR, DOI, citation
from .fitting import CI_METHODS, WEIGHTINGS, compare_models, fit
from .formatting import (
    PARAM_MEANING,
    format_se,
    format_value,
    model_label,
    param_label,
    percent,
    pretty_unit,
    short_list,
)
from .io import SYNONYMS, normalise_columns, read_data
from .io import sheet_names as io_sheet_names
from .methods import methods_text
from .models import MODEL_FAMILIES, MODELS
from .plotting import plot_fit

REPO = "https://github.com/mdrifatislam-biochemist/kinetiq"

# label -> (file name, where it lives in the repository, short description)
EXAMPLES = {
    "Michaelis–Menten (simulated, triplicates)": (
        "michaelis_menten.csv", "examples/data", "Simulated with Vmax = 12, Km = 8."),
    "Substrate inhibition (simulated)": (
        "substrate_inhibition.csv", "examples/data", "Simulated with Vmax = 50, Km = 15, Ksi = 250."),
    "Competitive inhibition (simulated)": (
        "competitive_inhibition.csv", "examples/data", "Simulated with Vmax = 100, Km = 10, Ki = 8."),
    "Dose-response / IC50 (simulated)": (
        "dose_response.csv", "examples/data", "Simulated with IC50 = 0.4, Hill slope = 1.2."),
    "Yeast ADH, NAD⁺ vs NADH (real, Wratten & Cleland 1963)": (
        "adh_wratten1963_fig3.csv", "validation/data",
        "Real published data: NADH inhibits competitively against NAD⁺ (published Ki = 0.61 mM)."),
}

FAMILY_LABELS = {
    "kinetics": "Enzyme kinetics (rate vs substrate)",
    "inhibition": "Enzyme inhibition (rate vs substrate, at several inhibitor concentrations)",
    "dose-response": "Dose-response (response vs concentration, IC50 / EC50)",
}

WEIGHTING_HELP = {
    "none": "No weighting: every point counts equally. Use when the scatter is about the same at all values.",
    "1/y2": "Relative (1/Y²): the error is a constant percentage of the measured value (rate or response), "
            "e.g. ±5%. Common for plate-reader data where scatter grows with the signal.",
    "1/y": "1/Y: the variance grows in proportion to the measured value (between the two other choices).",
}

WEIGHTING_SHORT = {"none": "none", "1/y": "1/Y", "1/y2": "relative (1/Y²)", "custom": "your sigma values"}


def true_minus(text: str) -> str:
    """Typographic minus signs in numbers ('= -5.3' -> '= −5.3'), as in the figures and tables."""
    return re.sub(r"(?<![\w.])-(?=\d)", "\u2212", text)


CI_HELP = {
    "asymptotic": "Asymptotic: fast, estimate ± t × standard error. Fine for well-determined parameters.",
    "profile": "Profile likelihood: more accurate with few points; can be asymmetric or open-ended (∞). "
               "Recommended for publication.",
    "bootstrap": "Bootstrap: refits many simulated data sets. Slower; reproducible with a fixed seed.",
}

# Fill-in files offered for download: (file name, contents).
CSV_TEMPLATES = {
    "Enzyme kinetics": ("kinetiq_template_kinetics.csv",
                        "substrate (uM),rate_1 (nmol/min),rate_2 (nmol/min),rate_3 (nmol/min)\n"
                        + "".join(f"{s},,,\n" for s in (0.5, 1, 2, 5, 10, 20, 50, 100))),
    "Enzyme inhibition": ("kinetiq_template_inhibition.csv",
                          "substrate (uM),inhibitor (uM),rate_1 (nmol/min),rate_2 (nmol/min)\n"
                          + "".join(f"{s},{i},,\n" for i in (0, 5, 20) for s in (1, 2, 5, 10, 20, 50))),
    "Dose-response (IC50)": ("kinetiq_template_dose_response.csv",
                             "concentration (uM),response_1 (% activity),response_2 (% activity)\n"
                             + "".join(f"{c},,\n" for c in (0.001, 0.01, 0.1, 0.3, 1, 3, 10, 100))),
}

TEMPLATES = {
    "kinetics": pd.DataFrame({"substrate": [0.5, 1, 2, 5, 10, 20, 50], "rate": [np.nan] * 7}),
    "inhibition": pd.DataFrame({"substrate": [1, 2, 5, 10, 20] * 2, "inhibitor": [0] * 5 + [5] * 5,
                                "rate": [np.nan] * 10}),
    "dose-response": pd.DataFrame({"dose": [0.001, 0.01, 0.1, 1, 10, 100], "response": [np.nan] * 6}),
}


# ---------------------------------------------------------------------------
# Look
# ---------------------------------------------------------------------------

def apply_style() -> None:
    css = (Path(__file__).parent / "templates" / "app.css").read_text(encoding="utf-8")
    st.markdown(f"<style>{css}</style>", unsafe_allow_html=True)


def hero() -> None:
    st.markdown(
        '<div class="kq-hero"><div class="kq-logo">k</div><div>'
        '<div class="kq-title">kinetiq</div>'
        '<div class="kq-sub">Enzyme kinetics and dose-response fitting, with honest uncertainty</div>'
        f'</div><div class="kq-pill">v{html.escape(__version__)}</div></div>',
        unsafe_allow_html=True)


def side_step(number: int, title: str) -> None:
    st.sidebar.markdown(f'<div class="kq-side-step"><span class="kq-step">{number}</span>'
                        f'<span class="kq-side-title">{html.escape(title)}</span></div>',
                        unsafe_allow_html=True)


def section(number: int | None, title: str) -> None:
    badge = f'<span class="kq-step">{number}</span>' if number else ""
    st.markdown(f'<div class="kq-section">{badge}<h3>{html.escape(title)}</h3></div>', unsafe_allow_html=True)


def tiles(items: list[tuple[str, str]], best: bool = True) -> None:
    cells = "".join(
        f'<div class="kq-tile{" kq-best" if best and i == 0 else ""}"><div class="kq-label">{html.escape(label)}'
        f'</div><div class="kq-value">{html.escape(value)}</div></div>'
        for i, (label, value) in enumerate(items))
    st.markdown(f'<div class="kq-tiles">{cells}</div>', unsafe_allow_html=True)


# ---------------------------------------------------------------------------
# Data input
# ---------------------------------------------------------------------------

def example_path(filename: str, folder: str) -> Path:
    """Find a bundled example file (installed package first, then a source checkout)."""
    here = Path(__file__).resolve().parent
    for candidate in (here / "example_data" / filename, here.parents[1] / folder / filename):
        if candidate.exists():
            return candidate
    raise FileNotFoundError(filename)


def detect_family(df: pd.DataFrame) -> str:
    if "dose" in df.columns and "response" in df.columns:
        return "dose-response"
    if "inhibitor" in df.columns and (pd.to_numeric(df["inhibitor"], errors="coerce").fillna(0) > 0).any():
        return "inhibition"
    return "kinetics"


def _read_upload(upload, sheet) -> pd.DataFrame:
    suffix = Path(upload.name).suffix.lower() or ".csv"
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / f"data{suffix}"
        path.write_bytes(upload.getvalue())
        df = read_data(path, sheet=sheet)
    df.attrs["source"] = upload.name
    df.attrs["sha256"] = hashlib.sha256(upload.getvalue()).hexdigest()
    if sheet is not None:
        df.attrs["sheet"] = sheet
    return df


def sheet_names(name: str, raw: bytes) -> list[str]:
    """Sheet names of an uploaded Excel file, with kinetiq's plain message if it is damaged."""
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / Path(name).name
        path.write_bytes(raw)
        return io_sheet_names(path)


def data_input() -> pd.DataFrame | None:
    """Sidebar controls that produce a normalised data frame (or None)."""
    side_step(1, "Your data")
    mode = st.sidebar.radio("Where is your data?", ["Upload a file", "Try an example", "Type or paste it"],
                            label_visibility="collapsed", key="data_mode")

    if mode == "Upload a file":
        upload = st.sidebar.file_uploader("CSV, TSV or Excel file", type=["csv", "tsv", "txt", "xlsx", "xlsm", "xls"],
                                          help="One measurement per row, with a header row naming the "
                                               "columns. Example below the panel.")
        st.sidebar.caption("No file yet? Download a template under *How should my file look?* in the middle "
                           "of the page, "
                           "fill in your numbers in Excel and save it (as .xlsx or .csv).")
        if upload is None:
            return None
        sheet = None
        if Path(upload.name).suffix.lower() in {".xlsx", ".xlsm", ".xls"}:
            sheets = sheet_names(upload.name, upload.getvalue())
            if len(sheets) > 1:
                sheet = st.sidebar.selectbox("Sheet", sheets, help="The Excel sheet that holds your measurements.")
        return _read_upload(upload, sheet)

    if mode == "Try an example":
        label = st.sidebar.selectbox("Example data set", list(EXAMPLES),
                                     help="Real or realistic data, to see what kinetiq does before using your own.")
        filename, folder, note = EXAMPLES[label]
        st.sidebar.caption(note)
        path = example_path(filename, folder)
        df = read_data(path)
        df.attrs["source"] = filename
        st.sidebar.download_button("Download this file", path.read_bytes(), file_name=filename,
                                   help="See how a kinetiq data file is laid out.")
        return df

    family = st.sidebar.selectbox("Experiment type", list(FAMILY_LABELS), format_func=FAMILY_LABELS.get,
                                  help="What you measured. This sets the columns of the table and the models "
                                       "kinetiq can fit.")
    unit_help = "Shown on the figure axes and next to the results, e.g. uM, mM, nM. Write u for µ."
    if family == "inhibition":
        units = {"substrate": st.sidebar.text_input("Substrate unit", "uM", help=unit_help),
                 "inhibitor": st.sidebar.text_input("Inhibitor unit", "uM", help=unit_help)}
    else:
        conc = st.sidebar.text_input("Concentration unit", "uM", help=unit_help)
        units = {"substrate": conc, "dose": conc}
    units["rate"] = units["response"] = st.sidebar.text_input(
        "Rate / response unit", "nmol/min" if family != "dose-response" else "%",
        help="The unit of what you measured, e.g. nmol/min, µmol/min/mg, % activity.")
    section(None, "Type or paste your data")
    st.caption("One measurement per row; repeat a concentration for replicates. Paste from Excel with "
               "Ctrl+V into the first cell. Add rows at the bottom of the table.")
    table = st.data_editor(TEMPLATES[family], num_rows="dynamic", width="stretch", key=f"editor_{family}")
    started = table.notna().any(axis=1)
    complete = table.notna().all(axis=1)
    skipped = int((started & ~complete).sum())
    table = table[complete]
    if len(table) == 0:
        return None
    if skipped:
        st.caption(f"{skipped} row{'s' if skipped > 1 else ''} with an empty cell "
                   f"{'are' if skipped > 1 else 'is'} left out of the analysis.")
    rename = {c: f"{c} ({units[c]})" if units.get(c, "").strip() else c for c in table.columns}
    df = normalise_columns(table.rename(columns=rename).astype(float))
    df.attrs["source"] = "your_data.csv"
    return df


def check_columns(df: pd.DataFrame) -> str | None:
    """Return a plain-language problem description, or None if the columns are usable."""
    has_kinetics = {"substrate", "rate"} <= set(df.columns)
    has_dose = {"dose", "response"} <= set(df.columns)
    if has_kinetics or has_dose:
        response = df["rate" if has_kinetics else "response"]
        measured = int(pd.to_numeric(response, errors="coerce").notna().sum())
        if measured < 3:
            return ("The file has the right columns but only "
                    f"{measured} measured value{'s' if measured != 1 else ''}. Type your measurements into the "
                    "empty rate or response columns (in Excel), save the file, and upload it again.")
        return None
    names = "; ".join(f"**{k}**: " + ", ".join(f"`{a}`" for a in v[:4]) for k, v in SYNONYMS.items())
    return ("kinetiq could not find the columns it needs. Name them for example `substrate (uM)` and "
            "`rate (nmol/min)` (add `inhibitor (uM)` for inhibition), or `concentration` and `response` "
            f"for dose-response. Recognised names — {names}. Columns found: "
            + (short_list(df.columns, quote="`") or "none"))


# ---------------------------------------------------------------------------
# Settings and analysis
# ---------------------------------------------------------------------------

def settings(family: str) -> dict:
    side_step(2, "Analysis settings")
    choices = (["compare"] if len(MODEL_FAMILIES[family]) > 1 else []) + MODEL_FAMILIES[family]
    model = st.sidebar.selectbox(
        "Model", choices,
        format_func=lambda m: f"Compare all {family} models (recommended)" if m == "compare" else model_label(m),
        help="Comparing lets kinetiq choose the model that the data support best (by AICc).")
    if model != "compare":
        st.sidebar.caption(f"`{MODELS[model].description.partition(': ')[2]}`")

    weights = st.sidebar.radio(
        "Weighting", list(WEIGHTINGS), format_func=lambda w: {
            "none": "None (equal weights)", "1/y2": "Relative, 1/Y²", "1/y": "In between, 1/Y"}[w],
        help="How much each point counts. If your repeats scatter more at high values than at low "
             "values, choose Relative. Not sure? Keep None.")
    st.sidebar.caption(WEIGHTING_HELP[weights])

    ci = st.sidebar.radio("Confidence intervals", list(CI_METHODS), format_func=str.capitalize,
                          help="The range in which each true parameter value probably lies. All three "
                               "methods give the same best-fit values; they differ only in this range.")
    st.sidebar.caption(CI_HELP[ci])
    bootstrap, seed = 0, None
    if ci == "bootstrap":
        bootstrap = st.sidebar.select_slider(
            "Resamples", [200, 500, 1000, 2000, 5000], value=1000,
            help="How many simulated data sets to fit. More gives steadier intervals but takes longer; "
                 "1000 is usual.")
        seed = int(st.sidebar.number_input("Random seed", min_value=0, value=1, step=1,
                                           help="The same seed gives exactly the same intervals."))
    confidence = st.sidebar.select_slider("Confidence level", [0.90, 0.95, 0.99], value=0.95,
                                          format_func=lambda c: f"{c:.0%}",
                                          help="95% is the usual choice in biology papers. A higher level "
                                               "gives wider intervals.")
    models = MODEL_FAMILIES[family] if model == "compare" else [model]
    return dict(models=models, weights=weights, ci=ci, bootstrap=bootstrap, seed=seed, confidence=confidence)


def run_analysis(df: pd.DataFrame, cfg: dict):
    kwargs = dict(weights=cfg["weights"], ci=cfg["ci"], bootstrap=cfg["bootstrap"], seed=cfg["seed"],
                  confidence=cfg["confidence"])
    if len(cfg["models"]) == 1:
        return [fit(df, cfg["models"][0], **kwargs)], None
    comparison, fitted = compare_models(df, cfg["models"], **kwargs)
    if not fitted:
        errors = list(dict.fromkeys(comparison["error"]))
        if len(errors) == 1:
            raise RuntimeError(errors[0])
        raise RuntimeError("No model could be fitted. " + " ".join(
            f"{model_label(m)}: {e}" for m, e in zip(comparison["model"], comparison["error"], strict=True)))
    return [fitted[m] for m in comparison["model"] if m in fitted], comparison


def _quote(word: str) -> str:
    """Quote for both Windows (cmd, PowerShell) and macOS/Linux shells."""
    return word if re.fullmatch(r"[\w.,/:=+-]+", word) else '"' + word.replace('"', '') + '"'


def equivalent_command(source: str, cfg: dict, sheet: str | None = None) -> str:
    parts = ["kinetiq", "fit", source]
    if sheet is not None:
        parts += ["--sheet", str(sheet)]
    if len(cfg["models"]) == 1:
        parts += ["--model", cfg["models"][0]]
    if cfg["weights"] != "none":
        parts += ["--weights", cfg["weights"]]
    parts += ["--ci", cfg["ci"]]
    if cfg["ci"] == "bootstrap":
        parts += ["--bootstrap", str(cfg["bootstrap"]), "--seed", str(cfg["seed"])]
    if cfg["confidence"] != 0.95:
        parts += ["--confidence", str(cfg["confidence"])]
    return " ".join(_quote(p) for p in parts)


# ---------------------------------------------------------------------------
# Results
# ---------------------------------------------------------------------------

def _ci_text(value: float, se: float) -> str:
    if np.isnan(value):
        return "—"
    if np.isinf(value):
        return "∞" if value > 0 else "−∞"
    return format_value(value, se).replace("-", "−")


def parameter_table(res, units: dict) -> pd.DataFrame:
    rows = []
    for p, value in res.params.items():
        se = res.stderr[p]
        low, high = res.ci[p]
        column = res.model.units_like.get(p)
        unit = pretty_unit(units.get(column, "")) if column else ""
        rows.append({
            "Parameter": param_label(p, text=True),
            "Estimate": format_value(value, se).replace("-", "−"),
            "Std. error": format_se(se) if np.isfinite(se) else "not determined",
            f"{percent(res.confidence)}% CI": "not determined" if np.isnan(low) and np.isnan(high)
            else f"{_ci_text(low, se)} – {_ci_text(high, se)}",
            "Unit": unit,
        })
    return pd.DataFrame(rows)


def _count(v) -> str:
    return str(int(v)) if isinstance(v, (int, float)) and np.isfinite(v) else "—"


def best_label(comparison: pd.DataFrame) -> str:
    """'Best model' only when AICc could rank the models."""
    return "Best model" if np.isfinite(comparison.iloc[0]["akaike_weight"]) else "Model shown"


def unranked_message(comparison: pd.DataFrame) -> str:
    """Why the models could not be ranked: other models failed, or too few points for AICc."""
    fitted = comparison["error"].isna() if "error" in comparison else pd.Series(True, index=comparison.index)
    if fitted.sum() < 2:
        failed = [model_label(m) for m in comparison.loc[~fitted, "model"]]
        return (f"Only {model_label(comparison.iloc[0]['model'])} could be fitted, so there is nothing to compare it "
                f"with ({', '.join(failed)} could not be fitted: see the Note column below).")
    return ("Too few data points to compare the models (AICc needs more points than parameters + 2). "
            "Measure at more concentrations.")


def comparison_table(comparison: pd.DataFrame) -> pd.DataFrame:
    comparison = comparison.reindex(columns=[*comparison.columns, *(
        c for c in ("n_params", "R2", "AICc", "delta_AICc", "akaike_weight", "n_warnings", "error")
        if c not in comparison)])
    comparison = comparison.astype({c: float for c in ("n_params", "R2", "AICc", "delta_AICc", "akaike_weight",
                                                       "n_warnings")})
    errors = comparison["error"]
    table = pd.DataFrame({
        "Model": comparison["model"].map(model_label),
        "Parameters": comparison["n_params"].map(_count),
        "R²": comparison["R2"].map(lambda v: f"{v:.4f}" if np.isfinite(v) else "—"),
        "AICc": comparison["AICc"].map(lambda v: f"{v:.2f}" if np.isfinite(v) else "—"),
        "ΔAICc": comparison["delta_AICc"].map(lambda v: f"{v:.2f}" if np.isfinite(v) else "—"),
        "Akaike weight": comparison["akaike_weight"].map(lambda v: f"{v:.3f}" if np.isfinite(v) else "—"),
        "Warnings": comparison["n_warnings"].map(_count),
    })
    if errors.notna().any():
        table["Note"] = [f"Could not be fitted: {e}" if isinstance(e, str) else "" for e in errors]
    return table


def build_downloads(results, comparison, units, source: str, command: str, seed=None,
                    sha256: str | None = None) -> dict[str, bytes]:
    """Report, tables, figures and methods text as bytes, made by the same code as the command line.

    Each figure is written for the screen (``<model>.png``) and for publication
    (``figures/<model>.pdf`` and ``.svg`` as vector graphics, ``_600dpi.png``).
    """
    from .report import write_report

    files: dict[str, bytes] = {}
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp)
        tables = []
        for res in results:
            name = res.model.name
            fig = plot_fit(res, out / f"{name}.png", units=units)
            files[f"{name}.png"] = (out / f"{name}.png").read_bytes()
            # dpi matters for PDF/SVG only when the markers of a very large data set are stored as an image.
            for suffix, kwargs in ((".pdf", {"dpi": 300}), (".svg", {"dpi": 300}), ("_600dpi.png", {"dpi": 600})):
                target = out / f"{name}{suffix}"
                fig.savefig(target, bbox_inches="tight", facecolor="white", **kwargs)
                files[f"figures/{name}{suffix}"] = target.read_bytes()
            plt.close(fig)
            table = res.to_frame()
            table.insert(0, "model", res.model.name)
            tables.append(table)
        files["parameters.csv"] = pd.concat(tables).to_csv(index=False).encode()
        if comparison is not None:
            files["model_comparison.csv"] = comparison.to_csv(index=False).encode()
        report = write_report(results, out / "report.html", comparison=comparison, units=units,
                              source=source, title=f"Kinetic analysis of {source}", command=command,
                              sha256=sha256)
        files["report.html"] = report.read_bytes()
    files["methods.txt"] = (methods_text(results, comparison, units, seed=seed) + "\n").encode()
    return files


def _fmt(value: float, fmt: str) -> str:
    return fmt.format(value) if np.isfinite(value) else "—"


def show_results(results, comparison, units, files: dict[str, bytes], command: str):
    section(3, "Results")
    top = results[0]
    if comparison is not None:
        best = comparison.iloc[0]
        weight = best["akaike_weight"]
        tiles([(best_label(comparison), model_label(best["model"])),
               ("Akaike weight", f"{weight:.2f}" if np.isfinite(weight) else "—"),
               ("R²", _fmt(top.r_squared, "{:.4f}")), ("Data points", str(top.n))])
        if np.isfinite(weight):
            st.caption("Best model = lowest AICc. The Akaike weight is its share of the evidence among the models "
                       "compared (0 to 1); it does not prove the mechanism.")
        else:
            st.warning(unranked_message(comparison))
        close = comparison.iloc[1:][comparison.iloc[1:]["delta_AICc"] < 2]
        if len(close):
            names = ", ".join(model_label(m) for m in close["model"])
            what = {"inhibition": "inhibitor and substrate concentrations",
                    "dose-response": "concentrations, especially near the IC50 and on both plateaus"}.get(
                        top.model.kind, "substrate concentrations, especially above Km")
            st.info(f"The data cannot clearly distinguish it from: {names} (ΔAICc < 2). "
                    f"Measuring at more {what} would help.")
        with st.expander("Model comparison table", expanded=True):
            st.dataframe(comparison_table(comparison), hide_index=True, width="stretch")
            st.caption("AICc scores how well a model fits, with a penalty for extra parameters: lower is "
                       "better. ΔAICc is the difference from the best model: below 2, the models are hard to "
                       "tell apart; above 10, the model is clearly worse.")
    else:
        tiles([("Model", model_label(top.model.name)), ("R²", _fmt(top.r_squared, "{:.4f}")),
               ("Data points", str(top.n)), ("Warnings", str(len(top.warnings)))])

    section(None, "Fitted models")
    tabs = st.tabs([model_label(r.model.name) for r in results])
    for tab, res in zip(tabs, results, strict=True):
        with tab:
            left, right = st.columns([1, 1], gap="large")
            with left:
                name, _, equation = res.model.description.partition(": ")
                st.markdown(f"**{name}** · `{equation or name}`")
                st.dataframe(parameter_table(res, units), hide_index=True, width="stretch")
                st.caption(f"n = {res.n} points · R² = {_fmt(res.r_squared, '{:.4f}')} · "
                           f"AICc = {_fmt(res.aicc, '{:.2f}')} · "
                           f"weighting: {WEIGHTING_SHORT[res.weighting]} · intervals: {res.ci_method}")
                st.caption(" ".join(f"**{param_label(p, text=True)}**: {PARAM_MEANING[p]}."
                                    for p in res.params if p in PARAM_MEANING))
                for w in res.warnings:
                    st.warning(true_minus(w))
                if not res.warnings:
                    st.caption("No warnings: nothing unusual was detected in this fit.")
            with right:
                name = res.model.name
                st.image(files[f"{name}.png"], width="stretch")
                b1, b2, b3 = st.columns(3)
                b1.download_button("PNG, 600 dpi", files[f"figures/{name}_600dpi.png"], f"{name}_600dpi.png",
                                   "image/png", width="stretch", key=f"png_{name}",
                                   help="High-resolution image for Word, PowerPoint or a poster.")
                b2.download_button("PDF (vector)", files[f"figures/{name}.pdf"], f"{name}.pdf", "application/pdf",
                                   width="stretch", key=f"pdf_{name}",
                                   help="Sharp at any size; preferred by most journals.")
                b3.download_button("SVG (vector)", files[f"figures/{name}.svg"], f"{name}.svg", "image/svg+xml",
                                   width="stretch", key=f"svg_{name}",
                                   help="Vector graphics, sharp at any size. Text is stored as outlines, so it "
                                        "looks the same on every computer; lines and colours can be edited in "
                                        "Inkscape or Illustrator.")

    section(4, "Download")
    c1, c2, c3 = st.columns(3)
    c1.download_button("Full report (HTML)", files["report.html"], "report.html", "text/html", type="primary",
                       width="stretch",
                       help="Open in a browser; print to PDF if needed. Contains everything above.")
    c2.download_button("Parameters (CSV)", files["parameters.csv"], "parameters.csv", "text/csv",
                       width="stretch",
                       help="The table of fitted values, standard errors and intervals, to open in Excel.")
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as zf:
        for name, content in files.items():
            zf.writestr(name, content)
    c3.download_button("Everything (ZIP)", buffer.getvalue(), "kinetiq_results.zip", "application/zip",
                       width="stretch",
                       help="Report, tables, methods text and every figure (PNG, PDF, SVG).")
    with st.expander("Methods paragraph for your report or thesis", expanded=True):
        st.caption("Describes exactly what was done. Copy it with the button at the top right of the box, "
                   "then check it and adapt it to your own style.")
        st.code(files["methods.txt"].decode().strip(), language=None, wrap_lines=True)
    with st.expander("Repeat this analysis with the command-line tool"):
        st.code(command, language="bash")
        example = next((f for f, _, _ in EXAMPLES.values() if f in command.split()), None)
        st.caption("Optional, for users of the command line: gives exactly the same numbers. Install with "
                   "`pip install kinetiq`, then run this in the folder that holds the data file."
                   + (" Save the typed data as your_data.csv first." if "your_data.csv" in command else "")
                   + (f" Get {example} with **Download this file** in the panel on the left." if example else ""))


# ---------------------------------------------------------------------------
# Page
# ---------------------------------------------------------------------------

def main():
    st.set_page_config(page_title="kinetiq", page_icon="🧪", layout="wide")
    apply_style()
    hero()

    try:
        df = data_input()
    except Exception as exc:  # show any reading problem in plain words, not a traceback
        st.error(f"Could not read the data: {exc}")
        df = None

    if df is None:
        if st.session_state.get("data_mode") == "Type or paste it":
            st.info("Fill in the measured values (every row needs all its numbers); rows with empty "
                    "cells are ignored.")
        else:
            st.info("⬅️ Start in the panel on the left: upload a file, choose an example, or type your data. "
                    "Then pick the settings and press **Analyse**.")
        with st.expander("How should my file look?"):
            st.markdown(
                "One measurement per row, with a header row. Units go in brackets.\n\n"
                "| substrate (uM) | rate (nmol/min) |\n|---|---|\n| 0.5 | 0.67 |\n| 1 | 1.38 |\n\n"
                "Add an `inhibitor (uM)` column for inhibition experiments, or use `concentration` and "
                "`response` for dose-response. Replicates can be extra rows, or extra columns named "
                "`rate_1`, `rate_2`, …\n\n**Templates:** download one, open it in Excel, type your measured "
                "values into the empty columns, change the units in brackets if needed, and save it.\n\n"
                "**Good to know:** concentrations must be the concentrations themselves, not log10 values; "
                "rates must be positive; decimal commas (0,5) and a title row above the column names are fine; "
                "empty cells and text such as `nd` are left out.")
            cols = st.columns(len(CSV_TEMPLATES))
            for col, (label, (filename, content)) in zip(cols, CSV_TEMPLATES.items(), strict=True):
                col.download_button(label, content.encode(), filename, "text/csv", width="stretch",
                                    key=f"template_{filename}")
        footer()
        return

    # Notes first: one of them may be the reason the columns are missing (e.g. "the data are on
    # another sheet: choose it in the Sheet menu").
    for note in df.attrs.get("notes", []):
        st.info(note)
    problem = check_columns(df)
    if problem:
        st.error(problem)
        footer()
        return

    family = detect_family(df)
    units = df.attrs.get("units", {})
    source = df.attrs.get("source", "data")
    response = "response" if family == "dose-response" else "rate"
    measured = int(pd.to_numeric(df[response], errors="coerce").notna().sum())
    with st.expander(f"Data: {source} · {measured} measurements · detected: {FAMILY_LABELS[family]}"):
        st.dataframe(df, width="stretch", height=240)

    cfg = settings(family)
    signature = (source, pd.util.hash_pandas_object(df, index=False).sum(), repr(sorted(cfg.items())))

    if st.sidebar.button("Analyse", type="primary", width="stretch"):
        slow = {"bootstrap": " (bootstrap intervals can take a minute)",
                "profile": " (profile intervals can take a little while)"}.get(cfg["ci"], "")
        with st.spinner(f"Fitting…{slow}"):
            try:
                results, comparison = run_analysis(df, cfg)
                command = equivalent_command(source, cfg, df.attrs.get("sheet"))
                files = build_downloads(results, comparison, units, source, command, seed=cfg["seed"],
                                        sha256=df.attrs.get("sha256"))
            except Exception as exc:
                st.session_state.pop("kinetiq_result", None)
                st.error(f"The analysis failed: {exc}")
            else:
                st.session_state["kinetiq_result"] = (signature, results, comparison, files, command)

    stored = st.session_state.get("kinetiq_result")
    if stored is None:
        st.info("Choose the settings on the left and press **Analyse**.")
    elif stored[0] != signature:
        st.info("The data or settings changed. Press **Analyse** to update the results.")
    else:
        _, results, comparison, files, command = stored
        show_results(results, comparison, units, files, command)
    footer()


def footer():
    st.markdown(
        f'<div class="kq-footer">kinetiq {html.escape(__version__)} · by {html.escape(AUTHOR)} · '
        f'<a href="{REPO}" target="_blank">source code</a> · '
        f'<a href="{REPO}/issues/new/choose" target="_blank">report a problem</a> · '
        f'DOI <a href="https://doi.org/{DOI}" target="_blank">{DOI}</a><br>'
        f'If you use kinetiq in your research, please cite: {html.escape(citation())}</div>',
        unsafe_allow_html=True)


if __name__ == "__main__":
    main()
