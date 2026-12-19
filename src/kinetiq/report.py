"""Self-contained HTML reports.

The report embeds its figures, so a single ``.html`` file can be emailed,
attached to a lab notebook or opened years later. It records the kinetiq
version, the date, and a checksum of the input file for reproducibility.
"""

from __future__ import annotations

import base64
import hashlib
import io
from datetime import datetime, timezone
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import scipy
from jinja2 import Environment, PackageLoader, select_autoescape

from . import __version__
from .citation import citation
from .fitting import WEIGHTING_LABELS, FitResult
from .formatting import format_se, format_value, model_label, param_label, percent, pretty_unit, true_minus
from .plotting import plot_fit

__all__ = ["write_report"]


def _figure_base64(result: FitResult, units) -> str:
    fig = plot_fit(result, units=units)
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return base64.b64encode(buf.getvalue()).decode("ascii")


def _fmt_ci(value: float, se: float) -> str:
    if np.isnan(value):
        return "—"
    if np.isinf(value):
        return "∞" if value > 0 else "−∞"
    return true_minus(format_value(value, se))


def unranked_note(comparison) -> str | None:
    """Why a comparison table has no Akaike weights, or None if the models were ranked."""
    if comparison is None or "akaike_weight" not in comparison or len(comparison) == 0 \
            or np.isfinite(comparison.iloc[0]["akaike_weight"]):
        return None
    fitted = comparison["error"].isna() if "error" in comparison else comparison["model"].notna()
    if fitted.sum() < 2:
        return (f"Only {model_label(comparison.iloc[0]['model'])} could be fitted, so the models could not be "
                "compared.")
    return ("Too few data points for AICc to rank the models (it needs more points than parameters + 2); the "
            "first model is shown. Measure at more concentrations.")


def _param_row(row, ci_cols, unit: str = "") -> dict:
    """Display strings for one parameter, rounded consistently to its standard error."""
    se = row.std_error
    rel = row["rel_error_%"]
    return {
        "parameter": param_label(row.parameter, html=True),
        "estimate": true_minus(format_value(row.estimate, se)),
        "std_error": format_se(se),
        "rel_error": f"{rel:.1f}%" if np.isfinite(rel) else "—",
        "ci_low": _fmt_ci(row[ci_cols[0]], se),
        "ci_high": _fmt_ci(row[ci_cols[1]], se),
        "unit": unit,
    }


def _unit(result: FitResult, parameter: str, units) -> str:
    column = result.model.units_like.get(parameter)
    return pretty_unit((units or {}).get(column, "")) if column else ""


def _num(value, fmt: str = "%.4f") -> str:
    """Format a number for the report; missing or infinite values become a dash or ∞."""
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return "—"
    if isinstance(value, float) and np.isinf(value):
        return "∞" if value > 0 else "−∞"
    return true_minus(fmt % value)


def _sha256(path) -> str | None:
    try:
        return hashlib.sha256(Path(path).read_bytes()).hexdigest()
    except (OSError, TypeError):
        return None


def write_report(results: list[FitResult], path: str | Path, *, comparison=None, units=None,
                 source: str = "(in-memory data)", title: str = "Kinetic analysis",
                 command: str = "", sha256: str | None = None) -> Path:
    """Write an HTML report for one or more fits.

    Parameters
    ----------
    results
        Fits to include, in display order.
    path
        Output ``.html`` file.
    comparison
        Optional model-comparison table from :func:`kinetiq.compare_models`.
    units
        Optional units per column (``read_data`` provides them in ``df.attrs["units"]``).
    source
        Name or path of the data file, shown in the report (and checksummed if it is a file).
    title
        Report title.
    command
        The command that reproduces the analysis, shown at the end of the report.
    sha256
        Checksum of the data file, when ``source`` is only a name (e.g. an upload).

    Returns
    -------
    pathlib.Path
        The path of the written report.
    """
    env = Environment(loader=PackageLoader("kinetiq", "templates"), autoescape=select_autoescape(["html", "j2"]))
    env.filters["num"] = _num
    template = env.get_template("report.html.j2")

    entries = []
    for r in results:
        frame = r.to_frame()
        ci_cols = [c for c in frame.columns if c.startswith("ci")]
        entries.append({
            "name": r.model.name, "label": model_label(r.model.name),
            "description": r.model.description, "n": r.n, "k": r.k,
            "r2": r.r_squared, "aicc": r.aicc, "ci_method": r.ci_method,
            "weighting": WEIGHTING_LABELS[r.weighting],
            "ci_label": f"{percent(r.confidence)}% CI",
            "params": [_param_row(row, ci_cols, _unit(r, row.parameter, units)) for _, row in frame.iterrows()],
            "warnings": [true_minus(w) for w in r.warnings],
            "figure": _figure_base64(r, units),
        })

    comp_rows = None
    if comparison is not None:
        comp_rows = []
        for row in comparison.to_dict("records"):
            row = {k: (None if isinstance(v, float) and np.isnan(v) else v) for k, v in row.items()}
            for count in ("n_params", "n", "n_warnings"):
                if row.get(count) is not None:
                    row[count] = int(row[count])  # 2, not 2.0, when another model failed
            row["label"] = model_label(row["model"])
            comp_rows.append(row)

    html = template.render(
        title=title, version=__version__, scipy_version=scipy.__version__, citation=citation(),
        timestamp=datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
        source=source, sha256=sha256 or _sha256(source), results=entries, comparison=comp_rows,
        command=command or "(Python API)", unranked_note=unranked_note(comparison),
    )
    path = Path(path)
    path.write_text(html, encoding="utf-8")
    return path
