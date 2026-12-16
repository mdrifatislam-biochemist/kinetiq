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
from .fitting import FitResult
from .plotting import plot_fit

__all__ = ["write_report"]


def _figure_base64(result: FitResult, units) -> str:
    fig = plot_fit(result, units=units)
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return base64.b64encode(buf.getvalue()).decode("ascii")


def _sha256(path) -> str | None:
    try:
        return hashlib.sha256(Path(path).read_bytes()).hexdigest()
    except (OSError, TypeError):
        return None


def write_report(results: list[FitResult], path: str | Path, *, comparison=None, units=None,
                 source: str = "(in-memory data)", title: str = "Kinetic analysis",
                 command: str = "") -> Path:
    """Write an HTML report for one or more fits.

    Parameters
    ----------
    results
        Fits to include, in display order.
    path
        Output ``.html`` file.
    comparison
        Optional model-comparison table from :func:`kinetiq.compare_models`.
    """
    env = Environment(loader=PackageLoader("kinetiq", "templates"), autoescape=select_autoescape(["html", "j2"]))
    template = env.get_template("report.html.j2")

    entries = []
    for r in results:
        frame = r.to_frame()
        ci_cols = [c for c in frame.columns if c.startswith("ci")]
        entries.append({
            "name": r.model.name, "description": r.model.description, "n": r.n, "k": r.k,
            "r2": r.r_squared, "aicc": r.aicc, "ci_method": r.ci_method,
            "ci_label": f"{round(r.confidence * 100)}% CI",
            "params": [{"parameter": row.parameter, "estimate": row.estimate, "std_error": row.std_error,
                        "rel_error": row["rel_error_%"], "ci_low": row[ci_cols[0]], "ci_high": row[ci_cols[1]]}
                       for _, row in frame.iterrows()],
            "warnings": r.warnings,
            "figure": _figure_base64(r, units),
        })

    comp_rows = None
    if comparison is not None:
        comp_rows = [
            {k: (None if isinstance(v, float) and np.isnan(v) else v) for k, v in row.items()}
            for row in comparison.to_dict("records")
        ]

    html = template.render(
        title=title, version=__version__, scipy_version=scipy.__version__,
        timestamp=datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
        source=source, sha256=_sha256(source), results=entries, comparison=comp_rows,
        command=command or "(Python API)",
    )
    path = Path(path)
    path.write_text(html, encoding="utf-8")
    return path
