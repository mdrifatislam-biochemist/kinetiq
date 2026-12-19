"""Publication-style figures for fitted models.

Every figure has two panels: the data with the fitted curve on top, and the
residuals (data minus fit) below. Residual plots are the quickest way to see
whether a model is systematically wrong -- residuals should scatter randomly
around zero, without curves or trends.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # draw to files; no screen needed
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from .fitting import FitResult  # noqa: E402
from .formatting import format_pm, model_label, param_label, pretty_unit  # noqa: E402

__all__ = ["plot_fit", "PALETTE"]

#: Colour-blind-safe categorical colours, used in this fixed order.
PALETTE = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
TEXT = "#191919"
TEXT_MUTED = "#666666"
GRID = "#e6e6e6"


def _style_axes(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(TEXT_MUTED)
    ax.tick_params(colors=TEXT_MUTED, labelcolor=TEXT)
    ax.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def _label(name: str, units: dict | None) -> str:
    pretty = {"substrate": "[Substrate]", "rate": "Rate", "inhibitor": "[Inhibitor]",
              "dose": "Concentration", "response": "Response"}.get(name, name)
    unit = (units or {}).get(name)
    unit = pretty_unit(unit) if unit else unit
    return f"{pretty} ({unit})" if unit else pretty


def plot_fit(result: FitResult, path: str | Path | None = None, *, units: dict | None = None,
             title: str | None = None, dpi: int = 200):
    """Plot data, fitted curve(s) and residuals.

    Parameters
    ----------
    result
        Output of :func:`kinetiq.fit`.
    path
        If given, the figure is saved here (PNG, PDF or SVG by extension).
    units
        Optional dict of units per column (``read_data`` provides this).
    title
        Optional figure title; defaults to the model name.

    Returns
    -------
    matplotlib.figure.Figure
    """
    model, data = result.model, result.data
    xname = model.variables[0]
    yname = result.response
    x, y = data[xname], data[yname]
    log_x = model.kind == "dose-response"

    fig, (ax, axr) = plt.subplots(
        2, 1, figsize=(6.4, 5.6), sharex=True, gridspec_kw={"height_ratios": [3, 1], "hspace": 0.08}
    )
    for a in (ax, axr):
        _style_axes(a)

    positive = x[x > 0]
    if log_x and positive.size:
        grid = np.geomspace(positive.min(), positive.max(), 300)
    else:
        # Draw the curve only over the measured range, so the figure does not
        # suggest data beyond the highest concentration tested.
        grid = np.linspace(0, x.max(), 300)

    residuals = result.residuals
    weighted = result.sigma is not None
    if weighted:
        # Weighted residuals are what should look like random scatter.
        residuals = residuals / result.sigma * float(np.sqrt(np.mean(result.sigma**2)))
    if "inhibitor" in model.variables:
        levels = np.unique(data["inhibitor"])
        for i, level in enumerate(levels):
            color = PALETTE[i % len(PALETTE)] if len(levels) <= len(PALETTE) else None
            mask = data["inhibitor"] == level
            lbl = f"{level:g} {pretty_unit((units or {}).get('inhibitor', ''))}".strip()
            ax.plot(grid, model.func(grid, np.full_like(grid, level), *result.params.values()),
                    color=color, linewidth=2, label=lbl)
            ax.plot(x[mask], y[mask], "o", color=color, markersize=6, markeredgecolor="white", markeredgewidth=1)
            axr.plot(x[mask], residuals[mask], "o", color=color, markersize=5,
                     markeredgecolor="white", markeredgewidth=0.8)
        # Outside the plot, on the right: never on top of the curves or the parameter box.
        leg = ax.legend(title=_label("inhibitor", units), frameon=False, fontsize=9, title_fontsize=9,
                        loc="upper left", bbox_to_anchor=(1.01, 1.0), borderaxespad=0.0)
        for t in leg.get_texts():
            t.set_color(TEXT)
    else:
        color = PALETTE[0]
        shown = x > 0 if log_x else np.ones_like(x, bool)
        ax.plot(grid, model.func(grid, *result.params.values()), color=color, linewidth=2)
        ax.plot(x[shown], y[shown], "o", color=color, markersize=6, markeredgecolor="white", markeredgewidth=1)
        axr.plot(x[shown], residuals[shown], "o", color=color, markersize=5,
                 markeredgecolor="white", markeredgewidth=0.8)

    if log_x:
        ax.set_xscale("log")
    else:
        ax.set_xlim(left=0)
        ax.set_ylim(bottom=min(0, float(np.min(y)) * 1.1))

    axr.axhline(0, color=TEXT_MUTED, linewidth=1)
    ax.set_ylabel(_label(yname, units), color=TEXT)
    axr.set_ylabel("Weighted\nresidual" if weighted else "Residual", color=TEXT)
    axr.set_xlabel(_label(xname, units), color=TEXT)

    # Parameter box, written in text colour (never the series colour).
    lines = [f"{param_label(p)} = {format_pm(v, result.stderr[p])}" for p, v in result.params.items()]
    lines.append(f"$R^2$ = {result.r_squared:.4f}")
    if weighted:
        lines.append(f"weighting: {result.weighting.replace('y2', 'Y²').replace('y', 'Y')}")
    lines.append("(± standard error)")
    # Put the box in the empty lower corner: lower-left for a falling
    # dose-response curve, lower-right otherwise.
    p = result.params
    falling = model.kind == "dose-response" and (p.get("top", 0) - p.get("bottom", 0)) * p.get("hill_slope", 0) > 0
    ax.text(0.02 if falling else 0.98, 0.04, "\n".join(lines), transform=ax.transAxes, fontsize=8.5,
            color=TEXT, ha="left" if falling else "right", va="bottom",
            bbox={"boxstyle": "round,pad=0.4", "facecolor": "white", "edgecolor": GRID})

    ax.set_title(title or model_label(model.name), color=TEXT, loc="left", fontsize=11)
    fig.align_ylabels([ax, axr])

    if path is not None:
        fig.savefig(path, dpi=dpi, bbox_inches="tight", facecolor="white")
    return fig
