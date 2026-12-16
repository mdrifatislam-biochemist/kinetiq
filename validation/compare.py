"""Compare kinetiq with R's nls() on published experimental datasets.

Run from the repository root:

    Rscript validation/scripts/r_reference.R    # (only needed if data change)
    python validation/compare.py

Writes:
    validation/results/comparison.csv   every parameter, both programs, differences
    validation/results/comparison.png   kinetiq vs R estimates (should lie on the diagonal)
    paper/validation.png                the same figure, for the JOSS paper
and prints a summary.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

import kinetiq

ROOT = Path(__file__).resolve().parent
DATA, RESULTS = ROOT / "data", ROOT / "results"


def run_comparison() -> pd.DataFrame:
    """Fit every dataset with kinetiq and join with R's reference values."""
    reference = pd.read_csv(RESULTS / "r_reference.csv")
    rows = []
    for (dataset, model), ref in reference.groupby(["dataset", "model"], sort=False):
        result = kinetiq.fit(kinetiq.read_data(DATA / f"{dataset}.csv"), model)
        for _, r in ref.iterrows():
            p = r["parameter"]
            rows.append({
                "dataset": dataset, "model": model, "parameter": p,
                "kinetiq_estimate": result.params[p], "r_estimate": r["r_estimate"],
                "kinetiq_std_error": result.stderr[p], "r_std_error": r["r_std_error"],
                "kinetiq_rss": result.rss, "r_rss": r["r_rss"],
                "n_warnings": len(result.warnings),
            })
    df = pd.DataFrame(rows)
    df["estimate_rel_diff"] = (df["kinetiq_estimate"] - df["r_estimate"]).abs() / df["r_estimate"].abs()
    df["std_error_rel_diff"] = (df["kinetiq_std_error"] - df["r_std_error"]).abs() / df["r_std_error"].abs()
    return df


def plot(df: pd.DataFrame, path: Path) -> None:
    import matplotlib.pyplot as plt

    from kinetiq.plotting import PALETTE, TEXT, _style_axes

    fig, axes = plt.subplots(1, 2, figsize=(9, 4.2))
    panels = [("estimate", "Parameter estimate"), ("std_error", "Standard error")]
    for ax, (col, label) in zip(axes, panels, strict=True):
        _style_axes(ax)
        x, y = df[f"r_{col}"].abs(), df[f"kinetiq_{col}"].abs()
        lims = [x.min() / 2, x.max() * 2]
        ax.plot(lims, lims, color="#999999", linewidth=1, zorder=1)
        ax.scatter(x, y, s=36, color=PALETTE[0], edgecolor="white", linewidth=1, zorder=2)
        ax.set(xscale="log", yscale="log", xlim=lims, ylim=lims)
        ax.set_xlabel(f"R nls(): {label.lower()}", color=TEXT)
        ax.set_ylabel(f"kinetiq: {label.lower()}", color=TEXT)
        worst = df[f"{col}_rel_diff"].max()
        ax.set_title(f"{label}s (max. relative difference {worst:.1e})", color=TEXT, loc="left", fontsize=10)
    fig.suptitle(f"kinetiq vs R on {df['dataset'].nunique()} published datasets ({len(df)} parameters)",
                 color=TEXT, x=0.02, ha="left", fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=200, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    df = run_comparison()
    df.to_csv(RESULTS / "comparison.csv", index=False)
    plot(df, RESULTS / "comparison.png")
    plot(df, ROOT.parent / "paper" / "validation.png")  # figure used in the JOSS paper
    pd.set_option("display.width", 160)
    print(df[["dataset", "parameter", "kinetiq_estimate", "r_estimate", "estimate_rel_diff",
              "std_error_rel_diff", "n_warnings"]].to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    print(f"\nLargest relative difference: estimates {df['estimate_rel_diff'].max():.2e}, "
          f"standard errors {df['std_error_rel_diff'].max():.2e}")
