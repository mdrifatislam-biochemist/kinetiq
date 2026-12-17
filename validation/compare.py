"""Compare kinetiq with R's nls() on published experimental datasets.

Run from the repository root:

    Rscript validation/scripts/r_reference.R    # (only needed if data change)
    python validation/compare.py

Writes:
    validation/results/comparison.csv   every parameter, both programs, differences
    validation/results/comparison.png   kinetiq vs R estimates (should lie on the diagonal)
    paper/validation.png                the same figure, for the JOSS paper
    validation/results/profile_comparison.csv   profile-likelihood CIs: kinetiq, R, exact
    validation/results/inhibition_comparison.csv  inhibition type and constants vs the 1963/1978 papers
and prints a summary.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats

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


def exact_km_profile_ci(S, y, km_hat, rss, confidence=0.95):
    """Exact profile-likelihood CI for Km in the Michaelis-Menten model.

    With Km fixed, the best Vmax has a closed form (linear least squares), so
    the profile needs no iterative optimiser and serves as an exact reference.
    """
    n = len(y)
    threshold = rss * (1 + stats.f.ppf(confidence, 1, n - 2) / (n - 2))

    def excess(km):
        g = S / (km + S)
        return float(np.sum((y - (g @ y) / (g @ g) * g) ** 2)) - threshold

    low = optimize.brentq(excess, 1e-12, km_hat, xtol=1e-14) if excess(1e-12) > 0 else 0.0
    grid = km_hat * np.geomspace(1, 1e3, 600)
    crossing = next((i for i, km in enumerate(grid) if excess(km) > 0), None)
    high = optimize.brentq(excess, grid[crossing - 1], grid[crossing], xtol=1e-14) if crossing else np.inf
    return low, high


def run_profile_comparison() -> pd.DataFrame:
    """kinetiq's profile-likelihood CIs vs the exact solution (Km) and R's confint()."""
    reference = pd.read_csv(RESULTS / "r_reference.csv")
    rows = []
    for (dataset, model), ref in reference.groupby(["dataset", "model"], sort=False):
        data = kinetiq.read_data(DATA / f"{dataset}.csv")
        result = kinetiq.fit(data, model, ci="profile")
        for _, r in ref.iterrows():
            p = r["parameter"]
            row = {"dataset": dataset, "parameter": p,
                   "kinetiq_low": result.ci[p][0], "kinetiq_high": result.ci[p][1],
                   "r_low": r["r_profile_low"], "r_high": r["r_profile_high"],
                   "exact_low": np.nan, "exact_high": np.nan}
            if model == "michaelis_menten" and p == "Km":
                row["exact_low"], row["exact_high"] = exact_km_profile_ci(
                    data["substrate"].to_numpy(), data["rate"].to_numpy(), result.params["Km"], result.rss)
            rows.append(row)
    return pd.DataFrame(rows)


#: Product-inhibition experiments on yeast alcohol dehydrogenase. "expected" is the
#: inhibition type predicted by the enzyme's ordered Bi Bi mechanism (and reported in
#: the papers); "published" are the constants reported by Wratten & Cleland (1963,
#: Table I, value and standard error in mM). Their slope constant corresponds to
#: kinetiq's Ki and their intercept constant to Kiu (mixed model).
INHIBITION_CASES = [
    {"dataset": "adh_wratten1963_fig3", "expected": ("competitive",),
     "constant": ("competitive", "Ki"), "published": (0.61, 0.05)},
    {"dataset": "adh_wratten1963_fig1", "expected": ("mixed", "noncompetitive"),
     "constant": ("mixed", "Kiu"), "published": (0.67, 0.12)},
    {"dataset": "adh_wratten1963_fig2", "expected": ("mixed", "noncompetitive"),
     "constant": ("mixed", "Kiu"), "published": (43.0, 8.0)},
    {"dataset": "adh_dickenson1978_fig7", "expected": ("mixed", "noncompetitive"),
     "constant": None, "published": None},
]


def run_inhibition_comparison() -> pd.DataFrame:
    """Does kinetiq choose the mechanistically expected inhibition type, and do its
    constants (with profile-likelihood 95% CIs) agree with the published ones?"""
    rows = []
    for case in INHIBITION_CASES:
        data = kinetiq.read_data(DATA / f"{case['dataset']}.csv")
        table, results = kinetiq.compare_models(
            data, ["competitive", "uncompetitive", "noncompetitive", "mixed"], ci="profile")
        best = table["model"].iloc[0]
        row = {"dataset": case["dataset"], "n": int(table["n"].iloc[0]), "best_model": best,
               "akaike_weight": float(table["akaike_weight"].iloc[0]),
               "expected": " or ".join(case["expected"]), "type_ok": best in case["expected"]}
        if case["constant"]:
            model, p = case["constant"]
            res = results[model]
            row.update({"constant": f"{model}:{p}", "kinetiq": res.params[p],
                        "ci_low": res.ci[p][0], "ci_high": res.ci[p][1],
                        "published": case["published"][0], "published_se": case["published"][1]})
            row["published_in_ci"] = row["ci_low"] <= row["published"] <= row["ci_high"]
        rows.append(row)
    return pd.DataFrame(rows)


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

    prof = run_profile_comparison()
    prof.to_csv(RESULTS / "profile_comparison.csv", index=False)
    exact = prof.dropna(subset=["exact_low"])
    finite = np.isfinite(exact["exact_high"])
    err_k = max((exact["kinetiq_low"] - exact["exact_low"]).abs().div(exact["exact_low"]).max(),
                (exact["kinetiq_high"] - exact["exact_high"])[finite].abs().div(exact["exact_high"][finite]).max())
    r_ok = exact[exact["r_high"].notna()]  # R's profiler fails (NA) on onpg_group2
    r_fin = np.isfinite(r_ok["exact_high"])
    err_r = max((r_ok["r_low"] - r_ok["exact_low"]).abs().div(r_ok["exact_low"]).max(),
                (r_ok["r_high"] - r_ok["exact_high"])[r_fin].abs().div(r_ok["exact_high"][r_fin]).max())
    print(f"Profile-likelihood CIs for Km vs exact solution ({len(exact)} datasets): "
          f"kinetiq max relative error {err_k:.1e}; R confint() {err_r:.1e} "
          f"on the {len(r_ok)} datasets where R's profiler succeeds")

    inh = run_inhibition_comparison()
    inh.to_csv(RESULTS / "inhibition_comparison.csv", index=False)
    print("\nEnzyme inhibition (yeast ADH, Wratten & Cleland 1963; Dickenson & Dickinson 1978):")
    print(inh.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
