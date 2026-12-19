"""A ready-to-adapt "Methods" paragraph describing a kinetiq analysis.

Students and researchers must describe how parameters were obtained. This
writes that description from the settings that were actually used, so it
cannot drift from the analysis. It is a starting point: authors should
check it and adapt it to their journal's style.
"""

from __future__ import annotations

import re

import numpy as np

from . import __version__
from .citation import DOI
from .formatting import (
    format_interval,
    format_se,
    format_value,
    model_label,
    param_label,
    percent,
    pretty_unit,
    true_minus,
)

_WEIGHTING = {
    "none": "with equal weights",
    "1/y": "with weights proportional to 1/Ŷ (iteratively reweighted using the fitted curve)",
    "1/y2": "with relative weighting, weights proportional to 1/Ŷ² (iteratively reweighted using the fitted curve)",
    "custom": "with user-supplied standard deviations as weights",
}


def _join(items: list[str]) -> str:
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]


def _model_names(names) -> str:
    """'competitive, mixed and uncompetitive inhibition' style list."""
    labels = [model_label(m) for m in names]
    lowered = [lab if lab.startswith(("Michaelis", "Hill")) else lab[0].lower() + lab[1:] for lab in labels]
    return _join(lowered)


def _ci_phrase(res, seed=None) -> str:
    pct = f"{percent(res.confidence)}%"
    method = res.ci_method
    if method.startswith("profile"):
        return f"{pct} profile-likelihood confidence intervals (F distribution)"
    if method.startswith("bootstrap"):
        detail = method[method.find("(") + 1:method.rfind(")")] if "(" in method else ""
        seed_text = f", random seed {seed}" if seed is not None else ""
        return f"{pct} residual-bootstrap confidence intervals (expanded percentile; {detail}{seed_text})"
    return f"{pct} asymptotic confidence intervals (t distribution)"


def _number(value: float, se: float) -> str:
    if np.isnan(value):
        return "not determined"
    if np.isinf(value):
        return "∞" if value > 0 else "−∞"
    return true_minus(format_value(value, se))


def _parameter_list(res, units: dict) -> str:
    parts = []
    for p, value in res.params.items():
        se = res.stderr[p]
        low, high = res.ci[p]
        column = res.model.units_like.get(p)
        name = param_label(p, text=True)
        unit = f" {pretty_unit(units[column])}" if column and units.get(column) else ""
        if np.isfinite(se):
            lo, hi = format_interval(low, high, se, missing="not determined")
            sep = " to " if lo.startswith("−") or hi.startswith("−") else "–"
            parts.append(f"{name} = {_number(value, se)} ± {true_minus(format_se(se))}{unit} ({lo}{sep}{hi})")
        elif np.isfinite(low) or np.isfinite(high):
            # No standard error, but the interval method may still bound it on one side.
            # Both bounds with the same rule (4 significant figures), not one rounded more than the other.
            lo, hi = _number(low, None), _number(high, None)
            parts.append(f"{name} = {true_minus(format_value(value, None))}{unit} (not well determined by the data; "
                         f"interval {lo} to {hi})")
        else:
            parts.append(f"{name} = {true_minus(format_value(value, None))}{unit} (not determined by the data)")
    return "; ".join(parts)


def _blanks_left_out(res) -> int:
    for w in res.warnings:
        m = re.match(r"(\d+) points? with \[S\] = 0 (was|were) left out", w)
        if m:
            return int(m.group(1))
    return 0


def methods_text(results, comparison=None, units: dict | None = None, seed: int | None = None) -> str:
    """Methods paragraph for a fit (``results[0]`` is the reported model)."""
    units = units or {}
    best = results[0]
    kind = "Dose-response data" if best.model.kind == "dose-response" else "Initial-rate data"
    blanks = _blanks_left_out(best)
    n_text = f"n = {best.n + blanks}" if not blanks else (
        f"n = {best.n + blanks}; {blanks} blank{'s' if blanks != 1 else ''} at zero substrate excluded "
        f"from the weighted fit, leaving {best.n}")
    sentences = []
    fitted, failed_note = comparison, []
    if comparison is not None and "error" in comparison:
        fitted = comparison[comparison["error"].isna()]
        failed = comparison[comparison["error"].notna()]
        if len(failed):
            failed_note = [f"The {_model_names(failed['model'])} model{'s' if len(failed) > 1 else ''} "
                           "could not be fitted to these data."]
    if comparison is not None and len(fitted) > 1:
        names = _model_names(fitted["model"])
        sentences.append(
            f"{kind} ({n_text}) were analysed with kinetiq {__version__} (Islam, 2026; "
            f"https://doi.org/{DOI}). The {names} models were each fitted to the untransformed data by "
            f"non-linear least squares (trust-region reflective algorithm, SciPy) {_WEIGHTING[best.weighting]}.")
        sentences += failed_note
        top = fitted.iloc[0]
        ranked = fitted[np.isfinite(fitted["akaike_weight"])] if "akaike_weight" in fitted else fitted.iloc[:0]
        unranked = fitted[~fitted.index.isin(ranked.index)]
        if len(ranked) >= 2:
            sentences.append(
                "The models were compared with the corrected Akaike information criterion (AICc); the "
                f"{_model_names([top['model']])} model had the lowest AICc "
                f"(Akaike weight {top['akaike_weight']:.3f}).")
            close = ranked.iloc[1:][ranked.iloc[1:]["delta_AICc"] < 2]
            if len(close):
                plural = "models" if len(close) > 1 else "model"
                tie = " (equal AICc)" if (close["delta_AICc"] == 0).all() else " (ΔAICc < 2)"
                sentences.append("The data could not clearly distinguish it from the "
                                 + _model_names(close["model"]) + f" {plural}{tie}.")
            if len(unranked):
                sentences.append(f"The {_model_names(unranked['model'])} model{'s' if len(unranked) > 1 else ''} "
                                 "had too few data points for AICc to be calculated and "
                                 f"{'were' if len(unranked) > 1 else 'was'} not included in the comparison.")
        else:
            sentences.append("There were too few data points for the corrected Akaike information criterion "
                             "(AICc) to be calculated for more than one model, so the models could not be "
                             f"ranked; the {_model_names([best.model.name])} model is reported.")
    else:
        sentences.append(
            f"{kind} ({n_text}) were analysed with kinetiq {__version__} (Islam, 2026; "
            f"https://doi.org/{DOI}). The {_model_names([best.model.name])} model was fitted to the untransformed "
            f"data by non-linear least squares (trust-region reflective algorithm, SciPy) "
            f"{_WEIGHTING[best.weighting]}.")
        sentences += failed_note
    if any(np.isfinite(se) for se in best.stderr.values()):
        sentences.append(
            f"Parameters are reported as estimate ± asymptotic standard error, with {_ci_phrase(best, seed)} in "
            f"parentheses: {_parameter_list(best, units)}.")
    else:
        bounds = [b for low_high in best.ci.values() for b in low_high]
        if any(np.isfinite(b) for b in bounds):
            sentences.append(f"None of the parameters had a finite standard error; {_ci_phrase(best, seed)} are "
                             f"given where the data limit them: {_parameter_list(best, units)}.")
        else:
            sentences.append(f"None of the parameters could be determined from these data: "
                             f"{_parameter_list(best, units)}.")
    if best.params.get("hill_slope", 0) < 0 and "IC50" in best.params:
        sentences.append("The fitted Hill slope is negative, so the response rises with the dose (Bottom is the "
                         "lower plateau) and IC50 is the concentration of half-maximal effect, usually called "
                         "EC50 for such curves.")
    if best.weighting in ("1/y", "1/y2"):
        sentences.append("Standard errors and confidence intervals were computed with the weights held at their "
                         "best-fit values.")
    return " ".join(sentences)
