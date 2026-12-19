"""Consistent, publication-style formatting of numbers, names and units.

Used by the figures, the HTML report and the text summary so that the same
value is always shown the same way.
"""

from __future__ import annotations

import math
import re

__all__ = ["format_pm", "format_value", "param_label", "model_label", "pretty_unit"]

NOT_DETERMINED = "not determined"


def _decimals_for(se: float) -> int:
    """Decimal places that show ``se`` to two significant figures."""
    return 1 - int(math.floor(math.log10(abs(se))))


def _use_scientific(value: float) -> bool:
    return value != 0 and (abs(value) >= 1e6 or abs(value) < 1e-4)


def format_value(value: float, se: float | None = None) -> str:
    """Format ``value`` to the precision justified by its standard error.

    The value is rounded to the same decimal place as the standard error,
    itself shown to two significant figures (e.g. 184.07 +/- 6.25 -> "184.1").
    Without a usable standard error, four significant figures are shown.

    The value always keeps at least two significant figures, and three when the
    standard error is as large as the value itself, so that a poorly determined
    value is not rounded beyond recognition (464 +/- 1274 -> "464", not "500")
    and a positive confidence limit never turns into 0.
    """
    if value is None or not math.isfinite(value):
        return str(value)
    if se is None or not math.isfinite(se) or se <= 0 or _use_scientific(value) or _use_scientific(se):
        return f"{value:.4g}"
    decimals = _decimals_for(se)
    if value != 0:
        min_sig = 3 if se >= abs(value) else 2
        decimals = max(decimals, min_sig - 1 - int(math.floor(math.log10(abs(value)))))
    if decimals <= 0:
        return f"{round(value, decimals):.0f}"
    return f"{value:.{decimals}f}"


def format_se(se: float) -> str:
    """Standard error to two significant figures."""
    if se is None or not math.isfinite(se):
        return NOT_DETERMINED
    if _use_scientific(se):
        return f"{se:.2g}"
    decimals = _decimals_for(se) if se > 0 else 0
    if decimals <= 0:
        return f"{round(se, decimals):.0f}"
    return f"{se:.{decimals}f}"


def format_pm(value: float, se: float) -> str:
    """'184.1 ± 6.2' with matching decimal places, or '2.1e+09 (not determined)'."""
    if se is None or not math.isfinite(se):
        return f"{value:.3g} ({NOT_DETERMINED})"
    return f"{format_value(value, se)} ± {format_se(se)}"


# -- names -------------------------------------------------------------------

_PARAM_MATHTEXT = {
    "Vmax": r"$V_\mathrm{max}$", "Km": r"$K_\mathrm{m}$", "K_half": r"$K_{0.5}$",
    "Ksi": r"$K_\mathrm{si}$", "Ki": r"$K_\mathrm{i}$", "Kiu": r"$K_\mathrm{iu}$",
    "n": r"$n_\mathrm{H}$", "IC50": r"IC$_{50}$", "hill_slope": "Hill slope",
    "bottom": "Bottom", "top": "Top",
}
_PARAM_HTML = {
    "Vmax": "V<sub>max</sub>", "Km": "K<sub>m</sub>", "K_half": "K<sub>0.5</sub>",
    "Ksi": "K<sub>si</sub>", "Ki": "K<sub>i</sub>", "Kiu": "K<sub>iu</sub>",
    "n": "n<sub>H</sub>", "IC50": "IC<sub>50</sub>", "hill_slope": "Hill slope",
    "bottom": "Bottom", "top": "Top",
}
_PARAM_TEXT = {
    "Vmax": "Vmax", "Km": "Km", "K_half": "K0.5", "Ksi": "Ksi", "Ki": "Ki", "Kiu": "Kiu",
    "n": "nH", "IC50": "IC50", "hill_slope": "Hill slope", "bottom": "Bottom", "top": "Top",
}
#: One-line meaning of each parameter, for readers without kinetics training.
PARAM_MEANING = {
    "Vmax": "the maximum rate, reached when the enzyme is saturated with substrate",
    "Km": "the substrate concentration that gives half the maximum rate",
    "K_half": "the substrate concentration that gives half the maximum rate",
    "n": "the Hill coefficient: above 1 means cooperative binding, 1 means none",
    "Ksi": "how strongly excess substrate inhibits (a lower value means stronger inhibition)",
    "Ki": "how tightly the inhibitor binds the free enzyme (a lower value means a stronger inhibitor)",
    "Kiu": "how tightly the inhibitor binds the enzyme–substrate complex (lower means stronger)",
    "IC50": "the concentration halfway between the two plateaus (IC50 or EC50)",
    "hill_slope": "how steep the curve is",
    "bottom": "the lower plateau of the curve",
    "top": "the upper plateau of the curve",
}
_MODEL_NAMES = {
    "michaelis_menten": "Michaelis–Menten", "hill": "Hill (cooperative)",
    "substrate_inhibition": "Substrate inhibition", "competitive": "Competitive inhibition",
    "uncompetitive": "Uncompetitive inhibition", "noncompetitive": "Non-competitive inhibition",
    "mixed": "Mixed inhibition", "dose_response": "Dose–response (4-parameter logistic)",
}


def param_label(name: str, html: bool = False, text: bool = False) -> str:
    """Display name of a parameter: matplotlib mathtext, HTML if ``html``, plain text if ``text``."""
    table = _PARAM_TEXT if text else _PARAM_HTML if html else _PARAM_MATHTEXT
    return table.get(name, name)


def true_minus(text: str) -> str:
    """Typographic minus signs in numbers ('= -5.3' -> '= −5.3'); exponents like 1e-5 stay as they are."""
    return re.sub(r"(?<![\w.])-(?=\d)", "\u2212", text)


def short_list(items, limit: int = 10, quote: str = "") -> str:
    """'a, b, c' -- or the first ``limit`` items and 'and N more', so a list never floods a message."""
    items = [f"{quote}{i}{quote}" for i in items]
    if len(items) <= limit:
        return ", ".join(items)
    return ", ".join(items[:limit]) + f" and {len(items) - limit} more"


def percent(fraction: float) -> str:
    """0.95 -> '95', 0.975 -> '97.5': a confidence level without misleading rounding."""
    return f"{round(fraction * 100, 6):g}"


def model_label(name: str) -> str:
    """Human-readable model name, e.g. 'michaelis_menten' -> 'Michaelis–Menten'."""
    return _MODEL_NAMES.get(name, name.replace("_", " ").capitalize())


def pretty_unit(unit: str) -> str:
    """Use the micro sign: 'uM/min' -> 'µM/min', 'umol' -> 'µmol'."""
    return re.sub(r"(?<![A-Za-z])u(?=(M|mol|g|L|l|m|s)\b|mol)", "µ", unit)
