"""Non-linear least-squares fitting, uncertainty estimation and model comparison.

The main entry points are:

* :func:`fit` -- fit one model to a data set and return a :class:`FitResult`.
* :func:`compare_models` -- fit several models and rank them with AICc.

Statistics used
---------------
* Parameters are estimated by non-linear least squares
  (:func:`scipy.optimize.curve_fit`, trust-region reflective algorithm).
* *Asymptotic* standard errors come from the covariance matrix of the fit,
  and confidence intervals use the Student t distribution.
* *Bootstrap* confidence intervals (optional, recommended) resample the
  residuals and refit many times; the percentile interval is reported.
  These do not assume the parameter estimates are normally distributed,
  which is often violated for Km and Ki.
* Models are compared with the corrected Akaike Information Criterion (AICc)
  and Akaike weights (Burnham & Anderson, 2002).
"""

from __future__ import annotations

import math
import warnings
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy import optimize, stats

from .formatting import param_label, percent, pretty_unit, true_minus
from .models import Model, get_model

__all__ = ["FitResult", "fit", "compare_models", "check_settings", "as_data_dict", "WEIGHTINGS",
           "CI_METHODS"]


# ---------------------------------------------------------------------------
# Data handling
# ---------------------------------------------------------------------------

def as_data_dict(data) -> dict[str, np.ndarray]:
    """Convert a DataFrame (or dict of lists) into a dict of float arrays."""
    from .io import to_number

    def column(values) -> np.ndarray:
        try:
            return np.asarray(values, dtype=float)
        except (TypeError, ValueError):  # text cells such as 'nd': left out of the fit
            return np.array([np.nan if (x := to_number(v)) is None else x for v in values], dtype=float)

    if isinstance(data, pd.DataFrame):
        return {c: column(data[c]) for c in data.columns
                if pd.api.types.is_numeric_dtype(data[c]) or pd.api.types.is_object_dtype(data[c])
                or pd.api.types.is_string_dtype(data[c])}
    return {k: column(v) for k, v in data.items()}


def _response_column(model: Model) -> str:
    return "response" if model.kind == "dose-response" else "rate"


def _check_columns(data: dict, model: Model) -> None:
    needed = (*model.variables, _response_column(model))
    missing = [c for c in needed if c not in data]
    if missing:
        raise ValueError(
            f"Model '{model.name}' needs the column(s) {missing}; "
            f"the data has {sorted(data)}."
        )


def _rows_kept(data: dict, model: Model) -> np.ndarray:
    """Rows with a number in every column the model needs."""
    cols = (*model.variables, _response_column(model))
    return np.all([np.isfinite(np.asarray(data[c], float)) for c in cols], axis=0)


def _clean(data: dict, model: Model) -> dict:
    """Keep only the columns the model needs and drop rows with missing values."""
    keep = _rows_kept(data, model)
    return {c: np.asarray(data[c], float)[keep] for c in (*model.variables, _response_column(model))}


def _check_sigma(sigma, rows: int) -> np.ndarray:
    """User-supplied standard deviations: one positive, finite number per data row."""
    raw = np.asarray(sigma)
    if raw.dtype.kind not in "iuf":  # not True/False, text or objects
        raise ValueError("'sigma' must hold numbers: the standard deviation of each data point.")
    if raw.ndim == 2 and raw.shape[1] == 1:
        raw = raw[:, 0]
    if raw.ndim != 1:
        raise ValueError(f"'sigma' must be a single column of numbers, one per data row; it has shape {raw.shape}.")
    sigma = raw.astype(float)
    if sigma.size != rows:
        raise ValueError(f"'sigma' needs one value per data row ({rows}); it has {sigma.size}.")
    if not np.all(np.isfinite(sigma) & (sigma > 0)):
        raise ValueError("Every 'sigma' value must be a positive, finite number (the standard deviation of "
                         "that point); found zero, negative or missing values.")
    return sigma


def _check_values(data: dict, model: Model) -> None:
    """Stop with a plain explanation when the numbers cannot be what the model needs."""
    for column in model.variables:
        values = data[column]
        if np.any(values < 0):
            if column == "dose":
                hint = (" They look like log10 concentrations (e.g. -9 for 1 nM). kinetiq needs the "
                        "concentrations themselves: in Excel, =10^A2 turns a log value into a concentration.")
            else:
                hint = " Check the file for typing errors or a column in the wrong place."
            raise ValueError(f"The {column} column has negative values (lowest {np.min(values):g}); "
                             f"concentrations cannot be negative.{hint}")
        if column in ("substrate", "dose") and not np.any(values > 0):
            raise ValueError(f"All {column} concentrations are 0. kinetiq needs measurements at "
                             f"several {column} concentrations above zero.")
    if "inhibitor" in model.variables and np.unique(data["inhibitor"]).size < 2:
        levels = ", ".join(f"{x:g}" for x in np.unique(data["inhibitor"]))
        raise ValueError(
            "Inhibition models need measurements at two or more inhibitor concentrations (usually including "
            f"0, i.e. no inhibitor); these data have only [I] = {levels}.")
    response = data[_response_column(model)]
    if np.all(response == 0):
        what = "rates" if model.kind != "dose-response" else "responses"
        raise ValueError(f"All {what} are 0: there is no {'enzyme activity' if what == 'rates' else 'effect'} "
                         "to fit. Check the file, or the units of the measurement.")
    if np.ptp(response) == 0:
        raise ValueError(f"The {_response_column(model)} is the same at every concentration ({response[0]:g}), "
                         "so there is no curve to fit.")
    if model.kind in ("kinetics", "inhibition"):
        rate = data[_response_column(model)]
        if np.median(rate) < 0:
            raise ValueError(
                "Most rates are negative, e.g. because the absorbance decreases as NADH is used up. "
                "Enter the rates as positive numbers (the size of the slope), then analyse again.")


# ---------------------------------------------------------------------------
# Results container
# ---------------------------------------------------------------------------

@dataclass
class FitResult:
    """The outcome of fitting one model to one data set (returned by :func:`fit`).

    Attributes
    ----------
    model
        The fitted :class:`~kinetiq.models.Model`.
    data
        The points used in the fit (dict of arrays; rows with missing values, and blanks left out
        of a weighted fit, are not included).
    params, stderr
        Estimate and asymptotic standard error of each parameter, by name. A standard error is
        NaN when the data cannot determine the parameter.
    ci
        ``(low, high)`` confidence interval of each parameter; a bound may be infinite (not limited
        by the data) or NaN (not determined).
    ci_method, confidence
        How the intervals were computed, and their confidence level (e.g. 0.95).
    rss, weighted_rss
        Residual sum of squares, and the weighted one minimised by a weighted fit (equal when
        unweighted).
    r_squared
        Coefficient of determination (unweighted).
    n
        Number of points used.
    aic, aicc, bic
        Information criteria; the residual variance counts as a parameter. ``aicc`` is infinite
        when there are too few points (n <= parameters + 2).
    bootstrap_samples
        Parameter values of each bootstrap refit (rows), or None.
    warnings
        Plain-language warnings about the fit.
    weighting, sigma
        The weighting used (``"none"``, ``"1/y"``, ``"1/y2"`` or ``"custom"``) and the relative
        standard deviation of each point (None when unweighted).
    """

    model: Model
    data: dict
    params: dict[str, float]
    stderr: dict[str, float]
    ci: dict[str, tuple[float, float]]
    ci_method: str
    confidence: float
    rss: float
    r_squared: float
    n: int
    aic: float
    aicc: float
    bic: float
    bootstrap_samples: np.ndarray | None = None
    warnings: list[str] = field(default_factory=list)
    weighting: str = "none"
    sigma: np.ndarray | None = None  # relative SD of each point used for weighting
    weighted_rss: float = float("nan")  # sum of ((y - fit) / sigma)^2; equals rss when unweighted

    # -- convenience ----------------------------------------------------------
    @property
    def k(self) -> int:
        """Number of fitted parameters."""
        return len(self.params)

    @property
    def response(self) -> str:
        """Name of the response column: ``"rate"`` or ``"response"``."""
        return _response_column(self.model)

    @property
    def fitted(self) -> np.ndarray:
        """The fitted curve at each data point."""
        return self.model.evaluate(self.data, list(self.params.values()))

    @property
    def residuals(self) -> np.ndarray:
        """Observed minus fitted response at each data point (unweighted)."""
        return self.data[self.response] - self.fitted

    def predict(self, **variables) -> np.ndarray:
        """Predict the response, e.g. ``result.predict(substrate=[1, 2, 3])``."""
        return self.model.evaluate(variables, list(self.params.values()))

    def to_frame(self) -> pd.DataFrame:
        """Parameter table with estimates, standard errors and confidence intervals."""
        pct = percent(self.confidence)
        rows = []
        for p, value in self.params.items():
            low, high = self.ci[p]
            se = self.stderr[p]
            rows.append({
                "parameter": p,
                "estimate": value,
                "std_error": se,
                "rel_error_%": abs(se / value) * 100 if value else np.nan,
                f"ci{pct}_low": low,
                f"ci{pct}_high": high,
            })
        return pd.DataFrame(rows)

    def summary(self) -> str:
        """Human-readable text summary."""
        pct = percent(self.confidence)
        lines = [
            f"Model: {self.model.name}  ({self.model.description})",
            f"n = {self.n} points, {self.k} parameters, R^2 = {self.r_squared:.4f}, "
            f"AICc = {self.aicc:.2f}"
            + (f", weighted RSS = {self.weighted_rss:.4g}" if self.sigma is not None else ""),
            f"Weighting: {WEIGHTING_LABELS[self.weighting]}",
            f"{pct}% confidence intervals: {self.ci_method}",
            "",
            f"{'parameter':<12}{'estimate':>14}{'std error':>16}{'CI low':>14}{'CI high':>14}",
        ]
        for p, v in self.params.items():
            lo, hi = self.ci[p]
            se = self.stderr[p]
            se_text = f"{se:>16.4g}" if np.isfinite(se) else f"{'not determined':>16}"
            lines.append(f"{p:<12}{v:>14.5g}{se_text}{lo:>14.5g}{hi:>14.5g}")
        if self.warnings:
            lines += ["", "Warnings:"] + [f"  - {w}" for w in self.warnings]
        return "\n".join(lines)

    def __str__(self) -> str:  # pragma: no cover - trivial
        return self.summary()


# ---------------------------------------------------------------------------
# Information criteria
# ---------------------------------------------------------------------------

def information_criteria(rss: float, n: int, k: int, sigma=None) -> tuple[float, float, float]:
    """AIC, AICc and BIC for a least-squares fit with ``k`` parameters.

    The error variance counts as one extra estimated parameter (K = k + 1).
    For a weighted fit, ``rss`` is the weighted sum of squares and ``sigma``
    the relative standard deviation of each point; the term 2*sum(ln sigma)
    keeps the criteria comparable between models whose weights differ.
    """
    K = k + 1
    rss = max(rss, np.finfo(float).tiny)
    log_sigma = 2.0 * float(np.sum(np.log(sigma))) if sigma is not None else 0.0
    aic = n * math.log(rss / n) + 2 * K + log_sigma
    aicc = aic + (2 * K * (K + 1)) / (n - K - 1) if n - K - 1 > 0 else math.inf
    bic = n * math.log(rss / n) + K * math.log(n) + log_sigma
    return aic, aicc, bic


# ---------------------------------------------------------------------------
# Weighting
# ---------------------------------------------------------------------------

#: Weighting schemes: name -> exponent of the fitted value in the point's SD.
#: "1/y": variance proportional to the rate (SD ~ sqrt(y), e.g. counting noise);
#: "1/y2": SD proportional to the rate (constant coefficient of variation).
WEIGHTINGS = {"none": 0.0, "1/y": 0.5, "1/y2": 1.0}
WEIGHTING_LABELS = {
    "none": "none (ordinary least squares)",
    "1/y": "1/Y (variance proportional to Y; IRLS, weights 1/Ŷ from the fitted curve)",
    "1/y2": "1/Y² (relative: SD proportional to Y; IRLS, weights 1/Ŷ² from the fitted curve)",
    "custom": "user-supplied sigma",
}


def _weight_sigma(fitted: np.ndarray, scheme: str) -> np.ndarray:
    """Relative SD of each point from the *fitted* curve (not the noisy data)."""
    power = WEIGHTINGS[scheme]
    magnitude = np.abs(fitted)
    floor = 1e-3 * float(np.max(magnitude)) if np.max(magnitude) > 0 else 1.0
    return np.maximum(magnitude, floor) ** power


def _weighted_fit(model: Model, data: dict, start, scheme: str):
    """Iteratively reweighted least squares: weights follow the fitted curve.

    Using the curve rather than the measured values avoids the bias that
    noisy (or zero/negative) measurements would cause, as in GraphPad Prism.
    """
    popt, _ = _curve_fit(model, data, start)
    sigma = None
    for _ in range(50):
        sigma = _weight_sigma(model.evaluate(data, popt), scheme)
        new, _ = _curve_fit(model, data, popt, sigma)
        change = np.max(np.abs(new - popt) / np.maximum(np.abs(popt), 1e-12))
        popt = new
        if change < 1e-9:
            break
    return popt, _weight_sigma(model.evaluate(data, popt), scheme)


# ---------------------------------------------------------------------------
# Fitting
# ---------------------------------------------------------------------------

def _orient(model: Model, popt) -> np.ndarray:
    """The 4PL curve with bottom <= top.

    y(x; bottom, top, IC50, h) is the same curve as y(x; top, bottom, IC50, -h), so a fit can end
    with the plateaus swapped. kinetiq always reports bottom as the lower plateau: a positive
    hill_slope is then a falling curve (inhibition) and a negative one a rising curve (activation).
    """
    names = list(model.params)
    if not {"bottom", "top", "hill_slope"} <= set(names):
        return popt
    b, t, h = names.index("bottom"), names.index("top"), names.index("hill_slope")
    popt = np.array(popt, float)
    if popt[b] > popt[t]:
        popt[b], popt[t], popt[h] = popt[t], popt[b], -popt[h]
    return popt


def _curve_fit(model: Model, data: dict, p0, sigma=None, maxfev: int = 20000):
    y = data[_response_column(model)]
    xdata = [data[v] for v in model.variables]

    def f(_, *params):
        return model.func(*xdata, *params)

    # Keep the starting point strictly inside the bounds.
    lower, upper = np.array(model.lower, float), np.array(model.upper, float)
    lo_in, hi_in = lower.copy(), upper.copy()
    fin_lo, fin_hi = np.isfinite(lower), np.isfinite(upper)
    lo_in[fin_lo] += 1e-9 * (np.abs(lower[fin_lo]) + 1)
    hi_in[fin_hi] -= 1e-9 * (np.abs(upper[fin_hi]) + 1)
    p0 = np.clip(np.asarray(p0, float), lo_in, hi_in)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", optimize.OptimizeWarning)
        popt, pcov = optimize.curve_fit(
            f, np.zeros_like(y), y, p0=p0, sigma=sigma, absolute_sigma=False,
            bounds=(lower, upper), method="trf", maxfev=maxfev,
        )
    return popt, pcov


#: Most function evaluations allowed for one bootstrap refit.
BOOTSTRAP_MAXFEV = 400

#: Ratio of smallest to largest singular value of the scaled Jacobian below
#: which the fit is treated as having unidentifiable parameters. Well-posed
#: fits in the test and validation data sets have ratios of 1e-3 to 0.2;
#: fits where a constant has run off towards infinity have ratios near 1e-8.
IDENTIFIABILITY_THRESHOLD = 1e-6

#: A standard error more than this many times the parameter (in the rescaled units of the fit)
#: means the data do not determine it.
MAX_RELATIVE_SE = 1e4

#: Smallest size used to scale a parameter in the identifiability check (rescaled units).
SCALE_FLOOR = 1e-3


def _covariance(model: Model, data: dict, popt, rss: float, sigma=None):
    """Parameter covariance matrix and a mask of unidentifiable parameters.

    SciPy's ``curve_fit`` inverts J^T J with a truncated pseudo-inverse. When a
    parameter has (almost) no effect on the curve -- e.g. a substrate-inhibition
    constant that has run off towards infinity because the data show no
    inhibition -- the truncation silently sets its variance to ~0, reporting a
    meaningless, perfectly precise estimate, and also understates the other
    parameters' errors. Here the Jacobian is computed by central differences,
    scaled by the parameter values (so the check does not depend on units),
    and inverted without truncation. Parameters lying in a near-null direction
    are flagged as not determinable and get a NaN standard error.
    """
    popt = np.asarray(popt, float)
    y = data[_response_column(model)]
    n, k = len(y), len(popt)
    J = np.empty((n, k))
    for j in range(k):
        step = 1e-6 * max(abs(popt[j]), 1e-12)
        up, down = popt.copy(), popt.copy()
        up[j] += step
        down[j] -= step
        J[:, j] = (model.evaluate(data, up) - model.evaluate(data, down)) / (2 * step)
    if sigma is not None:
        J = J / np.asarray(sigma, float)[:, None]
    # Scale each column by the parameter's size, so the check does not depend on units. The data are
    # already rescaled to numbers of order 1, so a floor keeps a parameter that is legitimately ~0
    # (e.g. a plateau at exactly 0) from having its column, and so its information, scaled away.
    scale = np.maximum(np.abs(popt), SCALE_FLOOR)
    _, sv, vt = np.linalg.svd(J * scale, full_matrices=False)

    unidentifiable = np.zeros(k, dtype=bool)
    if sv[0] == 0:
        unidentifiable[:] = True
    else:
        for i in np.flatnonzero(sv / sv[0] < IDENTIFIABILITY_THRESHOLD):
            # parameters that make up this "flat" direction
            unidentifiable |= np.abs(vt[i]) > 0.1

    residual_variance = rss / max(n - k, 1)
    # A zero singular value gives infinite (and inf * 0 = NaN) variances; those
    # parameters are flagged as unidentifiable, so silence NumPy's warnings.
    with np.errstate(divide="ignore", invalid="ignore"):
        inv_sq = np.where(sv > 0, 1.0 / sv**2, np.inf)
        cov = (vt.T * inv_sq) @ vt * residual_variance * np.outer(scale, scale)
        # A direction just above the threshold can still give standard errors of 1e14 times the
        # estimate: as useless as none, so those parameters are flagged too.
        unidentifiable |= ~(np.sqrt(np.abs(np.diag(cov))) / scale <= MAX_RELATIVE_SE)
    return cov, unidentifiable


def _heteroscedasticity(fitted, residuals, sigma) -> tuple[float, float] | None:
    """Spearman correlation between |(weighted) residual| and the fitted value.

    A significant positive correlation means the scatter grows with the
    response, violating the equal-variance assumption of the fit.
    """
    if len(fitted) < 8:
        return None
    standardised = residuals / sigma if sigma is not None else residuals
    if np.ptp(fitted) == 0 or np.ptp(np.abs(standardised)) == 0:
        return None
    rho, p = stats.spearmanr(np.abs(standardised), fitted)
    return float(rho), float(p)


def _fmt_p(p):
    """Format a p-value for a sentence: never print 'p = 0.000'."""
    return "p < 0.001" if p < 0.001 else f"p = {p:.3f}"


def _blank_note(count: int, weighting: str) -> list[str]:
    """Warning for blank points ([S] = 0) left out of a weighted fit."""
    if not count:
        return []
    points = "point with [S] = 0 was" if count == 1 else "points with [S] = 0 were"
    shown = {"1/y": "1/Y", "1/y2": "1/Y²"}.get(weighting, weighting)
    return [
        f"{count} {points} left out of the {shown}-weighted fit: the "
        "predicted rate there is zero, so relative weighting would give them almost infinite "
        "weight, and they carry no information about the parameters. Use weights='none' to "
        "keep them, or subtract blanks before fitting."
    ]


def _diagnostics(model: Model, data: dict, params: dict, stderr: dict,
                 fitted=None, sigma=None, weighting: str = "none", at_bound=None,
                 units: dict | None = None) -> list[str]:
    """Plain-language warnings about fits that should not be trusted blindly."""
    msgs = []

    def unit(column: str) -> str:
        """' nM' for a column with a known unit, else ''."""
        text = pretty_unit(str((units or {}).get(column) or "")).strip()
        return f" {text}" if text else ""

    n, k = len(data[_response_column(model)]), len(params)
    observed = data[_response_column(model)]
    shown = {"1/y": "1/Y", "1/y2": "1/Y²"}.get(weighting, weighting)
    if fitted is not None:
        # Residuals at rounding level (an exact curve) have no scatter to judge.
        exact = np.max(np.abs(observed - fitted)) <= 1e-9 * max(float(np.max(np.abs(observed))), 1e-300)
        het = None if exact else _heteroscedasticity(fitted, observed - fitted, sigma)
        if het and het[0] > 0 and het[1] < 0.05:
            rho, pval = het
            if weighting == "none":
                msgs.append(
                    f"The scatter of the data grows with the response (Spearman rho = {rho:.2f}, "
                    f"{_fmt_p(pval)}), so the points do not all have the same uncertainty. Consider "
                    f"weighted fitting (the Weighting setting in the app, --weights on the command line): "
                    f"1/Y² if the error is a constant percentage, or 1/Y if it grows more slowly."
                )
            else:
                advice = ("try 1/Y² weighting" if weighting == "1/y" else
                          "check for outliers, or whether another model describes the data better")
                how = "the supplied sigma values" if weighting == "custom" else f"{shown} weighting"
                msgs.append(
                    f"Even with {how} the scatter still grows with the response "
                    f"(Spearman rho = {rho:.2f}, {_fmt_p(pval)}); {advice}."
                )
        # A plateau at or near zero (within the floor the weights use) gives the points there huge weights.
        plateau_at_zero = model.kind == "dose-response" and \
            min(params["bottom"], params["top"]) <= 1e-3 * float(np.max(np.abs(fitted)))
        if weighting in ("1/y", "1/y2") and np.max(fitted) < 0:
            msgs.append(
                f"The fitted curve is negative everywhere ({np.min(fitted):.3g} to {np.max(fitted):.3g}). "
                f"{shown} weighting assumes positive measurements whose scatter grows with their size; "
                "enter the responses as positive numbers (e.g. % activity), or use no weighting.")
        elif weighting in ("1/y", "1/y2") and plateau_at_zero:
            low_name = "bottom" if params["bottom"] <= params["top"] else "top"  # always bottom after _orient
            low = true_minus(f"{params[low_name]:.3g}")
            msgs.append(
                "A plateau of the curve is at or below zero, or very close to it "
                f"({param_label(low_name, text=True)} = {low}{unit(_response_column(model))}), so "
                f"{shown} weighting gives the points near zero almost unlimited weight and distorts "
                "the fit. Relative weighting needs a response that stays positive: use no weighting "
                "here, or check whether background subtraction pushed values below zero."
            )
        # Not reachable with the built-in models (their curves cannot cross zero), but a custom Model can.
        elif weighting in ("1/y", "1/y2") and np.min(fitted) < 0 < np.max(fitted):
            msgs.append(
                f"The fitted curve crosses zero (it goes down to {np.min(fitted):.3g}), so {shown} "
                "weighting gives the points near zero almost unlimited weight and distorts the fit. "
                "Relative weighting needs a response that stays positive: use no weighting here, or "
                "check whether background subtraction pushed values below zero."
            )
    if n < k + 3:
        msgs.append(f"Only {n} data points for {k} parameters; estimates will be very uncertain.")
    design = np.column_stack([data[v] for v in model.variables])
    if "substrate" in model.variables:
        design = design[data["substrate"] > 0]  # the rate at [S] = 0 is 0 whatever the parameters
    levels = len({tuple(row) for row in design})
    if levels < k:
        what = (f"different {model.variables[0]} concentrations" if len(model.variables) == 1
                else "different combinations of " + " and ".join(model.variables) + " concentrations")
        msgs.append(f"Only {levels} {what} for {k} parameters: replicates do not help here, the curve "
                    "cannot be pinned down. Measure at more concentrations.")
    for p, v in params.items():
        se = stderr[p]
        name = param_label(p, text=True)  # "Hill slope", "K0.5": the names the app and report show
        if not np.isfinite(se):
            msgs.append(
                f"{name} cannot be determined from these data: changing it hardly changes the fitted "
                f"curve, so no standard error is reported. "
                f"The model has more parameters than the data can support; prefer a simpler model."
            )
        i = list(params).index(p)
        # Relative error only makes sense for strictly positive parameters
        # (not for e.g. the 'bottom' plateau, which can legitimately be ~0).
        if np.isfinite(se) and model.lower[i] >= 0 and v != 0 and abs(se / v) > 0.5:
            msgs.append(f"{name} is poorly determined (standard error is {abs(se / v):.0%} of the estimate).")
        # A constant far beyond the tested concentrations means "no detectable effect".
        column = model.units_like.get(p)
        if column in ("substrate", "inhibitor", "dose") and column in data and p not in ("Km", "K_half", "IC50"):
            top = float(np.max(data[column]))
            if top > 0 and v > 100 * top:
                msgs.append(
                    f"{name} ({v:.3g}{unit(column)}) is far above the highest tested {column} concentration "
                    f"({top:.3g}{unit(column)}): "
                    f"the effect it describes is not detectable in these data, so a simpler model is "
                    f"probably more appropriate."
                )
        # Audit #5: a constant that is determined, but lies beyond the tested range.
        if column in ("substrate", "inhibitor") and column in data and np.isfinite(se) and p not in ("Km", "K_half"):
            top = float(np.max(data[column]))
            if 2 * top < v <= 100 * top:
                msgs.append(
                    f"Note: {name} ({v:.3g}{unit(column)}) is {v / top:.1f} times the highest tested {column} "
                    f"concentration ({top:.3g}{unit(column)}). It is still determined by the data, but its upper "
                    f"limit is uncertain; measuring at higher concentrations would narrow it."
                )
        if at_bound is None:
            hits = [(label, bound) for bound, label in ((model.lower[i], "lower"), (model.upper[i], "upper"))
                    if np.isfinite(bound) and abs(v - bound) <= 1e-6 * max(1.0, abs(bound))]
        else:
            hits = [(label, bound) for name, label, bound in at_bound if name == p]
        for label, bound in hits:
            msgs.append(f"{name} hit its {label} bound ({bound:g}); the model may not suit the data.")
    # Classic experimental-design check: substrate range should bracket Km.
    for p in ("Km", "K_half"):
        name = param_label(p, text=True)
        if p in params and "substrate" in data:
            s_max = float(np.max(data["substrate"]))
            if params[p] > s_max:
                msgs.append(
                    f"{name} ({params[p]:.3g}{unit('substrate')}) is above the highest substrate concentration "
                    f"({s_max:.3g}{unit('substrate')}); Vmax and {name} are extrapolated. Consider measuring at "
                    f"higher substrate concentrations (ideally up to 5-10 x {name})."
                )
    if "IC50" in params and "dose" in data:
        doses = data["dose"][data["dose"] > 0]
        if doses.size and not (doses.min() <= params["IC50"] <= doses.max()):
            below = params["IC50"] < doses.min()
            edge = float(doses.min() if below else doses.max())
            msgs.append(
                f"IC50 ({params['IC50']:.3g}{unit('dose')}) is {'below the lowest' if below else 'above the highest'} "
                f"tested concentration ({edge:.3g}{unit('dose')}), so it is extrapolated and one plateau of the "
                f"curve is not measured. Measure at {'lower' if below else 'higher'} concentrations so that the "
                "curve reaches both plateaus.")
    return msgs


CI_METHODS = ("asymptotic", "profile", "bootstrap")


def _column_scales(data: dict, model: Model) -> dict[str, float]:
    """A power of ten near the typical size of each concentration and response column.

    The data are divided by these before fitting, so the optimiser always works
    with numbers of order 1, whatever the units: concentrations in mol/L
    (1e-9 M) or rates in M/s would otherwise meet absolute tolerances and
    step sizes meant for order-1 values, and stop short of the best fit.
    The model equations are unchanged by such a rescaling (each constant
    scales with its column), so the results are converted back exactly.
    """
    scales = {}
    for column in (*model.variables, _response_column(model)):
        values = np.abs(np.asarray(data[column], float))
        values = values[np.isfinite(values) & (values > 0)]
        scales[column] = 10.0 ** round(math.log10(float(np.median(values)))) if values.size else 1.0
    return scales


def fit(
    data,
    model: str | Model = "michaelis_menten",
    *,
    weights: str = "none",
    ci: str | None = None,
    bootstrap: int = 0,
    confidence: float = 0.95,
    seed: int | None = None,
    sigma=None,
    p0=None,
) -> FitResult:
    """Fit a kinetic or dose-response model to data.

    Parameters
    ----------
    data
        A :class:`pandas.DataFrame` or dict with the columns the model needs:
        ``substrate`` and ``rate`` (plus ``inhibitor`` for inhibition models),
        or ``dose`` and ``response`` for dose-response models.
        Replicates are simply additional rows.
    model
        Model name (see ``kinetiq.MODELS``) or a :class:`~kinetiq.models.Model`.
    weights
        ``"none"`` (default, ordinary least squares), ``"1/y"`` (variance
        proportional to the response) or ``"1/y2"`` (standard deviation
        proportional to the response, i.e. a constant percentage error).
        Weights are computed from the fitted curve, iteratively.
    ci
        How confidence intervals are computed:

        * ``"asymptotic"`` -- from the standard errors and the t distribution (fast);
        * ``"profile"`` -- profile likelihood: may be asymmetric, keeps close to
          nominal coverage with few data points (recommended for publication);
        * ``"bootstrap"`` -- residual bootstrap, expanded-percentile intervals.

        Default: ``"bootstrap"`` if ``bootstrap > 0``, otherwise ``"asymptotic"``.
    bootstrap
        Number of bootstrap resamples (default 1000 when ``ci="bootstrap"``).
    confidence
        Confidence level for the intervals (default 0.95).
    seed
        Random seed, making bootstrap results exactly reproducible.
    sigma
        Optional standard deviation of each point, used as *relative* weights
        (alternative to ``weights``): only the ratios between points matter, and
        the overall scatter is estimated from the residuals, as in SciPy's
        ``curve_fit(absolute_sigma=False)``.
    p0
        Optional starting values; otherwise these are guessed from the data.

    Returns
    -------
    FitResult
    """
    model = get_model(model) if isinstance(model, str) else model
    if weights not in WEIGHTINGS:
        raise ValueError(f"Unknown weighting '{weights}'. Choose from: {', '.join(WEIGHTINGS)}")
    if sigma is not None and weights != "none":
        raise ValueError("Give either 'sigma' or 'weights', not both.")
    check_settings(confidence, ci, bootstrap)
    bootstrap = int(bootstrap or 0)
    if ci is None:
        ci = "bootstrap" if bootstrap and bootstrap > 0 else "asymptotic"
    if ci == "bootstrap" and not bootstrap:
        bootstrap = 1000

    units = dict(getattr(data, "attrs", {}).get("units") or {})  # from read_data, for the warnings
    raw = as_data_dict(data)
    _check_columns(raw, model)
    if sigma is not None:
        sigma = _check_sigma(sigma, len(raw[_response_column(model)]))[_rows_kept(raw, model)]
    data = _clean(raw, model)
    if len(data[_response_column(model)]) == 0:
        needed = ", ".join((*model.variables, _response_column(model)))
        raise ValueError(
            f"No row has numbers in all the columns '{model.name}' needs ({needed}). Cells must hold plain "
            "numbers (e.g. 0.5, not '0.5 uM'); put units in the column names instead.")
    _check_values(data, model)
    dropped_blanks = 0
    if weights != "none" and "substrate" in model.variables:
        # A point at [S] = 0 has a predicted rate of exactly zero, so relative
        # weighting (1/Y, 1/Y^2) would give it almost infinite weight while it
        # says nothing about the parameters. Leave such blanks out.
        blank = data["substrate"] == 0
        dropped_blanks = int(blank.sum())
        if dropped_blanks:
            data = {c: a[~blank] for c, a in data.items()}
    response = _response_column(model)
    n, k = len(data[response]), len(model.params)
    if n <= k:
        raise ValueError(f"Need more than {k} data points to fit '{model.name}' (got {n}).")

    # Fit on rescaled numbers (see _column_scales); everything is converted back below.
    original = data
    scales = _column_scales(data, model)
    s_y = scales[response]
    pscale = np.array([scales.get(model.units_like.get(p), 1.0) for p in model.params])
    data = {c: (a / scales[c] if c in scales else a) for c, a in original.items()}
    y = data[response]
    if sigma is not None:
        sigma = np.asarray(sigma, float) / s_y

    start = model.guess(data) if p0 is None else list(np.asarray(p0, float) / pscale)
    weighting = "custom" if sigma is not None else weights
    try:
        if weights != "none":
            popt, sigma = _weighted_fit(model, data, start, weights)
        else:
            sigma = None if sigma is None else np.asarray(sigma, float)
            popt, _ = _curve_fit(model, data, start, sigma)
    except RuntimeError as exc:
        raise RuntimeError(f"The fit of '{model.name}' did not converge: {exc}") from exc

    popt = _orient(model, popt)
    fitted = model.evaluate(data, popt)
    rss = float(np.sum((y - fitted) ** 2))
    weighted_rss = rss if sigma is None else float(np.sum(((y - fitted) / sigma) ** 2))

    cov, unidentifiable = _covariance(model, data, popt, weighted_rss, sigma)
    variances = np.diag(cov)
    stderr_arr = np.sqrt(np.clip(variances, 0, None))
    stderr_arr[~np.isfinite(variances) | unidentifiable] = np.nan
    params = dict(zip(model.params, map(float, popt), strict=True))
    # Parameters stuck at a limit, judged in the rescaled units the optimiser used, so
    # that tiny values in mol/L or M/s are not mistaken for "at zero".
    at_bound = [(name, label, 0.0 if abs(bound) < 1e-9 else float(bound))
                for name, value, lo, hi in zip(model.params, popt, model.lower, model.upper, strict=True)
                for bound, label in ((lo, "lower"), (hi, "upper"))
                if np.isfinite(bound) and abs(value - bound) <= 1e-6 * max(1.0, abs(bound))]

    # Confidence intervals
    samples = None
    extra_notes: list[str] = []
    if ci == "bootstrap":
        samples = _bootstrap(model, data, popt, fitted, n_boot=bootstrap, seed=seed, sigma=sigma)
        # Expanded percentile interval: use the quantiles of the bootstrap
        # distribution that correspond to the t distribution's critical value.
        # Plain percentile intervals are too narrow with few data points
        # (~90% coverage for a nominal 95% at n = 10 in simulations).
        tail = stats.norm.sf(stats.t.ppf(0.5 + confidence / 2, df=max(n - k, 1)))
        low, high = np.nanquantile(samples, [tail, 1 - tail], axis=0)
        # A constant the data cannot bound from above makes the refits stop at
        # arbitrary huge values, so its upper quantile is meaningless. As for
        # profile intervals: if more draws than the tail fraction lie beyond
        # 1000x the highest tested concentration, report the limit as infinite.
        for j, name in enumerate(model.params):
            column = model.units_like.get(name)
            if column in data:
                far = 1e3 * float(np.max(np.abs(data[column])))
                col = samples[:, j]
                if np.mean(col[np.isfinite(col)] > far) > tail:
                    high[j] = np.inf
        ci_values = {p: (float(lo), float(hi)) for p, lo, hi in zip(model.params, low, high, strict=True)}
        # A parameter without a standard error whose bootstrap interval is still finite on both sides:
        # the refits started from the best fit and stayed near it on a flat ridge, so their spread says
        # nothing about it. Report no interval rather than a falsely narrow one. (A constant that ran
        # off to a huge value is restarted from a guess, explores, and gets an open-ended interval.)
        undetermined = [p for p, se in zip(model.params, stderr_arr, strict=True)
                        if not np.isfinite(se) and np.all(np.isfinite(ci_values[p]))]
        if undetermined:
            for p in undetermined:
                ci_values[p] = (np.nan, np.nan)
            shown = [param_label(p, text=True) for p in undetermined]
            names = shown[0] if len(shown) == 1 else ", ".join(shown[:-1]) + " and " + shown[-1]
            extra_notes.append(
                f"{names} cannot be determined from these data, so the bootstrap refits (which start from "
                f"the best fit) cannot show {'their' if len(undetermined) > 1 else 'its'} real uncertainty; "
                f"no bootstrap interval is reported for {'them' if len(undetermined) > 1 else 'it'}. Profile "
                "intervals (--ci profile on the command line, ci='profile' in Python) show how far the data "
                f"limit {'them' if len(undetermined) > 1 else 'it'}.")
        n_ok = int(np.all(np.isfinite(samples), axis=1).sum())
        ci_method = f"bootstrap, expanded percentile ({n_ok}/{bootstrap} successful resamples)"
        if n - k < 3:
            extra_notes.append(
                f"With {n} points for {k} parameters there are too few degrees of freedom for bootstrap "
                "intervals: they reduce to the most extreme resamples. Profile intervals are more reliable here.")
        if n_ok < 0.9 * bootstrap:
            extra_notes.append(
                f"Only {n_ok} of {bootstrap} bootstrap refits succeeded, so the bootstrap intervals may be "
                "unreliable. Profile intervals are an alternative.")
    elif ci == "profile":
        ci_values = _profile_ci(model, data, popt, sigma, weighted_rss, stderr_arr, confidence)
        ci_method = "profile likelihood (F distribution)"
    else:
        t = stats.t.ppf(0.5 + confidence / 2, df=max(n - k, 1))
        ci_values = {p: (params[p] - t * se, params[p] + t * se)
                     for p, se in zip(model.params, stderr_arr, strict=True)}
        ci_method = "asymptotic (t distribution)"
        for i, p in enumerate(model.params):
            if model.lower[i] >= 0 and ci_values[p][0] < 0:
                extra_notes.append(
                    f"The asymptotic interval for {param_label(p, text=True)} goes below zero, which is "
                    "impossible for this parameter: a symmetric interval cannot describe its uncertainty "
                    "here. Use profile or bootstrap intervals instead (the Confidence intervals setting in the app, "
                    "--ci profile on the command line, or ci='profile' in Python)."
                )

    # Parameters kept strictly positive have a tiny technical lower bound
    # (1e-12); an interval that runs down to it really reaches zero.
    for i, p in enumerate(model.params):
        lo, hi = ci_values[p]
        if 0 < model.lower[i] < 1e-9 and 0 <= lo <= model.lower[i] * (1 + 1e-6):
            ci_values[p] = (0.0, hi)

    # Back to the user's units.
    data, y = original, original[response]
    popt = popt * pscale
    params = dict(zip(model.params, map(float, popt), strict=True))
    stderr = dict(zip(model.params, map(float, stderr_arr * pscale), strict=True))
    ci_values = {p: (float(ci_values[p][0] * f), float(ci_values[p][1] * f))
                 for p, f in zip(model.params, pscale, strict=True)}
    if samples is not None:
        samples = samples * pscale
    if sigma is not None:
        sigma = sigma * s_y ** (WEIGHTINGS[weights] if weights != "none" else 1.0)
    fitted = model.evaluate(data, popt)
    rss = float(np.sum((y - fitted) ** 2))
    weighted_rss = rss if sigma is None else float(np.sum(((y - fitted) / sigma) ** 2))
    tss = float(np.sum((y - y.mean()) ** 2))
    r2 = 1 - rss / tss if tss > 0 else float("nan")
    aic, aicc, bic = information_criteria(weighted_rss, n, k, sigma)

    return FitResult(
        model=model, data=data, params=params, stderr=stderr, ci=ci_values, ci_method=ci_method,
        confidence=confidence, rss=rss, r_squared=r2, n=n, aic=aic, aicc=aicc, bic=bic,
        bootstrap_samples=samples,
        warnings=_blank_note(dropped_blanks, weighting)
        + _diagnostics(model, data, params, stderr, fitted, sigma, weighting, at_bound, units) + extra_notes,
        weighting=weighting, sigma=sigma, weighted_rss=weighted_rss,
    )


def _bootstrap(model, data, popt, fitted, *, n_boot, seed, sigma):
    """Residual bootstrap: add resampled residuals to the fitted curve and refit.

    For weighted fits the *standardised* residuals (residual / sigma) are
    resampled and scaled back by each point's own sigma, so a large residual
    from a high-rate point is never pasted onto a low-rate point (which could
    create impossible negative rates).
    """
    rng = np.random.default_rng(seed)
    resp = _response_column(model)
    scale = np.ones_like(fitted) if sigma is None else np.asarray(sigma, float)
    residuals = (data[resp] - fitted) / scale
    n, k = len(residuals), len(popt)
    # Centre, and rescale for the degrees of freedom used by the fit.
    residuals = (residuals - residuals.mean()) * math.sqrt(n / max(n - k, 1))
    # Starting values. A constant that ran off to a huge value (e.g. Ksi = 1e8
    # with [S] <= 1) cannot move again from there: its finite-difference
    # derivative underflows to exactly zero, so every refit would stay frozen at
    # the best fit. In that case each refit is also started with that constant
    # reset to its data-driven guess, and the better of the two fits is kept.
    starts = [np.asarray(popt, float)]
    guess = np.asarray(model.guess(data), float)
    restart = starts[0].copy()
    for j, name in enumerate(model.params):
        column = model.units_like.get(name)
        if column in data and abs(restart[j]) > 1e3 * float(np.max(np.abs(data[column]))):
            restart[j] = guess[j]
    if not np.array_equal(restart, starts[0]):
        starts.append(restart)
    weight = 1.0 / scale
    out = np.full((n_boot, k), np.nan)
    for b in range(n_boot):
        resampled = dict(data)
        resampled[resp] = fitted + scale * rng.choice(residuals, size=n, replace=True)
        best, best_rss = None, np.inf
        for start in starts:
            try:
                # Refits start next to the answer and normally converge in well under
                # 100 evaluations; one that needs thousands has failed, and is skipped
                # (and counted) rather than allowed to stall the whole bootstrap.
                p, _ = _curve_fit(model, resampled, start, sigma, maxfev=BOOTSTRAP_MAXFEV)
            except (RuntimeError, ValueError):
                continue
            rss = float(np.sum(((model.evaluate(resampled, p) - resampled[resp]) * weight) ** 2))
            if rss < best_rss:
                best, best_rss = p, rss
        if best is not None:
            out[b] = _orient(model, best)  # a failed resample stays NaN and is ignored
    return out


def _profile_ci(model, data, popt, sigma, weighted_rss, stderr, confidence):
    """Profile-likelihood confidence intervals.

    For each parameter in turn, it is fixed at trial values while all other
    parameters are re-fitted; the interval contains every value whose best
    (weighted) sum of squares stays below

        RSS_min * (1 + F(confidence; 1, n - k) / (n - k)).

    The intervals can be asymmetric, follow the real shape of the problem
    (unlike asymptotic intervals), and may be open-ended (infinite) when the
    data cannot bound a parameter on one side.
    """
    y = data[_response_column(model)]
    n, k = len(y), len(popt)
    threshold = weighted_rss * (1 + stats.f.ppf(confidence, 1, max(n - k, 1)) / max(n - k, 1))
    lower, upper = np.array(model.lower, float), np.array(model.upper, float)
    weight = np.ones(n) if sigma is None else 1.0 / np.asarray(sigma, float)
    out = {}
    for j, name in enumerate(model.params):
        others = [i for i in range(k) if i != j]
        guess = [popt[others]]

        def profile_rss(value, j=j, others=others, guess=guess):
            if not others:
                q = popt.copy()
                q[j] = value
                return float(np.sum(((model.evaluate(data, q) - y) * weight) ** 2))

            def residual(x):
                q = popt.copy()
                q[others] = x
                q[j] = value
                return (model.evaluate(data, q) - y) * weight

            best = None
            # Try a warm start (previous trial) and the best-fit values; keep the better.
            for x0 in (guess[0], popt[others]):
                x0 = np.clip(x0, lower[others] + 1e-12, upper[others] - 1e-12)
                sol = optimize.least_squares(residual, x0, bounds=(lower[others], upper[others]), method="trf")
                if best is None or sol.cost < best.cost:
                    best = sol
            guess[0] = best.x
            return float(2 * best.cost)

        # Beyond this distance from the estimate a bound is reported as
        # unbounded: the optimiser is unreliable there and such values are
        # physically meaningless anyway.
        column = model.units_like.get(name)
        reference = max(abs(popt[j]), float(np.max(np.abs(data[column]))) if column in data else 0.0, 1e-12)
        far = 1e3 * reference
        ends = []
        for direction in (-1, 1):
            guess[0] = popt[others]
            step = stderr[j] if np.isfinite(stderr[j]) and stderr[j] > 0 else 0.1 * max(abs(popt[j]), 1e-6)
            inside, end = popt[j], None
            limit = lower[j] if direction < 0 else upper[j]
            for _ in range(80):
                trial = inside + direction * step
                # Check the parameter's own limit first: a big step can jump past both
                # it and the "far" distance, and a bounded side must end at its limit.
                hit_limit = (direction < 0 and trial <= limit) or (direction > 0 and trial >= limit)
                if not hit_limit and abs(trial - popt[j]) > far:
                    break  # no crossing within a plausible range: unbounded
                if hit_limit:
                    trial = limit + (1e-12 * max(1.0, abs(limit)) if direction < 0 else -1e-12 * max(1.0, abs(limit)))
                    if direction * (trial - inside) <= 0:
                        end = limit  # the estimate is (within 1e-12 of) the bound itself
                        break
                if profile_rss(trial) > threshold:
                    # Bisection between the last value inside and the first outside.
                    a, b = inside, trial
                    tol = 1e-9 * max(1.0, abs(popt[j]))
                    for _ in range(100):
                        if abs(b - a) <= tol:
                            break
                        mid = 0.5 * (a + b)
                        if profile_rss(mid) > threshold:
                            b = mid
                        else:
                            a = mid
                    end = 0.5 * (a + b)
                    break
                if hit_limit:
                    end = limit
                    break
                inside, step = trial, step * 1.6
            ends.append(float(end) if end is not None else (-np.inf if direction < 0 else np.inf))
        out[name] = (ends[0], ends[1])
    return out


# ---------------------------------------------------------------------------
# Model comparison
# ---------------------------------------------------------------------------

#: Fewer resamples than this cannot give a usable percentile interval.
MIN_BOOTSTRAP = 50


def check_settings(confidence=0.95, ci=None, bootstrap=0) -> None:
    """Raise a clear ValueError for a confidence level, interval method or resample count that cannot work."""
    if not isinstance(confidence, (int, float)) or not 0 < confidence < 1:
        hint = f" (for example 0.95 for 95%, not {confidence:g})" if isinstance(confidence, (int, float)) \
            and 1 < confidence < 100 else " (for example 0.95 for 95%)"
        raise ValueError(f"The confidence level must be between 0 and 1{hint}.")
    if ci is not None and ci not in CI_METHODS:
        raise ValueError(f"Unknown confidence-interval method '{ci}'. Choose from: {', '.join(CI_METHODS)}")
    bootstrap = bootstrap or 0
    if isinstance(bootstrap, bool) or not isinstance(bootstrap, (int, float, np.integer, np.floating)) \
            or not float(bootstrap).is_integer():
        raise ValueError(f"The number of bootstrap resamples must be a whole number (got {bootstrap!r}).")
    if bootstrap < 0:
        raise ValueError("The number of bootstrap resamples cannot be negative.")
    if 0 < bootstrap < MIN_BOOTSTRAP:
        raise ValueError(f"{bootstrap} bootstrap resamples are too few for an interval; use at least "
                         f"{MIN_BOOTSTRAP} (1000 or more is recommended).")
    if bootstrap and ci in ("asymptotic", "profile"):
        raise ValueError(f"A number of bootstrap resamples was given, but the intervals are set to '{ci}'. "
                         "Choose bootstrap intervals, or leave out the number of resamples.")


def compare_models(data, models, **fit_kwargs) -> tuple[pd.DataFrame, dict[str, FitResult]]:
    """Fit several models to the same data and rank them by AICc.

    Parameters
    ----------
    data
        A DataFrame or dict, as for :func:`fit`.
    models
        Model names (or :class:`~kinetiq.models.Model` objects); a model named twice is fitted once.
    **fit_kwargs
        Passed to :func:`fit` for every model (``weights``, ``ci``, ``bootstrap``, ``confidence``,
        ``seed``, ``sigma``).

    Returns
    -------
    table : pandas.DataFrame
        One row per model, best (lowest AICc) first, with columns ``model``, ``n_params``, ``n``,
        ``R2``, ``RSS``, ``AICc``, ``BIC``, ``n_warnings``, ``delta_AICc`` and ``akaike_weight``
        (plus ``weighted_RSS`` for weighted fits, and ``error`` for models that could not be fitted).
        ``delta_AICc`` and ``akaike_weight`` are NaN when fewer than two models have a finite AICc.
    results : dict
        The :class:`FitResult` of each model that was fitted, by model name.

    Models that fail to fit are reported in the table with an error message instead of stopping
    the whole comparison.

    The Akaike weight of a model is its share of the evidence among the
    candidate models (the weights sum to 1); it ranks the models tested and
    does not prove a mechanism. All models are fitted to the same points:
    rows missing a value any of the models needs are left out of every fit.
    """
    check_settings(fit_kwargs.get("confidence", 0.95), fit_kwargs.get("ci"), fit_kwargs.get("bootstrap", 0))
    models = [get_model(name) if isinstance(name, str) else name for name in models]
    # The same model given twice (e.g. 'mm' and 'michaelis_menten') would be compared with itself.
    models = [m for i, m in enumerate(models) if m.name not in {x.name for x in models[:i]}]
    # Every model must be fitted to exactly the same points, or AICc values are not comparable:
    # keep only rows that have a value in every column any of the models uses.
    units = dict(getattr(data, "attrs", {}).get("units") or {})  # kept for the warnings of each fit
    data = as_data_dict(data)
    needed = {c for m in models for c in (*m.variables, _response_column(m)) if c in data}
    if needed:
        keep = np.all([np.isfinite(np.asarray(data[c], float)) for c in needed], axis=0)
        data = {c: np.asarray(a)[keep] for c, a in data.items()}
        if fit_kwargs.get("sigma") is not None:
            fit_kwargs = {**fit_kwargs, "sigma": _check_sigma(fit_kwargs["sigma"], keep.size)[keep]}
    results, rows = {}, []
    for model in models:
        frame = pd.DataFrame(data)
        frame.attrs["units"] = units
        try:
            res = fit(frame, model, **fit_kwargs)
        except (RuntimeError, ValueError) as exc:
            rows.append({"model": model.name, "error": str(exc)})
            continue
        results[model.name] = res
        rows.append({"model": model.name, "n_params": res.k, "n": res.n, "R2": res.r_squared,
                     "RSS": res.rss, "AICc": res.aicc, "BIC": res.bic,
                     "n_warnings": len(res.warnings)})
        if res.sigma is not None:
            # With weighting, the fit minimises the *weighted* RSS; that is the one to
            # compare between models (the unweighted RSS can even rise for a larger model).
            rows[-1]["weighted_RSS"] = res.weighted_rss
    table = pd.DataFrame(rows)
    if "AICc" in table and table["AICc"].notna().any():
        finite = np.isfinite(table["AICc"])
        if finite.sum() >= 2:
            # Only models with a finite AICc are compared; one with too few points for AICc
            # (n <= parameters + 2) gets no weight, rather than leaving the others to share it all.
            best = table.loc[finite, "AICc"].min()
            table["delta_AICc"] = (table["AICc"] - best).where(finite)
            rel = np.exp(-0.5 * table["delta_AICc"])
            table["akaike_weight"] = rel / rel.sum()
        else:
            table["delta_AICc"] = np.nan
            table["akaike_weight"] = np.nan
        table = table.sort_values("AICc", na_position="last").reset_index(drop=True)
    return table, results
