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

from .models import Model, get_model

__all__ = ["FitResult", "fit", "compare_models", "as_data_dict"]


# ---------------------------------------------------------------------------
# Data handling
# ---------------------------------------------------------------------------

def as_data_dict(data) -> dict[str, np.ndarray]:
    """Convert a DataFrame (or dict of lists) into a dict of float arrays."""
    if isinstance(data, pd.DataFrame):
        numeric = data.select_dtypes(include="number")
        return {c: numeric[c].to_numpy(dtype=float) for c in numeric.columns}
    return {k: np.asarray(v, dtype=float) for k, v in data.items()}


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


def _clean(data: dict, model: Model) -> dict:
    """Keep only the columns the model needs and drop rows with missing values."""
    cols = (*model.variables, _response_column(model))
    arrays = {c: np.asarray(data[c], float) for c in cols}
    keep = np.all([np.isfinite(a) for a in arrays.values()], axis=0)
    return {c: a[keep] for c, a in arrays.items()}


# ---------------------------------------------------------------------------
# Results container
# ---------------------------------------------------------------------------

@dataclass
class FitResult:
    """The outcome of fitting one model to one data set."""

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

    # -- convenience ----------------------------------------------------------
    @property
    def k(self) -> int:
        """Number of fitted parameters."""
        return len(self.params)

    @property
    def response(self) -> str:
        return _response_column(self.model)

    @property
    def fitted(self) -> np.ndarray:
        return self.model.evaluate(self.data, list(self.params.values()))

    @property
    def residuals(self) -> np.ndarray:
        return self.data[self.response] - self.fitted

    def predict(self, **variables) -> np.ndarray:
        """Predict the response, e.g. ``result.predict(substrate=[1, 2, 3])``."""
        return self.model.evaluate(variables, list(self.params.values()))

    def to_frame(self) -> pd.DataFrame:
        """Parameter table with estimates, standard errors and confidence intervals."""
        pct = round(self.confidence * 100)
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
        pct = round(self.confidence * 100)
        lines = [
            f"Model: {self.model.name}  ({self.model.description})",
            f"n = {self.n} points, {self.k} parameters, R^2 = {self.r_squared:.4f}, "
            f"AICc = {self.aicc:.2f}",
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

def information_criteria(rss: float, n: int, k: int) -> tuple[float, float, float]:
    """AIC, AICc and BIC for a least-squares fit with ``k`` parameters.

    The error variance counts as one extra estimated parameter (K = k + 1).
    """
    K = k + 1
    rss = max(rss, np.finfo(float).tiny)
    aic = n * math.log(rss / n) + 2 * K
    aicc = aic + (2 * K * (K + 1)) / (n - K - 1) if n - K - 1 > 0 else math.inf
    bic = n * math.log(rss / n) + K * math.log(n)
    return aic, aicc, bic


# ---------------------------------------------------------------------------
# Fitting
# ---------------------------------------------------------------------------

def _curve_fit(model: Model, data: dict, p0, sigma=None):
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
            bounds=(lower, upper), method="trf", maxfev=20000,
        )
    return popt, pcov


#: Ratio of smallest to largest singular value of the scaled Jacobian below
#: which the fit is treated as having unidentifiable parameters. Well-posed
#: fits in the test and validation data sets have ratios of 1e-3 to 0.2;
#: fits where a constant has run off towards infinity have ratios near 1e-8.
IDENTIFIABILITY_THRESHOLD = 1e-6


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
    scale = np.where(popt != 0, np.abs(popt), 1.0)
    _, sv, vt = np.linalg.svd(J * scale, full_matrices=False)

    unidentifiable = np.zeros(k, dtype=bool)
    if sv[0] == 0:
        unidentifiable[:] = True
    else:
        for i in np.flatnonzero(sv / sv[0] < IDENTIFIABILITY_THRESHOLD):
            # parameters that make up this "flat" direction
            unidentifiable |= np.abs(vt[i]) > 0.1

    residual_variance = rss / max(n - k, 1)
    with np.errstate(divide="ignore"):
        inv_sq = np.where(sv > 0, 1.0 / sv**2, np.inf)
    cov = (vt.T * inv_sq) @ vt * residual_variance * np.outer(scale, scale)
    return cov, unidentifiable


def _diagnostics(model: Model, data: dict, params: dict, stderr: dict) -> list[str]:
    """Plain-language warnings about fits that should not be trusted blindly."""
    msgs = []
    n, k = len(data[_response_column(model)]), len(params)
    if n < k + 3:
        msgs.append(f"Only {n} data points for {k} parameters; estimates will be very uncertain.")
    for p, v in params.items():
        se = stderr[p]
        if not np.isfinite(se):
            msgs.append(
                f"{p} cannot be determined from these data: changing it hardly changes the fitted "
                f"curve, so no standard error or asymptotic confidence interval is reported. "
                f"The model has more parameters than the data can support; prefer a simpler model."
            )
        i = list(params).index(p)
        # Relative error only makes sense for strictly positive parameters
        # (not for e.g. the 'bottom' plateau, which can legitimately be ~0).
        if np.isfinite(se) and model.lower[i] >= 0 and v != 0 and abs(se / v) > 0.5:
            msgs.append(f"{p} is poorly determined (standard error is {abs(se / v):.0%} of the estimate).")
        # A constant far beyond the tested concentrations means "no detectable effect".
        column = model.units_like.get(p)
        if column in ("substrate", "inhibitor", "dose") and column in data and p not in ("Km", "K_half", "IC50"):
            top = float(np.max(data[column]))
            if top > 0 and v > 100 * top:
                msgs.append(
                    f"{p} ({v:.3g}) is far above the highest tested {column} concentration ({top:.3g}): "
                    f"the effect it describes is not detectable in these data, so a simpler model is "
                    f"probably more appropriate."
                )
        for bound, label in ((model.lower[i], "lower"), (model.upper[i], "upper")):
            if np.isfinite(bound) and abs(v - bound) <= 1e-6 * max(1.0, abs(bound)):
                msgs.append(f"{p} hit its {label} bound ({bound:g}); the model may not suit the data.")
    # Classic experimental-design check: substrate range should bracket Km.
    for p in ("Km", "K_half"):
        if p in params and "substrate" in data:
            s_max = float(np.max(data["substrate"]))
            if params[p] > s_max:
                msgs.append(
                    f"{p} ({params[p]:.3g}) is above the highest substrate concentration "
                    f"({s_max:.3g}); Vmax and {p} are extrapolated. Consider measuring at "
                    f"higher substrate concentrations (ideally up to 5-10 x {p})."
                )
    if "IC50" in params and "dose" in data:
        doses = data["dose"][data["dose"] > 0]
        if doses.size and not (doses.min() <= params["IC50"] <= doses.max()):
            msgs.append("IC50 lies outside the tested concentration range; it is extrapolated.")
    return msgs


def fit(
    data,
    model: str | Model = "michaelis_menten",
    *,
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
    bootstrap
        Number of bootstrap resamples for confidence intervals. ``0`` (default)
        uses the faster asymptotic intervals; 1000 or more is recommended for
        publication.
    confidence
        Confidence level for the intervals (default 0.95).
    seed
        Random seed, making bootstrap results exactly reproducible.
    sigma
        Optional standard deviation of each point, for weighted fitting.
    p0
        Optional starting values; otherwise these are guessed from the data.

    Returns
    -------
    FitResult
    """
    model = get_model(model) if isinstance(model, str) else model
    raw = as_data_dict(data)
    _check_columns(raw, model)
    data = _clean(raw, model)
    y = data[_response_column(model)]
    n, k = len(y), len(model.params)
    if n <= k:
        raise ValueError(f"Need more than {k} data points to fit '{model.name}' (got {n}).")
    if sigma is not None:
        sigma = np.asarray(sigma, float)

    start = model.guess(data) if p0 is None else list(p0)
    try:
        popt, _ = _curve_fit(model, data, start, sigma)
    except RuntimeError as exc:
        raise RuntimeError(f"The fit of '{model.name}' did not converge: {exc}") from exc

    fitted = model.evaluate(data, popt)
    rss = float(np.sum((y - fitted) ** 2))

    if sigma is None:
        cov, unidentifiable = _covariance(model, data, popt, rss)
    else:
        weighted_rss = float(np.sum(((y - fitted) / sigma) ** 2))
        cov, unidentifiable = _covariance(model, data, popt, weighted_rss, sigma)
    variances = np.diag(cov)
    stderr_arr = np.sqrt(np.clip(variances, 0, None))
    stderr_arr[~np.isfinite(variances) | unidentifiable] = np.nan
    params = dict(zip(model.params, map(float, popt), strict=True))
    stderr = dict(zip(model.params, map(float, stderr_arr), strict=True))
    tss = float(np.sum((y - y.mean()) ** 2))
    r2 = 1 - rss / tss if tss > 0 else float("nan")
    aic, aicc, bic = information_criteria(rss, n, k)

    # Confidence intervals
    samples = None
    if bootstrap and bootstrap > 0:
        samples = _bootstrap(model, data, popt, fitted, n_boot=bootstrap, seed=seed, sigma=sigma)
        alpha = (1 - confidence) / 2
        low, high = np.nanquantile(samples, [alpha, 1 - alpha], axis=0)
        ci = {p: (float(lo), float(hi)) for p, lo, hi in zip(model.params, low, high, strict=True)}
        n_ok = int(np.all(np.isfinite(samples), axis=1).sum())
        ci_method = f"bootstrap percentile ({n_ok}/{bootstrap} successful resamples)"
    else:
        t = stats.t.ppf(0.5 + confidence / 2, df=max(n - k, 1))
        ci = {p: (params[p] - t * stderr[p], params[p] + t * stderr[p]) for p in model.params}
        ci_method = "asymptotic (t distribution)"

    return FitResult(
        model=model, data=data, params=params, stderr=stderr, ci=ci, ci_method=ci_method,
        confidence=confidence, rss=rss, r_squared=r2, n=n, aic=aic, aicc=aicc, bic=bic,
        bootstrap_samples=samples, warnings=_diagnostics(model, data, params, stderr),
    )


def _bootstrap(model, data, popt, fitted, *, n_boot, seed, sigma):
    """Residual bootstrap: add resampled residuals to the fitted curve and refit."""
    rng = np.random.default_rng(seed)
    resp = _response_column(model)
    residuals = data[resp] - fitted
    # Rescale residuals to correct for the degrees of freedom used by the fit.
    n, k = len(residuals), len(popt)
    residuals = residuals * math.sqrt(n / max(n - k, 1))
    out = np.full((n_boot, k), np.nan)
    for b in range(n_boot):
        resampled = dict(data)
        resampled[resp] = fitted + rng.choice(residuals, size=n, replace=True)
        try:
            out[b], _ = _curve_fit(model, resampled, popt, sigma)
        except (RuntimeError, ValueError):
            continue  # a failed resample is recorded as NaN and ignored
    return out


# ---------------------------------------------------------------------------
# Model comparison
# ---------------------------------------------------------------------------

def compare_models(data, models, **fit_kwargs) -> tuple[pd.DataFrame, dict[str, FitResult]]:
    """Fit several models to the same data and rank them by AICc.

    Returns a summary table (best model first) and a dict of the individual
    :class:`FitResult` objects. Models that fail to fit are reported in the
    table with an error message instead of stopping the whole comparison.

    The Akaike weight of a model can be read as the probability that it is the
    best of the candidate models for these data.
    """
    results, rows = {}, []
    for name in models:
        model = get_model(name) if isinstance(name, str) else name
        try:
            res = fit(data, model, **fit_kwargs)
        except (RuntimeError, ValueError) as exc:
            rows.append({"model": model.name, "error": str(exc)})
            continue
        results[model.name] = res
        rows.append({"model": model.name, "n_params": res.k, "n": res.n, "R2": res.r_squared,
                     "RSS": res.rss, "AICc": res.aicc, "BIC": res.bic,
                     "n_warnings": len(res.warnings)})
    table = pd.DataFrame(rows)
    if "AICc" in table and table["AICc"].notna().any():
        finite = np.isfinite(table["AICc"])
        best = table.loc[finite, "AICc"].min()
        table["delta_AICc"] = table["AICc"] - best
        rel = np.exp(-0.5 * table["delta_AICc"].where(finite))
        table["akaike_weight"] = rel / rel.sum()
        table = table.sort_values("AICc", na_position="last").reset_index(drop=True)
    return table, results
