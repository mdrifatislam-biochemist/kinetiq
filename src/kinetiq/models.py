"""Kinetic and dose-response model definitions.

Each model is described by a :class:`Model` object that bundles together:

* the rate equation itself (a plain Python function),
* the names of its parameters,
* which experimental variables it needs (substrate, inhibitor, or dose),
* sensible lower/upper bounds for each parameter, and
* a function that guesses starting values from the data.

Keeping all of this in one place means new models can be added by writing a
single function and one ``Model(...)`` entry in :data:`MODELS`.

Notation
--------
S     substrate concentration
I     inhibitor concentration
x     dose / concentration in a dose-response experiment
Vmax  maximal velocity
Km    Michaelis constant
Ki    inhibition constant for binding to free enzyme (competitive part)
Kiu   inhibition constant for binding to the enzyme-substrate complex
      (uncompetitive part)
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field

import numpy as np

INF = np.inf


# ---------------------------------------------------------------------------
# Rate equations
# ---------------------------------------------------------------------------

def michaelis_menten(S, Vmax, Km):
    """v = Vmax * S / (Km + S)"""
    S = np.asarray(S, dtype=float)
    return Vmax * S / (Km + S)


def hill(S, Vmax, K_half, n):
    """Hill equation for cooperative enzymes: v = Vmax * S^n / (K_half^n + S^n)"""
    S = np.asarray(S, dtype=float)
    # Written as Vmax / (1 + (K_half/S)^n): S^n alone overflows for large S or n.
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        ratio = np.where(S > 0, (K_half / np.where(S > 0, S, 1.0)) ** n, np.inf)
        return Vmax / (1.0 + ratio)


def substrate_inhibition(S, Vmax, Km, Ksi):
    """Uncompetitive substrate inhibition: v = Vmax * S / (Km + S * (1 + S / Ksi))"""
    S = np.asarray(S, dtype=float)
    return Vmax * S / (Km + S * (1.0 + S / Ksi))


def competitive(S, I, Vmax, Km, Ki):
    """Competitive inhibition: v = Vmax * S / (Km * (1 + I/Ki) + S)"""
    S, I = np.asarray(S, dtype=float), np.asarray(I, dtype=float)
    return Vmax * S / (Km * (1.0 + I / Ki) + S)


def uncompetitive(S, I, Vmax, Km, Kiu):
    """Uncompetitive inhibition: v = Vmax * S / (Km + S * (1 + I/Kiu))"""
    S, I = np.asarray(S, dtype=float), np.asarray(I, dtype=float)
    return Vmax * S / (Km + S * (1.0 + I / Kiu))


def noncompetitive(S, I, Vmax, Km, Ki):
    """Pure non-competitive inhibition (Ki = Kiu): v = Vmax * S / ((Km + S) * (1 + I/Ki))"""
    S, I = np.asarray(S, dtype=float), np.asarray(I, dtype=float)
    return Vmax * S / ((Km + S) * (1.0 + I / Ki))


def mixed(S, I, Vmax, Km, Ki, Kiu):
    """Mixed inhibition: v = Vmax * S / (Km * (1 + I/Ki) + S * (1 + I/Kiu))"""
    S, I = np.asarray(S, dtype=float), np.asarray(I, dtype=float)
    return Vmax * S / (Km * (1.0 + I / Ki) + S * (1.0 + I / Kiu))


def four_parameter_logistic(x, bottom, top, IC50, hill_slope):
    """Four-parameter logistic (4PL) dose-response curve.

    y = bottom + (top - bottom) / (1 + (x / IC50) ** hill_slope)

    A positive ``hill_slope`` gives a decreasing curve (inhibition, IC50);
    a negative one gives an increasing curve (activation, EC50).
    """
    x = np.asarray(x, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        ratio = np.where(x > 0, x / IC50, 0.0)
        return bottom + (top - bottom) / (1.0 + ratio**hill_slope)


# ---------------------------------------------------------------------------
# Initial-guess helpers
# ---------------------------------------------------------------------------
# Good starting values make non-linear fitting far more reliable. These use
# simple, robust features of the data (maximum rate, half-maximal point).

def _half_max_substrate(S, v):
    """Substrate concentration at which the rate is closest to half its maximum."""
    S, v = np.asarray(S, float), np.asarray(v, float)
    target = 0.5 * np.nanmax(v)
    return float(S[np.nanargmin(np.abs(v - target))]) or float(np.nanmedian(S[S > 0]))


def _guess_mm(data):
    S, v = data["substrate"], data["rate"]
    return [float(np.nanmax(v)) * 1.1, _half_max_substrate(S, v)]


def _guess_hill(data):
    return _guess_mm(data) + [1.0]


def _guess_substrate_inhibition(data):
    vmax, km = _guess_mm(data)
    # The observed peak underestimates Vmax when substrate inhibition is present.
    return [vmax * 1.5, km, float(np.nanmax(data["substrate"]))]


def _uninhibited(data):
    """Rows recorded without inhibitor (or all rows if there are none)."""
    I = np.asarray(data["inhibitor"], float)
    mask = I == 0
    if mask.sum() < 2:
        mask = np.ones_like(I, dtype=bool)
    return {"substrate": np.asarray(data["substrate"])[mask], "rate": np.asarray(data["rate"])[mask]}


def _guess_inhibitor_scale(data):
    I = np.asarray(data["inhibitor"], float)
    positive = I[I > 0]
    return float(np.median(positive)) if positive.size else 1.0


def _guess_one_ki(data):
    return _guess_mm(_uninhibited(data)) + [_guess_inhibitor_scale(data)]


def _guess_mixed(data):
    ki = _guess_inhibitor_scale(data)
    return _guess_mm(_uninhibited(data)) + [ki, ki]


def _guess_4pl(data):
    x, y = np.asarray(data["dose"], float), np.asarray(data["response"], float)
    order = np.argsort(x)
    x, y = x[order], y[order]
    low_dose, high_dose = float(np.mean(y[:2])), float(np.mean(y[-2:]))
    # Positive slope = response decreases with dose (inhibition).
    slope = 1.0 if low_dose >= high_dose else -1.0
    target = 0.5 * (low_dose + high_dose)
    positive = x > 0
    mid = float(x[positive][np.argmin(np.abs(y[positive] - target))]) if positive.any() else 1.0
    # With this parameterisation "bottom" is always the lower plateau and
    # "top" the upper plateau; the sign of the slope sets the direction.
    return [min(low_dose, high_dose), max(low_dose, high_dose), mid, slope]


# ---------------------------------------------------------------------------
# Model registry
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Model:
    """Everything kinetiq needs to know about one model."""

    name: str
    func: Callable
    params: tuple[str, ...]
    variables: tuple[str, ...]  # data columns passed to ``func`` before the parameters
    lower: tuple[float, ...]
    upper: tuple[float, ...]
    guess: Callable[[dict], list]
    description: str
    kind: str = "kinetics"  # "kinetics", "inhibition" or "dose-response"
    units_like: dict = field(default_factory=dict)  # parameter -> which data column it shares units with

    def __call__(self, *args):
        return self.func(*args)

    def evaluate(self, data: dict, params) -> np.ndarray:
        """Evaluate the model for the variables in ``data`` and the given parameter values."""
        return self.func(*[np.asarray(data[v], float) for v in self.variables], *params)


_POS = 1e-12  # strictly positive lower bound (avoids division by zero)

MODELS: dict[str, Model] = {
    m.name: m
    for m in [
        Model(
            "michaelis_menten", michaelis_menten, ("Vmax", "Km"), ("substrate",),
            (0, _POS), (INF, INF), _guess_mm,
            "Classic Michaelis-Menten kinetics: v = Vmax*S/(Km+S)",
            units_like={"Vmax": "rate", "Km": "substrate"},
        ),
        Model(
            "hill", hill, ("Vmax", "K_half", "n"), ("substrate",),
            (0, _POS, 0.1), (INF, INF, 10), _guess_hill,
            "Cooperative (sigmoidal) kinetics: v = Vmax*S^n/(K_half^n+S^n)",
            units_like={"Vmax": "rate", "K_half": "substrate"},
        ),
        Model(
            "substrate_inhibition", substrate_inhibition, ("Vmax", "Km", "Ksi"), ("substrate",),
            (0, _POS, _POS), (INF, INF, INF), _guess_substrate_inhibition,
            "Substrate inhibition: v = Vmax*S/(Km+S*(1+S/Ksi))",
            units_like={"Vmax": "rate", "Km": "substrate", "Ksi": "substrate"},
        ),
        Model(
            "competitive", competitive, ("Vmax", "Km", "Ki"), ("substrate", "inhibitor"),
            (0, _POS, _POS), (INF, INF, INF), _guess_one_ki,
            "Competitive inhibition: v = Vmax*S/(Km*(1+I/Ki)+S)", kind="inhibition",
            units_like={"Vmax": "rate", "Km": "substrate", "Ki": "inhibitor"},
        ),
        Model(
            "uncompetitive", uncompetitive, ("Vmax", "Km", "Kiu"), ("substrate", "inhibitor"),
            (0, _POS, _POS), (INF, INF, INF), _guess_one_ki,
            "Uncompetitive inhibition: v = Vmax*S/(Km+S*(1+I/Kiu))", kind="inhibition",
            units_like={"Vmax": "rate", "Km": "substrate", "Kiu": "inhibitor"},
        ),
        Model(
            "noncompetitive", noncompetitive, ("Vmax", "Km", "Ki"), ("substrate", "inhibitor"),
            (0, _POS, _POS), (INF, INF, INF), _guess_one_ki,
            "Pure non-competitive inhibition: v = Vmax*S/((Km+S)*(1+I/Ki))", kind="inhibition",
            units_like={"Vmax": "rate", "Km": "substrate", "Ki": "inhibitor"},
        ),
        Model(
            "mixed", mixed, ("Vmax", "Km", "Ki", "Kiu"), ("substrate", "inhibitor"),
            (0, _POS, _POS, _POS), (INF, INF, INF, INF), _guess_mixed,
            "Mixed inhibition: v = Vmax*S/(Km*(1+I/Ki)+S*(1+I/Kiu))", kind="inhibition",
            units_like={"Vmax": "rate", "Km": "substrate", "Ki": "inhibitor", "Kiu": "inhibitor"},
        ),
        Model(
            "dose_response", four_parameter_logistic, ("bottom", "top", "IC50", "hill_slope"), ("dose",),
            (-INF, -INF, _POS, -10), (INF, INF, INF, 10), _guess_4pl,
            "Four-parameter logistic: y = bottom+(top-bottom)/(1+(x/IC50)^hill_slope)",
            kind="dose-response",
            units_like={"bottom": "response", "top": "response", "IC50": "dose"},
        ),
    ]
}

#: Model groups that can be sensibly compared against each other.
MODEL_FAMILIES = {
    "kinetics": [n for n, m in MODELS.items() if m.kind == "kinetics"],
    "inhibition": [n for n, m in MODELS.items() if m.kind == "inhibition"],
    "dose-response": [n for n, m in MODELS.items() if m.kind == "dose-response"],
}


def get_model(name: str) -> Model:
    """Look up a model by name.

    Parameters
    ----------
    name
        A model name from :data:`MODELS` (e.g. ``"michaelis_menten"``), case-insensitive, or an
        alias: ``"mm"``, ``"4pl"``, ``"ic50"``, ``"ec50"``, ``"non_competitive"``.

    Returns
    -------
    Model

    Raises
    ------
    KeyError
        If there is no such model; the message lists the available ones.
    """
    key = name.strip().lower().replace("-", "_").replace(" ", "_")
    aliases = {"mm": "michaelis_menten", "4pl": "dose_response", "ic50": "dose_response",
               "ec50": "dose_response", "non_competitive": "noncompetitive"}
    key = aliases.get(key, key)
    if key not in MODELS:
        raise KeyError(f"Unknown model '{name}'. Available models: {', '.join(MODELS)}")
    return MODELS[key]
