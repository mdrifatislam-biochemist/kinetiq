"""Validation: kinetiq must recover known parameters from simulated data.

Each test simulates data from known "true" parameters, adds noise, fits the
model, and checks the true values are recovered. This is the standard way
to validate a fitting method. Validation against published literature
values is planned (see docs/ROADMAP.md).
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import kinetiq
from kinetiq import models as m
from kinetiq.fitting import information_criteria

RNG = np.random.default_rng(12345)


def simulate(func, true, noise=0.02, **variables):
    y = func(*variables.values(), **true)
    return y * (1 + RNG.normal(0, noise, size=y.shape))


def test_recovers_michaelis_menten_exactly_without_noise():
    S = np.array([0.5, 1, 2, 5, 10, 20, 50, 100.0])
    data = {"substrate": S, "rate": m.michaelis_menten(S, 42.0, 7.5)}
    res = kinetiq.fit(data, "michaelis_menten")
    assert res.params["Vmax"] == pytest.approx(42.0, rel=1e-6)
    assert res.params["Km"] == pytest.approx(7.5, rel=1e-6)
    assert res.r_squared == pytest.approx(1.0)


@pytest.mark.parametrize(
    "name,true,variables,rel",
    [
        ("michaelis_menten", {"Vmax": 12.0, "Km": 8.0}, {"substrate": np.geomspace(0.5, 128, 12)}, 0.05),
        ("hill", {"Vmax": 5.0, "K_half": 20.0, "n": 2.5}, {"substrate": np.geomspace(1, 200, 14)}, 0.08),
        ("substrate_inhibition", {"Vmax": 50.0, "Km": 15.0, "Ksi": 250.0},
         {"substrate": np.geomspace(1, 2000, 14)}, 0.12),
    ],
)
def test_recovers_single_substrate_models(name, true, variables, rel):
    S = np.repeat(variables["substrate"], 3)
    data = {"substrate": S, "rate": simulate(m.get_model(name).func, true, substrate=S)}
    res = kinetiq.fit(data, name)
    for p, v in true.items():
        assert res.params[p] == pytest.approx(v, rel=rel), p
        lo, hi = res.ci[p]
        assert lo < res.params[p] < hi


@pytest.mark.parametrize("name", ["competitive", "uncompetitive", "noncompetitive", "mixed"])
def test_recovers_inhibition_constants(name):
    model = m.get_model(name)
    true = dict(zip(model.params, [100.0, 10.0, 8.0, 30.0], strict=False))
    Sg, Ig = np.meshgrid(np.geomspace(1, 100, 8), [0, 5, 15, 40])
    S, I = np.repeat(Sg.ravel(), 2), np.repeat(Ig.ravel(), 2)
    data = pd.DataFrame({"substrate": S, "inhibitor": I,
                         "rate": simulate(model.func, true, substrate=S, inhibitor=I)})
    res = kinetiq.fit(data, name)
    for p, v in true.items():
        assert res.params[p] == pytest.approx(v, rel=0.15), p


@pytest.mark.parametrize("slope", [1.2, -1.2])
def test_recovers_ic50_and_ec50(slope):
    x = np.repeat(np.geomspace(1e-3, 30, 10), 2)
    true = {"bottom": 5.0, "top": 100.0, "IC50": 0.4, "hill_slope": slope}
    y = m.four_parameter_logistic(x, **true) + RNG.normal(0, 2.0, x.size)
    res = kinetiq.fit({"dose": x, "response": y}, "dose_response")
    assert res.params["IC50"] == pytest.approx(0.4, rel=0.15)
    assert res.params["hill_slope"] == pytest.approx(slope, rel=0.2)
    assert res.params["bottom"] == pytest.approx(5.0, abs=4)
    assert res.params["top"] == pytest.approx(100.0, abs=4)


def test_bootstrap_is_reproducible_and_brackets_estimate():
    S = np.repeat(np.geomspace(0.5, 128, 9), 3)
    data = {"substrate": S, "rate": simulate(m.michaelis_menten, {"Vmax": 12.0, "Km": 8.0}, substrate=S)}
    a = kinetiq.fit(data, "mm", bootstrap=200, seed=7)
    b = kinetiq.fit(data, "mm", bootstrap=200, seed=7)
    assert a.ci == b.ci
    assert "bootstrap" in a.ci_method
    for p in ("Vmax", "Km"):
        assert a.ci[p][0] < a.params[p] < a.ci[p][1]


def test_bootstrap_coverage_is_close_to_nominal():
    """Across many simulated experiments, ~95% of 95% CIs should contain the truth."""
    rng = np.random.default_rng(99)
    S = np.repeat(np.geomspace(0.5, 128, 9), 2)
    hits, trials = 0, 40
    for t in range(trials):
        rate = m.michaelis_menten(S, 12.0, 8.0) + rng.normal(0, 0.3, S.size)
        res = kinetiq.fit({"substrate": S, "rate": rate}, "mm", bootstrap=150, seed=t)
        hits += res.ci["Km"][0] <= 8.0 <= res.ci["Km"][1]
    assert hits / trials >= 0.8  # loose bound keeps the test fast and stable


def test_compare_models_prefers_true_model():
    S = np.repeat(np.geomspace(1, 2000, 12), 2)
    rate = simulate(m.substrate_inhibition, {"Vmax": 50.0, "Km": 15.0, "Ksi": 250.0}, substrate=S)
    table, results = kinetiq.compare_models({"substrate": S, "rate": rate},
                                            ["michaelis_menten", "hill", "substrate_inhibition"])
    assert table.iloc[0]["model"] == "substrate_inhibition"
    assert table["akaike_weight"].sum() == pytest.approx(1.0)
    assert set(results) == {"michaelis_menten", "hill", "substrate_inhibition"}


def test_competitive_data_identified_as_competitive():
    Sg, Ig = np.meshgrid(np.geomspace(1, 100, 8), [0, 5, 15, 40])
    S, I = np.repeat(Sg.ravel(), 2), np.repeat(Ig.ravel(), 2)
    rate = simulate(m.competitive, {"Vmax": 100.0, "Km": 10.0, "Ki": 8.0}, substrate=S, inhibitor=I)
    table, _ = kinetiq.compare_models({"substrate": S, "inhibitor": I, "rate": rate},
                                      ["competitive", "uncompetitive", "noncompetitive"])
    assert table.iloc[0]["model"] == "competitive"


def test_warns_when_substrate_range_too_low():
    S = np.array([0.1, 0.2, 0.5, 1, 2, 3])  # all far below Km = 50
    rate = m.michaelis_menten(S, 10, 50) * (1 + RNG.normal(0, 0.01, S.size))
    res = kinetiq.fit({"substrate": S, "rate": rate}, "mm")
    assert any("above the highest substrate" in w for w in res.warnings)


def test_missing_values_are_dropped_and_missing_columns_reported():
    data = {"substrate": [1, 2, 4, 8, 16, np.nan], "rate": [1, 1.6, 2.4, 3.1, 3.6, 4.0]}
    assert kinetiq.fit(data, "mm").n == 5
    with pytest.raises(ValueError, match="inhibitor"):
        kinetiq.fit(data, "competitive")


def test_too_few_points_raises():
    with pytest.raises(ValueError, match="more than"):
        kinetiq.fit({"substrate": [1, 2], "rate": [1, 2]}, "mm")


def test_information_criteria_penalise_parameters():
    aic2, aicc2, _ = information_criteria(rss=1.0, n=20, k=2)
    aic3, aicc3, _ = information_criteria(rss=1.0, n=20, k=3)
    assert aic3 - aic2 == pytest.approx(2.0)
    assert aicc3 > aicc2


def test_result_table_and_prediction():
    S = np.geomspace(0.5, 100, 10)
    res = kinetiq.fit({"substrate": S, "rate": m.michaelis_menten(S, 10, 5)}, "mm")
    table = res.to_frame()
    assert list(table["parameter"]) == ["Vmax", "Km"]
    assert res.predict(substrate=[5.0])[0] == pytest.approx(5.0, rel=1e-4)
    assert "Vmax" in res.summary()


# --- Regression tests for the QA audit of v0.1.0 -----------------------------

def _mm_only_data():
    """Michaelis-Menten data with no substrate inhibition (ONPG group 6, in uM/min)."""
    data = kinetiq.read_data(Path(__file__).resolve().parents[1] / "validation" / "data" / "onpg_group6.csv")
    data["rate"] *= 1000
    return data


def test_unidentifiable_parameter_has_no_fake_standard_error():
    # Audit issue #1: fitting substrate inhibition to data without inhibition sends
    # Ksi towards infinity; it must be reported as not determined, never as
    # a perfectly precise value (previously Ksi = 8e8 +/- 7e-17).
    res = kinetiq.fit(_mm_only_data(), "substrate_inhibition")
    assert np.isnan(res.stderr["Ksi"])
    assert np.isnan(res.ci["Ksi"][0]) and np.isnan(res.ci["Ksi"][1])
    assert any("Ksi cannot be determined" in w for w in res.warnings)
    # The other parameters keep honest (finite, not understated) errors.
    assert np.isfinite(res.stderr["Vmax"]) and res.stderr["Vmax"] > 10
    assert "not determined" in res.summary()


def test_redundant_mixed_inhibition_constant_is_flagged():
    Sg, Ig = np.meshgrid(np.geomspace(1, 100, 8), [0, 5, 15, 40])
    S, I = np.repeat(Sg.ravel(), 2), np.repeat(Ig.ravel(), 2)
    rate = simulate(m.competitive, {"Vmax": 100.0, "Km": 10.0, "Ki": 8.0}, substrate=S, inhibitor=I)
    res = kinetiq.fit({"substrate": S, "inhibitor": I, "rate": rate}, "mixed")
    if res.params["Kiu"] > 1e5:  # Kiu ran off to infinity: purely competitive data
        assert np.isnan(res.stderr["Kiu"])
    assert np.isfinite(res.stderr["Ki"])


def test_well_posed_fits_report_finite_errors_matching_curve_fit():
    from scipy.optimize import curve_fit
    S = np.geomspace(0.5, 100, 10)
    rate = m.michaelis_menten(S, 10, 5) * (1 + RNG.normal(0, 0.03, S.size))
    res = kinetiq.fit({"substrate": S, "rate": rate}, "mm")
    _, pcov = curve_fit(m.michaelis_menten, S, rate, p0=[10, 5])
    assert np.allclose(list(res.stderr.values()), np.sqrt(np.diag(pcov)), rtol=1e-4)


def test_comparison_table_uses_n_params_and_aicc_counts_variance():
    # Audit issue #4: the column is called n_params, and AICc uses K = n_params + 1.
    S = np.repeat(np.geomspace(0.5, 128, 9), 2)
    data = {"substrate": S, "rate": simulate(m.michaelis_menten, {"Vmax": 12.0, "Km": 8.0}, substrate=S)}
    table, _ = kinetiq.compare_models(data, ["michaelis_menten", "hill"])
    assert "n_params" in table and "k" not in table
    row = table.set_index("model").loc["michaelis_menten"]
    K, n = row["n_params"] + 1, row["n"]
    expected = n * np.log(row["RSS"] / n) + 2 * K + 2 * K * (K + 1) / (n - K - 1)
    assert row["AICc"] == pytest.approx(expected)


def test_note_when_constant_is_beyond_tested_range():
    # Audit issue #5: Ksi about 3.5 x the highest substrate concentration.
    rng = np.random.default_rng(5)
    S = np.repeat(np.array([0.1, 0.2, 0.5, 1, 2, 4, 6.0]), 3)
    rate = m.substrate_inhibition(S, 12.0, 0.03, 21.0) * (1 + rng.normal(0, 0.02, S.size))
    res = kinetiq.fit({"substrate": S, "rate": rate}, "substrate_inhibition")
    assert any(w.startswith("Note: Ksi") for w in res.warnings)

