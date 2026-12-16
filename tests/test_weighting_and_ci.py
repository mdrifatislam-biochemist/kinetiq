"""Weighted fitting (audit issue #2) and confidence-interval methods (audit issue #3)."""

from pathlib import Path

import numpy as np
import pytest
from click.testing import CliRunner

import kinetiq
from kinetiq import models as m
from kinetiq.cli import main
from kinetiq.fitting import information_criteria

ROOT = Path(__file__).resolve().parents[1]


def onpg(group):
    data = kinetiq.read_data(ROOT / "validation" / "data" / f"onpg_group{group}.csv")
    data["rate"] *= 1000 if group in (3, 4, 5, 6) else 1
    return data


def proportional_noise_data(seed=3):
    rng = np.random.default_rng(seed)
    S = np.repeat(np.geomspace(0.2, 50, 10), 3)
    rate = m.michaelis_menten(S, 100.0, 4.0) * (1 + rng.normal(0, 0.08, S.size))  # constant CV
    return {"substrate": S, "rate": rate}


# --- weighting -----------------------------------------------------------------

def test_weighted_fit_recovers_parameters():
    res = kinetiq.fit(proportional_noise_data(), "mm", weights="1/y2")
    assert res.params["Vmax"] == pytest.approx(100, rel=0.08)
    assert res.params["Km"] == pytest.approx(4.0, rel=0.15)
    assert res.weighting == "1/y2" and res.sigma is not None


def test_weights_follow_the_curve_so_units_do_not_matter():
    data = proportional_noise_data()
    scaled = dict(data, rate=data["rate"] * 1000)  # e.g. mM/min -> uM/min
    a, b = kinetiq.fit(data, "mm", weights="1/y2"), kinetiq.fit(scaled, "mm", weights="1/y2")
    assert a.params["Km"] == pytest.approx(b.params["Km"], rel=1e-6)
    assert a.stderr["Km"] == pytest.approx(b.stderr["Km"], rel=1e-4)


def test_weighting_changes_audit_dataset_as_expected():
    unweighted = kinetiq.fit(onpg(6), "mm")
    relative = kinetiq.fit(onpg(6), "mm", weights="1/y2")
    assert unweighted.params["Km"] == pytest.approx(2.479, abs=1e-3)
    assert relative.params["Km"] == pytest.approx(2.82, abs=0.01)


def test_heteroscedasticity_warning_and_its_resolution():
    assert any("scatter of the data grows" in w for w in kinetiq.fit(onpg(6), "mm").warnings)
    assert not any("scatter" in w for w in kinetiq.fit(onpg(6), "mm", weights="1/y2").warnings)


def test_no_heteroscedasticity_warning_for_constant_noise():
    rng = np.random.default_rng(0)
    S = np.repeat(np.geomspace(0.5, 100, 10), 2)
    rate = m.michaelis_menten(S, 10, 5) + rng.normal(0, 0.2, S.size)
    assert not any("scatter" in w for w in kinetiq.fit({"substrate": S, "rate": rate}, "mm").warnings)


def test_bad_weighting_arguments():
    data = proportional_noise_data()
    with pytest.raises(ValueError, match="Unknown weighting"):
        kinetiq.fit(data, "mm", weights="1/x")
    with pytest.raises(ValueError, match="not both"):
        kinetiq.fit(data, "mm", weights="1/y", sigma=np.ones(30))
    with pytest.raises(ValueError, match="confidence-interval method"):
        kinetiq.fit(data, "mm", ci="magic")


def test_information_criteria_unchanged_by_unit_weights():
    assert information_criteria(2.0, 12, 2, np.ones(12)) == information_criteria(2.0, 12, 2)


def test_weighted_bootstrap_brackets_estimates():
    res = kinetiq.fit(onpg(6), "mm", weights="1/y2", bootstrap=300, seed=1)
    for p in ("Vmax", "Km"):
        assert res.ci[p][0] < res.params[p] < res.ci[p][1]
    assert "expanded percentile" in res.ci_method


# --- confidence intervals --------------------------------------------------------

def test_profile_ci_matches_exact_solution():
    import importlib.util
    spec = importlib.util.spec_from_file_location("compare", ROOT / "validation" / "compare.py")
    compare = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(compare)
    data = onpg(6)
    res = kinetiq.fit(data, "mm", ci="profile")
    low, high = compare.exact_km_profile_ci(data["substrate"].to_numpy(), data["rate"].to_numpy(),
                                            res.params["Km"], res.rss)
    assert res.ci["Km"][0] == pytest.approx(low, rel=1e-6)
    assert res.ci["Km"][1] == pytest.approx(high, rel=1e-6)
    assert "profile" in res.ci_method


def test_profile_ci_is_open_ended_when_data_cannot_bound_a_parameter():
    # ONPG group 2 (with a transcription error): Km has no upper limit.
    res = kinetiq.fit(kinetiq.read_data(ROOT / "validation" / "data" / "onpg_group2.csv"), "mm", ci="profile")
    assert res.ci["Km"][0] == pytest.approx(0.715, abs=1e-3)
    assert res.ci["Km"][1] == np.inf
    # Substrate inhibition on data without inhibition: Ksi has a lower limit only.
    si = kinetiq.fit(onpg(6), "substrate_inhibition", ci="profile")
    assert 50 < si.ci["Ksi"][0] < 500 and si.ci["Ksi"][1] == np.inf


def test_profile_ci_is_asymmetric_for_km():
    res = kinetiq.fit(onpg(6), "mm", ci="profile")
    lo, hi = res.ci["Km"]
    assert (hi - res.params["Km"]) > (res.params["Km"] - lo)  # Km uncertainty is skewed upwards


def test_cli_weights_and_profile(tmp_path):
    data = ROOT / "validation" / "data" / "onpg_group6.csv"
    out = tmp_path / "res"
    result = CliRunner().invoke(main, ["fit", str(data), "-m", "mm", "--weights", "1/y2", "--ci", "profile",
                                       "-o", str(out)])
    assert result.exit_code == 0, result.output
    assert "Weighting: 1/Y²" in result.output and "profile likelihood" in result.output
    html = (out / "report.html").read_text(encoding="utf-8")
    assert "1/Y²" in html and "profile likelihood" in html


def test_bootstrap_ci_is_open_ended_for_undetermined_constant():
    # Follow-up QA report: Puromycin (untreated) shows no substrate inhibition, so Ksi
    # cannot be bounded from above. The bootstrap refits stop at arbitrary huge values;
    # the upper limit must be reported as infinite (as profile intervals do), not as a number.
    data = kinetiq.read_data(ROOT / "validation" / "data" / "puromycin_untreated.csv")
    res = kinetiq.fit(data, "substrate_inhibition", ci="bootstrap", bootstrap=300, seed=1)
    low, high = res.ci["Ksi"]
    assert np.isinf(high) and np.isfinite(low) and low > 0
    # The constants that the data do determine keep finite intervals around the estimate.
    for p in ("Vmax", "Km"):
        lo, hi = res.ci[p]
        assert np.isfinite(lo) and np.isfinite(hi) and lo < res.params[p] < hi
    # No refit may stay frozen at the best-fit values.
    best = np.array([res.params[p] for p in res.model.params])
    assert not np.any(np.all(np.isclose(res.bootstrap_samples, best, rtol=1e-9), axis=1))
