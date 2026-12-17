"""Validation on published experimental data against an independent implementation.

validation/results/r_reference.csv holds fits of the same models to the same
published datasets made with R's nls() (see validation/scripts/r_reference.R).
kinetiq must reproduce R's estimates and standard errors.
"""

import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("compare", ROOT / "validation" / "compare.py")
compare = importlib.util.module_from_spec(spec)
spec.loader.exec_module(compare)


@pytest.fixture(scope="module")
def comparison():
    return compare.run_comparison()


def test_all_reference_datasets_were_fitted(comparison):
    assert comparison["dataset"].nunique() == 15
    assert len(comparison) == 32


def test_estimates_match_r(comparison):
    worst = comparison.loc[comparison["estimate_rel_diff"].idxmax()]
    assert worst["estimate_rel_diff"] < 1e-3, worst.to_dict()


def test_standard_errors_match_r(comparison):
    worst = comparison.loc[comparison["std_error_rel_diff"].idxmax()]
    assert worst["std_error_rel_diff"] < 1e-3, worst.to_dict()


def test_residual_sum_of_squares_matches_r(comparison):
    rel = (comparison["kinetiq_rss"] - comparison["r_rss"]).abs() / comparison["r_rss"]
    assert rel.max() < 1e-6


def test_classic_puromycin_values(comparison):
    # Treated cells: Vmax = 212.7, Km = 0.06412 (Bates & Watts, 1988).
    treated = comparison[comparison["dataset"] == "puromycin_treated"].set_index("parameter")
    assert treated.loc["Vmax", "kinetiq_estimate"] == pytest.approx(212.7, abs=0.05)
    assert treated.loc["Km", "kinetiq_estimate"] == pytest.approx(0.06412, abs=5e-6)


@pytest.fixture(scope="module")
def profile_comparison():
    return compare.run_profile_comparison()


def test_profile_ci_matches_exact_km_on_all_michaelis_menten_datasets(profile_comparison):
    exact = profile_comparison.dropna(subset=["exact_low"])
    assert len(exact) == 14
    assert ((exact["kinetiq_low"] - exact["exact_low"]).abs() / exact["exact_low"]).max() < 1e-6
    finite = exact[exact["exact_high"] != float("inf")]
    assert ((finite["kinetiq_high"] - finite["exact_high"]).abs() / finite["exact_high"]).max() < 1e-6


def test_profile_ci_agrees_with_r_for_dose_response(profile_comparison):
    rye = profile_comparison[profile_comparison["dataset"] == "ryegrass"]
    for col in ("low", "high"):
        rel = ((rye[f"kinetiq_{col}"] - rye[f"r_{col}"]).abs() / rye[f"r_{col}"].abs()).max()
        assert rel < 0.02


@pytest.fixture(scope="module")
def inhibition():
    return compare.run_inhibition_comparison()


def test_inhibition_type_matches_mechanism(inhibition):
    # Yeast ADH follows an ordered Bi Bi mechanism, which predicts competitive inhibition
    # of NADH by NAD+ and mixed/non-competitive patterns for the other product pairs.
    assert inhibition["type_ok"].all(), inhibition[["dataset", "best_model", "expected"]]


def test_inhibition_constants_match_wratten_cleland_1963(inhibition):
    checked = inhibition.dropna(subset=["published"])
    assert len(checked) == 3
    # Every published constant lies inside kinetiq's 95% profile-likelihood interval.
    assert checked["published_in_ci"].all(), checked
    fig3 = checked.set_index("dataset").loc["adh_wratten1963_fig3"]
    assert fig3["kinetiq"] == pytest.approx(0.61, rel=0.05)  # Kiq of NAD+, published 0.61 +/- 0.05 mM
