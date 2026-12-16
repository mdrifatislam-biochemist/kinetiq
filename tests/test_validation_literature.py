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
