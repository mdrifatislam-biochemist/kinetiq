"""Cases from the eleventh external QA review (commit 5606895). Each test reproduces one finding."""

import re
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import kinetiq
import kinetiq.formatting as fmt
from kinetiq.methods import methods_text

ROOT = Path(__file__).resolve().parent.parent
MINUS = "\u2212"


def _csv(tmp_path, text, name="data.csv"):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return kinetiq.read_data(path)


# Problem 1 (changes fitted numbers): '5 uM' in the inhibitor column was read as 0 (a control).
def test_1_text_in_the_inhibitor_column_is_not_a_control(tmp_path):
    df = _csv(tmp_path, "substrate (uM),inhibitor (uM),rate (nmol/min)\n"
                        "1,0,2\n2,0,3.5\n5,0,5.5\n10,0,7\n1,5 uM,1\n2,5,2\n5,5,3\n10,5,4.5\n1,control,2.1\n")
    notes = " ".join(df.attrs["notes"])
    assert np.isnan(df["inhibitor"].iloc[4])  # the '5 uM' row
    assert df["inhibitor"].iloc[8] == 0  # 'control' still means no inhibitor
    assert "'5 uM'" in notes and "1 cell in the inhibitor column was" in notes
    assert kinetiq.fit(df, "competitive").n == 8  # the unreadable row is left out, not fitted as I = 0


def test_1_empty_inhibitor_cells_are_still_controls(tmp_path):
    df = _csv(tmp_path, "substrate,inhibitor,rate\n1,,2\n2,,3.5\n1,5,1\n2,5,2\n")
    assert list(df["inhibitor"]) == [0, 0, 5, 5]


DR = pd.DataFrame({"dose": [1, 1, 2, 2, 5, 5.0], "response": [-5.0, -5.2, 50.0, 49.8, 100.0, 100.2]})
SMALL = pd.DataFrame({"substrate": [1, 2, 5, 10, 20, 50.0],
                      "rate": [2e-5, 3.5e-5, 5.5e-5, 7e-5, 8e-5, 9e-5]})


# Problem 2: ASCII hyphen for negative estimates without a standard error.
def test_2_negative_estimates_without_se_use_a_true_minus():
    text = methods_text([kinetiq.fit(DR, "dose_response", ci="profile")], None, {})
    assert not re.search(r"= -\d", text)


# Problem 3: exponents printed as e- in one output and e− in another.
def test_3_exponents_are_written_the_same_everywhere(tmp_path):
    from kinetiq.app import parameter_table

    res = kinetiq.fit(SMALL)
    html = kinetiq.write_report([res], tmp_path / "r.html").read_text(encoding="utf-8")
    table = parameter_table(res, {}).to_string()
    text = methods_text([res], None, {})
    for out in (html, table, text):
        assert re.search(r"\de-\d", out) is None and re.search(rf"\de{MINUS}\d", out)


# Problem 4: '9e-07' (one significant figure) for a standard error.
def test_4_scientific_standard_errors_keep_two_significant_figures():
    assert fmt.format_se(9.03146e-07) == "9.0e-07"


# Problem 5: Akaike weight with 2 or 3 decimals; box and tables rounding differently; CI limits
# with different decimals.
def test_5_consistent_rounding():
    df = kinetiq.read_data(ROOT / "examples" / "data" / "michaelis_menten.csv")
    comparison, fitted = kinetiq.compare_models(df, ["michaelis_menten", "hill"])
    text = methods_text([fitted[m] for m in comparison["model"]], comparison, {})
    assert re.search(r"Akaike weight \d\.\d{3}\)", text)
    assert fmt.format_pm(2.961234e9, np.nan) == "2.961e+09 (not determined)"
    low, high = fmt.format_interval(-1.7512, 8.1043, 2.3)
    assert len(low.split(".")[1]) == len(high.split(".")[1])
    low, high = fmt.format_interval(0.009684, 0.16712, 0.04)
    assert len(low.split(".")[1]) == len(high.split(".")[1]) and float(low) > 0


# Problem 7: the IC50 warning gave no value, unit or advice.
def test_7_ic50_outside_the_range_says_where_and_what_to_do(tmp_path):
    dose = np.array([1, 2, 5, 10, 20, 50.0])
    resp = 100 / (1 + dose / 500) + np.random.default_rng(1).normal(0, 0.5, dose.size)
    df = _csv(tmp_path, "concentration (nM),response (%)\n"
                        + "".join(f"{d},{r}\n" for d, r in zip(dose, resp, strict=True)))
    text = " ".join(kinetiq.fit(df, "dose_response").warnings)
    assert "IC50 (" in text and "nM" in text and "Measure at higher concentrations" in text


# Problem 8: missing units and internal names in warnings; grammar; double note.
def test_8_plateau_warning_uses_display_name_unit_and_near_zero(tmp_path):
    dose = np.array([0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100.0])
    resp = 100 / (1 + (dose / 1.0)) * (1 + np.random.default_rng(4).normal(0, 0.02, dose.size))
    df = _csv(tmp_path, "concentration (uM),response (% activity)\n"
                        + "".join(f"{d},{r}\n" for d, r in zip(dose, resp, strict=True)))
    res = kinetiq.fit(df, "dose_response", weights="1/y2")
    plateau = [w for w in res.warnings if "plateau of the curve" in w]
    assert res.params["bottom"] <= 1e-3 * 100
    assert plateau and "Bottom = " in plateau[0] and "% activity" in plateau[0]


def test_8_warnings_use_readable_parameter_names():
    res = kinetiq.fit(DR, "dose_response")
    assert not any("hill_slope" in w or "bottom " in w for w in res.warnings)


def test_8_duplicate_column_message_grammar(tmp_path):
    with pytest.raises(ValueError, match=r"appears more than once \(as 'rate_1 \(uM/s\)' and 'RATE_1 \(nM/s\)'\)"):
        _csv(tmp_path, "substrate,rate_1 (uM/s),RATE_1 (nM/s)\n1,2,3\n2,3,4\n")


def test_8_unreadable_rate_cells_are_reported_once(tmp_path):
    df = _csv(tmp_path, "substrate,rate\n1,1\n2,nd\n5,0.5 uM\n10,4\n20,5\n")
    notes = df.attrs["notes"]
    assert any("'nd'" in n for n in notes) and not any("no rate value" in n for n in notes)


# Problem 9: scientific wording.
def test_9_parameter_meanings_and_report_footer(tmp_path):
    from kinetiq.formatting import param_meaning

    assert "below 1" in param_meaning("hill", "n")
    assert "below half" in param_meaning("substrate_inhibition", "Km")
    assert "half the maximum rate" in param_meaning("michaelis_menten", "Km")
    df = kinetiq.read_data(ROOT / "examples" / "data" / "michaelis_menten.csv")
    html = kinetiq.write_report([kinetiq.fit(df, weights="1/y2")], tmp_path / "r.html").read_text(encoding="utf-8")
    assert "ln" in html and "model_comparison.csv" in html
