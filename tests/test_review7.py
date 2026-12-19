"""Cases from the seventh external QA review (commit 629c842). Each test reproduces one finding."""

import warnings

import numpy as np
import openpyxl
import pandas as pd
import pytest

from kinetiq import fit, read_data
from kinetiq.models import four_parameter_logistic

S = np.array([0.5, 1, 2, 4, 8, 16, 32, 64] * 3, float)
V = 12 * S / (8 + S) * (1 + 0.03 * np.sin(np.arange(S.size)))
DF = pd.DataFrame({"substrate": S, "rate": V})
TWO_DOSES = pd.DataFrame({"dose": [1.0, 1.0, 1.0, 10.0, 10.0, 10.0],
                          "response": [80.0, 81.0, 79.0, 20.0, 21.0, 19.0]})


def two_sheets(tmp_path):
    wb = openpyxl.Workbook()
    wb.active.title = "Lab Notes"
    wb.active.append(["Date", "Operator"])
    wb.active.append(["2026-01-01", "RI"])
    ws = wb.create_sheet("Kinetics Data")
    ws.append(["substrate (uM)", "rate (nmol/min)"])
    for s, v in zip(S[:8], V[:8], strict=True):
        ws.append([s, v])
    path = tmp_path / "two.xlsx"
    wb.save(path)
    return path


def test_1_bootstrap_resamples_keep_bottom_below_top():
    d = np.array([0.1, 0.3, 1, 3, 10, 30, 100])
    y = np.array([60, 58, 50, 48, 42, 40, 41]) + np.array([15, -18, 12, -14, 16, -15, 10])
    res = fit({"dose": d, "response": y}, "dose_response", ci="bootstrap", bootstrap=300, seed=7)
    samples = res.bootstrap_samples
    ok = np.all(np.isfinite(samples), axis=1)
    assert np.all(samples[ok, 0] <= samples[ok, 1])


def test_2_app_shows_the_other_sheet_hint(tmp_path):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    path = two_sheets(tmp_path)

    at = AppTest.from_string(
        "import kinetiq.app as app\n"
        "original = app.data_input\n"
        f"app.data_input = lambda: app.read_data({str(path)!r})\n"
        "try:\n    app.main()\nfinally:\n    app.data_input = original\n").run(timeout=60)
    shown = " ".join(e.value for e in [*at.info, *at.error, *at.warning])
    assert "Kinetics Data" in shown


@pytest.mark.parametrize("sigma", [[True] * 24, np.ones((2, 12)), ["0.1"] * 24])
def test_3_sigma_must_be_one_column_of_numbers(sigma):
    with pytest.raises(ValueError, match="sigma"):
        fit(DF, "mm", sigma=sigma)


def test_3b_single_column_sigma_is_fine():
    assert fit(DF, "mm", sigma=np.ones((24, 1))).n == 24


@pytest.mark.parametrize("model", ["hill", "substrate_inhibition"])
def test_4_blanks_do_not_count_as_a_concentration(model):
    df = pd.DataFrame({"substrate": [0, 0, 1, 1, 10, 10], "rate": [0.0, 0.05, 2.0, 2.1, 8.0, 7.9]})
    assert any("different substrate concentrations" in w for w in fit(df, model).warnings)


def test_5_undetermined_wording():
    res = fit(TWO_DOSES, "dose_response", ci="bootstrap", bootstrap=100, seed=1)
    text = " ".join(res.warnings)
    assert " and top and " not in text
    assert "asymptotic confidence interval" not in text
    pytest.importorskip("streamlit")
    from kinetiq.app import parameter_table

    assert "— – —" not in parameter_table(res, {}).to_string()


def test_6_cli_stops_plainly_when_no_kinetiq_columns(tmp_path):
    from click.testing import CliRunner

    from kinetiq.cli import main

    out = CliRunner().invoke(main, ["fit", str(two_sheets(tmp_path)), "-o", str(tmp_path / "o")])
    assert out.exit_code == 1
    assert "Detected" not in out.output and "could not find the columns" in out.output
    assert "Kinetics Data" in out.output


def test_7a_weighting_names_are_written_one_way():
    dose = np.array([0.001, 0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100])
    y = four_parameter_logistic(dose, -90, -10, 0.5, 1.2) * (1 + 0.02 * np.sin(np.arange(10)))
    for w in fit({"dose": dose, "response": y}, "dose_response", weights="1/y2").warnings:
        assert "1/y2" not in w and "1/y " not in w


def test_7b_xls_reads_without_deprecation_warning():
    from pathlib import Path

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        read_data(Path(__file__).parent / "data" / "michaelis_menten.xls")


def test_7c_exact_curve_has_no_scatter_warning():
    dose = np.array([0.0, 0.001, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 100.0])
    res = fit({"dose": dose, "response": four_parameter_logistic(dose, 0.0, 100.0, 0.5, 1.5)}, "dose_response")
    assert not any("scatter" in w for w in res.warnings)
