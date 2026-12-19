"""Cases from the sixth external QA review (commit 910577e). Each test reproduces one finding."""

import warnings

import numpy as np
import openpyxl
import pandas as pd
import pytest

from kinetiq import fit, read_data
from kinetiq.fitting import _profile_ci, check_settings, compare_models
from kinetiq.methods import methods_text
from kinetiq.models import four_parameter_logistic, get_model, hill

S = np.array([0.5, 1, 2, 4, 8, 16, 32, 64] * 3, float)
V = 12 * S / (8 + S) * (1 + 0.03 * np.sin(np.arange(S.size)))
DF = pd.DataFrame({"substrate": S, "rate": V})
TWO_DOSES = pd.DataFrame({"dose": [1.0, 1.0, 1.0, 10.0, 10.0, 10.0],
                          "response": [80.0, 81.0, 79.0, 20.0, 21.0, 19.0]})


def write(tmp_path, text, name="data.csv"):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return path


def test_1_bootstrap_warns_for_parameters_the_data_cannot_determine():
    res = fit(TWO_DOSES, "dose_response", ci="bootstrap", bootstrap=100, seed=1)
    assert any("bootstrap" in w and "cannot" in w and "profile" in w.lower() for w in res.warnings)
    # an interval for a parameter without a standard error must not look precise
    assert not np.all(np.isfinite(res.ci["hill_slope"]))


@pytest.mark.parametrize("sigma", [-0.05 * V, np.zeros(V.size), np.full(V.size, np.nan), np.ones(3)])
def test_2_bad_sigma_is_refused(sigma):
    with pytest.raises(ValueError, match="sigma"):
        fit(DF, "mm", sigma=sigma)


def test_3_ambiguous_comma_next_to_dot_decimals_gets_a_note(tmp_path):
    df = read_data(write(tmp_path, 'substrate (uM),rate (nmol/min)\n0.5,1\n"1,109",2\n1.958,3\n'))
    assert df["substrate"].tolist() == [0.5, 1109.0, 1.958]
    assert any("could mean" in n and "1,109" in n for n in df.attrs["notes"])


def test_4_huge_standard_errors_are_treated_as_undetermined():
    df = pd.DataFrame({"dose": [0.1, 0.1, 10.0, 10.0, 100.0], "response": [100, 99, 50, 51, 10]})
    res = fit(df, "dose_response", ci="profile")
    for p, se in res.stderr.items():
        assert not np.isfinite(se) or se < 1e4 * max(abs(res.params[p]), 1), (p, se)
    assert not any("%" in w and "poorly determined" in w and len(w) > 120 for w in res.warnings)
    assert any("different dose" in w for w in res.warnings)


def test_5_plateau_at_exactly_zero_is_determined():
    dose = np.array([0.0, 0.001, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 100.0])
    exact = four_parameter_logistic(dose, 0.0, 100.0, 0.5, 1.5)
    noisy = exact * (1 + 0.01 * np.sin(np.arange(10)))
    for weights, y in (("none", noisy), ("1/y2", noisy), ("1/y2", exact)):
        res = fit({"dose": dose, "response": y}, "dose_response", weights=weights, ci="profile")
        assert np.isfinite(res.stderr["bottom"]), weights
        assert not any("bottom cannot be determined" in w for w in res.warnings)


def test_6_bottom_is_always_the_lower_plateau():
    dose = np.array([0.001, 0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100])
    y = four_parameter_logistic(dose, 5, 95, 0.5, 1.4) + np.sin(np.arange(10))
    res = fit({"dose": dose, "response": y}, "dose_response", p0=[95.0, 5.0, 0.5, -1.4])
    assert res.params["bottom"] < res.params["top"] and res.params["hill_slope"] > 0
    assert res.ci["bottom"][1] < res.ci["top"][0]
    rising = fit({"dose": dose, "response": four_parameter_logistic(dose, 10, 100, 0.3, -1.5)
                  + np.sin(np.arange(10))}, "dose_response")
    assert rising.params["bottom"] < rising.params["top"] and rising.params["hill_slope"] < 0
    assert "EC50" in methods_text([rising])


def test_7_profile_stops_at_a_bound_the_estimate_sits_on():
    mm = get_model("michaelis_menten")
    s = np.array([1e-12, 1e-11, 1e-10, 1.0, 10.0])
    data = {"substrate": s, "rate": mm.func(s, 10.0, 1e-12)}
    popt = np.array([10.0, 1e-12])
    low, high = _profile_ci(mm, data, popt, None, 1e-6, np.array([0.01, np.nan]), 0.95)["Km"]
    assert low <= 1e-12 <= high


def test_8_interval_bounds_without_se_use_one_precision():
    res = fit(TWO_DOSES, "dose_response", ci="profile")
    text = methods_text([res])
    assert "−10.00 to 10.00" in text or "−10 to 10" in text
    res.ci["hill_slope"] = (0.999623, 1.021385)
    res.params["hill_slope"] = 1.0
    assert "interval 0.9996 to 1.021" in methods_text([res])


def test_9_one_fitted_model_is_not_blamed_on_too_few_points(tmp_path):
    from click.testing import CliRunner

    from kinetiq.cli import main

    path = tmp_path / "d.csv"
    DF.to_csv(path, index=False)
    out = CliRunner().invoke(main, ["fit", str(path), "-m", "mm", "-m", "competitive", "-o", str(tmp_path / "o")])
    assert out.exit_code == 0, out.output
    assert "Too few data points" not in out.output
    assert "could not be fitted" in out.output


def test_10_all_negative_curve_gets_its_own_weighting_warning():
    dose = np.array([0.001, 0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100])
    y = four_parameter_logistic(dose, -90, -10, 0.5, 1.2) * (1 + 0.02 * np.sin(np.arange(10)))
    res = fit({"dose": dose, "response": y}, "dose_response", weights="1/y2")
    assert not any("near zero" in w for w in res.warnings)
    assert any("negative" in w for w in res.warnings)


def test_11_app_sheet_list_reports_damaged_excel_files():
    pytest.importorskip("streamlit")
    from kinetiq.app import sheet_names

    for name, raw in (("bad.xlsx", b"not an excel"), ("bad.xls", b"not an xls"), ("bad.xlsm", b"x")):
        with pytest.raises(ValueError, match="could not be opened as an Excel file"):
            sheet_names(name, raw)


def test_11b_app_offers_sheets_of_xlsm(tmp_path):
    pytest.importorskip("streamlit")
    from kinetiq.app import sheet_names

    wb = openpyxl.Workbook()
    wb.active.title = "A"
    wb.create_sheet("B")
    path = tmp_path / "book.xlsm"
    wb.save(path)
    assert sheet_names("book.xlsm", path.read_bytes()) == ["A", "B"]


def test_12_no_columns_note_names_the_resolved_sheet(tmp_path):
    wb = openpyxl.Workbook()
    wb.active.title = "First"
    wb.active.append(["time", "od"])
    ws = wb.create_sheet("Second")
    ws.append(["substrate", "rate"])
    path = tmp_path / "two.xlsx"
    wb.save(path)
    note = " ".join(read_data(path, sheet="1").attrs["notes"])
    assert "sheet 'First'" in note and "sheet(s) Second" in note


@pytest.mark.parametrize("bootstrap", [50.5, float("nan"), float("inf"), True])
def test_13a_bootstrap_must_be_a_whole_number(bootstrap):
    with pytest.raises(ValueError, match="whole number|too few"):
        check_settings(0.95, "bootstrap", bootstrap)


def test_13b_sigma_follows_rows_left_out():
    df = DF.copy()
    df.loc[3, "rate"] = np.nan
    sigma = np.full(len(df), 0.1)
    res = fit(df, "mm", sigma=sigma)
    assert res.n == len(df) - 1
    table, _ = compare_models(df, ["mm", "hill"], sigma=sigma)
    assert table["error"].isna().all() if "error" in table else True


def test_13c_comparison_table_when_every_model_failed():
    pytest.importorskip("streamlit")
    from kinetiq.app import comparison_table

    table = pd.DataFrame({"model": ["hill", "michaelis_menten"], "error": ["too few", "too few"]})
    out = comparison_table(table)
    assert list(out["Parameters"]) == ["—", "—"] and "Note" in out


def test_14_custom_sigma_wording():
    s = np.repeat([0.5, 1, 2, 4, 8, 16, 32], 2)
    v = 10 * s / (2 + s) * (1 + 0.1 * np.tile([1, -1], 7))
    res = fit({"substrate": s, "rate": v}, "mm", sigma=np.ones(s.size))
    assert not any("custom weighting" in w for w in res.warnings)
    assert any("the supplied sigma values" in w for w in res.warnings)


def test_15_extreme_powers_are_stable():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert np.allclose(hill([0, 1, 1e40], 100, 1, 10), [0, 50, 100])
        assert np.allclose(four_parameter_logistic([0, 1e-100, 1, 1e100], 0, 100, 1, 10), [100, 100, 50, 0])
        assert np.allclose(four_parameter_logistic([0, 1e-100, 1, 1e100], 0, 100, 1, -10), [0, 0, 50, 100])


def test_15b_real_xls_file():
    from pathlib import Path

    path = Path(__file__).parent / "data" / "michaelis_menten.xls"
    df = read_data(path)
    assert len(df) > 5 and {"substrate", "rate"} <= set(df.columns)
    assert df.attrs["units"].get("substrate")
