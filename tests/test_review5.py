"""Cases from the fifth external QA review (commit 17b46f6). Each test reproduces one finding."""

import numpy as np
import openpyxl
import pandas as pd
import pytest
from click.testing import CliRunner

from kinetiq import compare_models, fit, read_data, write_report
from kinetiq.cli import main
from kinetiq.methods import methods_text
from kinetiq.models import MODEL_FAMILIES

MM = "examples/data/michaelis_menten.csv"


def write(tmp_path, text, name="data.csv"):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return path


@pytest.mark.parametrize("text, expected", [
    ('substrate (nM),rate (nmol/min)\n0.5,0.1\n1.500,0.3\n500,1.1\n"1,000",2.0\n"2,000",3.4\n"4,000",5.3\n'
     '"8,000",7.4\n', [0.5, 1.5, 500, 1000, 2000, 4000, 8000]),
    ("substrate (nM);rate (nmol/min)\n0,5;0,1\n1,500;0,3\n500;1,1\n1.000;2,0\n2.000;3,4\n4.000;5,3\n8.000;7,4\n",
     [0.5, 1.5, 500, 1000, 2000, 4000, 8000]),
    ("substrate (nM);rate (nmol/min)\n1.500;0.2\n1,000;2.0\n1,000,000;11.9\n", [1.5, 1000, 1e6]),
])
def test_1_one_locale_column_is_not_mixed(tmp_path, text, expected):
    df = read_data(write(tmp_path, text))
    assert df["substrate"].tolist() == expected
    assert not any("mixes" in n for n in df.attrs["notes"])


@pytest.mark.parametrize("value", [95, 1.0, 0.0, -0.5])
def test_2_confidence_must_be_a_fraction(value):
    df = read_data(MM)
    with pytest.raises(ValueError, match="between 0 and 1"):
        fit(df, "michaelis_menten", confidence=value)
    with pytest.raises(ValueError, match="between 0 and 1"):
        compare_models(df, MODEL_FAMILIES["kinetics"], confidence=value)


def test_2b_confidence_95_on_the_command_line(tmp_path):
    result = CliRunner().invoke(main, ["fit", MM, "--confidence", "95", "-o", str(tmp_path / "out")])
    assert result.exit_code != 0 and "0.95" in result.output
    assert not (tmp_path / "out" / "methods.txt").exists()


def _xlsx(tmp_path):
    path = tmp_path / "data.xlsx"
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Data"
    ws.append(["substrate (uM)", "rate (nmol/min)"])
    for s, v in [(0.5, 1.1), (1, 2.0), (2, 3.5), (4, 5.4), (8, 7.1), (16, 8.9)]:
        ws.append([s, v])
    wb.save(path)
    return path


def test_3_missing_sheet_and_corrupt_excel_give_clear_errors(tmp_path):
    path = _xlsx(tmp_path)
    with pytest.raises(ValueError, match="Data"):
        read_data(path, sheet="NoSuchSheet")
    bad = tmp_path / "bad.xlsx"
    bad.write_text("not an excel file")
    with pytest.raises(ValueError, match="Excel"):
        read_data(bad)
    for args in (["fit", str(path), "--sheet", "NoSuchSheet"], ["fit", str(bad)]):
        result = CliRunner().invoke(main, args + ["-o", str(tmp_path / "out")])
        assert result.exit_code == 1 and not isinstance(result.exception, (KeyError, OSError)), result.output
        assert "Traceback" not in result.output


def test_3b_sheet_number_on_command_line(tmp_path):
    assert len(read_data(_xlsx(tmp_path), sheet="1")) == 6  # the first sheet, counted from 1


def test_4_same_model_twice_is_fitted_once(tmp_path):
    table, fits = compare_models(read_data(MM), ["mm", "michaelis_menten", "hill"])
    assert table["model"].tolist().count("michaelis_menten") == 1 and len(table) == 2
    result = CliRunner().invoke(main, ["fit", MM, "-m", "mm", "-m", "michaelis_menten", "-o", str(tmp_path / "o")])
    assert result.exit_code == 0
    assert "Michaelis–Menten and Michaelis–Menten" not in (tmp_path / "o" / "methods.txt").read_text()


def test_5_app_comparison_table_shows_why_a_model_failed():
    from kinetiq.app import comparison_table
    df = pd.DataFrame({"substrate": [0.5, 1.0, 2.0], "rate": [1.109, 1.958, 3.48]})
    table, _ = compare_models(df, MODEL_FAMILIES["kinetics"])
    shown = comparison_table(table)
    text = shown.to_string()
    assert "nan" not in text.lower() and "2.0" not in shown["Parameters"].tolist()
    assert any("Need more than 3 data points" in str(v) for v in shown["Note"])


@pytest.mark.parametrize("kwargs", [dict(bootstrap=-10), dict(bootstrap=1), dict(ci="profile", bootstrap=100),
                                    dict(ci="asymptotic", bootstrap=100)])
def test_6_bootstrap_settings_are_checked(kwargs):
    with pytest.raises(ValueError, match="bootstrap"):
        fit(read_data(MM), "michaelis_menten", **kwargs)


def test_6b_negative_bootstrap_on_command_line(tmp_path):
    result = CliRunner().invoke(main, ["fit", MM, "--bootstrap", "-10", "-o", str(tmp_path / "out")])
    assert result.exit_code != 0


def test_7_methods_names_the_interval_when_no_standard_error():
    df = pd.DataFrame({"dose": [1.0, 1.0, 1.0, 10.0, 10.0, 10.0], "response": [80.0, 81.0, 79.0, 20.0, 21.0, 19.0]})
    res = fit(df, "dose_response", ci="profile")
    assert all(not np.isfinite(se) for se in res.stderr.values())
    assert "95% profile-likelihood confidence intervals" in methods_text([res])


def test_8_unranked_models_are_not_called_best(tmp_path):
    df = pd.DataFrame({"substrate": [0.5, 1.0, 2.0, 4.0], "rate": [1.109, 1.958, 3.48, 5.434]})
    table, fits = compare_models(df, MODEL_FAMILIES["kinetics"])
    assert not np.isfinite(table["akaike_weight"]).any()
    html = write_report([fits[m] for m in table["model"]], tmp_path / "r.html", comparison=table).read_text()
    assert 'class="best"' not in html
    from kinetiq.app import best_label
    assert best_label(table) != "Best model"
    assert best_label(compare_models(read_data(MM), MODEL_FAMILIES["kinetics"])[0]) == "Best model"
