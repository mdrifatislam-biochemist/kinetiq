"""Files as they come out of a lab: odd layouts, text cells, impossible values (QA review, section 2)."""

import numpy as np
import pandas as pd
import pytest

from kinetiq import compare_models, fit, read_data
from kinetiq.io import to_number
from kinetiq.methods import methods_text
from kinetiq.report import write_report

S = [0.5, 1, 2, 4, 8, 16, 32, 64]
V = [round(10 * s / (5 + s), 3) for s in S]


def write(tmp_path, text, name="data.csv"):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return path


def mm_csv(sep=",", rows=None):
    rows = rows or [(s, v) for s, v in zip(S, V, strict=True)]
    return f"substrate (uM){sep}rate (nmol/min)\n" + "".join(f"{s}{sep}{v}\n" for s, v in rows)


@pytest.mark.parametrize("text, expected", [
    ("0,5", 0.5), ("1.5", 1.5), ("-2", -2.0), ("1e-9", 1e-9), ("1,5E-3", 1.5e-3), ("1.234,5", 1234.5),
    ("1,234.5", 1234.5), ("\u22121", -1.0), (" 7 ", 7.0), ("nd", None), ("", None), ("<0.1", None),
    ("1.2o", None), (3, 3.0), (float("nan"), None),
])
def test_to_number(text, expected):
    assert to_number(text) == expected


def test_decimal_commas_with_semicolons(tmp_path):
    df = read_data(write(tmp_path, mm_csv(";").replace(".", ",")))
    assert df["rate"].tolist() == V
    assert any("decimal comma" in n for n in df.attrs["notes"])
    assert fit(df).params["Km"] == pytest.approx(5, rel=1e-3)


def test_decimal_commas_tab_separated(tmp_path):
    df = read_data(write(tmp_path, mm_csv("\t").replace(".", ","), "data.tsv"))
    assert df["substrate"].tolist() == S


@pytest.mark.parametrize("bad", ["nd", " ", "<0.1", "error"])
def test_text_in_rate_is_left_out_with_a_note(tmp_path, bad):
    rows = [(s, v) for s, v in zip(S, V, strict=True)]
    rows[3] = (S[3], bad)
    df = read_data(write(tmp_path, mm_csv(rows=rows)))
    res = fit(df)
    assert res.n == 7
    if bad.strip():
        assert any("left out" in n and bad.strip() in n for n in df.attrs["notes"])


def test_text_in_inhibitor_means_no_inhibitor(tmp_path):
    lines = ["substrate (uM),inhibitor (uM),rate"]
    for i in (0, 2, 5):
        for s in S:
            label = "control" if i == 0 else i
            lines.append(f"{s},{label},{10 * s / (5 * (1 + i / 2) + s):.4f}")
    df = read_data(write(tmp_path, "\n".join(lines)))
    assert (df["inhibitor"] == 0).sum() == len(S)
    assert any("taken as 0" in n for n in df.attrs["notes"])
    table, _ = compare_models(df, ["competitive", "noncompetitive"])
    assert table.iloc[0]["model"] == "competitive" and table.iloc[0]["n"] == 24


def test_duplicate_columns_explained(tmp_path):
    with pytest.raises(ValueError, match="both mean 'rate'"):
        read_data(write(tmp_path, "substrate,rate,v\n1,2,3\n2,3,4\n"))


def test_replicates_plus_average_explained(tmp_path):
    with pytest.raises(ValueError, match="Delete the 'rate' column"):
        read_data(write(tmp_path, "substrate,rate_1,rate_2,rate\n1,2,2,2\n2,3,3,3\n"))


def test_title_row_above_header(tmp_path):
    df = read_data(write(tmp_path, "Lab 3: enzyme kinetics\nGroup B\n" + mm_csv()))
    assert df["rate"].tolist() == V and df.attrs["units"]["substrate"] == "uM"
    assert any("row 3" in n for n in df.attrs["notes"])


def test_title_row_in_excel(tmp_path):
    path = tmp_path / "data.xlsx"
    rows = [["Lab 3 kinetics", None], ["substrate (uM)", "rate"]] + [[s, v] for s, v in zip(S, V, strict=True)]
    pd.DataFrame(rows).to_excel(path, header=False, index=False)
    assert read_data(path)["substrate"].tolist() == S


def test_empty_unit_brackets(tmp_path):
    df = read_data(write(tmp_path, mm_csv().replace("(uM)", "()")))
    assert "substrate" in df.columns and "substrate" not in df.attrs["units"]


def test_empty_replicate_cells_are_not_rows(tmp_path):
    text = "substrate,rate_1,rate_2,rate_3\n" + "".join(f"{s},{v},{v},\n" for s, v in zip(S, V, strict=True))
    df = read_data(write(tmp_path, text))
    assert len(df) == 2 * len(S)


@pytest.mark.parametrize("column, values, message", [
    ("dose", [-9, -8, -7, -6, -5, -4], "log10"),
    ("substrate", [-1, 1, 2, 4, 8, 16], "negative"),
    ("substrate", [0, 0, 0, 0, 0, 0], "All substrate"),
])
def test_impossible_concentrations(column, values, message):
    response = "response" if column == "dose" else "rate"
    data = {column: values, response: [90, 80, 50, 20, 10, 5]}
    with pytest.raises(ValueError, match=message):
        fit(data, "dose_response" if column == "dose" else "michaelis_menten")


def test_negative_rates_explained():
    with pytest.raises(ValueError, match="positive"):
        fit({"substrate": S, "rate": [-v for v in V]})


def test_models_compared_on_the_same_points():
    data = pd.DataFrame({"substrate": S * 2, "rate": V * 2, "inhibitor": [0] * 8 + [2] * 7 + [np.nan]})
    table, fitted = compare_models(data, ["competitive", "noncompetitive"])
    assert set(table["n"]) == {15}


@pytest.mark.parametrize("rates", [[0.0] * 8, V[:4]])
def test_report_survives_zero_rates_and_tiny_data(tmp_path, rates):
    data = {"substrate": S[:len(rates)], "rate": rates}
    table, fitted = compare_models(data, ["michaelis_menten", "hill"])
    results = [fitted[m] for m in table["model"] if m in fitted]
    write_report(results, tmp_path / "r.html", comparison=table)
    text = methods_text(results, table)
    assert "nan" not in text


def test_methods_text_skips_failed_models():
    data = {"substrate": S[:4], "inhibitor": [0, 2, 0, 2], "rate": V[:4]}
    table, fitted = compare_models(data, ["competitive", "mixed"])
    assert "error" in table and table["error"].notna().any()
    results = [fitted[m] for m in table["model"] if m in fitted]
    text = methods_text(results, table)
    assert "could not be fitted" in text
    assert "competitive and mixed" not in text


def test_methods_text_mentions_blanks_and_fixed_weights():
    data = {"substrate": [0, 0] + S, "rate": [0.01, 0.0] + V}
    res = fit(data, weights="1/y2", ci="profile")
    text = methods_text([res])
    assert "2 blanks at zero substrate excluded" in text and f"leaving {len(S)}" in text
    assert "held at their best-fit values" in text and "F distribution" in text
    assert "asymptotic standard error" in text


def test_report_records_checksum_of_upload(tmp_path):
    res = fit({"substrate": S, "rate": V})
    html = write_report([res], tmp_path / "r.html", source="upload.csv", sha256="abc123def4567890").read_text()
    assert "abc123def456" in html


def test_bootstrap_warns_with_too_few_degrees_of_freedom():
    dose = [0.1, 1, 10, 100, 1000]
    res = fit({"dose": dose, "response": [98, 90, 52, 11, 3]}, "dose_response", ci="bootstrap",
              bootstrap=50, seed=1)
    assert any("degrees of freedom" in w for w in res.warnings)


def test_warnings_name_the_app_setting_not_only_flags():
    rng = np.random.default_rng(0)
    s = np.repeat(S, 3)
    v = 10 * s / (5 + s) * (1 + 0.15 * rng.standard_normal(s.size))
    res = fit({"substrate": s, "rate": v})
    text = " ".join(res.warnings)
    if "scatter" in text:
        assert "Weighting setting in the app" in text
