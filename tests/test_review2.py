"""Cases from the second external QA review (35 lab-style files). Each test reproduces one finding."""

import numpy as np
import pandas as pd
import pytest
from click.testing import CliRunner

from kinetiq import compare_models, fit, read_data
from kinetiq.cli import main
from kinetiq.methods import methods_text

S = [0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0]
V = [1.109, 1.958, 3.48, 5.434, 7.096, 8.905, 10.405, 11.06]


def mm_rows(sep=",", dec="."):
    return "".join(f"{str(s).replace('.', dec)}{sep}{str(v).replace('.', dec)}\n" for s, v in zip(S, V, strict=True))


def test_1_cp1252_file_with_micro_sign(tmp_path):
    path = tmp_path / "data.csv"
    path.write_bytes(("substrate (µM),rate (nmol/min)\n" + mm_rows()).encode("cp1252"))
    assert len(path.read_bytes()) % 2 == 0 or True
    df = read_data(path)
    assert df["substrate"].tolist() == S and df.attrs["units"]["substrate"] == "µM"


def test_1b_utf16_file_still_read(tmp_path):
    path = tmp_path / "data.csv"
    path.write_bytes(("substrate (µM)\trate\n" + mm_rows("\t")).encode("utf-16"))
    assert read_data(path)["rate"].tolist() == V


def test_2_thousands_separators_in_comma_file(tmp_path):
    path = tmp_path / "data.csv"
    doses = ["500", "1,000", "2,000", "4,000", "8,000", "16,000", "32,000", "1,000,000"]
    path.write_text("substrate (nM),rate (nmol/min)\n"
                    + "".join(f'"{d}","{v:.2f}"\n' for d, v in zip(doses, V, strict=True)))
    assert read_data(path)["substrate"].tolist() == [500, 1000, 2000, 4000, 8000, 16000, 32000, 1e6]


def test_2b_decimal_commas_still_work_in_semicolon_file(tmp_path):
    path = tmp_path / "data.csv"
    path.write_text("substrate (uM);rate\n" + mm_rows(";", ","))
    assert read_data(path)["rate"].tolist() == V


def test_2c_thousands_dots_in_semicolon_decimal_comma_file(tmp_path):
    path = tmp_path / "data.csv"
    path.write_text("substrate (nM);rate\n500;1,5\n1.000;2,5\n2.000;3,25\n")
    df = read_data(path)
    assert df["substrate"].tolist() == [500, 1000, 2000] and df["rate"].tolist() == [1.5, 2.5, 3.25]


def test_3_semicolon_file_with_commas_in_title(tmp_path):
    path = tmp_path / "data.csv"
    path.write_text("Lab 3, Enzyme Kinetics, Group B, Bench 4, Oct 12\n"
                    "Date: 2026-10-12, Temp: 25 C, Buffer: Tris-HCl, pH 7.4\n"
                    "substrate (uM);rate (nmol/min)\n" + mm_rows(";", ","))
    assert read_data(path)["rate"].tolist() == V


def _xlsx(path, build):
    import openpyxl

    wb = openpyxl.Workbook()
    build(wb.active)
    wb.save(path)


def test_4_merged_inhibitor_cells_are_filled(tmp_path):
    path = tmp_path / "data.xlsx"
    levels = [0, 5, 15]

    def build(ws):
        ws.append(["inhibitor (uM)", "substrate (uM)", "rate"])
        row = 2
        for i in levels:
            for s in S:
                ws.append([i if s == S[0] else None, s, 100 * s / (10 * (1 + i / 8) + s)])
            ws.merge_cells(start_row=row, start_column=1, end_row=row + len(S) - 1, end_column=1)
            row += len(S)

    _xlsx(path, build)
    df = read_data(path)
    assert sorted(df["inhibitor"].unique()) == levels
    assert (df["inhibitor"] == 5).sum() == len(S)
    assert any("merged" in n.lower() for n in df.attrs["notes"])


def test_6_merged_group_header_above_replicates(tmp_path):
    path = tmp_path / "data.xlsx"

    def build(ws):
        ws.append(["BIOL 101 Enzyme Kinetics Lab", None, None, None])
        ws.append([None, "Rate (nmol/min)", None, None])
        ws.append(["substrate (uM)", "rep1", "rep2", "rep3"])
        for s, v in zip(S, V, strict=True):
            ws.append([s, v, v * 1.01, v * 0.99])
        ws.merge_cells("A1:D1")
        ws.merge_cells("B2:D2")

    _xlsx(path, build)
    df = read_data(path)
    assert len(df) == 3 * len(S) and df.attrs["units"].get("rate") == "nmol/min"


def test_5_no_false_bound_warning_in_molar_units():
    rng = np.random.default_rng(2)
    dose = np.logspace(-11, -6, 12)
    resp = 5 + 95 / (1 + (dose / 2e-9) ** 1.3) * (1 + 0.04 * rng.standard_normal(12))
    res = fit({"dose": dose, "response": resp}, "dose_response")
    assert not any("bound" in w for w in res.warnings)
    s = np.array(S) * 1e-6
    v = 1.2e-8 * s / (5e-6 + s) * (1 + 0.02 * np.sin(np.arange(8)))
    res = fit({"substrate": s, "rate": v})
    assert not any("bound" in w for w in res.warnings)


def test_7_inhibitor_control_keeps_rate_notes(tmp_path):
    path = tmp_path / "data.csv"
    lines = ["substrate (uM),inhibitor (uM),rate"]
    for i in (0, 5):
        for s, v in zip(S, V, strict=True):
            lines.append(f"{s},{'control' if i == 0 else i},{v / (1 + i / 10):.3f}")
    lines[4] = lines[4].rsplit(",", 1)[0] + ",nd"
    path.write_text("\n".join(lines))
    notes = " ".join(read_data(path).attrs["notes"])
    assert "'nd'" in notes and "taken as 0" in notes


def test_8_duplicate_replicate_headers(tmp_path):
    path = tmp_path / "data.csv"
    rows = "".join(f"{s},{v},{v},{v}\n" for s, v in zip(S, V, strict=True))
    path.write_text("substrate (uM),rep1,rep1,rep2\n" + rows)
    with pytest.raises(ValueError, match="rep1"):
        read_data(path)


def test_9_all_zero_rates_explained():
    with pytest.raises(ValueError, match="All rates are 0"):
        fit({"substrate": S, "rate": [0.0] * 8})


def test_9b_constant_response_explained():
    with pytest.raises(ValueError, match="same at every"):
        fit({"dose": S, "response": [50.0] * 8}, "dose_response")


def test_11_header_after_many_metadata_lines(tmp_path):
    path = tmp_path / "data.csv"
    path.write_text("".join(f"Meta line {i}: value {i}\n" for i in range(18))
                    + "substrate (uM),rate (nmol/min)\n" + mm_rows())
    assert read_data(path)["rate"].tolist() == V


def test_12_cli_does_not_print_nan_weight(tmp_path):
    path = tmp_path / "data.csv"
    path.write_text("substrate (uM),rate\n" + "".join(f"{s},{v}\n" for s, v in list(zip(S, V, strict=True))[:4]))
    result = CliRunner().invoke(main, ["fit", str(path), "--out", str(tmp_path / "out")])
    assert result.exit_code == 0, result.output
    assert "weight nan" not in result.output.lower() and "too few data points" in result.output.lower()


def test_13_no_usable_rows_message(tmp_path):
    path = tmp_path / "data.csv"
    path.write_text("substrate,rate\n0.5 uM,1.1 nmol/min\n1 uM,2 nmol/min\n2 uM,3 nmol/min\n")
    result = CliRunner().invoke(main, ["fit", str(path), "--out", str(tmp_path / "out")])
    assert result.exit_code != 0
    assert "All substrate concentrations are 0" not in result.output
    assert "no rows" in result.output.lower() or "numbers" in result.output.lower()


def test_14_no_akaike_weight_when_other_models_have_no_aicc():
    s = [1.0, 2.0, 4.0, 8.0, 16.0]
    v = [10 * x**3 / (4**3 + x**3) for x in s]
    table, fitted = compare_models({"substrate": s, "rate": v}, ["michaelis_menten", "hill", "substrate_inhibition"])
    assert not np.isfinite(table["akaike_weight"]).any()
    results = [fitted[m] for m in table["model"] if m in fitted]
    text = methods_text(results, table)
    assert "Akaike weight 1.00" not in text and "could not be ranked" in text


@pytest.mark.parametrize("level, label", [(0.975, "97.5%"), (0.995, "99.5%"), (0.95, "95%")])
def test_15_confidence_level_not_rounded(level, label):
    res = fit({"substrate": S, "rate": V}, confidence=level)
    assert f"{label} asymptotic" in methods_text([res])
    assert f"ci{label[:-1]}_low" in res.to_frame().columns


def test_16_exact_ties_mentioned():
    data = {"substrate": S * 2, "inhibitor": [0.0] * 8 + [5.0] * 8, "rate": V + [v / 1.5 for v in V]}
    table, fitted = compare_models(data, ["competitive", "noncompetitive"])
    table.loc[1, "delta_AICc"] = 0.0  # force an exact tie
    results = [fitted[m] for m in table["model"] if m in fitted]
    assert "could not clearly distinguish it from the" in methods_text(results, table)
    assert "(equal AICc)" in methods_text(results, table)


def test_17_no_interval_lead_in_when_nothing_determined():
    data = {"dose": S, "response": [50.0, 50.0, 50.1, 49.9, 50.0, 50.1, 49.9, 50.0]}
    res = fit(data, "dose_response")
    text = methods_text([res])
    if all(not np.isfinite(se) for se in res.stderr.values()):
        assert "± asymptotic standard error" not in text


def test_18_multisheet_hint(tmp_path):
    path = tmp_path / "data.xlsx"
    with pd.ExcelWriter(path) as xw:
        pd.DataFrame({"Lab notebook": ["notes here"]}).to_excel(xw, sheet_name="Notes", index=False)
        pd.DataFrame({"substrate (uM)": S, "rate": V}).to_excel(xw, sheet_name="Kinetics", index=False)
    notes = " ".join(read_data(path).attrs["notes"])
    assert "Kinetics" in notes and "sheet" in notes.lower()


def test_18_single_inhibitor_level_explained():
    data = {"substrate": S, "inhibitor": [10.0] * 8, "rate": V}
    with pytest.raises(ValueError, match="two or more inhibitor"):
        fit(data, "uncompetitive")


def test_18_header_only_file_keeps_columns(tmp_path):
    path = tmp_path / "data.csv"
    path.write_text("substrate (uM),rate (nmol/min)\n")
    assert {"substrate", "rate"} <= set(read_data(path).columns)
