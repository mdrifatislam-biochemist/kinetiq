"""Cases from the fourth external QA review (commit 3386184). Each test reproduces one finding."""

import openpyxl
import pytest

from kinetiq import read_data
from kinetiq.io import to_number

S = [0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0]
V = [1.109, 1.958, 3.48, 5.434, 7.096, 8.905, 10.405, 11.06]


def write(tmp_path, text, name="data.csv"):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return path


def test_1a_mixed_marks_in_one_column_are_decimals(tmp_path):
    df = read_data(write(tmp_path, "substrate (uM);rate (nmol/min)\n0,5;1,109\n1,0;1.958\n2,0;3,480\n4,0;5,434\n"
                                   "8,0;7,096\n16,0;8,905\n"))
    assert df["rate"].tolist() == [1.109, 1.958, 3.48, 5.434, 7.096, 8.905]
    notes = " ".join(df.attrs["notes"])
    assert "mixes" in notes and "read as 1109" not in notes


def test_1b_one_dot_decimal_in_comma_column(tmp_path):
    df = read_data(write(tmp_path, "substrate (uM);rate (nmol/min)\n0,5;1,1\n1,000;1,9\n1.5;2,8\n2,000;3,5\n"
                                   "4,000;5,4\n8,000;7,1\n"))
    assert df["substrate"].tolist() == [0.5, 1.0, 1.5, 2.0, 4.0, 8.0]
    assert any("mixes" in n for n in df.attrs["notes"])


def test_1c_excel_numbers_with_mixed_text(tmp_path):
    path = tmp_path / "data.xlsx"
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.append(["substrate (uM)", "rate (nmol/min)"])
    for s, v in [(0.5, 1.109), (1.0, "1.958"), (2.0, "3,480"), (4.0, 5.434), (8.0, 7.096), (16.0, 8.905)]:
        ws.append([s, v])
    wb.save(path)
    df = read_data(path)
    assert df["rate"].tolist() == [1.109, 1.958, 3.48, 5.434, 7.096, 8.905]
    assert not any("'3,480' was read as 3480" in n for n in df.attrs["notes"])


@pytest.mark.parametrize("text, decimal", [("1,500e-9", None), ("1.500e-9", None), ("1.500e-9", ","),
                                           ("1,500e-9", ",")])
def test_2_scientific_notation_never_has_thousands(text, decimal):
    assert to_number(text, decimal) in (None, 1.5e-9)
    assert to_number("1,500e-9", ".") is None


def test_2b_scientific_notation_in_files(tmp_path):
    df = read_data(write(tmp_path, "substrate (M);rate (nmol/min)\n5,0e-7;1.1\n1,000e-6;2.0\n2.000e-6;3.5\n"
                                   "4.0e-6;5.4\n8.0e-6;7.1\n1.6e-5;8.9\n"))
    assert df["substrate"].tolist() == [5e-7, 1e-6, 2e-6, 4e-6, 8e-6, 1.6e-5]
    df = read_data(write(tmp_path, 'substrate (M),rate (nmol/min)\n5.0e-7,1.1\n"1,000e-6",2.0\n2.0e-6,3.5\n'
                                   "4.0e-6,5.4\n8.0e-6,7.1\n1.6e-5,8.9\n"))
    assert df["substrate"].tolist() == [5e-7, 1e-6, 2e-6, 4e-6, 8e-6, 1.6e-5]


@pytest.mark.parametrize("text", ["0 500", "-0 500", "00 500"])
def test_3_leading_zero_space_is_a_typo(text):
    assert to_number(text) is None


def test_4_unit_from_unrelated_title_is_not_inherited(tmp_path):
    path = tmp_path / "data.xlsx"
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.append(["Inhibitor (uM)", None])
    ws.append(["substrate", "rate"])
    for s, v in zip(S, V, strict=True):
        ws.append([s, v])
    ws.merge_cells("A1:B1")
    wb.save(path)
    assert read_data(path).attrs["units"] == {}
    df = read_data(write(tmp_path, "Rate (nmol/min)\nsubstrate,rate\n" + "".join(f"{s},{v}\n" for s, v in
                                                                               zip(S, V, strict=True))))
    assert "substrate" not in df.attrs["units"]  # the title is above substrate, but is not its unit


def test_4b_unit_over_replicates_still_inherited(tmp_path):
    path = tmp_path / "data.xlsx"
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.append(["Substrate (uM)", "Rate (nmol/min)", None])
    ws.append([None, "rep1", "rep2"])
    for s, v in zip(S, V, strict=True):
        ws.append([s, v, v])
    ws.merge_cells("A1:A2")
    ws.merge_cells("B1:C1")
    wb.save(path)
    assert read_data(path).attrs["units"] == {"substrate": "uM", "rate": "nmol/min"}


@pytest.mark.parametrize("text", [
    '"substrate (nM; pH 7.4)",rate (nmol/min)\n"500",1\n"1,000",2\n"2,000",3\n"4,000",5\n"8,000",7\n"16,000",9\n',
    '"Experiment 1\nBuffer: Tris; pH 7.4\nGroup A"\nsubstrate (nM),rate (nmol/min)\n500,1\n"1,000",2\n"2,000",3\n'
    '"4,000",5\n"8,000",7\n"16,000",9\n'])
def test_5_semicolon_in_quotes_does_not_change_delimiter(tmp_path, text):
    df = read_data(write(tmp_path, text))
    assert df["substrate"].tolist() == [500, 1000, 2000, 4000, 8000, 16000]


def test_6_equivalent_replicate_units(tmp_path):
    rows = "".join(f"{s},{v},{v}\n" for s, v in zip(S, V, strict=True))
    df = read_data(write(tmp_path, "substrate (uM),rate_1 (uM/min),rate_2 (\u00b5M/min)\n" + rows))
    assert len(df) == 2 * len(S)


def test_7_trailing_decimal_comma(tmp_path):
    df = read_data(write(tmp_path, "substrate (nM);rate (nmol/min)\n500;1,\n1.000;2,\n2.000;3,\n4.000;5,\n"
                                   "8.000;7,\n16.000;9,\n"))
    assert df["rate"].tolist() == [1, 2, 3, 5, 7, 9]
    assert df["substrate"].tolist() == [500, 1000, 2000, 4000, 8000, 16000]


def test_8_empty_merged_cells_give_no_note(tmp_path):
    path = tmp_path / "data.xlsx"
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.append(["substrate (uM)", "rate (nmol/min)"])
    for s, v in zip(S, V, strict=True):
        ws.append([s, v])
    ws.merge_cells("A20:B22")
    wb.save(path)
    assert not any("erged" in n for n in read_data(path).attrs["notes"])
