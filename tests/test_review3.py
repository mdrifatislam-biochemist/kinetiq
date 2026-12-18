"""Cases from the third external QA review (commit edd9353). Each test reproduces one finding."""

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


@pytest.mark.parametrize("text", ["1 2", "5 4", "1_2", "inf", "-inf", "nan", "1e400"])
def test_1_2_never_silently_accept(text):
    for decimal in (None, ".", ","):
        assert to_number(text, decimal) is None


@pytest.mark.parametrize("text, expected", [("1 000", 1000.0), ("12 345,5", 12345.5), ("1\u00a0000", 1000.0)])
def test_1_space_thousands_still_work(text, expected):
    assert to_number(text) == expected


def test_1_space_typo_is_left_out_with_note(tmp_path):
    rows = "".join(f"{s},{'1 2' if i == 0 else v}\n" for i, (s, v) in enumerate(zip(S, V, strict=True)))
    df = read_data(write(tmp_path, "substrate (uM),rate (nmol/min)\n" + rows))
    assert len(df.dropna(subset=["rate"])) == 7 and any("'1 2'" in n for n in df.attrs["notes"])


def test_3_semicolon_dot_thousands_with_integer_rates(tmp_path):
    df = read_data(write(tmp_path, "substrate (nM);rate (nmol/min)\n500;1\n1.000;2\n2.000;3\n4.000;5\n"
                                   "8.000;7\n1.000.000;12\n"))
    assert df["substrate"].tolist() == [500, 1000, 2000, 4000, 8000, 1e6]
    assert not any("decimal comma" in n for n in df.attrs["notes"])


def test_4_excel_text_numbers_european(tmp_path):
    path = tmp_path / "data.xlsx"
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.append(["substrate (nM)", "rate (nmol/min)"])
    for s, v in [("500", "0,5"), ("1.000", "1,1"), ("2.000", "2,0"), ("5.000", "4,5"), ("10.000", "6,8"),
                 ("1.000.000,5", "11,9")]:
        ws.append([s, v])
    wb.save(path)
    df = read_data(path)
    assert df["substrate"].tolist() == [500, 1000, 2000, 5000, 10000, 1000000.5]
    assert df["rate"].tolist() == [0.5, 1.1, 2.0, 4.5, 6.8, 11.9]


def test_5_ambiguous_dot_values_are_never_read_silently(tmp_path):
    # 1.125 next to decimal commas: written the file's way it is 1125 (as review 2 asked for 1.000),
    # but it could also be a dot decimal, so the reading must be stated.
    df = read_data(write(tmp_path, "substrate (uM);rate (nmol/min)\n0,5;1.125\n1,0;1.958\n2,0;3.480\n"
                                   "4,0;5.434\n8,0;7.096\n16,0;8.905\n"))
    assert df["substrate"].tolist() == [0.5, 1, 2, 4, 8, 16]
    assert df["rate"].tolist() == [1125, 1958, 3480, 5434, 7096, 8905]
    note = next(n for n in df.attrs["notes"] if "could mean" in n)
    assert "'1.125'" in note and "1.125" in note and "1125" in note


def test_5b_ambiguous_dot_alone_is_a_decimal_with_note(tmp_path):
    df = read_data(write(tmp_path, "substrate (uM);rate (nmol/min)\n1;1.125\n2;1.958\n4;3.480\n"))
    assert df["rate"].tolist() == [1.125, 1.958, 3.48]
    assert any("could mean" in n for n in df.attrs["notes"])


def test_6_quoted_decimal_commas_in_comma_file(tmp_path):
    df = read_data(write(tmp_path, '"dose (nM)","response (%)"\n"0,01","99,5"\n"0,03","97,3"\n"0,1","90,2"\n'))
    assert df["dose"].tolist() == [0.01, 0.03, 0.1] and df["response"].tolist() == [99.5, 97.3, 90.2]


def test_6b_comma_file_thousands_still_thousands(tmp_path):
    df = read_data(write(tmp_path, 'substrate (nM),rate\n500,1.1\n"1,000",2.0\n"2,000",3.4\n'))
    assert df["substrate"].tolist() == [500, 1000, 2000]


@pytest.mark.parametrize("encoding", ["utf-16-be", "utf-16-le"])
def test_7_utf16_without_bom(tmp_path, encoding):
    path = tmp_path / "data.csv"
    path.write_bytes(("substrate (µM),rate (nmol/min)\n" + "".join(f"{s},{v}\n" for s, v in zip(S, V, strict=True)))
                     .encode(encoding))
    assert read_data(path)["rate"].tolist() == V


def test_8_horizontal_merge_in_data_row_not_duplicated(tmp_path):
    path = tmp_path / "data.xlsx"
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.append(["substrate (uM)", "rep1", "rep2", "rep3"])
    for s, v in zip(S, V, strict=True):
        ws.append([s, v, v, v])
    ws.merge_cells("B5:C5")
    wb.save(path)
    df = read_data(path)
    assert len(df) == 3 * len(S) - 1


def test_9_merged_title_over_two_columns(tmp_path):
    path = tmp_path / "data.xlsx"
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.append(["Inhibitor (uM)", None])
    ws.append(["substrate", "rate"])
    for s, v in zip(S, V, strict=True):
        ws.append([s, v])
    ws.merge_cells("A1:B1")
    wb.save(path)
    assert read_data(path)["rate"].tolist() == V


@pytest.mark.parametrize("header", ["substrate (uM),Rep1,rep1,rep2",
                                    "substrate (uM),rate_1 (uM/min),rate_1 (nmol/min),rate_2 (uM/min)"])
def test_10_duplicate_names_ignoring_case_and_units(tmp_path, header):
    rows = "".join(f"{s},{v},{v},{v}\n" for s, v in zip(S, V, strict=True))
    with pytest.raises(ValueError, match="more than once"):
        read_data(write(tmp_path, header + "\n" + rows))


def test_10b_replicates_with_different_units(tmp_path):
    rows = "".join(f"{s},{v},{v}\n" for s, v in zip(S, V, strict=True))
    with pytest.raises(ValueError, match="units"):
        read_data(write(tmp_path, "substrate (uM),rate_1 (uM/min),rate_2 (nmol/min)\n" + rows))


def test_11_uncached_formulas_explained(tmp_path):
    path = tmp_path / "data.xlsx"
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.append(["substrate (uM)", "rate"])
    for s, v in zip(S, V, strict=True):
        ws.append([s, f"={v}*1"])
    wb.save(path)
    notes = " ".join(read_data(path).attrs["notes"])
    assert "formula" in notes.lower() and "save" in notes.lower()
