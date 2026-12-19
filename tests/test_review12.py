"""Cases from the twelfth external QA review (commit 407c3ae, pre-release). Each test reproduces one finding."""

import json
import re
from pathlib import Path

import numpy as np
import pytest

import kinetiq

ROOT = Path(__file__).resolve().parent.parent


# Problem 1: Streamlit 1.40-1.48 cannot run the app (width="stretch" arrived in 1.49).
def test_1_streamlit_lower_bound_supports_the_app():
    text = (ROOT / "pyproject.toml").read_text(encoding="utf-8")  # (tomllib needs Python 3.11)
    for name in ("app", "desktop", "dev"):
        line = next(line for line in text.splitlines() if line.startswith(f"{name} = ["))
        assert '"streamlit>=1.49"' in line, line
    assert "streamlit>=1.49" in (ROOT / "environment.yml").read_text(encoding="utf-8")


# Problem 2 (could change fitted numbers): 'N/A' in the inhibitor column was read as 0.
@pytest.mark.parametrize("marker", ["N/A", "na", "-", "—"])
def test_2_missing_markers_are_not_controls(tmp_path, marker):
    path = tmp_path / "inh.csv"
    path.write_text("substrate,inhibitor,rate\n1,0,2\n2,0,3.5\n5,0,5.5\n1,5,1\n2,5,2\n5,5,3\n"
                    f"10,{marker},4\n", encoding="utf-8")
    df = kinetiq.read_data(path)
    assert np.isnan(df["inhibitor"].iloc[-1])
    assert any(repr(marker) in n for n in df.attrs["notes"])


# Problem 3: the ADH example swapped substrate and inhibitor.
def test_3_adh_example_description_matches_the_file():
    from kinetiq.app import EXAMPLES

    note = next(v[2] for k, v in EXAMPLES.items() if "ADH" in k)
    header = (ROOT / "validation" / "data" / "adh_wratten1963_fig3.csv").read_text(encoding="utf-8")
    assert "substrate = NADH, inhibitor = NAD+" in header
    assert "NAD⁺ inhibits competitively against NADH" in note


# Problem 4: `kinetiq app` listened on every network address, not only this computer.
def test_4_app_listens_only_on_this_computer(monkeypatch):
    from click.testing import CliRunner

    from kinetiq import cli

    calls = []
    import subprocess

    monkeypatch.setattr(subprocess, "call", lambda cmd: calls.append(cmd) or 0)
    CliRunner().invoke(cli.main, ["app", "--no-browser"])
    cmd = calls[0]
    assert cmd[cmd.index("--server.address") + 1] == "127.0.0.1"


# Problem 5: the Colab notebook used the old wording and 2 decimals.
def test_5_colab_notebook_wording():
    nb = json.loads((ROOT / "notebooks" / "kinetiq_colab.ipynb").read_text(encoding="utf-8"))
    text = "".join("".join(c["source"]) for c in nb["cells"])
    assert "probability that this is the best" not in text and "share of the evidence" in text
    assert ":.3f" in text and "methods.txt" in text


# Problem 7: validation table with mixed decimals for Akaike weights.
def test_7_validation_table_uses_three_decimals():
    text = (ROOT / "validation" / "README.md").read_text(encoding="utf-8")
    rows = [line for line in text.splitlines() if "adh_" in line and line.startswith("|")]
    weights = re.findall(r"(?:competitive|mixed) \((\d\.\d+)|; mixed (\d\.\d+)\)", " ".join(rows))
    weights = [a or b for a, b in weights]
    assert weights and all(len(w.split(".")[1]) == 3 for w in weights)


# Round 13, problem 1 (changed fitted numbers): the text 'nan' in the inhibitor column was taken as 0.
@pytest.mark.parametrize("marker", ["nan", "NaN", " nan "])
def test_r13_1_nan_text_is_not_a_control(tmp_path, marker):
    path = tmp_path / "inh.csv"
    path.write_text("substrate,inhibitor,rate\n1,0,10\n2,0,18\n5,0,33\n10,0,50\n1,5,6\n2,5,12\n5,5,24\n10,5,38\n"
                    f"20,{marker},30\n", encoding="utf-8")
    df = kinetiq.read_data(path)
    assert np.isnan(df["inhibitor"].iloc[-1]) and kinetiq.fit(df, "competitive").n == 8
    assert not any("taken as 0" in n for n in df.attrs["notes"])


# Round 13, problem 2: compare_models dropped the units from the warnings.
def test_r13_2_compare_models_keeps_units_in_warnings():
    df = kinetiq.read_data(ROOT / "examples" / "data" / "competitive_inhibition.csv")
    _, fitted = kinetiq.compare_models(df, ["competitive", "mixed"])
    far = [w for w in fitted["mixed"].warnings if "far above" in w]
    assert far and "µM" in far[0]


# Round 13, problem 3: the notebook blamed "too few points" when only one model could be fitted.
def test_r13_3_colab_names_the_real_reason():
    nb = json.loads((ROOT / "notebooks" / "kinetiq_colab.ipynb").read_text(encoding="utf-8"))
    text = "".join("".join(c["source"]) for c in nb["cells"])
    assert "could not be compared" in text


def _read(tmp_path, text):
    path = tmp_path / "data.csv"
    path.write_text(text, encoding="utf-8")
    return kinetiq.read_data(path)


# Round 14, problem 1: '#N/A' in the first column was taken for a comment line and dropped silently.
@pytest.mark.parametrize("error", ["#N/A", "#DIV/0!", "#VALUE!", " #N/A"])
def test_r14_1_excel_errors_are_not_comment_lines(tmp_path, error):
    df = _read(tmp_path, f"# a real comment\nsubstrate,rate\n1,10\n2,18\n5,33\n{error},99\n")
    assert len(df) == 4 and any(error.strip() in n for n in df.attrs["notes"])


# Round 14, problem 2: an empty concentration was left out without a note.
@pytest.mark.parametrize("columns", ["substrate,rate", "concentration,response"])
def test_r14_2_empty_concentration_is_reported(tmp_path, columns):
    df = _read(tmp_path, f"{columns}\n1,10\n2,18\n,42\n5,33\n")
    assert any("no " in n and "concentration" in n for n in df.attrs["notes"])


# Round 14, problem 3: row numbers in notes did not count comment lines.
def test_r14_3_notes_use_the_file_line_numbers(tmp_path):
    df = _read(tmp_path, "# comment line\nsubstrate,rate\n1,10\n2,18\n5,nd\n")
    assert any("row 5 'rate'" in n for n in df.attrs["notes"])


# Round 14, problem 4: empty inhibitor cells counted once per replicate column.
def test_r14_4_inhibitor_cells_counted_once(tmp_path):
    df = _read(tmp_path, "substrate,inhibitor,rate_1,rate_2\n1,,10,11\n2,,18,19\n5,10,20,21\n10,10,33,34\n")
    assert any(n.startswith("2 cells in the inhibitor column") for n in df.attrs["notes"])


# Round 15, problem 1: an unreadable concentration hid the note about an empty one.
def test_r15_1_empty_concentration_reported_next_to_unreadable_one(tmp_path):
    df = _read(tmp_path, "substrate,rate\n#N/A,\n,10\n1,2\n5,7\n10,9\n50,11\n")
    notes = " ".join(df.attrs["notes"])
    assert "'#N/A'" in notes and "1 row has no substrate concentration" in notes


# Round 15, problem 2: a row without any measured rate was counted as an inhibitor control.
def test_r15_2_unmeasured_rows_are_not_counted_as_controls(tmp_path):
    df = _read(tmp_path, "substrate (uM),inhibitor (uM),rate_1,rate_2\n1,,2.0,2.1\n5,,\n10,5,5.0,5.2\n50,5,9.0,9.1\n")
    assert any(n.startswith("1 cell in the inhibitor column") for n in df.attrs["notes"])
