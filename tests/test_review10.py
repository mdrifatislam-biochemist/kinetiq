"""Cases from the tenth external QA review (commit 3dface8). Each test reproduces one finding."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import kinetiq
from kinetiq.methods import methods_text

ROOT = Path(__file__).resolve().parent.parent
MINUS = "\u2212"


# Problem 1: changing a unit after Analyse left old units in the figures and downloads, unflagged.
def test_1_changing_a_unit_marks_the_results_out_of_date():
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    script = ("import pandas as pd, streamlit as st\n"
              "import kinetiq.app as app\n"
              "original = st.data_editor\n"
              "st.data_editor = lambda df, **k: pd.DataFrame({'substrate': [0.5, 1, 2, 5, 10, 20, 50.0],"
              " 'rate': [2.1, 3.7, 5.9, 8.4, 10.0, 11.1, 11.9]})\n"
              "st.session_state.setdefault('data_mode', 'Type or paste it')\n"
              "try:\n    app.main()\nfinally:\n    st.data_editor = original\n")
    at = AppTest.from_string(script).run(timeout=60)
    at.sidebar.button[0].click().run(timeout=120)
    assert not any("changed" in i.value for i in at.info)
    [t for t in at.text_input if t.label == "Concentration unit"][0].set_value("mM").run(timeout=60)
    assert any("data or settings changed" in i.value for i in at.info)


# Problem 2: ASCII hyphens for negative AICc and interval bounds.
def test_2_negative_numbers_use_a_true_minus(tmp_path):
    from kinetiq.app import _fmt, comparison_table

    df = kinetiq.read_data(ROOT / "examples" / "data" / "michaelis_menten.csv")
    comparison, _ = kinetiq.compare_models(df, ["michaelis_menten", "hill"])
    comparison["AICc"] = -abs(comparison["AICc"])
    assert all(v.startswith(MINUS) for v in comparison_table(comparison)["AICc"])
    assert _fmt(-28.81, "{:.2f}") == f"{MINUS}28.81"
    df = kinetiq.read_data(ROOT / "examples" / "data" / "dose_response.csv")
    res = kinetiq.fit(df, "dose_response")
    res.params["bottom"] = -abs(res.params["bottom"]) - 1
    html = kinetiq.write_report([res], tmp_path / "r.html").read_text(encoding="utf-8")
    assert f"<td>{MINUS}" in html and "<td>-" not in html


# Problem 3: the "No file yet?" hint stayed after a file was uploaded.
def test_3_template_hint_only_before_upload():
    import inspect

    from kinetiq import app

    source = inspect.getsource(app.data_input)
    hint = source.index("No file yet?")
    assert source.rfind("if upload is None:", 0, hint) > source.rfind("st.sidebar.file_uploader", 0, hint)


# Problem 4: raw 'hill_slope' in the methods text; no unit in the "far above" warning.
def test_4_methods_text_uses_readable_names():
    df = kinetiq.read_data(ROOT / "examples" / "data" / "dose_response.csv")
    text = methods_text([kinetiq.fit(df, "dose_response")], None, df.attrs["units"])
    assert "hill_slope" not in text and "Hill slope = " in text


def test_4_warnings_name_the_unit():
    s = np.array([1, 2, 5, 10, 20, 50.0] * 3)
    i = np.repeat([0, 50, 200.0], 6)
    v = 30 * s / (5 + s) * (1 + np.random.default_rng(2).normal(0, 0.01, s.size))
    df = pd.DataFrame({"substrate (mM)": s, "inhibitor (nM)": i, "rate (nmol/min)": v})
    path = Path(__import__("tempfile").mkdtemp()) / "no_effect.csv"
    df.to_csv(path, index=False)
    data = kinetiq.read_data(path)
    text = " ".join(kinetiq.fit(data, "mixed").warnings)
    assert "far above the highest tested inhibitor concentration" in text and "nM" in text
