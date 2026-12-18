"""The Streamlit app (``kinetiq app``), tested headlessly with Streamlit's AppTest."""

from pathlib import Path

import pytest

pytest.importorskip("streamlit")
from streamlit.testing.v1 import AppTest  # noqa: E402

from kinetiq.app import EXAMPLES, equivalent_command, example_path  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = str(ROOT / "app" / "streamlit_app.py")


def _app():
    return AppTest.from_file(SCRIPT, default_timeout=120).run()


def _markdown(at):
    return " ".join(m.value for m in at.markdown)


def _radio(at, label):
    return next(r for r in at.sidebar.radio if r.label == label)


def test_start_page_explains_what_to_do():
    at = _app()
    assert not at.exception
    assert "upload a file, choose an example" in at.info[0].value


@pytest.mark.parametrize("example", list(EXAMPLES))
def test_every_example_runs(example):
    at = _app()
    _radio(at, "Where is your data?").set_value("Try an example").run()
    at.sidebar.selectbox[0].set_value(example).run()
    at.sidebar.button[0].click().run()
    assert not at.exception
    assert not at.error
    assert len(at.tabs) >= 1
    assert any(b.label == "Full report (HTML)" for b in at.get("download_button"))


def test_adh_example_matches_validation():
    at = _app()
    _radio(at, "Where is your data?").set_value("Try an example").run()
    at.sidebar.selectbox[0].set_value(next(k for k in EXAMPLES if "ADH" in k)).run()
    _radio(at, "Confidence intervals").set_value("profile").run()
    at.sidebar.button[0].click().run()
    assert "Best model</div><div class=\"kq-value\">Competitive inhibition" in _markdown(at)
    table = next(d.value for d in at.dataframe if "Parameter" in d.value.columns)
    ki = table[table["Parameter"] == "Ki"].iloc[0]
    assert ki["Estimate"] == "0.598"
    assert ki["95% CI"] == "0.516 – 0.696"


def test_typed_data_runs_and_changed_settings_ask_for_rerun():
    at = _app()
    _radio(at, "Where is your data?").set_value("Type or paste it").run()
    assert "Fill in the measured values" in at.info[0].value
    s = [0.5, 1, 2, 5, 10, 20, 50]  # the template's substrate column; fill in the rates
    noise = [1.02, 0.97, 1.01, 0.99, 1.03, 0.98, 1.0]
    edits = {"edited_rows": {i: {"rate": 10 * x / (4 + x) * e} for i, (x, e) in enumerate(zip(s, noise, strict=True))},
             "added_rows": [], "deleted_rows": []}
    at.session_state["editor_kinetics"] = edits
    at.run()
    # Older Streamlit test runners forget table edits between runs; a browser keeps them.
    at.session_state["editor_kinetics"] = edits
    at.sidebar.button[0].click().run()
    assert not at.exception and not at.error
    assert "Best model</div><div class=\"kq-value\">Michaelis" in _markdown(at)
    at.session_state["editor_kinetics"] = edits
    _radio(at, "Weighting").set_value("1/y2").run()
    assert any("settings changed" in i.value for i in at.info)


def test_wrong_columns_give_plain_message():
    at = AppTest.from_string(
        "import pandas as pd\n"
        "from kinetiq.app import check_columns\n"
        "import streamlit as st\n"
        "st.write(check_columns(pd.DataFrame({'time': [1], 'absorbance': [2]})))\n").run()
    assert "could not find the columns" in at.markdown[0].value


def test_example_files_are_found():
    for filename, folder, _ in EXAMPLES.values():
        assert example_path(filename, folder).exists()


def test_equivalent_command():
    cfg = dict(models=["competitive"], weights="1/y2", ci="bootstrap", bootstrap=500, seed=3, confidence=0.95)
    assert equivalent_command("my data.csv", cfg) == (
        "kinetiq fit 'my data.csv' --model competitive --weights 1/y2 --ci bootstrap --bootstrap 500 --seed 3")


def test_templates_and_empty_template_message():
    import io

    import pandas as pd

    from kinetiq.app import CSV_TEMPLATES, check_columns
    from kinetiq.io import normalise_columns

    for filename, content in CSV_TEMPLATES.values():
        empty = normalise_columns(pd.read_csv(io.StringIO(content)))
        assert "only 0 measured values" in check_columns(empty), filename


def test_publication_files_and_methods_text():
    at = _app()
    _radio(at, "Where is your data?").set_value("Try an example").run()
    at.sidebar.selectbox[0].set_value(next(k for k in EXAMPLES if "Competitive" in k)).run()
    at.sidebar.button[0].click().run()
    labels = [b.label for b in at.get("download_button")]
    for label in ("PNG, 600 dpi", "PDF (vector)", "SVG (vector)"):
        assert label in labels
    methods = next(c.value for c in at.code if "were analysed with kinetiq" in c.value)
    assert "competitive inhibition model had the lowest AICc" in methods
