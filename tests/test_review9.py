"""Cases from the ninth external QA review (commit 75bac28). Each test reproduces one finding."""

import re
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import pytest

import kinetiq
from kinetiq import desktop
from kinetiq.plotting import plot_fit

ROOT = Path(__file__).resolve().parent.parent


def _covered(fig):
    """(data markers, curve points) inside the parameter box, markers counted with their radius."""
    ax = fig.axes[0]
    renderer = fig.canvas.get_renderer()
    box = ax.texts[0].get_bbox_patch().get_window_extent(renderer)
    data = curve = 0
    for line in ax.get_lines():
        xy = ax.transData.transform(np.column_stack(line.get_data()).astype(float))
        xy = xy[np.all(np.isfinite(xy), axis=1)]
        marker = line.get_linestyle() in ("None", "none", "", " ")
        r = line.get_markersize() / 2 * fig.dpi / 72 if marker else 0
        n = int(np.sum((xy[:, 0] >= box.x0 - r) & (xy[:, 0] <= box.x1 + r)
                       & (xy[:, 1] >= box.y0 - r) & (xy[:, 1] <= box.y1 + r)))
        if marker:
            data += n
        else:
            curve += n
    return data, curve


def _inhibition_12_levels():
    rng = np.random.default_rng(7)
    s = np.array([0.5, 1, 2, 5, 10, 20, 50])
    rows = [(si, i, 100 * si / (10 * (1 + i / 5) + si) + rng.normal(0, 1.0))
            for i in (0, 0.5, 1, 2, 4, 8, 12, 16, 20, 30, 50, 100) for si in s]
    return pd.DataFrame(rows, columns=["substrate", "inhibitor", "rate"])


def _hill_with_outlier():
    rng = np.random.default_rng(3)
    s = np.array([0.5, 1, 2, 4, 6, 8, 10, 12, 15, 20, 30, 50], float)
    v = 50 * s**4 / (10**4 + s**4) + rng.normal(0, 0.2, s.size)
    v[-1] = 8.0
    return pd.DataFrame({"substrate": s, "rate": v})


def _mixed_5_levels():
    rng = np.random.default_rng(11)
    s = np.array([1, 2, 5, 10, 20, 50, 100.0])
    rows = []
    for i in (0, 1, 3, 10, 30):
        for si in s:
            v = 80 * si / (8 * (1 + i / 4) + si * (1 + i / 20))
            rows.append((si, i, v * (1 + rng.normal(0, 0.03))))
    return pd.DataFrame(rows, columns=["substrate", "inhibitor", "rate"])


CASES = {
    "inhibition_12_levels": (_inhibition_12_levels, "competitive", {"substrate": "uM", "inhibitor": "uM"}),
    "hill_outlier": (_hill_with_outlier, "hill", {"substrate": "uM", "rate": "nmol/min"}),
    "mixed_long_units": (_mixed_5_levels, "mixed", {"substrate": "uM", "inhibitor": "nM",
                                                    "rate": "nmol/min/mg protein"}),
    "mm_very_long_units": (lambda: _hill_with_outlier().iloc[:-1], "michaelis_menten",
                           {"substrate": "µmol/L (reconstituted in 50 mM Tris-HCl buffer, pH 7.4, 37 °C)",
                            "rate": "nmol/min/mg total purified enzyme protein"}),
}


# Problems 1 and 2: the box hid measured points (an outlier) or long curves.
@pytest.mark.parametrize("case", CASES)
def test_1_2_parameter_box_hides_no_data_point_and_no_curve(case):
    make, model, units = CASES[case]
    fig = plot_fit(kinetiq.fit(make(), model), units=units)
    fig.canvas.draw()
    assert _covered(fig) == (0, 0)


@pytest.mark.parametrize("name, model", [("michaelis_menten.csv", "michaelis_menten"),
                                         ("dose_response.csv", "dose_response"),
                                         ("competitive_inhibition.csv", "competitive"),
                                         ("substrate_inhibition.csv", "substrate_inhibition")])
def test_1_2_examples_keep_the_box_inside_the_plot(name, model):
    df = kinetiq.read_data(ROOT / "examples" / "data" / name)
    fig = plot_fit(kinetiq.fit(df, model), units=df.attrs["units"])
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    box = fig.axes[0].texts[0].get_bbox_patch().get_window_extent(renderer)
    assert box.x1 <= fig.axes[0].get_window_extent(renderer).x1 + 1  # normal data: box stays in its corner
    assert _covered(fig) == (0, 0)


# Problem 3: more than 8 inhibitor levels repeated colours.
def test_3_every_inhibitor_level_has_its_own_colour():
    fig = plot_fit(kinetiq.fit(_inhibition_12_levels(), "competitive"))
    curves = [line for line in fig.axes[0].get_lines() if line.get_linestyle() == "-"]
    colours = {matplotlib.colors.to_hex(line.get_color()) for line in curves}
    assert len(curves) == 12 and len(colours) == 12


# Problem 4: 50,000 points made 12 MB SVG files.
def test_4_large_data_sets_give_small_vector_files(tmp_path):
    rng = np.random.default_rng(1)
    s = rng.uniform(0.5, 100, 20000)
    df = pd.DataFrame({"substrate": s, "rate": 10 * s / (5 + s) * (1 + rng.normal(0, 0.05, s.size))})
    res = kinetiq.fit(df)
    plot_fit(res, tmp_path / "f.svg")
    plot_fit(res, tmp_path / "f.pdf")
    assert (tmp_path / "f.svg").stat().st_size < 1_500_000
    assert (tmp_path / "f.pdf").stat().st_size < 1_000_000


# Problem 5: documented maxima were rounded down.
def test_5_validation_maxima_in_the_docs_are_upper_bounds():
    comp = pd.read_csv(ROOT / "validation" / "results" / "comparison.csv")
    est, se = comp["estimate_rel_diff"].max(), comp["std_error_rel_diff"].max()
    readme = (ROOT / "validation" / "README.md").read_text(encoding="utf-8")
    paper = (ROOT / "paper" / "paper.md").read_text(encoding="utf-8")
    roadmap = (ROOT / "docs" / "ROADMAP.md").read_text(encoding="utf-8")
    for text, pattern in ((readme, r"([\d.]+) × 10⁻⁴"), (roadmap, r"([\d.]+) × 10⁻⁴"),
                          (paper, r"\$([\d.]+) \\times 10\^\{-4\}\$")):
        values = [float(v) * 1e-4 for v in re.findall(pattern, text)]
        assert values[0] >= est and values[1] >= se, values
    assert "rounded" in readme  # the 2 × 10⁻⁶ figure is for the rounded bound


# Problem 6: a second copy of kinetiq (or --self-test) emptied the running copy's log.
def test_6_opening_a_log_twice_keeps_both(monkeypatch, tmp_path):
    monkeypatch.setenv("LOCALAPPDATA", str(tmp_path))
    first = desktop._open_log("server")
    first.write("FIRST_COPY_DATA\n")
    second = desktop._open_log("server")
    second.write("SECOND\n")
    first.close()
    second.close()
    text = (tmp_path / "kinetiq" / "logs" / "server.log").read_text(encoding="utf-8")
    assert "FIRST_COPY_DATA" in text and "SECOND" in text


def test_6_big_logs_are_moved_aside(monkeypatch, tmp_path):
    monkeypatch.setenv("LOCALAPPDATA", str(tmp_path))
    logs = tmp_path / "kinetiq" / "logs"
    logs.mkdir(parents=True)
    (logs / "kinetiq.log").write_text("x" * (desktop.LOG_LIMIT + 10))
    desktop._open_log("kinetiq").close()
    assert (logs / "kinetiq.old.log").exists()
    assert (logs / "kinetiq.log").stat().st_size < 1000


# Problem 7: 200 unrecognised columns gave a 2,600-character message.
def test_7_long_column_lists_are_shortened(tmp_path):
    from click.testing import CliRunner

    from kinetiq.app import check_columns
    from kinetiq.cli import main

    df = pd.DataFrame(np.ones((3, 200)), columns=[f"col_{i}" for i in range(200)])
    message = check_columns(df)
    assert "and 190 more" in message and "col_199" not in message and len(message) < 900
    df.to_csv(tmp_path / "wide.csv", index=False)
    result = CliRunner().invoke(main, ["fit", str(tmp_path / "wide.csv"), "-o", str(tmp_path / "out")])
    assert "and 190 more" in result.output and "col_199" not in result.output


TYPED = ("import numpy as np, pandas as pd, streamlit as st\n"
         "import kinetiq.app as app\n"
         "original = st.data_editor\n"
         "st.data_editor = lambda df, **k: pd.DataFrame({'substrate': [1, 2, 5, 10, 20, 50, 100.0],"
         " 'inhibitor': [0, 0, 0, 5, 5, 5, np.nan], 'rate': [3, 5, 8, 5, 8, 11, np.nan]})\n"
         "st.session_state.setdefault('data_mode', 'Type or paste it')\n"
         "try:\n"
         "    df = app.data_input()\n"
         "finally:\n"
         "    st.data_editor = original\n"
         "st.write(repr(df.attrs.get('units')))\n")


# Problems 8 and 9: one unit for substrate and inhibitor; incomplete typed rows dropped silently.
def test_8_9_typed_inhibition_data_has_two_units_and_reports_skipped_rows():
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    at = AppTest.from_string(TYPED).run(timeout=60)
    at.selectbox[0].set_value("inhibition").run(timeout=60)
    labels = [t.label for t in at.text_input]
    assert "Substrate unit" in labels and "Inhibitor unit" in labels
    [t for t in at.text_input if t.label == "Inhibitor unit"][0].set_value("nM").run(timeout=60)
    shown = " ".join(str(m.value) for m in [*at.markdown, *at.caption])
    assert "'inhibitor': 'nM'" in shown and "'substrate': 'uM'" in shown
    assert "1 row with an empty cell is left out" in shown


# Problem 10: raw parameter names, weighting missing from the caption, ASCII minus in warnings.
def test_10_plain_language_results():
    from kinetiq.app import comparison_table, parameter_table, true_minus  # noqa: F401

    df = kinetiq.read_data(ROOT / "examples" / "data" / "dose_response.csv")
    table = parameter_table(kinetiq.fit(df, "dose_response"), df.attrs["units"])
    assert list(table["Parameter"]) == ["Bottom", "Top", "IC50", "Hill slope"]
    assert true_minus("bottom = -5.31 (1e-5); 4-parameter") == "bottom = \u22125.31 (1e\u22125); 4-parameter"


def test_10_app_explains_its_settings_and_results():
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    at = AppTest.from_string("import kinetiq.app as app\napp.main()\n").run(timeout=60)
    at.radio(key="data_mode").set_value("Try an example").run(timeout=60)
    for widget in [*at.radio, *at.select_slider]:
        if widget.key != "data_mode":
            assert widget.help, widget.label
    at.sidebar.button[0].click().run(timeout=120)
    shown = " ".join(str(c.value) for c in at.caption)
    assert "weighting:" in shown and "ΔAICc is the difference" in shown and "Km" in shown
    assert "Download this file" in shown  # how to get the example file for the command line
