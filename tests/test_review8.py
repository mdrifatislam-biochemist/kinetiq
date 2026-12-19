"""Cases from the eighth external QA review (commit 4e9e08a). Each test reproduces one finding."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import kinetiq
from kinetiq import desktop
from kinetiq.plotting import plot_fit

ROOT = Path(__file__).resolve().parent.parent


def _hidden_points(fig):
    ax = fig.axes[0]
    renderer = fig.canvas.get_renderer()
    box = ax.texts[0].get_bbox_patch().get_window_extent(renderer)
    hidden = 0
    for line in ax.get_lines():
        xy = ax.transData.transform(np.column_stack(line.get_data()).astype(float))
        xy = xy[np.all(np.isfinite(xy), axis=1)]
        hidden += int(np.sum((xy[:, 0] >= box.x0) & (xy[:, 0] <= box.x1)
                             & (xy[:, 1] >= box.y0) & (xy[:, 1] <= box.y1)))
    return hidden


@pytest.mark.parametrize("weights", ["none", "1/y", "1/y2"])
def test_1_parameter_box_hides_no_data_or_curve(weights):
    df = kinetiq.read_data(ROOT / "examples" / "data" / "substrate_inhibition.csv")
    fig = plot_fit(kinetiq.fit(df, "substrate_inhibition", weights=weights), units=df.attrs["units"])
    fig.canvas.draw()
    assert _hidden_points(fig) == 0


def test_2_3_validation_numbers_in_the_docs_match_the_results():
    comp = pd.read_csv(ROOT / "validation" / "results" / "comparison.csv")
    assert comp["estimate_rel_diff"].max() < 1.35e-4 and comp["std_error_rel_diff"].max() < 1.65e-4
    readme = (ROOT / "validation" / "README.md").read_text(encoding="utf-8")
    paper = (ROOT / "paper" / "paper.md").read_text(encoding="utf-8")
    assert "1.7 × 10⁻⁴" in readme and "1.7 \\times 10^{-4}" in paper
    assert "except the lower bound of `bottom`" in readme


def test_4_second_copy_does_not_touch_the_log(monkeypatch):
    calls = []
    monkeypatch.setattr(desktop, "_first_instance", lambda: False)
    monkeypatch.setattr(desktop, "_message", lambda *a, **k: None)
    monkeypatch.setattr(desktop, "_redirect_output", lambda name: calls.append(name))
    assert desktop.run() == 0
    assert calls == []


class _Window:
    def __init__(self, fail=False):
        self.loaded, self.fail = None, fail

    def load_html(self, text):
        if self.fail:
            raise RuntimeError("window closed")
        self.loaded = text

    load_url = load_html


def test_5_error_page_escapes_the_log_folder_and_survives_a_closed_window(monkeypatch, tmp_path):
    folder = tmp_path / "A&B <lab>"
    monkeypatch.setattr(desktop, "log_dir", lambda: folder)
    monkeypatch.setattr(desktop, "wait_until_up", lambda url, server: False)
    window = _Window()
    desktop._load_when_ready(window, "http://127.0.0.1:1", None)
    assert "A&amp;B &lt;lab&gt;" in window.loaded
    desktop._load_when_ready(_Window(fail=True), "http://127.0.0.1:1", None)  # no exception


def test_6_report_tables(tmp_path):
    df = pd.DataFrame({"substrate": [1, 2, 4], "rate": [1.2, 2.1, 3.0]})
    table, fits = kinetiq.compare_models(df, ["mm", "hill"])
    path = kinetiq.write_report([fits["michaelis_menten"]], tmp_path / "r.html", comparison=table,
                                units={"substrate": "uM", "rate": "nmol/min"})
    html = path.read_text(encoding="utf-8")
    assert "<td>2.0</td>" not in html and "<td>2</td>" in html
    assert "Michaelis–Menten" in html and "<td>michaelis_menten</td>" not in html
    assert "<th>Unit</th>" in html and "µM" in html
    assert "could not be compared" in html


def test_7_plot_box_has_units_and_minus_signs():
    df = kinetiq.read_data(ROOT / "examples" / "data" / "dose_response.csv")
    res = kinetiq.fit(df, "dose_response")
    res.params["bottom"] = -abs(res.params["bottom"])
    fig = plot_fit(res, units=df.attrs["units"])
    text = fig.axes[0].texts[0].get_text()
    assert "µM" in text and "\u2212" in text and " -" not in text


def test_8_docs_and_docstrings():
    conduct = (ROOT / "CODE_OF_CONDUCT.md").read_text(encoding="utf-8")
    assert "to be added" not in conduct
    assert "## Getting help" in (ROOT / "README.md").read_text(encoding="utf-8")
    for func in (kinetiq.compare_models, kinetiq.read_data, kinetiq.write_report, kinetiq.get_model):
        assert "Returns" in func.__doc__, func.__name__
    for attribute in ("params", "stderr", "ci", "r_squared", "aicc", "sigma", "weighted_rss"):
        assert attribute in kinetiq.FitResult.__doc__
    env = (ROOT / "environment.yml").read_text(encoding="utf-8")
    assert "xlrd" in env and "streamlit" in env
