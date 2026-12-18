"""Tests for file reading, the command-line interface and HTML reports."""

from pathlib import Path

import pandas as pd
import pytest
from click.testing import CliRunner

import kinetiq
from kinetiq.cli import main
from kinetiq.io import normalise_columns

EXAMPLES = Path(__file__).resolve().parents[1] / "examples" / "data"


def test_column_synonyms_and_units():
    df = normalise_columns(pd.DataFrame({"[S] (mM)": [1, 2], "V0 [umol/min]": [3, 4], "Inhibitor": [0, 1]}))
    assert list(df.columns) == ["substrate", "rate", "inhibitor"]
    assert df.attrs["units"] == {"substrate": "mM", "rate": "umol/min"}


def test_wide_replicates_become_rows():
    df = normalise_columns(pd.DataFrame({"substrate": [1, 2], "rate_1": [1.0, 2.0], "rate_2": [1.1, 2.1]}))
    assert len(df) == 4
    assert set(df["replicate"]) == {"1", "2"}


def test_read_excel(tmp_path):
    path = tmp_path / "data.xlsx"
    pd.DataFrame({"substrate (uM)": [1, 2, 4], "rate": [1, 2, 3]}).to_excel(path, index=False)
    df = kinetiq.read_data(path)
    assert list(df.columns) == ["substrate", "rate"]
    assert df.attrs["units"]["substrate"] == "uM"


def test_read_missing_file():
    with pytest.raises(FileNotFoundError):
        kinetiq.read_data("does_not_exist.csv")


@pytest.mark.parametrize("name", ["michaelis_menten", "substrate_inhibition",
                                  "competitive_inhibition", "dose_response"])
def test_example_files_load(name):
    df = kinetiq.read_data(EXAMPLES / f"{name}.csv")
    assert len(df) > 10


def test_cli_fit_writes_all_outputs(tmp_path):
    out = tmp_path / "res"
    result = CliRunner().invoke(main, ["fit", str(EXAMPLES / "michaelis_menten.csv"), "-o", str(out),
                                       "--bootstrap", "50", "--seed", "1"])
    assert result.exit_code == 0, result.output
    assert "Best model by AICc: michaelis_menten" in result.output
    for f in ("report.html", "parameters.csv", "model_comparison.csv", "michaelis_menten.png"):
        assert (out / f).exists(), f
    html = (out / "report.html").read_text()
    assert "Model comparison" in html and "data:image/png;base64" in html


def test_cli_single_model_and_bad_model(tmp_path):
    runner = CliRunner()
    ok = runner.invoke(main, ["fit", str(EXAMPLES / "dose_response.csv"), "-m", "ic50", "-o", str(tmp_path)])
    assert ok.exit_code == 0, ok.output
    assert "IC50" in ok.output
    bad = runner.invoke(main, ["fit", str(EXAMPLES / "dose_response.csv"), "-m", "nope", "-o", str(tmp_path)])
    assert bad.exit_code != 0
    assert "Unknown model" in bad.output


def test_cli_models_lists_everything():
    result = CliRunner().invoke(main, ["models"])
    assert result.exit_code == 0
    for name in kinetiq.MODELS:
        assert name in result.output


def test_cite_command_and_author_in_version(tmp_path):
    from click.testing import CliRunner

    from kinetiq import __version__
    from kinetiq.citation import citation
    from kinetiq.cli import main

    runner = CliRunner()
    out = runner.invoke(main, ["--version"]).output
    assert __version__ in out and "Md Rifat Islam" in out and "kinetiq cite" in out
    out = runner.invoke(main, ["cite"]).output
    assert "Islam, M. R." in out and f"Version {__version__}" in out and "@software{kinetiq," in out
    bib = runner.invoke(main, ["cite", "--bibtex"]).output
    assert bib.startswith("@software{kinetiq,") and "Islam, Md Rifat" in bib and bib.rstrip().endswith("}")
    # The HTML report carries the same citation.
    data = Path(__file__).resolve().parents[1] / "examples" / "data" / "michaelis_menten.csv"
    result = runner.invoke(main, ["fit", str(data), "-m", "michaelis_menten", "-o", str(tmp_path)])
    assert result.exit_code == 0, result.output
    assert citation() in (tmp_path / "report.html").read_text(encoding="utf-8")


def test_app_opens_browser_through_windows_under_wsl(monkeypatch):
    import subprocess
    import urllib.request
    import webbrowser

    from kinetiq import cli

    calls = []
    monkeypatch.setattr(urllib.request, "urlopen", lambda *a, **k: None)
    monkeypatch.setattr(subprocess, "run", lambda cmd, **k: calls.append(cmd))
    monkeypatch.setattr(webbrowser, "open", lambda url: calls.append(["webbrowser", url]))

    monkeypatch.setattr(cli, "_is_wsl", lambda: True)
    cli._open_browser_when_ready("http://localhost:8501")
    monkeypatch.setattr(cli, "_is_wsl", lambda: False)
    cli._open_browser_when_ready("http://localhost:8501")
    assert calls == [["explorer.exe", "http://localhost:8501"], ["webbrowser", "http://localhost:8501"]]


def test_cli_writes_methods_paragraph(tmp_path):
    out = tmp_path / "res"
    result = CliRunner().invoke(main, ["fit", str(EXAMPLES / "michaelis_menten.csv"), "-m", "michaelis_menten",
                                       "--out", str(out)])
    assert result.exit_code == 0, result.output
    text = (out / "methods.txt").read_text(encoding="utf-8")
    assert text.startswith("Initial-rate data (n = ")
    assert "Michaelis–Menten model was fitted" in text and "Km = " in text
