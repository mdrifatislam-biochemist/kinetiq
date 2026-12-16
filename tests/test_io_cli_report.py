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
