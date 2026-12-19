"""Command-line interface: ``kinetiq fit``, ``kinetiq app``, ``kinetiq models`` and ``kinetiq cite``.

Examples
--------
Fit the best of the basic kinetic models and write a report::

    kinetiq fit examples/data/michaelis_menten.csv --out results/

Fit one specific model with 2000 bootstrap resamples::

    kinetiq fit mydata.xlsx --model competitive --bootstrap 2000 --seed 1
"""

from __future__ import annotations

import shlex
import sys
from pathlib import Path

import click
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from . import __version__
from .citation import AUTHOR, bibtex, citation
from .fitting import CI_METHODS, WEIGHTINGS, check_settings, compare_models, fit
from .formatting import short_list
from .io import read_data
from .models import MODEL_FAMILIES, MODELS, get_model
from .plotting import plot_fit
from .report import write_report


def _auto_family(df: pd.DataFrame) -> str:
    if "dose" in df.columns and "response" in df.columns:
        return "dose-response"
    if "inhibitor" in df.columns and (pd.to_numeric(df["inhibitor"], errors="coerce").fillna(0) > 0).any():
        return "inhibition"
    return "kinetics"


@click.group()
@click.version_option(__version__, prog_name="kinetiq",
                      message=f"%(prog)s, version %(version)s\nby {AUTHOR}. To cite kinetiq: kinetiq cite")
def main():
    """kinetiq: reproducible enzyme kinetics and dose-response analysis.

    Written by Md Rifat Islam. To cite it, run: kinetiq cite
    """


@main.command("cite")
@click.option("--bibtex", "as_bibtex", is_flag=True, help="Print only the BibTeX entry.")
def cite(as_bibtex):
    """Show how to cite kinetiq in a publication."""
    if as_bibtex:
        click.echo(bibtex())
        return
    click.echo("If kinetiq contributes to a publication, please cite it as:\n")
    click.echo(f"  {citation()}\n")
    click.echo("BibTeX (for LaTeX or reference managers):\n")
    click.echo(bibtex())


@main.command("app")
@click.option("--port", default=8501, show_default=True, help="Port for the local web server.")
@click.option("--no-browser", is_flag=True, help="Do not open a web browser.")
def app_command(port, no_browser):
    """Open the point-and-click kinetiq app in your web browser."""
    try:
        import streamlit  # noqa: F401
    except ImportError as exc:
        raise click.ClickException(
            'The app needs Streamlit. Install it with:  pip install "kinetiq[app]"') from exc
    import subprocess
    import threading

    url = f"http://localhost:{port}"
    script = Path(__file__).with_name("_launcher") / "kinetiq_app.py"
    click.echo(f"Starting the kinetiq app at {url}\nIf no browser window opens, open that address "
               "yourself. Press Ctrl+C here to stop the app.")
    # Headless mode skips Streamlit's first-run e-mail question; kinetiq opens the
    # browser itself, which also works under WSL, where Streamlit's attempt fails.
    # Only this computer can open the app (127.0.0.1): the data never leave it, not even to the local network.
    cmd = [sys.executable, "-m", "streamlit", "run", str(script), "--server.port", str(port),
           "--server.address", "127.0.0.1", "--server.headless", "true", "--browser.gatherUsageStats", "false",
           "--client.toolbarMode", "minimal", "--theme.base", "light", "--theme.primaryColor", "#2563eb"]
    if not no_browser:
        threading.Thread(target=_open_browser_when_ready, args=(url,), daemon=True).start()
    raise SystemExit(subprocess.call(cmd))


def _is_wsl() -> bool:
    try:
        return "microsoft" in Path("/proc/version").read_text().lower()
    except OSError:
        return False


def _open_browser_when_ready(url: str, timeout: float = 30.0) -> None:
    """Wait until the app answers, then open it in the user's browser."""
    import subprocess
    import time
    import urllib.request
    import webbrowser

    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        try:
            urllib.request.urlopen(url, timeout=1)  # noqa: S310 - a localhost address we built
            break
        except OSError:
            time.sleep(0.5)
    else:
        return
    if _is_wsl():
        # Linux inside Windows has no browser of its own: ask Windows to open the address.
        try:
            subprocess.run(["explorer.exe", url], check=False, stdout=subprocess.DEVNULL,
                           stderr=subprocess.DEVNULL)
            return
        except OSError:
            pass
    webbrowser.open(url)


@main.command("models")
def list_models():
    """List the available models."""
    for family, names in MODEL_FAMILIES.items():
        click.secho(f"\n{family}", bold=True)
        for name in names:
            click.echo(f"  {name:<22} {MODELS[name].description}")


@main.command("fit")
@click.argument("data", type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("-m", "--model", "models", multiple=True,
              help="Model to fit (repeat to compare several). Default: compare all models "
                   "suited to the data's columns.")
@click.option("-w", "--weights", type=click.Choice(list(WEIGHTINGS)), default="none", show_default=True,
              help="Weighting: 1/y if the variance grows with the rate, 1/y2 for a constant percentage error.")
@click.option("--ci", "ci_method", type=click.Choice(list(CI_METHODS)), default=None,
              help="Confidence intervals: asymptotic (fast), profile (recommended for publication) or "
                   "bootstrap. Default: bootstrap if --bootstrap is given, otherwise asymptotic.")
@click.option("-b", "--bootstrap", type=click.IntRange(min=0), default=0, show_default=True,
              help="Bootstrap resamples (implies --ci bootstrap; 1000+ recommended).")
@click.option("--seed", type=int, default=None, help="Random seed for reproducible bootstrap results.")
@click.option("--confidence", default=0.95, show_default=True,
              help="Confidence level of the intervals, as a fraction (0.95 = 95%).")
@click.option("--sheet", default=None, help="Excel sheet name or number, counted from 1 (default: first sheet).")
@click.option("-o", "--out", type=click.Path(file_okay=False, path_type=Path), default=Path("kinetiq_results"),
              show_default=True, help="Output folder.")
@click.option("--title", default=None, help="Title for the report.")
def fit_command(data, models, weights, ci_method, bootstrap, seed, confidence, sheet, out, title):
    """Fit model(s) to DATA (CSV, TSV or Excel) and write tables, figures and an HTML report."""
    try:
        check_settings(confidence, ci_method, bootstrap)
        # One fit per model, even if it was named twice (e.g. -m mm -m michaelis_menten).
        models = tuple(dict.fromkeys(get_model(m).name for m in models))
    except (KeyError, ValueError) as exc:
        raise click.ClickException(str(exc).strip('"')) from exc
    try:
        df = read_data(data, sheet=sheet)
    except ValueError as exc:
        raise click.ClickException(str(exc)) from exc
    for note in df.attrs.get("notes", []):
        click.echo(f"Note: {note}")
    units = df.attrs.get("units", {})

    if not models:
        if not ({"substrate", "rate"} <= set(df.columns) or {"dose", "response"} <= set(df.columns)):
            raise click.ClickException(
                "kinetiq could not find the columns it needs (columns found: "
                f"{short_list(map(str, df.columns)) or 'none'}). Name them for example 'substrate (uM)' and "
                "'rate (nmol/min)' (add 'inhibitor (uM)' for inhibition), or 'concentration' and 'response' "
                "for dose-response.")
        family = _auto_family(df)
        models = MODEL_FAMILIES[family]
        article = "an" if family[0] in "aeiou" else "a"
        click.echo(f"Detected {article} {family} data set; comparing: {', '.join(models)}")

    out.mkdir(parents=True, exist_ok=True)
    kwargs = dict(weights=weights, ci=ci_method, bootstrap=bootstrap, seed=seed, confidence=confidence)

    if len(models) == 1:
        try:
            results = [fit(df, models[0], **kwargs)]
        except (KeyError, ValueError, RuntimeError) as exc:
            raise click.ClickException(str(exc)) from exc
        comparison = None
    else:
        try:
            comparison, fitted = compare_models(df, models, **kwargs)
        except (KeyError, ValueError) as exc:
            raise click.ClickException(str(exc)) from exc
        if not fitted:
            raise click.ClickException("No model could be fitted:\n" + comparison.to_string(index=False))
        results = [fitted[name] for name in comparison["model"] if name in fitted]
        comparison.to_csv(out / "model_comparison.csv", index=False)

    tables = []
    for res in results:
        click.echo("\n" + res.summary())
        fig = plot_fit(res, out / f"{res.model.name}.png", units=units)
        plt.close(fig)
        table = res.to_frame()
        table.insert(0, "model", res.model.name)
        tables.append(table)
    pd.concat(tables).to_csv(out / "parameters.csv", index=False)

    if comparison is not None:
        best = comparison.iloc[0]
        if np.isfinite(best["akaike_weight"]):
            click.secho(f"\nBest model by AICc: {best['model']} (Akaike weight {best['akaike_weight']:.3f})",
                        bold=True)
        else:
            failed = comparison["model"][comparison["error"].notna()] if "error" in comparison else []
            if len(comparison) - len(failed) < 2:
                click.secho(f"\nOnly {best['model']} could be fitted, so there is nothing to compare it with "
                            f"({', '.join(failed)} could not be fitted: see model_comparison.csv).", bold=True)
            else:
                click.secho(f"\nToo few data points to rank the models by AICc (it needs more points than "
                            f"parameters + 2); showing {best['model']}. Measure at more concentrations.", bold=True)

    from .methods import methods_text

    (out / "methods.txt").write_text(methods_text(results, comparison, units, seed=seed) + "\n", encoding="utf-8")
    command = "kinetiq " + " ".join(shlex.quote(a) for a in sys.argv[1:])
    report = write_report(results, out / "report.html", comparison=comparison, units=units,
                          source=str(data), title=title or f"Kinetic analysis of {data.name}", command=command)
    click.echo(f"\nResults written to {out}/ (report: {report.name})")


if __name__ == "__main__":  # pragma: no cover
    main()
