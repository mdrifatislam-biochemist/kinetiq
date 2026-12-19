# kinetiq

**Reproducible enzyme kinetics and dose-response analysis, with honest uncertainty and model comparison.**

[![Tests](https://github.com/mdrifatislam-biochemist/kinetiq/actions/workflows/tests.yml/badge.svg)](https://github.com/mdrifatislam-biochemist/kinetiq/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://github.com/mdrifatislam-biochemist/kinetiq/blob/main/LICENSE)
[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/mdrifatislam-biochemist/kinetiq/blob/main/notebooks/kinetiq_colab.ipynb)
[![PyPI](https://img.shields.io/pypi/v/kinetiq?cacheSeconds=3600)](https://pypi.org/project/kinetiq/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25337053.svg)](https://doi.org/10.5281/zenodo.25337053)
![Python](https://img.shields.io/badge/python-3.10%2B-blue)
![Status](https://img.shields.io/badge/status-alpha-orange)

kinetiq fits Michaelis–Menten, cooperative, substrate-inhibition, enzyme-inhibition
(competitive, uncompetitive, non-competitive, mixed) and dose-response (IC50/EC50) models
to your plate-reader or spectrophotometer data. In one command it gives you:

- parameter estimates (Vmax, Km, Ki, IC50, …) with standard errors and **confidence intervals**
  (asymptotic, profile-likelihood or bootstrap),
- **model comparison** (AICc and Akaike weights) to decide e.g. *competitive vs. mixed inhibition*,
- **plain-language warnings** when a result should not be trusted (e.g. your substrate range does not reach Km),
- publication-quality **figures with residual plots**, and
- a single self-contained **HTML report** that records software versions and a checksum (SHA-256) of your
  data file, and a ready-to-adapt **Methods paragraph**.

![Competitive inhibition fit produced by kinetiq](https://raw.githubusercontent.com/mdrifatislam-biochemist/kinetiq/main/docs/images/competitive_example.png?v=0.3.0)

*Figure: kinetiq fit of the (simulated) competitive-inhibition example data set.*

## Why kinetiq?

Many labs still fit kinetic data with linearised plots (Lineweaver–Burk), which distort
experimental error, or with commercial software whose analyses are hard to reproduce.
kinetiq is free, scriptable, and designed so that the analysis behind a reported Km or
IC50 can be repeated exactly by anyone, from the raw data file.

## Try it online, no installation

Open the **[kinetiq Colab notebook](https://colab.research.google.com/github/mdrifatislam-biochemist/kinetiq/blob/main/notebooks/kinetiq_colab.ipynb)** in your browser, upload a CSV or Excel file and press ▶.
It runs on Google Colab (free, needs a Google account), shows the results and lets you download the
report. No installation, but it needs a Google account; on Windows the installer below is even simpler.

## Point-and-click app

kinetiq includes an app for people who prefer menus to commands: load a file (or an example, or type
the numbers in), choose the settings, press **Analyse**, and download the report, publication-quality
figures (600-dpi PNG, PDF, SVG) and a ready-to-adapt Methods paragraph.

**Windows, no Python needed** (64-bit Windows 10 or 11): download `kinetiq-<version>-windows-setup.exe`
from the [latest release](https://github.com/mdrifatislam-biochemist/kinetiq/releases/latest), install it, and start
kinetiq from the Start menu. It works offline: nothing is uploaded, and no internet connection is needed
after installing. See [docs/WINDOWS.md](docs/WINDOWS.md), including what to do about the
"Windows protected your PC" message, and the [code signing policy](docs/CODE_SIGNING_POLICY.md).

**With Python (any system):** run these in a terminal (on Windows: Command Prompt or PowerShell) after
installing [Python](https://www.python.org/downloads/):

```bash
pip install "kinetiq[app]"
kinetiq app
```

The app opens in your web browser and runs on your own computer; your data stay on it.
It uses exactly the same calculations as the command line.

![The kinetiq app fitting published yeast alcohol dehydrogenase inhibition data](https://raw.githubusercontent.com/mdrifatislam-biochemist/kinetiq/main/docs/images/app.png?v=0.3.0)

## Installation

kinetiq needs Python 3.10 or newer.

```bash
pip install kinetiq
```

The latest development version can be installed from GitHub:

```bash
pip install git+https://github.com/mdrifatislam-biochemist/kinetiq.git
```

Or with **conda** (recommended if you use Anaconda/Miniforge), which also installs the
development tools:

```bash
git clone https://github.com/mdrifatislam-biochemist/kinetiq.git
cd kinetiq
conda env create -f environment.yml
conda activate kinetiq
```

## Quick start (command line)

1. Put your data in a CSV or Excel file, one measurement per row:

   | substrate (uM) | rate (nmol/min/mg) |
   |---|---|
   | 0.5 | 0.67 |
   | 1   | 1.38 |
   | …   | …    |

   Add an `inhibitor (uM)` column for inhibition experiments, or use
   `concentration` and `response` columns for dose-response experiments.
   Replicates can be extra rows or extra columns (`rate_1`, `rate_2`, …).

   Good to know:
   - Concentrations must be the concentrations themselves (e.g. `1e-9` M or `1` nM), **not log10 values**;
     any unit works, as long as it is the same throughout a column.
   - Rates must be **positive**: for a decrease in absorbance (e.g. NADH consumption at 340 nm), enter the
     size of the slope.
   - Use `0` (or `control`) in the inhibitor column for measurements without inhibitor.
   - Decimal commas (`0,5`), a title row above the column names, and empty cells or text such as `nd`
     are handled; kinetiq lists anything it left out.
   - For activation curves (EC50), the midpoint is still called `IC50` in the results, and `hill_slope`
     is negative.

2. Run:

   ```bash
   kinetiq fit mydata.csv --bootstrap 1000 --seed 1 --out results/
   ```

   kinetiq detects the experiment type from the column names, fits every suitable
   model, ranks them, and writes to `results/`:

   | File | Contents |
   |---|---|
   | `report.html` | Full report: comparison, parameters, warnings, figures |
   | `parameters.csv` | Estimates, standard errors and confidence intervals |
   | `model_comparison.csv` | AICc, ΔAICc and Akaike weights |
   | `<model>.png` | Figure for each model |
   | `methods.txt` | Methods paragraph describing exactly what was done |

3. To fit one specific model: `kinetiq fit mydata.csv --model competitive`.
   List all models with `kinetiq models`.

4. Useful options:

   | Option | When to use it |
   |---|---|
   | `--ci profile` | Profile-likelihood confidence intervals: accurate with few points and can be asymmetric (recommended for publication) |
   | `--bootstrap 1000 --seed 1` | Bootstrap confidence intervals, exactly reproducible |
   | `--weights 1/y2` | The error is a constant percentage of the rate (kinetiq warns you when the scatter grows with the rate) |
   | `--weights 1/y` | The variance grows in proportion to the rate |

Try it on an example data set (download it, or use `examples/data/` in a cloned copy of the repository):

```bash
curl -O https://raw.githubusercontent.com/mdrifatislam-biochemist/kinetiq/main/examples/data/competitive_inhibition.csv
kinetiq fit competitive_inhibition.csv --bootstrap 1000 --seed 1
```

On Windows, type `curl.exe` instead of `curl` (in PowerShell, `curl` means something else), or save the
file from your browser.

## Quick start (Python)

```python
import kinetiq

data = kinetiq.read_data("examples/data/michaelis_menten.csv")
result = kinetiq.fit(data, "michaelis_menten", bootstrap=1000, seed=1)
print(result.summary())
result.to_frame()                      # parameter table as a pandas DataFrame
kinetiq.plot_fit(result, "fit.png")

table, fits = kinetiq.compare_models(data, ["michaelis_menten", "hill", "substrate_inhibition"])
```

## Available models

| Name | Equation | Use for |
|---|---|---|
| `michaelis_menten` | v = Vmax·S / (Km + S) | Standard hyperbolic kinetics |
| `hill` | v = Vmax·Sⁿ / (K½ⁿ + Sⁿ) | Cooperative / allosteric enzymes |
| `substrate_inhibition` | v = Vmax·S / (Km + S(1 + S/Ksi)) | Rate falls at high substrate |
| `competitive` | v = Vmax·S / (Km(1 + I/Ki) + S) | Inhibitor competes with substrate |
| `uncompetitive` | v = Vmax·S / (Km + S(1 + I/Kiu)) | Inhibitor binds the ES complex |
| `noncompetitive` | v = Vmax·S / ((Km + S)(1 + I/Ki)) | Pure non-competitive (Ki = Kiu) |
| `mixed` | v = Vmax·S / (Km(1 + I/Ki) + S(1 + I/Kiu)) | General reversible inhibition |
| `dose_response` | y = bottom + (top − bottom) / (1 + (x/IC50)^h) | IC50 / EC50 (4-parameter logistic) |

## How the statistics work

- **Fitting**: non-linear least squares on the untransformed data (SciPy, trust-region reflective
  algorithm with physically sensible parameter bounds). No linearisation.
- **Weighting** (`--weights 1/y` or `1/y2`): iteratively reweighted least squares, with weights taken
  from the fitted curve (not the noisy measurements). kinetiq tests whether the scatter grows with
  the response (Spearman correlation of |residual| vs fitted value) and suggests weighting if it does.
  Blank points at [S] = 0 are left out of weighted fits (their predicted rate is zero), with a note.
- **Uncertainty**: standard errors from the Jacobian, computed without truncation so that parameters
  the data cannot determine are reported as "not determined" rather than with a misleading error.
  Three kinds of confidence interval:
  - *asymptotic* (default): estimate ± t × standard error;
  - *profile likelihood* (`--ci profile`): found by re-fitting with each parameter fixed; may be
    asymmetric or open-ended (∞) and keeps close to nominal coverage with few data points;
  - *bootstrap* (`--bootstrap N`): residual bootstrap (weighted residuals for weighted fits) with
    expanded-percentile intervals, which correct the too-narrow plain percentile intervals at small n.
    Use `--seed` to make them exactly reproducible.
- **Model selection**: corrected Akaike Information Criterion (AICc). A ΔAICc below ~2 means the
  data cannot clearly distinguish two models.
- **Validation**: kinetiq recovers known parameters from simulated data, reproduces R's `nls()` on
  15 published datasets, its profile-likelihood intervals match the exact solution to 10⁻⁸, and it
  picks the inhibition type predicted by the mechanism in published yeast alcohol dehydrogenase
  product-inhibition data (see [validation/README.md](https://github.com/mdrifatislam-biochemist/kinetiq/blob/main/validation/README.md)).

## Project status and roadmap

kinetiq is in early development (v0.3). See [docs/ROADMAP.md](https://github.com/mdrifatislam-biochemist/kinetiq/blob/main/docs/ROADMAP.md) for planned
features and the path to a peer-reviewed release.

## Getting help

- **Questions and problems:** open an issue at
  https://github.com/mdrifatislam-biochemist/kinetiq/issues. Attach the data file (or a small
  example with the same layout) and the output of `kinetiq --version`.
- **The Windows app does not start:** attach the files in the log folder that the error
  message names (see [docs/WINDOWS.md](https://github.com/mdrifatislam-biochemist/kinetiq/blob/main/docs/WINDOWS.md)).
- **Unexpected results:** read the notes and warnings in the report first; they explain how
  the file was read and which results to treat with care.

## Contributing

Bug reports, feature requests and pull requests are welcome; see [CONTRIBUTING.md](https://github.com/mdrifatislam-biochemist/kinetiq/blob/main/CONTRIBUTING.md).
Please follow the [Code of Conduct](https://github.com/mdrifatislam-biochemist/kinetiq/blob/main/CODE_OF_CONDUCT.md).

## Citation

If you use kinetiq in your research, please cite it. The command

```bash
kinetiq cite
```

prints a ready-to-use citation and a BibTeX entry (`kinetiq cite --bibtex` for BibTeX only);
every HTML report also ends with the citation. The same metadata are in
[CITATION.cff](https://github.com/mdrifatislam-biochemist/kinetiq/blob/main/CITATION.cff)
(GitHub shows a "Cite this repository" button).

## License

MIT, see [LICENSE](https://github.com/mdrifatislam-biochemist/kinetiq/blob/main/LICENSE).

> **Note on example data:** all files in `examples/data/` are *simulated* from known parameters
> (see `examples/make_example_data.py`) and are not real measurements.
