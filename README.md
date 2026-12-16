# kinetiq

**Reproducible enzyme kinetics and dose-response analysis, with honest uncertainty and model comparison.**

[![Tests](https://github.com/mdrifatislam-biochemist/kinetiq/actions/workflows/tests.yml/badge.svg)](https://github.com/mdrifatislam-biochemist/kinetiq/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
![Python](https://img.shields.io/badge/python-3.10%2B-blue)
![Status](https://img.shields.io/badge/status-alpha-orange)

kinetiq fits Michaelis–Menten, cooperative, substrate-inhibition, enzyme-inhibition
(competitive, uncompetitive, non-competitive, mixed) and dose-response (IC50/EC50) models
to your plate-reader or spectrophotometer data. In one command it gives you:

- parameter estimates (Vmax, Km, Ki, IC50, …) with **bootstrap confidence intervals**,
- **model comparison** (AICc and Akaike weights) to decide e.g. *competitive vs. mixed inhibition*,
- **plain-language warnings** when a result should not be trusted (e.g. your substrate range does not reach Km),
- publication-quality **figures with residual plots**, and
- a single self-contained **HTML report** that records software versions and a checksum of your data file.

![Competitive inhibition fit produced by kinetiq](docs/images/competitive_example.png)

*Figure: kinetiq fit of the (simulated) competitive-inhibition example data set.*

## Why kinetiq?

Many labs still fit kinetic data with linearised plots (Lineweaver–Burk), which distort
experimental error, or with commercial software whose analyses are hard to reproduce.
kinetiq is free, scriptable, and designed so that the analysis behind a reported Km or
IC50 can be repeated exactly by anyone, from the raw data file.

## Installation

kinetiq needs Python 3.10 or newer.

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

(A `pip install kinetiq` release on PyPI is planned.)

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

3. To fit one specific model: `kinetiq fit mydata.csv --model competitive`.
   List all models with `kinetiq models`.

Try it on the bundled examples:

```bash
kinetiq fit examples/data/competitive_inhibition.csv --bootstrap 1000 --seed 1
```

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
- **Uncertainty**: asymptotic standard errors by default; with `--bootstrap N`, residual-bootstrap
  percentile confidence intervals, which do not assume the estimates are normally distributed.
  Use `--seed` to make them exactly reproducible.
- **Model selection**: corrected Akaike Information Criterion (AICc). A ΔAICc below ~2 means the
  data cannot clearly distinguish two models.
- **Validation**: the test suite checks that kinetiq recovers known parameters from simulated
  data, that bootstrap intervals have close to nominal coverage, and that model comparison
  identifies the true mechanism.

## Project status and roadmap

kinetiq is in early development (v0.1). See [docs/ROADMAP.md](docs/ROADMAP.md) for planned
features and the path to a peer-reviewed release.

## Contributing

Bug reports, feature requests and pull requests are welcome; see [CONTRIBUTING.md](CONTRIBUTING.md).
Please follow the [Code of Conduct](CODE_OF_CONDUCT.md).

## Citation

If you use kinetiq in your research, please cite it using the metadata in
[CITATION.cff](CITATION.cff) (GitHub shows a "Cite this repository" button).

## License

MIT, see [LICENSE](LICENSE).

> **Note on example data:** all files in `examples/data/` are *simulated* from known parameters
> (see `examples/make_example_data.py`) and are not real measurements.
