# Project guide: how kinetiq is organised

This guide explains every part of the project in plain language, for someone coming from
the life sciences. Read it alongside the code.

## The map

```
kinetiq/                         ← the repository
├── src/kinetiq/                 ← THE SOFTWARE ITSELF
│   ├── __init__.py              ← front door: what `import kinetiq` gives you
│   ├── models.py                ← the biochemistry: rate equations (Michaelis–Menten, inhibition…)
│   ├── fitting.py               ← the statistics: fitting, confidence intervals, AICc, warnings
│   ├── io.py                    ← reading CSV/Excel files and recognising column names
│   ├── formatting.py            ← rounding numbers sensibly (e.g. 464 ± 1300) for reports
│   ├── citation.py              ← author, DOI and the text printed by `kinetiq cite`
│   ├── plotting.py              ← making figures
│   ├── report.py                ← building the HTML report
│   ├── cli.py                   ← the `kinetiq` command you type in a terminal
│   ├── app.py                   ← the point-and-click app (`kinetiq app`), built with Streamlit
│   ├── methods.py               ← writes the Methods paragraph for reports and theses
│   ├── desktop.py               ← opens the app in its own window (behind kinetiq.exe)
│   ├── _launcher/               ← tiny script `kinetiq app` hands to Streamlit
│   └── templates/               ← report.html.j2 (layout of the report) and app.css (look of the app)
├── tests/                       ← automatic checks that the software gives correct answers
├── examples/
│   ├── data/                    ← SIMULATED example data sets (also copied into the package: see pyproject.toml)
│   └── make_example_data.py     ← the script that simulated them
├── validation/                  ← checks against PUBLISHED REAL DATA and R (see validation/README.md)
│   ├── data/                    ← the published datasets as CSV
│   ├── scripts/                 ← R scripts: export the data, make reference fits
│   ├── results/                 ← comparison table and figure
│   └── compare.py               ← fits everything with kinetiq and compares with R
├── packaging/windows/           ← recipe for kinetiq.exe and its installer (see docs/WINDOWS.md)
├── app/                         ← entry point for hosting the app online (Streamlit Community Cloud)
├── notebooks/                   ← Google Colab notebook: use kinetiq in the browser, no install
├── paper/                       ← draft JOSS paper (paper.md) and references (paper.bib)
├── docs/                        ← this guide, the roadmap, README images
├── .github/workflows/           ← GitHub Actions: run tests, build the paper PDF, publish releases to PyPI, build the Windows installer
├── .github/ISSUE_TEMPLATE/      ← forms people fill in when they report a bug or ask a question
├── pyproject.toml               ← package "ID card": name, version, dependencies
├── README.md                    ← the front page people see on GitHub
├── CHANGELOG.md                 ← what changed in each version
├── CONTRIBUTING.md              ← how others can help
├── CODE_OF_CONDUCT.md           ← community rules (JOSS requires this)
├── CITATION.cff                 ← how to cite kinetiq (GitHub reads this)
└── LICENSE                      ← MIT open-source license
```

## How a command flows through the code

When you run `kinetiq fit mydata.csv`:

1. **`cli.py`** receives the command and options.
2. **`io.py`** (`read_data`) opens the file, renames columns to standard names
   (`substrate`, `rate`, `inhibitor`, `dose`, `response`) and records units.
3. **`cli.py`** decides which models suit the data (inhibitor column → inhibition models).
4. **`fitting.py`** (`fit` / `compare_models`) fits each model from **`models.py`**,
   computes confidence intervals and AICc, and adds warnings.
5. **`plotting.py`** draws each fit; **`report.py`** combines everything into `report.html`, and
   **`methods.py`** writes the Methods paragraph (`methods.txt`).

## Key ideas, translated

| Term | What it means here |
|---|---|
| Non-linear least squares | Adjust Vmax, Km… until the curve passes as close as possible to the points (minimum sum of squared differences). |
| Residual | Measured value minus fitted value. Should look like random scatter around zero. |
| Standard error | Approximate ± uncertainty of a parameter. |
| Bootstrap | Re-create many "fake repeat experiments" by reshuffling the residuals, refit each, and see how much the parameters vary. Gives robust confidence intervals. |
| Seed | Fixes the random numbers so the bootstrap gives exactly the same answer every time. |
| AICc | A score balancing goodness of fit against number of parameters. Lower is better; it stops you choosing a complex model just because it fits slightly better. |
| Akaike weight | Probability-like score (0–1) for each model being the best of those compared. |
| Weighting | Giving less influence to points that are known to be noisier (e.g. high rates when the error is a percentage). |
| Profile likelihood | A confidence interval found by fixing one parameter at trial values, re-fitting the others, and seeing how far it can move before the fit becomes significantly worse. |
| Unit test | A tiny program that checks one thing is correct, e.g. "rate = Vmax/2 when S = Km". |
| CI (continuous integration) | GitHub runs all tests automatically on every change, on Windows, macOS and Linux. |

## Everyday commands

```bash
pip install -e ".[dev]"      # install your working copy (once)
pytest                        # run all tests
ruff check .                  # check code style
kinetiq fit examples/data/michaelis_menten.csv     # try the tool
python examples/make_example_data.py               # regenerate example data
```

## Good habits

- Make **small commits with clear messages** (e.g. "Add partial mixed inhibition model").
  A history of steady work over months is exactly what JOSS reviewers and PhD committees like to see.
- **Every new feature gets a test.**
- Record user-visible changes in `CHANGELOG.md`.
- Never present simulated data as real measurements.
