# Contributing to kinetiq

Thank you for your interest in kinetiq! Contributions of all sizes are welcome —
from reporting a typo to adding a new kinetic model.

## Reporting bugs and asking for features

Open an [issue](https://github.com/mdrifatislam-biochemist/kinetiq/issues) and include:

- what you did (the command or code, and ideally a small data file),
- what you expected to happen, and what happened instead,
- your kinetiq version (`kinetiq --version`) and operating system.

## Getting help

If you are unsure how to analyse your data, [open a question](https://github.com/mdrifatislam-biochemist/kinetiq/issues/new/choose).

## Setting up a development copy

```bash
git clone https://github.com/mdrifatislam-biochemist/kinetiq.git
cd kinetiq
python -m venv .venv
source .venv/bin/activate          # on Windows: .venv\Scripts\activate
pip install -e ".[dev]"
pytest                              # all tests should pass
```

Or, with conda:

```bash
conda env create -f environment.yml
conda activate kinetiq
pytest
```

## Making a change

1. Create a branch: `git checkout -b my-change`.
2. Make your change and **add a test** for it in `tests/`.
3. Run `pytest` and `ruff check .` and make sure both pass.
4. Add a line to `CHANGELOG.md` under *Unreleased*.
5. Open a pull request describing what you changed and why.

## Adding a new model

Models live in `src/kinetiq/models.py`. To add one:

1. Write the rate equation as a function, with a docstring giving the equation.
2. Add a `Model(...)` entry to `MODELS` with parameter names, bounds and an initial-guess function.
3. Add tests in `tests/test_models.py` (limiting cases, e.g. "reduces to Michaelis–Menten when I = 0")
   and in `tests/test_fitting.py` (recovers known parameters from simulated data).
4. Cite the source of the equation in the docstring.
