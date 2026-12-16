# Changelog

All notable changes to kinetiq are recorded here.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and the project uses [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Added
- Validation on 15 published experimental datasets (Puromycin, β-galactosidase/ONPG, *T. cruzi*
  trans-sialidase, ryegrass dose-response) against R's `nls()`; agreement within 1.3e-4
  (`validation/`, `tests/test_validation_literature.py`).
- Test: a pure non-competitive inhibitor at [I] = Ki halves the apparent Vmax.

### Changed
- Python 3.10 or newer is now required (Python 3.9 reached end of life in October 2025
  and is no longer available on GitHub's Linux test machines).

## [0.1.0] - 2026-12-16

### Added
- Models: Michaelis–Menten, Hill, substrate inhibition, competitive, uncompetitive,
  non-competitive and mixed inhibition, four-parameter logistic dose-response.
- Non-linear least-squares fitting with asymptotic and residual-bootstrap confidence intervals.
- Model comparison with AICc, BIC and Akaike weights.
- Plain-language diagnostic warnings (substrate range, poorly determined or unbounded parameters).
- Flexible CSV/TSV/Excel reader with column synonyms, units and wide-format replicates.
- Figures with residual panels and self-contained HTML reports.
- `kinetiq fit` and `kinetiq models` command-line tools.
- Simulated example data sets and a validation test suite.
