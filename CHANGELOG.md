# Changelog

All notable changes to kinetiq are recorded here.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and the project uses [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Added
- Code signing policy (`docs/CODE_SIGNING_POLICY.md`), linked from the README, in preparation for
  free code signing of the Windows installer by SignPath Foundation.
- The Windows page and roadmap record the code signing status (not signed yet) and the options.

## [0.3.0] - 2026-12-19

The point-and-click app and the Windows program, plus fifteen rounds of external review. Most fixes
make lab files read more safely and messages clearer; the validation against published and
reference results still passes. The app needs Streamlit 1.49 or newer.

### Added
- **Point-and-click app** (`kinetiq app`, after `pip install "kinetiq[app]"`): upload a file, pick an
  example or type the data in; choose model, weighting and interval method from menus; see the model
  comparison, parameter table, warnings and figures; download the report, tables or everything as a ZIP.
  It calls the same functions as `kinetiq fit` and shows the equivalent command. Built with Streamlit;
  `app/streamlit_app.py` lets it be hosted on Streamlit Community Cloud.
- The example data sets (and the real yeast ADH data set) are now installed with the package.
- **Windows installer** (`kinetiq-<version>-windows-setup.exe`, attached to each GitHub release): installs
  kinetiq as a normal program with its own window, Start-menu entry and icon; no Python and no
  administrator rights needed. Built and tested (self-test, silent install and uninstall) by a new
  GitHub Actions workflow; see `docs/WINDOWS.md`, which also describes the code-signing plan.
  New `desktop` extra (`pip install "kinetiq[desktop]"`) and `python -m kinetiq.desktop` launcher.
- **Publication outputs:** every figure can be downloaded as a 600-dpi PNG and as vector PDF and SVG,
  and a ready-to-adapt **Methods paragraph** describes exactly what was done (models, weighting,
  model selection, interval method, parameters with units). `kinetiq fit` writes it as `methods.txt`.
- Fill-in CSV templates (kinetics, inhibition, dose-response) in the app, and a plain message when an
  uploaded file has no measured values yet.
- Modern look for the app: gradient header, dark sidebar with numbered steps, summary tiles for the
  results, card-style sections (`kinetiq/templates/app.css`).
- `kinetiq app` opens the browser itself (also under WSL, through Windows) and skips Streamlit's
  first-run e-mail question; `--no-browser` turns the browser opening off.
- Issue forms (bug report, feature request, question) and a pull-request checklist.

### Fixed
- **Results no longer depend on the units.** With concentrations in mol/L (e.g. 1e-9 M) or rates in M/s
  the optimiser stopped short of the best fit (IC50 0.892 instead of 0.944 nM in one test). Data are now
  rescaled internally before fitting and the results converted back; M, nM and µM give the same answer.
- Files from real labs are read correctly: decimal commas, a title row above the column names, text or
  empty cells (`nd`, `<0.1`, ` `; left out and listed), `control`/empty in the inhibitor column (= 0),
  empty unit brackets, and old `.xls` files. Duplicate columns, or replicates plus an average column,
  give a clear message instead of a crash.
- Numbers in lab files are read more safely (third external review): each column gets its own decimal
  mark, decided by the values that can only be read one way; a value that could mean either (`1.125` or
  `1,000`) follows the other columns and is reported in a note whenever it is read as thousands.
  European numbers stored as text in Excel, dot thousands in semicolon files and quoted decimal commas
  in comma files are now read correctly. Spaces are accepted only between digit groups (`1 000`), so a
  typo like `1 2` is left out and listed instead of read as 12; `inf`, `nan` and `1_2` are not numbers.
- UTF-16 files without a byte-order mark (big- or little-endian); an Excel value merged across several
  columns in the data is used once, not copied into each column; a title merged over the header no
  longer hides the real header row; duplicate column names are caught regardless of capitals and units,
  and replicate columns in different units give a clear message; Excel formulas without saved results
  (files made by scripts) are explained, with the fix (open and save the file in Excel).
- Fourth external review: a column that mixes decimal commas and points (`1,109` and `1.958`) is read
  with both as decimal marks and a note, instead of 1000× too large; scientific notation never has
  thousands separators (`1,500e-9` is 1.5e-9); `0 500` is a typo, not 500; a unit in the row above the
  header is only used for the same column (or for replicates under Rate/Response); a semicolon inside
  quotes no longer changes how a comma file is read; `uM/min` and `µM/min` are the same unit; `1,` is
  read as 1; empty merged cells give no note.
- Fifth external review: settings that cannot work are refused with a plain message instead of giving
  nonsense: `--confidence 95` (it must be a fraction, 0.95), negative or very few (< 50) bootstrap
  resamples, and a resample count together with `--ci profile`/`asymptotic` (it was silently ignored).
  A missing Excel sheet or a damaged Excel file gives a clear message instead of a crash, and
  `--sheet 2` picks the second sheet. The same model named twice (`-m mm -m michaelis_menten`) is fitted
  once. A column using one number style throughout (`0.5`, `1.500`, `1,000`) is no longer taken as
  mixed. In the app, failed models show why they failed and counts show no `NaN`; models that AICc
  cannot rank are not called "best" in the app or the report; the Methods text names the interval
  method when no standard error could be computed.
- Sixth review: no bootstrap interval for a parameter the data cannot determine when its
  refits only stayed near the best fit (a warning points to profile intervals); standard errors
  more than 10,000 times the estimate count as undetermined; a plateau at exactly 0 is no longer
  reported as undetermined; the 4PL curve is always reported with bottom as the lower plateau,
  and a rising curve's IC50 is explained as an EC50 in the Methods text; a warning when there are
  fewer different concentrations than parameters; `sigma` must be positive and finite, with one
  value per row, and follows the rows that are left out; whole numbers only for bootstrap
  resamples; profile intervals end at a bound the estimate sits on; both bounds of an interval
  without a standard error are given to the same precision; "only one model could be fitted" is
  no longer reported as "too few data points"; separate warnings for an all-negative curve with
  relative weighting and for user-supplied sigma; a value like `1,109` next to dot decimals gets a
  "could mean" note; the app reports damaged Excel files plainly and offers the sheets of `.xlsm`
  files; the "no kinetiq columns" note names the sheet that was read; the Hill and 4PL equations
  no longer overflow for extreme values; a real `.xls` file is now tested.
- Seventh review: bootstrap resamples of the 4PL curve keep bottom as the lower plateau, so
  plateaus are never mixed in the intervals; the app shows the file's notes (e.g. "the data are on
  another sheet") before saying the columns are missing; the command line stops with a plain
  message, without trying any fit, when no kinetiq columns are found; `sigma` must be one column
  of numbers; blanks at [S] = 0 no longer count as a tested concentration; clearer wording for
  parameters that cannot be determined, and "not determined" instead of "— – —" in the app;
  weightings are always written 1/Y and 1/Y²; no scatter warning for an exact curve; .xls files
  are read without a pandas deprecation notice (with calamine when installed).
- Eighth review: the parameter box in figures goes to the corner that hides no data or curve
  (it covered the falling end of substrate-inhibition curves), and shows units and proper minus
  signs; the weighted-residual axis says the residuals are scaled; the HTML report gives model
  names, whole-number counts, a Unit column, and a sentence when models could not be ranked; the
  desktop app no longer empties the running copy's log when started twice, escapes the log
  folder in its error page, closes a log handle it left open, survives the window being closed
  during start-up, and checks for .xls support in its self-test; corrected numbers in the paper
  and validation notes (standard errors agree with R to 1.6e-4; the ryegrass `bottom` lower bound
  differs from R by 0.6% because R's bound lies outside the confidence region); "Getting help"
  section in the README; complete docstrings for the public functions; Python 3.14 tested.
- Windows program check (verdict GO): an empty concentration is reported even next to an
  unreadable one; rows with no measured rate are not counted as inhibitor controls; shorter
  figure download labels (PNG, PDF, SVG) so they fit on small laptop screens.
- Final release check (verdict GO; these only improve the notes): Excel errors such as #N/A at the
  start of a CSV line are read as unreadable cells, not dropped as comment lines; empty substrate or
  dose cells get a note; row numbers in notes match the lines of the file, comment lines included;
  empty inhibitor cells are counted once, not once per replicate column.
- Release check: the text 'nan' typed into the inhibitor column is no longer taken as 0 (only
  truly empty cells are); `compare_models` keeps the units in each model's warnings; the Colab
  notebook names the real reason when models could not be ranked.
- Pre-release review: the app needs Streamlit 1.49 or newer (`width="stretch"`), so the minimum
  version is now 1.49; 'n/a', 'na' and dashes in the inhibitor column are no longer taken as 0 (they
  often mean "missing"), so that row is left out and named; `kinetiq app` listens only on this
  computer (127.0.0.1); the yeast ADH example says correctly that NAD⁺ inhibits against NADH; the
  Colab notebook and validation table use the current wording and three-decimal Akaike weights.
- Eleventh review: text in the inhibitor column that is not a number or a word meaning "no
  inhibitor" (e.g. '5 uM') is no longer read as 0 (an uninhibited control); that row is left out and
  named in a note. One rounding rule for both limits of an interval, standard errors in scientific
  notation keep two significant figures (9.0e-07), the Akaike weight has three decimals everywhere,
  and true minus signs are used in exponents and in every output. Warnings use the displayed
  parameter names (Hill slope, K0.5) and units; the IC50 warning says where IC50 lies and what to
  measure; the plateau warning also covers a plateau just above zero. Unreadable response cells are
  reported once. Scientific wording: the Hill coefficient below 1, Vmax and Km in the
  substrate-inhibition model, and how weighted AICc is computed.
- Tenth review (no problem found that changes a fitted number): changing a unit after pressing
  Analyse now marks the results out of date; true minus signs for negative AICc values and report
  numbers; the template hint disappears once a file is uploaded; the methods text uses readable
  parameter names (Hill slope, Bottom); "far above the tested concentration" warnings give the unit.
- Ninth review: the parameter box never hides a measured point or a curve. Corners that would cover
  a data point (marker size included) are ruled out before corners that touch a curve, and when no
  corner is empty (long units, many curves, an outlier in the corner) the box goes outside the plot,
  below the legend. More than 8 inhibitor levels get an ordered colour scale instead of repeated
  colours. With more than 2,000 points, the markers in PDF/SVG files are stored as a 300 dpi image
  (50,000 points: 0.4 MB instead of 12 MB per SVG). Logs are appended to (moved aside above 2 MB),
  so a second copy of kinetiq or `--self-test` no longer empties a running copy's log. Long column
  lists in messages are shortened ("and 190 more"). App: separate substrate and inhibitor units for
  typed inhibition data; a note when typed rows with an empty cell are left out; readable
  parameter names (Hill slope, K0.5) with a one-line meaning of each; weighting in the fit caption;
  AICc and ΔAICc explained; help texts on every setting; typographic minus signs in warnings; the
  spinner names the slow step only when there is one. Docs: the validation maxima are now upper
  bounds (1.4 × 10⁻⁴ and 1.7 × 10⁻⁴). Tests no longer leak replaced app functions into later tests.
- Clear messages instead of nonsense fits for log10 doses, negative or all-zero concentrations and
  negative rates; all compared models are fitted to the same points.
- The report and app no longer crash when R² or AICc cannot be calculated (all-zero rates, very few points).
- Methods paragraph: leaves out models that failed to fit, says when AICc could not rank the models,
  gives n before and after excluding blanks, keeps one-sided intervals, and states that "±" is the
  asymptotic standard error, that profile intervals use the F distribution, and that weights were held
  fixed for the intervals.
- Reports made in the app now include the SHA-256 checksum of the uploaded file.
- Bootstrap warns when there are too few degrees of freedom or many refits failed.
- Warnings name the app's settings instead of only command-line flags; the Akaike weight is described
  as a share of evidence; the command shown in the app includes the Excel sheet and Windows-safe quotes.
- Windows program: opens a "Starting…" window at once; only one copy at a time; works behind campus
  proxies; fits small screens; never leaves hidden processes in browser mode; better logs; the
  installer closes a running kinetiq before updating. Docs: requirements, offline use, updating,
  antivirus, the "Unknown publisher" SmartScreen text, and log-folder instructions.

These were found by an external QA review of the Windows installer and app (December 2026).
- Second review (35 lab-style test files): Windows-1252 files with "µ" are read correctly (they were
  mistaken for UTF-16); in comma-separated files "1,000" is a thousand (it was read as 1.0), and the
  decimal mark is decided for the whole file; the separator and header row are found by looking for the
  column names (titles with commas, up to 100 lines of instrument metadata); merged Excel cells are
  filled in (merged inhibitor blocks were set to 0), and a merged unit header above rep1, rep2, … is
  used; repeated column names are explained; notes about unreadable rate cells are no longer lost.
- Clear messages for all-zero or constant responses, a single inhibitor concentration, and files where
  no row has plain numbers; no false "hit its lower bound" warning for values in mol/L or M/s.
- Akaike weights are only given when at least two models have a finite AICc; the Methods paragraph and
  the command line say when models could not be ranked, mention exact ties, and print confidence levels
  exactly (97.5%, not 98%). Inhibition figures put the legend outside the plot.
- Bootstrap with relative weighting could take minutes when single refits failed to converge; a refit
  now gives up after 400 evaluations and is counted as failed, as before.
- New warning when a dose-response plateau is at or below zero under 1/Y or 1/Y² weighting (the
  weighting then distorts the fit).

### Changed
- README: removed the outdated "PyPI release is planned" note, shows how to download an example
  file after `pip install`, and mentions the blank-point rule and the ADH validation.
- GitHub Actions updated to their current versions (Node.js 24); the release workflow can be run
  by hand to build and test the package without publishing.

## [0.2.2] - 2026-12-17

Fixes from the v0.2.1 QA handoff report, plus the Colab notebook and the ADH inhibition validation.

### Added
- Google Colab notebook (`notebooks/kinetiq_colab.ipynb`) to run kinetiq in the browser without
  installing anything: choose an example or upload a file, pick settings from menus, and download
  the report. Linked from the README ("Open in Colab").
- Validation of the inhibition models on published data: product inhibition of yeast alcohol
  dehydrogenase (Wratten & Cleland 1963; Dickenson & Dickinson 1978; digitised by Olson 2026,
  CC BY 4.0). kinetiq chooses the inhibition type predicted by the enzyme's mechanism in all four
  experiments, and the three published constants lie inside its 95% profile intervals.
- Zenodo DOI (10.5281/zenodo.25337053, all versions) in `kinetiq cite`, the reports, CITATION.cff and a README badge.

### Fixed (v0.2.1 QA handoff report)
- Blank points at [S] = 0 are now left out of `1/y` and `1/y2` weighted fits, with a warning. Their
  predicted rate is zero, so relative weighting gave them almost infinite weight: with three blanks,
  the Km interval under `1/y2` widened from about 2.7–3.6 to 0–204.
- A warning now appears when an asymptotic interval of a positive parameter goes below zero, and
  points to profile or bootstrap intervals.
- Interval limits that reach a parameter's technical floor are shown as 0 instead of 1e-12.
- Profile intervals of a positive parameter could show a lower limit of −∞ when one search step
  jumped past the parameter's floor; they now stop at the floor (0).
- No more NumPy "invalid value" warnings when a parameter cannot be determined.
- Stress tests (negative rates, missing and unbalanced replicates, missing values, partial curves) on
  all inhibition models and the 4PL model, under every weighting and interval method, ran without
  errors.

## [0.2.1] - 2026-12-17

First release archived on Zenodo (the 0.2.0 archive did not complete).

### Added
- `kinetiq cite` prints a ready-to-use citation and BibTeX entry (`--bibtex` for BibTeX only);
  `kinetiq --version` and `kinetiq --help` name the author, and every HTML report ends with
  the full citation instead of only "please cite kinetiq".

## [0.2.0] - 2026-12-17

First release on PyPI (`pip install kinetiq`).

### Added
- Validation on 15 published experimental datasets (Puromycin, β-galactosidase/ONPG, *T. cruzi*
  trans-sialidase, ryegrass dose-response) against R's `nls()`; agreement within 1.3e-4 (estimates) and 1.6e-4 (standard errors)
  (`validation/`, `tests/test_validation_literature.py`).
- Test: a pure non-competitive inhibitor at [I] = Ki halves the apparent Vmax.

### Added (audit issues #2 and #3)
- Weighted fitting: `--weights 1/y` and `--weights 1/y2` (Python: `fit(..., weights=...)`), using
  iteratively reweighted least squares with weights from the fitted curve; AICc/BIC include the
  weighting term so models remain comparable.
- Warning when the scatter grows with the response (Spearman test), suggesting weighting.
- Weighted residual bootstrap (standardised residuals), which can no longer create negative rates
  by moving large high-rate residuals onto low-rate points; residuals are also centred.
- Profile-likelihood confidence intervals: `--ci profile` (Python: `fit(..., ci="profile")`).
  They match the exact solution to 1e-8 on 14 published Michaelis–Menten datasets, where R's
  `confint()` differs by up to 1.3% and fails on one dataset.
- Figures show weighted residuals for weighted fits; reports state the weighting.

### Added (audit issue #5, contributed by Md Rifat Islam)
- Information note when a well-determined constant (e.g. Ksi, Ki) lies 2–100× above the highest
  tested concentration: its upper limit is uncertain and higher concentrations would narrow it.

### Changed
- Bootstrap intervals are now *expanded percentile* intervals. Plain percentile intervals were too
  narrow with few points (simulated coverage 90–92% for a nominal 95% at n = 10; now 95%).
- Added `environment.yml` for installing with conda.
- Python 3.10 or newer is now required (Python 3.9 reached end of life in October 2025
  and is no longer available on GitHub's Linux test machines).

### Fixed
(from an external QA & statistical audit of v0.1.0)
- Parameters that cannot be determined from the data (e.g. a substrate-inhibition constant
  running off to infinity) were reported with a meaningless near-zero standard error
  (e.g. 8e8 ± 7e-17), because SciPy's covariance uses a truncated pseudo-inverse. kinetiq
  now computes the covariance itself from a scaled Jacobian, reports such parameters as
  "not determined" with a plain-language warning, and no longer understates the other
  parameters' errors in that fit. Well-posed fits are unchanged (validation against R).
- `model_comparison.csv`: column `k` renamed to `n_params`; the report states that AICc and
  BIC count the residual variance (K = n_params + 1).
- Figures and reports: values rounded to the precision of their standard error and
  consistent between figure and report; "±" labelled as standard error; fitted curves drawn
  only over the measured concentration range; proper symbols (Vmax, Km, µM) and model names.
- Very small p-values in warnings are shown as "p < 0.001" instead of "p = 0.000".

(from the follow-up QA report on the updated version)
- Bootstrap froze when the best fit had a diverged constant (e.g. Ksi ~ 1e8 with [S] <= 1.1):
  its finite-difference derivative underflowed to zero, so every refit stayed at the best fit,
  giving a zero-width Ksi interval and a biased Vmax interval. Refits now also start from the
  data-driven guess for such constants and keep the better fit.
- Bootstrap intervals for a constant the data cannot bound from above are open-ended
  (upper limit ∞, as with profile intervals) instead of the value where the refits stopped.
- Values whose standard error is as large as the value keep three significant figures
  (464 ± 1300, not 500 ± 1300), and a positive confidence limit is no longer shown as 0.
- Weighted fits: `model_comparison.csv` has a `weighted_RSS` column (the quantity the fit
  minimises), the summary prints it, and the weighting label and report state that weights
  come from the fitted curve (IRLS, 1/Ŷ²) rather than from the observed values.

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
