# Roadmap: from v0.1 to a JOSS publication

**Current release: v0.3.0 (19 December 2026)**: Python package on PyPI, point-and-click app,
Windows installer (unsigned) and Colab notebook; see `CHANGELOG.md`.

This is the plan for turning kinetiq into a peer-reviewed publication in the
[Journal of Open Source Software (JOSS)](https://joss.theoj.org). Tick items off as you go.

> **Read first:** JOSS reviews *software*, not just a paper. Reviewers look for
> sustained development over months, real research use, tests, documentation and a clear
> "statement of need". Read the [JOSS review criteria](https://joss.readthedocs.io/en/latest/review_criteria.html)
> and [submission requirements](https://joss.readthedocs.io/en/latest/submitting.html) yourself,
> including the current policy on using AI tools and how to disclose it (an "AI usage disclosure"
> section is required in the paper).
> JOSS also expects the submitting author to be a major contributor to the code, so
> doing the phases below yourself really matters.

## Phase 0 — Foundations ✅ (done, December 2026)

- [x] Package structure, MIT license, `pyproject.toml`
- [x] 8 models, non-linear fitting, bootstrap confidence intervals, AICc model comparison
- [x] Diagnostics, figures, HTML reports, command-line tool
- [x] Test suite (simulated-data validation) and GitHub Actions CI
- [x] README, CONTRIBUTING, Code of Conduct, CITATION.cff, CHANGELOG
- [x] Draft structure for `paper/paper.md`

## Phase 1 — Make it yours and make it real (weeks 1–4)

- [x] Rename the GitHub repository to `kinetiq`.
- [x] Get an ORCID and add it to `CITATION.cff` and `paper/paper.md` (0009-0006-3266-4938).
- [ ] Read through `docs/PROJECT_GUIDE.md` and every file in `src/kinetiq/`; ask about anything unclear.
- [x] **Literature validation, part 1** (done together, December 2026): kinetiq matches R's `nls()` to
      within 1.4 × 10⁻⁴ (estimates) and 1.7 × 10⁻⁴ (standard errors) on 15 published datasets — see `validation/README.md`.
- [ ] **Literature validation, part 2 (you):**
  - [ ] Verify the "Published" values in `validation/README.md` against the original sources
        (Bates & Watts 1988 is in most university libraries; Ritz et al. 2015 is open access) and tick them.
  - [x] Find one published **enzyme inhibition** dataset: yeast ADH product inhibition (Wratten & Cleland 1963;
        Dickenson & Dickinson 1978), see `validation/README.md`. **You:** check the published constants in the paper.
- [ ] **Outlier warning:** the ONPG group 2 dataset shows a single typo can inflate Km four-fold.
      Add a diagnostic that flags points with unusually large standardised residuals (with a test using
      `validation/data/onpg_group2.csv`). A good first feature to write yourself.
- [ ] Run kinetiq on real data from your own lab (with permission) and note what was confusing or missing.
- [ ] **Your first feature:** add a model yourself, e.g. *partial (hyperbolic) mixed inhibition* or the
      *three-parameter logistic*, following "Adding a new model" in `CONTRIBUTING.md`.

## Phase 2 — Features that bench scientists need (weeks 5–10)

From the QA & statistical audit of v0.1.0 (all six issues are now addressed):
- [x] **Audit #2 — weighting:** `--weights none|1/y|1/y2` in the command line (the Python API already
      has `sigma`), a warning when the scatter grows with the rate (Spearman test of |residual| vs fitted),
      and a bootstrap that resamples weighted residuals so it cannot create negative rates.
- [x] **Audit #3 — small-sample intervals** (done: profile-likelihood intervals and expanded-percentile bootstrap): bootstrap percentile intervals are ~15% narrower than
      t-based intervals at n = 10. Note: the audit's suggested fix (rescaling residuals by √(n/(n−p)))
      is *already* implemented; the real cause is that percentile intervals behave like z-intervals.
      Options: profile-likelihood intervals, a studentised bootstrap, or reporting the wider interval.
- [x] **Audit #5 (done by you, in WSL) — information note** when an identifiable constant (e.g. Ksi) lies > 2× above the
      highest concentration tested.
- [x] **Follow-up QA report** (bootstrap freeze on a diverged Ksi, rounding when SE > estimate,
      ∞ for open-ended bootstrap limits, weighted RSS column and IRLS label): all four fixed.
- [x] **v0.2.1 QA handoff report** (blank [S] = 0 points under 1/Y² weighting, asymptotic intervals
      below zero, stress tests on messy inhibition and 4PL data): fixed in v0.2.2.

- [ ] Plate-reader import: read a 96-well layout plus a plate map (which well = which condition).
- [ ] Initial-rate calculation from progress curves (absorbance vs. time → slope of the linear phase),
      including unit conversion with the extinction coefficient (Beer–Lambert).
- [ ] Blank/background subtraction and outlier flagging.
- [x] Weighted fitting option in the command-line tool (`--weights 1/y` or `1/y2`).
- [ ] Global fitting of several data sets sharing parameters (e.g. one Km, a separate Vmax per
      experiment). Real need: the eight ONPG student groups in `validation/data/` differ mainly in
      Vmax (135–209 µM/min), so pooling them inflates the scatter; fitting them separately gives
      Km = 2.98 ± 0.62 mM (mean ± SD).
- [x] Simple web app (Streamlit): `kinetiq app`. Also the Google Colab notebook.
- [x] Windows installer (`kinetiq-<version>-windows-setup.exe`), built and tested on GitHub Actions.
- [x] Test the Windows program on a real Windows laptop (built and checked there in the 15th review).
- [x] Code signing, first try: applied to SignPath Foundation (20 Dec 2026); declined for now because
      the project is new (they want stars, users, outside mentions). Reapply when kinetiq is more widely used.
- [ ] Microsoft Store: free individual developer account (ID check), then an MSIX package that the
      Store signs for free, so students install without a warning. See docs/WINDOWS.md.
- [ ] Get users online: write to lecturers who teach enzyme kinetics practicals, post once on
      r/labrats / r/biochemistry, register on bio.tools, a 2-minute demo video.
- [ ] Put the app online (Streamlit Community Cloud) so people can use it without installing anything.
- [ ] Ask 2–3 lab colleagues to try the app on their own data and write down what confused them.

## Phase 3 — Documentation and users (weeks 8–14, overlapping)

- [ ] Tutorial Jupyter notebook walking through a complete analysis in Python code. (The Colab
      notebook covers point-and-click use; a code tutorial for the Python API is still missing.)
- [ ] Documentation website (MkDocs + GitHub Pages) with API reference and "which model should I use?" guide.
- [x] Publish to PyPI (`pip install kinetiq`): 0.2.0, 0.2.1 and 0.2.2 (2026-12-17) and 0.3.0 (2026-12-19) released via `.github/workflows/release.yml`.
- [x] Archive a release on Zenodo: v0.2.1, v0.2.2 and v0.3.0 (v0.3.0: 10.5281/zenodo.25425297); concept DOI 10.5281/zenodo.25337053 (all versions).
- [ ] Share with your lab, department, and online communities (Biostars, Reddit r/labrats, Bluesky/X);
      ask people to open issues. Evidence of real users strengthens the JOSS submission.

## Phase 4 — Submit to JOSS (not before 15 June 2027)

JOSS's 2026 screening gates (all required, or the submission is desk-rejected; see
[submitting](https://joss.readthedocs.io/en/latest/submitting.html)):
- [ ] **More than six months of public history**: the repository became public on 15 Dec 2026,
      so submit after 15 June 2027.
- [ ] **Iterative development**: JOSS checks how commits are spread over time; a burst of work in a
      few days or weeks counts against you. Keep improving kinetiq steadily, in small commits, every month.
- [ ] **Evidence of research use**, at least by you: kinetiq used on real data in your own project,
      thesis, poster or preprint, ideally also by someone else. Plans for future use do not count.
- [ ] **Open-source practice**: releases, changelog, tests, CI, CONTRIBUTING (done); use issues
      for your own to-do items too, so the history shows the work.

- [ ] Write `paper/paper.md` in your own words: Summary, Statement of need, State of the field,
      Software design, Research impact statement, AI usage disclosure (750–1750 words). Each section in
      the file has questions to answer. Compare with tools you have actually tried.
- [ ] Check the paper PDF builds (GitHub Actions → "Draft JOSS paper" → download artifact).
- [ ] Make sure all JOSS checklist items pass: license, installation instructions, example usage,
      API documentation, automated tests, community guidelines.
- [ ] Write a complete, honest AI usage disclosure (tools, versions, where used, how you verified it).
- [ ] Make a tagged release (e.g. v1.0.0) and Zenodo DOI.
- [ ] Submit at https://joss.theoj.org/papers/new and respond to reviewers on GitHub.

## Ideas for later

- Bayesian fitting (posterior distributions for Km/Ki)
- Tight-binding (Morrison) inhibition for potent inhibitors
- Two-substrate mechanisms (ping-pong, ordered sequential)
- Integration with R via `reticulate`
