# Validation on published experimental data

This folder checks that kinetiq gives correct answers on **real, published measurements**,
by comparing it with an independent, long-established implementation: R's `nls()`.

![kinetiq vs R](results/comparison.png)

## Result

On 15 published datasets (32 parameters), kinetiq's parameter estimates and standard errors
agree with R's `nls()` to within a relative difference of **1.3 × 10⁻⁴** (most agree to 6–8
significant digits). The residual sums of squares agree to better than 10⁻⁶, i.e. both
programs find the same best fit. This is checked automatically on every change by
`tests/test_validation_literature.py`.

The two programs are independent: kinetiq uses SciPy's trust-region reflective algorithm and
its own starting values; R uses Gauss–Newton with its own self-starting model (`SSmicmen`)
for Michaelis–Menten, and the bounded PORT algorithm for the dose-response model.

## Profile-likelihood confidence intervals

For the Michaelis–Menten model the profile likelihood of Km can be computed exactly (with Km fixed,
the best Vmax is a linear least-squares solution), which gives an exact reference:

| Datasets | kinetiq `--ci profile` | R `confint()` |
|---|---|---|
| 13 MM datasets (Km) | max. relative error 1 × 10⁻⁸ | max. relative error 1.3 × 10⁻² |
| ONPG group 2 (contains a typo) | (0.715, ∞) = exact | fails (lower 5.38, upper NA) |
| Ryegrass dose-response (4 parameters) | agrees with R to < 0.02% | — |

R's profiler interpolates a spline through a few profile points, which limits its accuracy;
kinetiq solves for each bound directly. Results: `results/profile_comparison.csv`.

## Datasets

| File(s) | Experiment | Model | Original source | Redistributed from |
|---|---|---|---|---|
| `puromycin_treated.csv`, `puromycin_untreated.csv` | Galactosyltransferase (Golgi membranes): initial rate vs substrate, enzyme untreated / treated with puromycin | Michaelis–Menten | Treloar (1974), MSc thesis, University of Toronto; Bates & Watts (1988), *Nonlinear Regression Analysis and Its Applications*, Wiley, Appendix A1.3 | R `datasets` package |
| `onpg_group1.csv` … `onpg_group8.csv` | β-galactosidase initial rate vs ONPG, eight student groups (University of Málaga) | Michaelis–Menten | Aledo, J. C. — R package `renz` v0.2.1 | CRAN `renz` |
| `tcts_lactose_*.csv` | *Trypanosoma cruzi* trans-sialidase, rate vs donor at four lactose concentrations | Michaelis–Menten (apparent) | *Biochemistry* 2008, 47, 3507–3512 (PMID 18284211) | CRAN `renz` |
| `ryegrass.csv` | Ryegrass root length vs ferulic acid | 4-parameter logistic | Inderjit, Streibig & Olofsdotter (2002), *Physiologia Plantarum* 114, 422–428 | CRAN `drc` |

The data files carry their source in their first lines. They come from GPL-licensed R packages;
measured values are facts, but please keep the attribution when reusing them.

### Note on the puromycin enzyme

The data come from Margaret A. Treloar's MSc thesis, *Effects of Puromycin on
Galactosyltransferase in Golgi Membranes* (University of Toronto, 1974), as given in R's
dataset bibliography (`share/bibliographies/datasets.R` in the R sources) and in Bates & Watts
(1988), Appendix A1.3. The enzyme is therefore **galactosyltransferase** in Golgi membranes. The
amount of radioactive product was counted (counts/min) at each substrate concentration (ppm), and
the initial rate (counts/min/min) was calculated from these counts; the experiment was done once
with the enzyme treated with puromycin and once untreated. The thesis itself was not consulted:
the exact substrate and enzyme source are not stated in these secondary sources.

## Comparison with published values

These are the values reported in the literature for the same data. **They must be checked by
you against the original publications** before being quoted anywhere (paper, poster, interview).

| Dataset | Parameter | kinetiq | Published | Source | Verified? |
|---|---|---|---|---|---|
| Puromycin, treated | Vmax | 212.7 | 212.7 | Bates & Watts (1988) | ☐ |
| Puromycin, treated | Km | 0.06412 | 0.06412 | Bates & Watts (1988) | ☐ |
| Ryegrass | IC50 (ED50) | 3.058 | 3.06 | Ritz et al. (2015) *PLoS ONE* 10:e0146021 (drc paper, LL.4 model) | ☐ |
| Ryegrass | Hill slope | 2.982 | 2.98 | same | ☐ |

## Interesting findings (good material for the paper's "Validation" section)

- **ONPG group 2** contains a probable transcription error: a rate of 12.9 at 8 mM where the
  neighbouring points imply ~130. This single point inflates Km about four-fold (12.4 mM vs
  2.3–3.4 mM for the other seven groups) and R² drops to 0.74. kinetiq flags Km as poorly
  determined, and the residual plot makes the outlier obvious; an explicit outlier warning
  is planned (see `docs/ROADMAP.md`).
- **TcTS**: the apparent Km at the two higher lactose concentrations (11–15 mM) is above the
  highest donor concentration tested (7.7 mM); kinetiq warns that Vmax and Km are extrapolated.

## Reproducing

```bash
# 1. (only if you change the data) export the datasets from the R packages
Rscript validation/scripts/export_datasets.R <folder with .rda files>
# 2. reference fits with R
Rscript validation/scripts/r_reference.R
# 3. kinetiq fits, comparison table and figure
python validation/compare.py
```

Results: `results/r_reference.csv`, `results/comparison.csv`, `results/comparison.png`.
Reference fits were made with R 4.3.3.

## Still missing: enzyme inhibition

No suitable published inhibition dataset (raw rates at several inhibitor concentrations plus
reported Ki) was found in R packages. See the roadmap for how to add one.
