---
title: 'kinetiq: reproducible enzyme kinetics and dose-response analysis in Python'
tags:
  - Python
  - biochemistry
  - enzyme kinetics
  - enzyme inhibition
  - dose-response
authors:
  - name: Md Rifat Islam
    orcid: 0009-0006-3266-4938
    affiliation: 1
affiliations:
  - name: TODO – your department, university, country
    index: 1
date: 16 December 2026
bibliography: paper.bib
---

<!--
  DRAFT. This is a starting structure, not a finished paper.
  Before submitting to JOSS you must:
    * rewrite every section in your own words and from your own experience;
    * replace every TODO;
    * verify every citation yourself (open each DOI);
    * keep the paper roughly 750-1750 words (JOSS limit);
    * check JOSS's current author guidelines, including its policy on
      disclosing the use of AI tools: https://joss.readthedocs.io
-->

# Summary

Steady-state enzyme kinetics and dose-response experiments are among the most common
measurements in biochemistry, molecular biology and drug discovery. Parameters such as the
Michaelis constant ($K_m$), maximal velocity ($V_{max}$), inhibition constants ($K_i$) and
half-maximal inhibitory concentrations (IC50) are obtained by fitting non-linear models to
initial-rate or response data [@michaelis1913; @johnson2011; @cornishbowden2012]. `kinetiq` is a Python
package and command-line tool that performs these fits directly on the untransformed data,
reports parameter uncertainty with bootstrap confidence intervals [@efron1993], ranks
competing mechanisms with the corrected Akaike Information Criterion [@burnham2002], warns
the user in plain language when an estimate should not be trusted, and writes a
self-contained report that makes the analysis reproducible.

# Statement of need

<!-- TODO: In your own words. Describe the problem from YOUR lab experience:
     who analyses this kind of data, what they currently use, and what goes wrong. -->

Linearised analyses such as Lineweaver–Burk plots remain widespread despite distorting
experimental error [@cornishbowden2012]. Non-linear fitting is available in commercial packages
and in general-purpose environments, but the former are not freely reproducible and the
latter require programming experience that many experimental biologists do not have.
`kinetiq` targets bench scientists and students: a single command reads a CSV or Excel file
as exported from a plate reader, detects the experiment type, fits all suitable models, and
explains the result.

TODO: State of the field. Compare kinetiq with existing tools that you have researched
and tried yourself (for example GraphPad Prism, the R packages `drc` and `renz`, KinTek
Explorer). Cite each one only after checking the reference. Explain specifically what
kinetiq adds (e.g. automatic mechanism comparison, diagnostics, reproducible reports,
free and scriptable).

# Functionality

`kinetiq` provides Michaelis–Menten, Hill, substrate-inhibition, competitive,
uncompetitive, non-competitive and mixed inhibition models and the four-parameter logistic
dose-response model. Parameters are estimated by bounded non-linear least squares using
SciPy [@virtanen2020], optionally weighted (1/Y or 1/Y², by iteratively reweighted least squares)
when the scatter grows with the rate. Asymptotic standard errors are always reported; optionally,
profile-likelihood intervals or residual-bootstrap (expanded percentile) intervals are computed,
the latter with a user-supplied random seed so that they are exactly reproducible. When several models are fitted, they are ranked by
AICc and Akaike weights. Diagnostics flag common experimental-design problems, for example
a substrate range that does not reach $K_m$, or an inhibition constant far outside the
tested concentrations. Results are written as CSV tables, figures with residual panels
[@hunter2007], and an HTML report recording the software versions and a checksum of the
input file. Data handling uses NumPy and pandas [@harris2020; @mckinney2010].

# Validation

<!-- TODO: rewrite in your own words. Add bibliography entries for Wratten & Cleland (1963),
     Dickenson & Dickinson (1978) and Olson (2026, doi:10.5281/zenodo.25022181) after checking
     each reference yourself; see validation/README.md. -->

The test suite checks that `kinetiq` recovers known parameters from simulated data for every
model, that bootstrap intervals achieve close to nominal coverage, and that AICc identifies
the mechanism used to simulate the data. In addition, `kinetiq` was compared with R's `nls()`
[@rcore] on 15 published experimental datasets, including the Puromycin data
[@batesandwatts1988], β-galactosidase kinetics, and a ryegrass dose-response experiment
[@inderjit2002]. Parameter estimates and standard errors agreed to within a relative
difference of $1.3 \times 10^{-4}$ (\autoref{fig:validation}). For Michaelis–Menten data the
profile-likelihood interval of $K_m$ can be computed exactly; `kinetiq`'s profile intervals match
it to $10^{-8}$ on 14 datasets, whereas R's `confint()` deviates by up to 1.3% and fails on a
dataset containing a transcription error. On published product-inhibition data for yeast alcohol
dehydrogenase (Wratten & Cleland 1963; Dickenson & Dickinson 1978), `kinetiq` selects the inhibition
type predicted by the enzyme's ordered mechanism in all four experiments, and the three published
inhibition constants lie inside its 95% profile-likelihood intervals.

![Parameter estimates and standard errors from kinetiq and R's nls() for 32 parameters in 15
published datasets.\label{fig:validation}](validation.png)

# Acknowledgements

TODO

# References
