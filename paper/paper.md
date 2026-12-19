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
  HOW TO USE THIS FILE
  JOSS (2026 rules) requires exactly these sections: Summary, Statement of need, State of the
  field, Software design, Research impact statement, AI usage disclosure, Acknowledgements,
  References. Total length 750-1750 words. No API documentation in the paper.
  Rules: https://joss.readthedocs.io/en/latest/paper.html

  Each section below has a comment with (1) what JOSS wants, (2) questions for YOU to answer
  from your own experience, and (3) facts you can use. Text outside comments is a DRAFT to
  rewrite in your own words. Delete every comment before submitting.
  Earliest possible submission: after 15 June 2027 (6 months of public history), and only with
  evidence that kinetiq is used in research (see "Research impact statement").
-->

# Summary

<!-- JOSS: high-level purpose, for a NON-SPECIALIST reader. No jargon; explain what an enzyme
     rate constant is in one sentence. ~150-200 words. -->

Steady-state enzyme kinetics and dose-response experiments are among the most common
measurements in biochemistry, molecular biology and drug discovery. Parameters such as the
Michaelis constant ($K_m$), maximal velocity ($V_{max}$), inhibition constants ($K_i$) and
half-maximal inhibitory concentrations (IC50) are obtained by fitting non-linear models to
initial-rate or response data [@michaelis1913; @johnson2011; @cornishbowden2012]. `kinetiq` is a Python
package and command-line tool that performs these fits directly on the untransformed data,
reports how uncertain each parameter is, ranks competing mechanisms with the corrected Akaike
Information Criterion [@burnham2002], warns the user in plain language when an estimate should not
be trusted, and writes a self-contained report that makes the analysis reproducible.

# Statement of need

<!-- JOSS: what problem, WHO the users are, relation to other work. Reviewers reject vague text.
     ~200-300 words.
     YOUR questions (answer honestly, from your own lab experience):
       1. In your lab or course, how did people get Km / Ki / IC50? Which software, which plot?
       2. What went wrong, or what was hard? (A real example is worth more than any claim.)
       3. Who exactly would use kinetiq? (e.g. MSc students, small labs without Prism licences)
       4. What does kinetiq let them do that they could not do before? -->

Linearised analyses such as Lineweaver–Burk plots remain widespread despite distorting
experimental error [@cornishbowden2012]. Non-linear fitting is available in commercial packages
and in general-purpose environments, but the former are not freely reproducible and the
latter require programming experience that many experimental biologists do not have.
`kinetiq` targets bench scientists and students: a single command reads a CSV or Excel file
as exported from a plate reader, detects the experiment type, fits all suitable models, and
explains the result.

# State of the field

<!-- JOSS: compare with commonly used tools AND justify "build vs. contribute": why not add these
     features to an existing project instead? ~200-300 words.
     YOUR tasks:
       1. Try each tool yourself (at least read its documentation) and note what it can and
          cannot do. Candidates: GraphPad Prism (commercial); R packages drc (dose-response) and
          renz (enzyme kinetics, used in our validation); Python lmfit (general curve fitting);
          KinTek Explorer and COPASI (mechanistic/kinetic simulation); any others you find.
       2. For each, one honest sentence: what it does well, and what is missing for a bench
          biologist (cost? coding needed? no model comparison? no inhibition models?).
       3. Build vs. contribute: why a new Python package rather than adding to renz or lmfit?
          (Possible reasons to CHECK, not assume: different language/audience, they are general
          libraries rather than end-user tools, scope differences.)
     Cite each tool only after opening its reference yourself. -->

TODO

# Software design

<!-- JOSS: the TRADE-OFFS you weighed and WHY they matter for the science, not a file list.
     ~250-350 words. Pick the 3-4 decisions you understand best and explain each as
     "we could have done A or B; we chose B because ...".
     Decisions in kinetiq you can draw on (read docs/PROJECT_GUIDE.md and validation/README.md):
       - Fit untransformed data by non-linear least squares instead of linearised plots.
       - Three interval methods: asymptotic (fast, symmetric, can go below zero), profile
         likelihood (asymmetric, may be open-ended), bootstrap with expanded percentiles
         (plain percentiles were too narrow at small n). Why offer more than one?
       - Weighting by iteratively reweighted least squares with weights from the FITTED curve,
         not the noisy measurements; blank points at [S] = 0 excluded from weighted fits.
       - Identifiability: parameters the data cannot determine are reported as "not determined"
         instead of with a misleading standard error.
       - Model choice by AICc and Akaike weights rather than R² or p-values.
       - Plain-language warnings and a self-contained HTML report with a data checksum
         (reproducibility) versus a richer but harder interface.
       - One set of calculations behind four interfaces: a point-and-click app (also as a Windows
         program that needs no Python and works offline), a Colab notebook, the command line, and
         the Python API. The app shows the equivalent command, and every output records the settings.
       - Publication outputs: 600-dpi PNG, PDF and SVG figures and a generated Methods paragraph. -->

TODO

# Research impact statement

<!-- JOSS: EVIDENCE of use, not plans. "Aspirational statements about future use are not
     sufficient." At minimum, use by the developer in research.
     What you have now (credible significance): the validation below, PyPI and Windows releases
     (v0.3.0, 19 Dec 2026), Zenodo DOI, tests.
     What you still need (realised impact), any of:
       - kinetiq used on real data in your own research (thesis, lab project, poster, preprint);
       - another lab or student using it (an issue they opened, an email, a thesis that cites it);
       - a course or workshop where it was used.
     Collect these from now on, with links. -->

The test suite checks that `kinetiq` recovers known parameters from simulated data for every
model, that bootstrap intervals achieve close to nominal coverage, and that AICc identifies
the mechanism used to simulate the data. In addition, `kinetiq` was compared with R's `nls()`
[@rcore] on 15 published experimental datasets, including the Puromycin data
[@batesandwatts1988], β-galactosidase kinetics, and a ryegrass dose-response experiment
[@inderjit2002]. Parameter estimates agreed to within a relative difference of
$1.4 \times 10^{-4}$ and standard errors to within $1.7 \times 10^{-4}$ (\autoref{fig:validation}). For Michaelis–Menten data the
profile-likelihood interval of $K_m$ can be computed exactly; `kinetiq`'s profile intervals match
it to $10^{-8}$ on 14 datasets, whereas R's `confint()` deviates by up to 1.3% and fails on a
dataset containing a transcription error. On published product-inhibition data for yeast alcohol
dehydrogenase (Wratten & Cleland 1963; Dickenson & Dickinson 1978), `kinetiq` selects the inhibition
type predicted by the enzyme's ordered mechanism in all four experiments, and the three published
inhibition constants lie inside its 95% profile-likelihood intervals.
<!-- TODO: add bibliography entries for Wratten & Cleland (1963), Dickenson & Dickinson (1978) and
     Olson (2026, doi:10.5281/zenodo.25022181) after checking each reference yourself. -->

![Parameter estimates and standard errors from kinetiq and R's nls() for 32 parameters in 15
published datasets.\label{fig:validation}](validation.png)

# AI usage disclosure

<!-- JOSS REQUIRES this section. It must name the tools and versions, say where they were used
     (code, tests, docs, paper) and what kind of help (generation, refactoring, drafting...),
     and confirm that you reviewed, edited and validated all AI output and made the core design
     decisions. Incomplete disclosure is treated as an ethical breach. Be specific and honest.
     TODO: add the exact model names and versions (in the Claude app: the model shown for your
     sessions; for Gemini, the version you used). Edit the draft below so it is TRUE for you,
     especially the last sentence: it must describe what you actually did. -->

Generative AI was used extensively in developing `kinetiq`. Claude (Anthropic; TODO: model and
version), used through Claude Code, generated most of the source code, the tests, the validation
scripts, the documentation and a first draft of this paper, under the author's direction.
Gemini (Google; TODO: version) was used to perform independent quality-assurance audits of
released versions, whose findings were then fixed and covered by regression tests. TODO: describe
your own role precisely, e.g. which design decisions you made, how you checked the code (reading
it, running the test suite, comparing results with R and with published values), and which
sections of this paper you wrote yourself.

# Acknowledgements

TODO

# References
