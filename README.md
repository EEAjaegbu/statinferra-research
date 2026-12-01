# StatInferra | Paper 01 reproducibility package

**Release candidate:** v3.1.1 · **Author:** Ebuka Emmanuel Ajaegbu · Independent Researcher, Lagos, Nigeria · [ORCID](https://orcid.org/0009-0000-8244-5633)

Live application: https://statinferra.vercel.app/

Companion manuscript: *A Computational Framework for Exploring Probability Distributions and Statistical Inference: An Interactive R Shiny Laboratory*.

This repository contains StatInferra Version 3.1.1, its companion research manuscript, computational validation results, datasets and reproducibility materials. The manuscript is an author-reviewed working paper and has not undergone formal peer review.

The software is publicly available through GitHub and is prepared for permanent archival preservation through Zenodo.

## Quick start

Extract the archive and open its root directory. In R (tested source-level environment: R 4.5.2 on Windows 11), run `source("environment/install_R_dependencies.R")`, then `shiny::runApp(".")`. This is a conventional local Shiny run, not a reconstruction of the Vercel deployment. The direct packages are shiny and ggplot2. Their exact runtime versions are not recorded in the supplied validation session; no lockfile is claimed. The session record identifies shinylive 0.5.0, but does not establish the deployed package versions.

Run the original base-R validation from the root:

```sh
Rscript validation/Paper_01_Validate_v31.R app.R
```

The unchanged harness writes to `~/paper01-validation/`. Compare its output with `validation/source_validation_checks.csv`; inspect any FAIL rows. The stored v3.1.1 run has 154 PASS rows. The script filename reflects its original v3.1 name. Local machine paths in newly generated session logs should be removed before sharing. The harness tests extracted computational functions, not the complete reactive application.

## Independently recompute the numerical evidence

Python 3.11+ with the packages in `environment/requirements-python.txt` is recommended. From the root:

```sh
python -m pip install -r environment/requirements-python.txt
python scripts/verify_evidence.py
```

The script compares the actual exports with analytical references and writes results and a regenerated comparison plot to `results/recomputed/`. The included `results/verified/` snapshot was produced during packaging. Exact last-bit differences may vary across libraries and platforms. The independent R reference scripts can be run using `Rscript case_studies/01/reference_calculations.R` and `Rscript case_studies/02/reference_calculations.R`. The generated app scripts can be run in RStudio using `source()` in separate clean sessions; their graphs may open in the plotting device. They have been inspected, not executed here. The Normal script was transcribed from the author-provided generated code, with whitespace reformatted. The reference R scripts are newly prepared portable copies, not the original execution logs.

## Evidence map

| Manuscript section | Files |
|---|---|
| 6, Tables 2–3 | `monte_carlo/data/`: two author CSVs with the same 10,000 observations, different event indicators |
| 6.1, Table 4 | `case_studies/01/data/`: 8-row application export and 21-row full-support R reference, plus R summary and query CSVs |
| 6.2, Table 5 | `case_studies/02/data/`: 1,799-point normal export; screenshots and original density PDF in `evidence/` |
| 6.3 | `monte_carlo/evidence/`: author screenshot evidence only; underlying Binomial and repeated-experiment datasets unavailable |
| 7, Table 6 | `validation/`: original harness, new test log and sanitized session record |
| Figures 1–4 | `figures/`: embedded manuscript image assets and original Figure 3; original Normal plot PDF in case study 02 |

The probability exports cover finite plotting windows (Binomial outcomes 0–7, Normal approximately ±2.57583). They are not full-support exports. All supplied observations are synthetic. No actual company transaction data are included. Original evidence filenames are preserved where practical; later calculator captures are named by original capture time. Mobile screenshots are supplementary, not independent test logs.

## Integrity and publication

`SHA256SUMS.txt` lists all packaged files other than itself. On Linux/macOS use `sha256sum -c SHA256SUMS.txt` (macOS may use `shasum -a 256 -c SHA256SUMS.txt`). The exact archived app MD5 is `e9dbd41aff2708ed546b54cefd6ddb23`.

Read `PUBLICATION_CHECKLIST.md` before public upload. The proposed MIT software licence is pending author approval and is not yet an active licence. The manuscript, screenshots and data require a separate author-approved deposit licence. Do not claim the source archive matches the live deployment until verified. No external submission or GitHub release has been made.
