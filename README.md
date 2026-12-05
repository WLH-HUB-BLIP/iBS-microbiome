# IBS_Microbiome_CrossCohort_Audit

Cross-cohort audit of machine-learning-based gut microbiome diagnostics for diarrhea-predominant irritable bowel syndrome (IBS-D), combined with two-sample Mendelian randomization to identify causal microbial taxa.

This repository accompanies the manuscript **"Generalization Collapse in Microbiome-Based Diagnosis of IBS: A Methodological Critique and a Mendelian Randomization Route to Causal Microbial Targets."**

## Overview

Gut-microbiome-based diagnostic models for IBS often report high accuracy in internal cross-validation, yet few are tested across independent cohorts. This project systematically evaluates the cross-cohort generalizability of a 14-genera logistic-regression model and dissects the contribution of batch effects to its apparent performance. In parallel, we use two-sample Mendelian randomization (MR) to prioritize potentially causal microbial taxa.

**Key findings**

- A 14-genera model achieved an apparent AUC of 0.816 and a cross-validated AUC of 0.791 in a single 16S training cohort, but declined to an external AUC of 0.591 (95% CI 0.540–0.642) on two independent cohorts, near chance.
- The model became anti-calibrated externally (calibration slope −0.26), indicating higher predicted risk corresponded to lower observed risk.
- PERMANOVA showed cohort (batch) explained R² = 0.233 of microbiome variation before correction, falling to R² = 0.047 after MMUPHin correction.
- Two-sample MR nominated Prevotellaceae as a suggestive causal risk factor for IBS (OR 1.20 per SD, 95% CI 1.05–1.37, P = 0.0058), the only taxon with concordant observational and genetic evidence.

## Repository Structure

```
.
├── scripts/
│   ├── 08_feature_selection_model.R    # LASSO + random forest + logistic regression
│   ├── 09_external_validation.R        # Blind external validation + calibration + DCA
│   ├── 12_debunking_figures.R          # Figure 1 (AUC contrast) + Figure 2 (PCoA / batch)
│   ├── 14_MR_sensitivity_figures.R     # MR sensitivity analysis + forest/scatter/funnel plots
│   └── 15_run_MR.R                     # Main two-sample MR (MiBioGen -> FinnGen)
├── data/                               # (not tracked) input data, see below
└── results/                            # (not tracked) generated outputs
```

## Dependencies

The analysis is implemented in R (≥ 4.1). Required packages:

| Package | Purpose |
|---|---|
| `data.table`, `dplyr` | Data manipulation |
| `meta`, `metafor` | Meta-analysis (Hedges' g, REML, Hartung–Knapp) |
| `glmnet` | LASSO logistic regression |
| `randomForest` | Random-forest feature ranking |
| `rms`, `pROC` | Logistic regression, ROC / AUC (DeLong) |
| `vegan` | Bray–Curtis distance, PERMANOVA, PCoA |
| `MMUPHin` | Batch-effect correction |
| `TwoSampleMR` | Two-sample Mendelian randomization |
| `ggplot2` | Visualization |

Install with:

```r
install.packages(c("data.table", "dplyr", "meta", "metafor", "glmnet",
                   "randomForest", "rms", "pROC", "vegan", "ggplot2"))
# MMUPHin and TwoSampleMR are not on CRAN
# MMUPHin:    install.packages("MMUPHin")  # or BiocManager::install("MMUPHin")
# TwoSampleMR: remotes::install_github("MRCIEU/TwoSampleMR")
```

## Data Acquisition

The raw input data are **not included** in this repository. They must be downloaded from the following public sources and placed under `data/` (or the paths referenced in the scripts).

1. **Gut microbiome abundance profiles (16S + shotgun, genus level)** — GMrepo v2 database (https://gmrepo.humangut.info). We used the genus-level abundance matrix (`genus_matrix.csv`) and sample metadata (`runs_meta.csv`) for three cohorts: PRJEB37924 (16S, n = 507, training), PRJNA1143938 (shotgun metagenomics, n = 401), and PRJNA682378 (16S, n = 149). GMrepo v2 harmonizes taxonomic annotations across heterogeneous pipelines into a consistent genus-level nomenclature, enabling cross-platform comparison.

2. **Gut microbiome GWAS summary statistics** — MiBioGen consortium (https://mibiogen.gcc.rug.nl). Download `MBG.allHits.p1e4.txt` (genome-wide significant associations for 211 bacterial taxa).

3. **IBS GWAS summary statistics** — FinnGen release 9, phenotype `K11_IBS` (https://www.finngen.fi). Download `finngen_R9_K11_IBS.gz`.

> Note: the FinnGen summary file is large (~725 MB). The scripts read only the required columns.

## Script Execution Order

The analysis pipeline should be run in the following order:

| Step | Script | Description |
|---|---|---|
| 1 | `scripts/08_feature_selection_model.R` | Train set preprocessing, LASSO + random-forest feature selection (14 genera), logistic regression, apparent AUC |
| 2 | `scripts/09_external_validation.R` | Blind external validation on two cohorts, ROC / AUC (DeLong CI), calibration, DCA |
| 3 | `scripts/12_debunking_figures.R` | Internal-vs-external AUC contrast (Figure 1) and PCoA batch-effect quantification with PERMANOVA (Figure 2) |
| 4 | `scripts/15_run_MR.R` | Two-sample MR (MiBioGen → FinnGen): IV selection (P < 1e-5, 10-Mb clumping, palindromic removal, F > 10), IVW / MR-Egger / weighted median |
| 5 | `scripts/14_MR_sensitivity_figures.R` | Cochran's Q heterogeneity and MR-Egger intercept sensitivity tests, plus forest / scatter / funnel plots |

Run each script from the repository root (or update the input/output paths at the top of each script to match your local directory layout).

## Citation

If you use this code or the associated results, please cite the accompanying manuscript and the underlying data sources (GMrepo v2, MiBioGen, FinnGen).

## License

[MIT](LICENSE)
