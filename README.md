# inph-csf-meta

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24524958.svg)](https://doi.org/10.5281/zenodo.24524958)

R pipeline and study-level data for the systematic review and meta-analysis

> **Cerebrospinal fluid biomarker profiles of idiopathic normal pressure hydrocephalus compared with healthy
> controls and Alzheimer's disease: a systematic review and meta-analysis.**
> Irin Sultana Nila, Md. Masudul Haque, Kyunghun Kang, Ki-Su Park. *Scientific Reports* (under review).

The pipeline pools standardized mean differences (SMDs) of CSF biomarkers between patients with idiopathic
normal pressure hydrocephalus (iNPH) and two comparator groups (healthy controls, Alzheimer's disease),
pools diagnostic sensitivity and specificity for iNPH versus Alzheimer's disease, and runs the leave-one-out,
sensitivity, exploratory subgroup, age meta-regression and small-study analyses. It renders Figure 3,
Table 2, Supplementary Figures S1–S11 and Supplementary Tables S3–S6 and S9, and the 2×2 counts of
Supplementary Table S8.

## Which version reproduces the article

**v1.2.0 (this release) reproduces every number, table and figure of the revised article.** Earlier
versions are kept for transparency only:

| Version | Date | Status |
|---|---|---|
| v1.0.0 | 25 Nov 2026 | Archived before the final data re-run; SMD results from intermediate extraction data (for example NfL vs HC 0.61, k = 6). Do not use. |
| v1.1.0 | 2 Dec 2026 | GitHub only (never archived on Zenodo). Final SMD data, but the diagnostic analysis pooled the R1-submitted 2×2 tables, several of which were not oriented with iNPH as the positive condition. Superseded. |
| v1.2.0 | 22 Dec 2026 | Final SMD data (identical SMD results to v1.1.0); diagnostic 2×2 tables verified against the primary papers; boundary rule restored; SMD-derived AUC (Supplementary Table S6) restored; group sizes added to all forest plots. |

The changes from v1.1.0 are listed in the commit history and in `data/diagnostic_performance.xlsx`
(sheet `Not_primary` keeps the R1-submitted counts next to the reason each was replaced).

## Output-to-article map

| Article item | Produced by | File(s) in `output/` |
|---|---|---|
| Table 2 | Step 07 | `tables/Table2.docx`, `tables/Table2_data.csv` |
| Figure 2 (data) | Step 05 | `tables/Figure2_overview_data.csv` |
| Figure 3 | Step 11 | `figures/composite/Figure3_diagnostic_accuracy.{tiff,pdf}` |
| Supplementary Figures S1–S9 | Step 11 | `figures/composite/Supplementary_Figure_S1_…` to `S9_…` |
| Supplementary Figure S10 | Step 08 | `figures/composite/Supplementary_Figure_S10_funnel.{tiff,pdf}` |
| Supplementary Figure S11 | Step 14 | `figures/composite/Supplementary_Figure_S11_QUADAS2.{tiff,pdf}` |
| Supplementary Table S3 | Step 07 | `tables/Supplementary_Table_S3.docx`, `…_S3_data.csv` |
| Supplementary Table S4 | Step 07 | `tables/Supplementary_Table_S4.docx`, `…_S4_data.csv`, `…_S4_excluded.csv` |
| Supplementary Table S5 | Steps 03, 07 | `tables/Supplementary_Table_S5.docx` (pooled estimates and 2×2 counts), `…_S5_data.csv`, `…_S5_counts.csv` |
| Supplementary Table S6 | Steps 03, 07 | `tables/Supplementary_Table_S6.docx`, `…_S6_data.csv` |
| Supplementary Table S8 (counts columns) | Step 07 | `tables/Supplementary_Table_S8_counts.csv` |
| Supplementary Table S9 (diagnostic robustness and model diagnostics) | Steps 03, 07 | `tables/Supplementary_Table_S9_diagnostic_robustness.docx`, `diagnostic_sensitivity.csv`, `diagnostic_model_details.csv` |
| Leave-one-out, SMD | Step 02 | `tables/loo_*.csv` |
| Age subgroups and meta-regression | Step 10 | `tables/age_*.csv` |
| SMD sensitivity analyses (repository only) | Step 12 | `tables/Repository_Table_R1_SMD_sensitivity.docx`, `sensitivity_*.csv` |
| Exploratory subgroups (repository only) | Step 13 | `tables/Repository_Table_R2_subgroups.docx`, `subgroup_*.csv` |

## Repository layout

```
inph-csf-meta/
├── data/            extracted study-level data (see data/README.md)
├── R/               reusable modules: data loading, SMD and diagnostic models, meta-regression, plotting
├── scripts/         numbered run scripts 01–13 (run in order)
├── output/tables/   result tables (CSV and Word) from the published run
├── CITATION.cff     how to cite this archive
├── LICENSE          MIT (code)
└── LICENSE-DATA.md  CC BY 4.0 (data and result tables)
```

Figures are not stored; they are regenerated in `output/figures/` by the scripts.

## Requirements

R 4.6.1 with metafor 5.2-1, mada 0.5.12, mvmeta 1.0.3, readxl 1.6.0, dplyr 1.2.1, tidyr 1.3.2,
stringr 1.6.0, purrr 1.2.2, scales 1.4.0, ggplot2 4.0.4, patchwork 1.3.2 and officer 0.7.9 (the versions
used for the published results; the full session information is in `output/tables/session_info.txt`).
Script 01 installs missing packages on first run.

## How to run

Open `inph-csf-meta.Rproj` in RStudio and run the scripts from the project root, in order:

```r
source("scripts/01_validate_data.R")           # data checks; builds the analysis dataset
source("scripts/02_smd_metaanalysis.R")        # SMD meta-analysis, prediction intervals, leave-one-out
source("scripts/03_diagnostic_metaanalysis.R") # diagnostic accuracy vs AD + robustness analyses
source("scripts/03b_ptau_univariate.R")        # separate logit models for sensitivity and specificity
source("scripts/04_render_figures.R")          # single forest plots and summary ROC plots
source("scripts/05_figure2_overview.R")        # overview of pooled SMDs (Figure 2 data)
source("scripts/06_supplementary_preview.R")   # optional preview sheets
source("scripts/07_tables.R")                  # Table 2, Supplementary Tables S3-S6 and S9 (Word); S8 counts
source("scripts/08_publication_bias.R")        # funnel plots and Egger-type tests
source("scripts/09_sensitivity_loo.R")         # leave-one-out panels
source("scripts/10_age_metaregression.R")      # age subgroups and meta-regression
source("scripts/11_composite_figures.R")       # Figure 3 and Supplementary Figures S1–S9
source("scripts/12_sensitivity_analyses.R")    # SMD sensitivity analyses (repository table R1)
source("scripts/13_subgroup_analyses.R")       # exploratory subgroups (repository table R2)
source("scripts/14_quadas2_traffic_light.R")   # QUADAS-2 figure (Supplementary Figure S11)
```

Script 02 depends on 01; scripts 04–13 depend on 02, and 04, 07 and 11 also use the diagnostic outputs of 03.

## Methods implemented

| Setting (in `R/00_setup.R`) | Value | Meaning |
|---|---|---|
| `RE_METHOD` | `"REML"` | Random-effects estimator for SMDs (Hedges' g). |
| `USE_KNHA` | `FALSE` | Wald-type (z-based) confidence intervals. |
| `MIN_K` | 3 | Minimum number of independent studies for pooling; otherwise study-level estimates only. |
| `PI_MIN_K` | 5 | Minimum number of studies for reporting a 95% prediction interval (t distribution, k − 2 df). |

- **Included reports.** The primary data are the corrected extraction workbooks (R1, 25 Nov 2026). Vanninen 2021
  (same 33 controls as Vanninen 2023) and Kudo 2000 in the AD comparison (orthopaedic controls, no AD group)
  are excluded. The two Kawamura 2021 iNPH cohorts share one comparator group and are combined. Seppälä 2012
  (ventricular CSF; AD and iNPH classified within one cohort) is included, with a sensitivity analysis without
  it. Every change made at R1 is listed, with its source page, in sheet `List decisions` of each workbook.
- **Diagnostic accuracy (script 03).** iNPH is the positive condition: every 2×2 table was verified against the
  primary report and reoriented where the authors had treated AD as positive. Group sizes are those that
  reproduce every printed rate for a marker when two or more rates agree; otherwise the enrolled group sizes
  with the nearest whole-number counts. Bivariate (Reitsma) model when at least four studies contribute and
  the between-study correlation is not at its boundary (|ρ| ≤ 0.99); otherwise separate random-effects logit
  models without a summary ROC curve or AUC (`DTA_BOUNDARY_FALLBACK = TRUE`). A continuity correction of 0.5
  is applied to tables with a zero cell; no estimate is pooled from fewer than three studies. Robustness:
  leave-one-out (omitting Hoshi 2021 also checks spectrum bias), Kawamura 2021 p-tau181 added back,
  alternative denominators, count-source and QUADAS-2 domain 3 exclusions.
- **SMD-derived AUC (script 03, Supplementary Table S6, exploratory).** AUC = Φ(|SMD|/√2) (McGraw and Wong)
  from each pooled SMD with k ≥ 3; theoretical discrimination, not observed accuracy.
- **Forest plots.** Each SMD forest plot shows the number of iNPH and comparator participants per study, with
  the totals on the pooled row and in the caption; the diagnostic forest plots show TP, FP, FN, TN and the
  group sizes.
- **Sensitivity analyses (script 12).** Each scenario removes rows from the primary set: directly reported
  means and SDs only; one report per centre or series; range-derived means omitted (Said 2022, Torretta 2018
  and 2021); Kamalian 2024 omitted; clinical control groups omitted; lumbar CSF only; studies with both
  comparator arms; AD comparisons with CSF-based AD diagnosis omitted; Jurjević 2017 AD comparison omitted.
- **Subgroup analyses (script 13, exploratory).** iNPH criteria, control type, assay, CSF sampling setting,
  AD criteria and shunt-responder restriction; a characteristic is tested only when at least two documented
  categories each contain at least three studies, with the omnibus test of a mixed-effects meta-regression.
- **Small-study effects (script 08).** Funnel plots with the modified Egger test of Pustejovsky and Rodgers
  (primary) and the conventional Egger test (sensitivity) for biomarkers with at least 10 studies.

## Not produced by this pipeline

Figure 1 (PRISMA flow diagram), Figure 2 (drawn from `output/tables/Figure2_overview_data.csv`), Table 1,
Supplementary Tables S1–S2 (JBI appraisal), S7 (clinical context and recruitment) and S8 (study-level
diagnostic characteristics; its 2×2 count columns come from `output/tables/Supplementary_Table_S8_counts.csv`)
were prepared outside the pipeline.

Participants: the 40 reports of the systematic review include 4,030 participants (iNPH 1,616; HC 897;
AD 1,517); the 39 reports in the meta-analysis (Vanninen 2021 excluded, same controls as Vanninen 2023)
include 3,949 (iNPH 1,568; HC 864; AD 1,517). Sums of reported group sizes; some same-centre cohorts may
overlap.

## Citation

Please cite the article and this archive (`CITATION.cff`), using the v1.2.0 version DOI shown on the
Zenodo record (all versions: https://doi.org/10.5281/zenodo.24524958). When reusing the extracted values,
please also cite the original studies.

## Licence

Code: MIT (`LICENSE`). Data in `data/` and tables in `output/tables/`: CC BY 4.0 (`LICENSE-DATA.md`).

## Contact

Ki-Su Park (corresponding author), Department of Neurosurgery, School of Medicine, Kyungpook National
University, Daegu, Republic of Korea — kisupark@knu.ac.kr
