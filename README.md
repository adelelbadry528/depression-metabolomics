# Metabolomics of depression in plasma and CSF (ST000062 and ST000063)

Re-analysis of two public, already-processed GC-TOF MS metabolomics datasets from the Metabolomics Workbench: plasma (ST000062, 97 samples) and cerebrospinal fluid (ST000063, 94 samples). The study description reports age- and gender-matched subjects with depression (based on the Beck Depression Inventory) and controls from a general-population sample.

**Question.** Which metabolites and pathways differ between the two groups, and how do plasma and CSF compare?

**Status.** Exploratory analysis, no replication cohort. Read the limitations before citing any result.

## Pipeline (R 4.5.2, WSL2 Ubuntu, seed 42)

| Step | Script | What it does |
| --- | --- | --- |
| 1 | `01`, `01b`, `01c` | Inspect mwTab files, check group labels, duplicates, plasma-CSF pairing |
| 2 | `02`, `02b` | Remove duplicate rows, QC, PQN normalisation, log2, autoscaling; total-signal diagnostics |
| 3 | `03`, `03b` | PCA (with and without PQN), near-duplicate metabolites |
| 4 | `04` | limma (`~ group + run date`, robust eBayes, BH FDR), sensitivity analyses, permutation check |
| 5 | `05` | Plasma versus CSF concordance |
| 6 | `06`, `06b` | PLS-DA with cross-validation, permutation test, run-date check |
| 7 | `07` | KEGG pathway enrichment (ORA and rank test) |
| 99 | `99_session_info.R` | Package versions |

Run everything with `bash run_all.sh`. Each script writes a text output to `results/tables/` and figures to `results/figures/`. All scripts set `project_dir` at the top; edit it if you move the project.

## Main findings

- **Differential analysis (limma, FDR < 0.05):** 6 metabolites in plasma (143 tested) and 12 in CSF (158 tested). Label permutations within run date gave at most 2 (plasma) and 12 (CSF) FDR hits in 200 shuffles.
- **PLS-DA (cross-validated, 2 components):** CSF Q2 about 0.36 to 0.38, balanced accuracy about 0.77 to 0.78, stable after run-date adjustment. Plasma Q2 0.14 to 0.18, falling to 0.03 after run-date adjustment.
- **Plasma versus CSF:** no concordance (Spearman rho of log2 fold change -0.148, p = 0.116, 114 shared metabolites; same direction for 43%).
- **Pathways:** none significant after Benjamini-Hochberg correction in either tissue (smallest BH p 0.39 in plasma, 0.86 in CSF). Nominal signals (CSF citrate cycle, plasma taurine and hypotaurine metabolism) are hypotheses only.

## Limitations that matter

1. Total signal per sample separates the groups perfectly in both tissues (opposite directions), which suggests a technical or processing difference that cannot be adjusted for statistically. PQN removes the global shift but not metabolite-specific artefacts.
2. Age, sex, BMI and medication are not in the processed data, so none can be adjusted for.
3. Run date is associated with group in plasma (Fisher p = 0.026); the plasma results are fragile (6 hits fall to 3 without the sparse run date).
4. Groups are labelled "Score 0" and "Score 50"; treating Group 1 as controls and Group 2 as the depression group is an assumption. Depression status is based on a questionnaire, not a clinical diagnosis.
5. Plasma and CSF were analysed as unpaired: pairing could not be established from the processed files.
6. Pathway analysis has low power (about 100 annotated metabolites, pathways of 3 to 12 members). Several CSF hits are listed in HMDB as plant, microbial or exposome compounds (for example shikimic acid and dehydroabietic acid), so part of the CSF signal may not be endogenous.

## Repository layout

```
scripts/        numbered R scripts (run in order)
data/raw/       mwTab files from Metabolomics Workbench (ST000062, ST000063)
data/processed/ normalised matrices, metadata, cached KEGG files
results/tables  text outputs, result tables, sessionInfo files
results/figures PCA, volcano, concordance, PLS-DA, pathway figures
run_all.sh      reruns everything
```

Full details, all numbers and the data issues found along the way are in the project report (`project_report.md`).
