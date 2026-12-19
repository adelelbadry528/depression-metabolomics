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
| 8 | `08` | CSF sensitivity analysis without likely exogenous compounds |
| 9 | `09` | Leave-one-run-date-out limma; PLS-DA with 100 CV repeats |
| 10 | `10` | Chemical-class enrichment (KEGG BRITE classes, Kolmogorov-Smirnov test, as in ChemRICH) |
| 11 | `11` | Elastic-net logistic regression with nested cross-validation (AUC, permutation test, feature stability) |
| 99 | `99_session_info.R` | Package versions |

Run everything with `bash run_all.sh` from the project root (paths are found with the `here` package). Each script writes a text output to `results/tables/` and figures to `results/figures/`. Exact package versions are in `renv.lock` (restore with `renv::restore()`).

`run_all.sh` was tested end to end on a clean copy (raw mwTab files only): the regenerated differential-analysis, pathway, cross-tissue and PLS-DA tables were identical to the ones in this repository.

## Main findings

> **Read this first.** Total metabolite signal per sample separates the two groups perfectly, in opposite directions in plasma and CSF. This points to a technical or processing difference between the groups that normalisation cannot fully remove, so every result below may be partly technical. Run date is also linked to group in plasma. The CSF results are the more robust ones (they survive run-date adjustment, exclusion of likely exogenous compounds and nested cross-validation), but they remain exploratory.

- **Differential analysis (limma, FDR < 0.05):** 6 metabolites in plasma (143 tested) and 12 in CSF (158 tested). Label permutations within run date gave at most 2 (plasma) and 12 (CSF) FDR hits in 200 shuffles.
- **PLS-DA (cross-validated, 2 components):** CSF Q2 about 0.36 to 0.38, balanced accuracy about 0.77 to 0.78, stable after run-date adjustment. Plasma Q2 0.14 to 0.18, falling to 0.03 after run-date adjustment.
- **Plasma versus CSF:** no concordance (Spearman rho of log2 fold change -0.148, p = 0.116, 114 shared metabolites; same direction for 43%).
- **Pathways:** none significant after Benjamini-Hochberg correction in either tissue (smallest BH p 0.39 in plasma, 0.86 in CSF). Nominal signals (CSF citrate cycle, plasma taurine and hypotaurine metabolism) are hypotheses only.

## Follow-up analyses

- **CSF without likely exogenous compounds** (shikimic acid, dehydroabietic acid, 3,6-anhydro sugars; removed before normalisation): all 8 endogenous FDR hits remain (xylulose, glycerol-alpha-phosphate, alpha-ketoglutarate, citric acid, mannose, gluconic acid, aminomalonate, hydroxylamine), with unchanged fold changes; PLS-DA Q2 falls from 0.37 to 0.32 (balanced accuracy 0.77 to 0.75), so the CSF separation does not depend on these compounds.
- **Run date:** with 100 CV repeats, CSF Q2 = 0.37 (95% range 0.31-0.42) versus plasma Q2 = 0.18 (0.07-0.27). Leaving out one run date at a time, most CSF hits stay significant in 2 of 3 runs (the run without them drops 45 of 94 samples), while 3 of 6 plasma hits never survive. The plasma signal is the less stable one.
- **Chemical classes** (as a complement to the low-power KEGG pathways): in plasma, amino acids (22 of 26 lower in the depression group), carboxylic acids and a small neurotransmitter class (3 compounds) reach FDR < 0.05; no class is significant in CSF (smallest FDR 0.17). Given the plasma run-date issue, these plasma class results are hypotheses.

- **Elastic net with nested CV** (stratified 5-fold outer loop x 20 repeats; alpha and lambda tuned in an inner loop on the training folds only; 100 label permutations within run date):

  | Tissue | Run date alone | Metabolites | Metabolites, run-date adjusted |
  |---|---|---|---|
  | Plasma | AUC 0.57 | 0.75 (0.70-0.79) | 0.69 (0.63-0.74) |
  | CSF | AUC 0.51 | 0.87 (0.83-0.90) | 0.86 (0.82-0.90) |

  All metabolite models beat the permutation null (median AUC about 0.49, p = 0.01, the smallest possible with 100 permutations). In CSF the signal does not depend on run date; in plasma part of it does. The most stable CSF predictors include the same compounds as the limma hits (xylulose, glycerol-alpha-phosphate, alpha-ketoglutarate), but also the likely exogenous compounds (dehydroabietic acid, shikimic acid, 3,6-anhydro sugars), so the CSF classifier should not be read as a purely endogenous signature.

- **Low-abundance features:** dropping the 20% least abundant metabolites (median intensity) before PQN and limma keeps every plasma and CSF hit that is still measured (4 of 4 in plasma, 8 of 8 in CSF). The two plasma hits that disappear are the faintest ones, glutaric acid (1st intensity percentile) and nicotinamide (10th), so they should be treated with extra caution. In CSF the four hits removed by the 20% filter are alpha-ketoglutarate, aminomalonate and the two 3,6-anhydro sugars. Dropping 40% keeps 7 of 7 measured CSF hits and adds isocitric acid as a new hit.
- **Structure-based groups (ChemRICH-style):** metabolites were matched to PubChem (184 structures), grouped by Tanimoto similarity of atom-pair fingerprints (average-linkage clustering, cut at 0.6, groups of at least 3), and each group was tested with a Kolmogorov-Smirnov test on the limma t statistics. One group per tissue passes FDR < 0.05: in plasma a glutamate-related group (glutamic acid, glutamine, alpha-ketoglutarate, glutaric acid and related compounds; FDR 0.007), and in CSF a large sugar and sugar-acid group (47 compounds, including xylulose, the 3,6-anhydro sugars, mannose and gluconic acid; FDR 1e-5). The CSF citrate group (citric, isocitric acid) is close (FDR 0.07). This agrees with the chemical-class result in plasma, and adds a sugar signal in CSF that the class-based test did not show; given the exogenous compounds in that group, it is a hypothesis. (Step 13 was run in R 4.6.0 on Windows with ChemmineR 3.64.0, which is not in renv.lock; versions in results/tables/sessionInfo_step13.txt.)

## Limitations that matter

1. Total signal per sample separates the groups perfectly in both tissues (opposite directions), which suggests a technical or processing difference that cannot be adjusted for statistically. PQN removes the global shift but not metabolite-specific artefacts.
2. Age, sex, BMI and medication are not in the processed data, so none can be adjusted for.
3. Run date is associated with group in plasma (Fisher p = 0.026); the plasma results are fragile (6 hits fall to 3 without the sparse run date).
4. Groups are labelled "Group 1 - Score 0" and "Group 2 - Score 50". The deposited files describe 50 subjects with depression (Beck Depression Inventory) and 50 age- and gender-matched controls but do not state which label is which; Score 0 is read as the control group because a BDI score of 0 means no depressive symptoms. Depression status is based on a questionnaire, not a clinical diagnosis.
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
