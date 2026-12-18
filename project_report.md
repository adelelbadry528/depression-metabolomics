# Depression metabolomics in plasma and CSF (Metabolomics Workbench ST000062 and ST000063)

**Re-analysis of processed data: QC, log2 + PQN normalisation, limma differential analysis, PCA, PLS-DA, cross-tissue comparison and KEGG pathway enrichment**

Project report, draft v1, 2026-12-13. Every number below is taken from saved output files in "/mnt/d/Depression metabolomics project" (paths in section 11). All items first marked for checking were verified against the scripts and result files on 2026-12-13.

## 1. Summary

- **Question.** Which metabolites and pathways differ between the two groups (Group 1 "Score 0", treated as controls, and Group 2 "Score 50", treated as the depression group; depression status is based on the Beck Depression Inventory in a population sample) in plasma (ST000062) and CSF (ST000063), and how do the two tissues compare?
- **Design.** Plasma (97 samples) and CSF (94 samples) were analysed separately and treated as unpaired. Pipeline: duplicate removal, log2 transform, probabilistic quotient normalisation (PQN), PCA, limma (~ group + run date), PLS-DA with cross-validation, plasma-versus-CSF concordance, KEGG enrichment.
- **Main result.** limma (FDR < 0.05) finds 6 metabolites in plasma (3 up, 3 down in Group 2; 143 tested) and 12 in CSF (5 up, 7 down; 158 tested). A label-permutation check within run date gives a mean of 0.06 FDR hits (max 2) in plasma and 0.10 (max 12) in CSF. Cross-validated PLS-DA is moderate in CSF (Q2 about 0.36 to 0.38, balanced accuracy about 0.77 to 0.78) and weak in plasma (Q2 0.14 to 0.18, balanced accuracy 0.70 to 0.71).
- **Plasma versus CSF.** No evidence of concordance: Spearman rho of log2 fold changes -0.148 (p = 0.116) over 114 shared metabolites, and 43.0% share direction (binomial p = 0.16).
- **Pathways.** No KEGG pathway is significant after Benjamini-Hochberg correction in any test or tissue (smallest BH p 0.39 in plasma, 0.86 in CSF). Nominal signals (CSF: citrate cycle, pentose and glucuronate interconversions; plasma: taurine and hypotaurine metabolism) are hypotheses only.
- **Robustness.** CSF results are stable across normalisation choices (11 to 25 FDR hits) and unchanged by run-date adjustment inside cross-validation (Q2 0.359 to 0.372). Plasma results are fragile: FDR hits fall from 6 to 3 when the sparse run date is excluded, and PLS-DA Q2 falls from 0.137 to 0.032 after run-date adjustment.
- **Caveats that matter.** (1) Total signal per sample separates the two groups perfectly in both tissues (AUC 1 in plasma, 0 in CSF), which points to a technical or processing difference that cannot be adjusted for statistically. (2) Age, sex, BMI and medication are not in the processed data (the study description states age and gender matching, which cannot be verified or adjusted for here). (3) Run date is associated with group in plasma (Fisher p = 0.026). (4) About 94 to 97 samples per tissue and about 100 pathway-annotated metabolites give low power for pathway analysis. See section 9.

## 2. Data and samples

Two public Metabolomics Workbench studies were used as already-processed mwTab files (raw files in data/raw): ST000062, "Biomarkers for Depression in Human Plasma in a Population Sample", and ST000063, "Biomarkers for Depression in Human Cerebrospinal Fluid in a Population Sample". Both come from a West Coast Metabolomics Center pilot project with UCLA investigators. According to the study description, plasma and CSF were collected in a general-population sample of more than 600 subjects, depressive symptoms were measured with the Beck Depression Inventory (BDI), and the analysed subsets are age- and gender-matched subjects with major depressive disorder (n = 50) and control subjects (n = 50); the description also says that most subjects with severe depressive symptoms in the cohort are not under treatment (the sentence is cut off in the mwTab file, so its end is unknown). The sample collection field is empty. Profiling was untargeted GC-TOF MS (Agilent 6890N gas chromatograph, Leco GC-TOF mass spectrometer); the annotation fields (BinBase identifiers, Fiehn retention-index type) match this platform. Only processed intensity tables, group labels and run dates are available; no raw data were processed.

| | Plasma (ST000062) | CSF (ST000063) |
| --- | --- | --- |
| Samples with data | 97 | 94 |
| Group 1, "Score 0" (control, assumed) | 48 | 47 |
| Group 2, "Score 50" (depression, assumed) | 49 | 47 |
| Metabolite rows in the file / after name-based duplicate removal | 153 / 149 | 167 / 162 |
| Metabolites after near-duplicate removal (used in limma, PLS-DA, enrichment) | 143 | 158 |
| Missing values / values <= 0 | 0 / 0 | 0 / 0 |

Three CSF samples listed in the factor table had no data and were dropped before analysis (CSF_41 in Group 1; CSF_71 and CSF_84 in Group 2); the factor table therefore has 48 and 49 CSF samples, and 47 and 47 have data. Plasma has no such gaps, and in both tissues the group labels in the data and factor tables agree for every sample (results/tables/step1b_checks_output.txt).

Group by run date (batch balance):

| Plasma run date | Group 1 | Group 2 | CSF run date | Group 1 | Group 2 |
| --- | --- | --- | --- | --- | --- |
| 140319 | 22 | 21 | 140317 | 20 | 25 |
| 140320 | 18 | 27 | 140318 | 23 | 21 |
| 140321 | 8 | 1 | 140319 | 4 | 1 |

Assumptions and gaps: the files label the groups "Source: Group 1 - Score 0" and "Source: Group 2 - Score 50" and do not define "Score". The study description (50 controls, 50 subjects with depression by BDI) and the group sizes in the files (plasma 48 and 49; CSF 47 and 47) make Group 1 = controls and Group 2 = depression group the plausible mapping, but it remains an assumption (the files do not state how the Score label relates to the BDI). The processed metadata contain only subject ID, sample ID, group label, an index and run date, so age, sex, BMI, medication and clinical details are unavailable, and the age and gender matching stated in the study description cannot be checked. Plasma and CSF are analysed as unpaired groups and no claim is made about individuals, although the study description suggests that both fluids may come from the same subjects. Subject numbering follows the group in both tissues: every Group 1 sample has an index of 50 or below (48 of 48 in plasma and in CSF) and every Group 2 sample an index above 50 (49 of 49 in each); the reason is unknown. Pairing check (results/tables/step1c_output.txt): the plasma and CSF indices both run from 1 to 100, 94 index values occur in both tissues, and the group label agrees for all 94, but this agreement follows automatically from the index-group relation above and is not evidence of pairing. A permutation test of the median correlation of shared metabolites between index-matched plasma and CSF samples (119 shared metabolites, 91 matched pairs) gave an observed median r of 0.046 against a permuted-pairing mean of -0.0004 (95th percentile 0.025, maximum 0.046; empirical p = 0.002, B = 1,000). The correlation is statistically distinguishable from zero but tiny, so the processed files cannot show that the same individuals contributed both fluids, and both tissues are analysed as unpaired. Run date is associated with group in plasma (Fisher exact p = 0.026) and not in CSF (p = 0.31).

## 3. Methods

### 3.1 Environment

All analysis ran in R 4.5.2 (2025-10-31) on Ubuntu 26.04 LTS under WSL2 (conda environment EGCB), with scripts run from the command line. Random seed: set.seed(42) in every script. PLS-DA used the pls package 2.8.5 (apt package r-cran-pls). limma 3.62.2. A sessionInfo file is saved for every step (results/tables/sessionInfo_step*.txt).

### 3.2 Parsing and preprocessing (scripts 00 to 02)

The mwTab files were parsed into a samples-by-metabolites matrix, a sample metadata table (group, run date) and a metabolite annotation table (KEGG, PubChem, InChIKey). Rows whose metabolite names became identical after normalising punctuation (for example "butane-2_3-diol NIST" and "butane-2,3-diol NIST") were collapsed to one row, keeping the comma-named row (plasma 153 to 149, CSF 167 to 162; the removed names are in results/tables/step2_removed_duplicates.csv). The paired rows were near-identical but not exactly equal (Pearson r = 1.000 on log10 values; SD of the log10 difference 0.0000 to 0.0013; results/tables/step1c_output.txt). No values were missing and none were <= 0 (smallest value 4.136 in plasma, 1.089 in CSF), so no imputation was needed. Alternative if values were missing: half-minimum or kNN imputation after removing metabolites with many missing values.

Intensities were log2-transformed because they are strongly right-skewed (per-metabolite median intensity ranges from 86.8 to 274,600 in plasma and from 89.2 to 1,023,000 in CSF) and variance rises with intensity. Alternatives: generalised log or cube-root transformation.

Samples were then normalised by PQN on the raw intensities, and the normalised values were log2-transformed: each sample is divided by the median quotient of its metabolite intensities relative to a reference profile, which is the per-metabolite median over all samples of that tissue (both groups); the factor is the median of the sample-to-reference quotients. PQN dilution factors ranged from 0.788 to 1.23 in plasma (CV 0.087) and from 0.797 to 1.34 in CSF (CV 0.115). PQN was chosen because total signal differed between groups (section 4.1), which makes total-sum normalisation unsafe. Alternatives (median and sum normalisation) were run as sensitivity analyses (section 5). Unit-variance (auto) scaling was used for PCA and PLS-DA (checked: scaled means about 0 and SDs 1 in both tissues). PCA used the log2 + PQN + autoscaled matrix (data/processed/*_scaled_auto.csv).

### 3.3 Sample QC and PCA (scripts 02b, 03)

Total signal per sample was checked with a robust z-score (|z| > 3.5; no sample flagged in either tissue). PCA used the log2 + PQN + autoscaled matrix, with a log2 + autoscaled matrix without PQN as a comparison. Each of the first five PCs was tested against group (Wilcoxon p and AUC) and run date (Kruskal-Wallis). Outliers were flagged with Hotelling T2 at the 99% limit (9.77 in plasma, 9.79 in CSF), using a rule declared before the results were seen, and were not removed.

### 3.4 Near-duplicate metabolites (script 03b)

Script 03b listed pairs of metabolites with Pearson r >= 0.95 (plasma 6 pairs, CSF 6 pairs; r >= 0.99 in 6 and 4 pairs) and proposed removing same-name-stem pairs. Script 04 then applied a broader rule, removing one member of every pair with r >= 0.999 on the log2 + PQN values (NEARDUP_R in 04_differential.R); this rule was added after the 03b output had been seen, so it is a post-hoc choice. It removed 6 plasma and 4 CSF rows (the pairs with r of about 1.0000 in the 03b output); in every removed pair the kept row has a KEGG ID and the dropped row does not. The tie-break is: keep the row with a KEGG ID when only one has it, otherwise the row with the higher median raw intensity (drop_near_duplicates in 04_differential.R). Pairs with high but lower correlation between distinct compounds (for example oxalic acid and parabanic acid r = 0.94, stearic and arachidic acid r = 0.96) were kept.

### 3.5 Differential analysis (script 04)

limma was fitted on the log2 + PQN matrix of each tissue with the model ~ group + run date (Group 1 as reference; log2FC = Group 2 minus Group 1), robust empirical Bayes moderation (eBayes with robust = TRUE) and Benjamini-Hochberg FDR. Run date was included as a batch covariate. A metabolite is called "robust" when it has FDR < 0.05 in the primary model and the same direction of change in all sensitivity analyses (04_differential.R); in both tissues the robust set was identical in size to the primary FDR < 0.05 set (6 and 12), so the robust flag adds no extra filtering here. Sensitivity analyses repeated the model with (a) median normalisation, (b) sum normalisation, (c) flagged samples removed (plasma 3, CSF 2), (d) the sparse run date removed (plasma 140321, CSF 140319) and (e) no run-date covariate. As an empirical check, group labels were shuffled within run date 200 times and the number of nominal and FDR hits was counted.

### 3.6 Plasma versus CSF (script 05)

Metabolites were matched by KEGG ID where present (otherwise by exact name); one row was kept when a key appeared twice within a tissue (1 in each). Concordance of the limma log2FC values was tested with Spearman correlation and a binomial test on direction agreement (null: 50%). The tests treat metabolites as independent, which is optimistic because many are correlated.

### 3.7 PLS-DA (scripts 06, 06b)

PLS-DA was fitted as PLS regression on a 0/1 group response (pls::plsr, kernel PLS) with 2 components, fixed before looking at cross-validation. Autoscaling was done inside each cross-validation fold using training means and SDs only, to avoid data leakage. Performance is the mean over 10 repeats of stratified 5-fold cross-validation: Q2 (1 minus prediction error sum of squares over total sum of squares) and balanced accuracy. A permutation test shuffled the group labels 1,000 times and repeated the whole pipeline (2 CV repeats per permutation); p = (1 + number of permuted Q2 >= observed) / 1,001, so the smallest possible p is 0.000999. Cross-validation for 1 to 5 components is reported as a sensitivity check. VIP scores come from the model fitted on all samples and are descriptive only. Because the models do not include run date, script 06b (i) tests whether the scores are associated with run date inside each group, and (ii) repeats cross-validation after removing run-date effects estimated on the training fold only (regression on run-date dummies plus group, run-date coefficients subtracted from training and test samples; a test sample from a run date unseen in training receives no adjustment).

### 3.8 KEGG pathway enrichment (script 07)

Compound-pathway links (rest.kegg.jp, link/pathway/compound) and the list of human pathways (list/pathway/hsa) were downloaded once and cached in data/processed (file date 2026-12-13); 19,837 links, 373 human pathway entries, 298 pathways used after removing overview maps (pathway numbers 011xx and 012xx), covering 3,335 compounds. Only KEGG compound IDs (C#####) were used; drug IDs (D#####) were removed. For each tissue the background was all measured metabolites with a compound ID that belong to at least one human pathway (plasma 102, CSF 107). Over-representation analysis (one-sided hypergeometric test) was run for three hit definitions (FDR < 0.05, the robust flag, nominal p < 0.05), and a threshold-free Wilcoxon rank-sum test on -log10(p) compared pathway members with the rest. Pathways need at least 3 background members; ORA needs at least 3 hits; Benjamini-Hochberg correction is applied across pathways within each tissue and test. Direction of change is not used.

## 4. Quality control results

### 4.1 Total signal differs perfectly between groups

| | Plasma | CSF |
| --- | --- | --- |
| Raw total signal, min / median / max | 2,265,000 / 2,445,000 / 2,492,000 | 5,954,000 / 6,345,000 / 6,741,000 |
| Median total signal, Group 1 versus Group 2 | 2,277,060 versus 2,459,800 | 6,706,550 versus 5,969,570 |
| Ratio Group 2 / Group 1 | 1.080 | 0.890 |
| AUC of total signal for group (after duplicate removal) | 1 | 0 |
| Wilcoxon p | 2.22e-17 | 6.92e-17 |
| Without normalisation: metabolites higher in Group 2 | 119 of 149 (79.9%), sign-test p 9.6e-14 | 26 of 162 (16.0%), p 3.5e-19 |
| After PQN: metabolites higher in Group 2 | 82 of 149 (55.0%), p 0.25 | 78 of 162 (48.1%), p 0.70 |

The separation holds inside each run date (all Wilcoxon p between 1.2e-08 and 2.1e-08 where both groups have more than one sample), and the group medians are almost identical across run dates (plasma Group 1: 2,273,000 to 2,281,100; Group 2: 2,454,200 to 2,459,900). A difference this regular is not what run-to-run instrument variation would produce, and it goes in opposite directions in the two tissues. The data cannot show why; a group-specific difference in sample preparation or in how the deposited values were processed is a plausible explanation that was not tested. PQN removes the global shift (median log2FC 0.032 in plasma and -0.005 in CSF after PQN, versus 0.162 and -0.208 before), but it cannot correct metabolite-specific artefacts, and total signal cannot be added as a covariate because it is perfectly collinear with group. PQN factors also differ by group (Wilcoxon p 8.3e-07 in plasma, 6.8e-11 in CSF) and by run date (p 0.0075 and 0.010). The largest contributions to the raw plasma difference were stearic acid, glucose and oxoproline (the last lower in Group 2); in CSF they were fructose, urea and oxoproline (all lower in Group 2).

### 4.2 PCA

With PQN, PC1 (14.3% of variance in plasma, 19.0% in CSF) is strongly associated with run date (p 5.3e-11 and 1.6e-06) and not with group (p 0.85 in both). The group signal sits in lower-variance components: plasma PC2 (7.4%; AUC 0.721, p 1.8e-04) and PC4 (AUC 0.659, p 0.0070); CSF PC3 (5.2%; AUC 0.804, p 3.7e-07). Without normalisation the group signal is stronger (plasma PC2 AUC 0.808; CSF PC3 AUC 0.842), consistent with the total-signal shift in section 4.1. Hotelling T2 flagged 2 plasma samples (140319ajlsa10_3, 140320ajlsa23_1) and 1 CSF sample (140317ajlsa49_1) on PC1 to PC2; with PC3 included, 3 plasma and 2 CSF samples were flagged. None was removed from the primary analysis.

## 5. Differential analysis results

| | Plasma | CSF |
| --- | --- | --- |
| Samples / metabolites in the model | 97 / 143 | 94 / 158 |
| FDR < 0.05 (primary model) | 6 | 12 |
| Up / down in Group 2 | 3 / 3 | 5 / 7 |
| Nominal p < 0.05 | 27 | 43 |
| Permuted labels (200), nominal p < 0.05: mean (max) | 7.2 (22) | 7.7 (38) |
| Permuted labels (200), FDR < 0.05: mean (max) | 0.06 (2) | 0.10 (12) |

FDR < 0.05 metabolites (log2FC = Group 2 minus Group 1):

| Tissue | Metabolite | log2FC | p | FDR |
| --- | --- | --- | --- | --- |
| Plasma | nicotinamide | 0.859 | 1.91e-05 | 0.0027 |
| Plasma | 2-ketoisocaproic acid | 0.667 | 1.71e-04 | 0.012 |
| Plasma | squalene | 0.637 | 5.07e-04 | 0.022 |
| Plasma | oxoproline | -0.370 | 7.11e-04 | 0.022 |
| Plasma | threonic acid | -0.569 | 8.41e-04 | 0.022 |
| Plasma | glutaric acid | -0.446 | 9.15e-04 | 0.022 |
| CSF | xylulose NIST | -0.679 | 3.74e-08 | 5.9e-06 |
| CSF | glycerol-alpha-phosphate | 0.895 | 3.34e-07 | 2.6e-05 |
| CSF | shikimic acid | -1.589 | 6.32e-06 | 3.3e-04 |
| CSF | alpha-ketoglutarate | 0.377 | 4.60e-05 | 0.0018 |
| CSF | 3,6-anhydro-D-galactose | -0.614 | 5.97e-05 | 0.0019 |
| CSF | dehydroabietic acid | 0.235 | 2.16e-04 | 0.0057 |
| CSF | citric acid | 0.658 | 4.80e-04 | 0.011 |
| CSF | 3,6-anhydro-D-glucose | -0.534 | 6.58e-04 | 0.013 |
| CSF | mannose | -0.336 | 1.08e-03 | 0.019 |
| CSF | gluconic acid | -0.331 | 1.27e-03 | 0.020 |
| CSF | hydroxylamine | 0.392 | 1.66e-03 | 0.024 |
| CSF | aminomalonate | -0.363 | 1.85e-03 | 0.024 |

Sensitivity of the number of FDR < 0.05 metabolites:

| Analysis | Plasma | CSF |
| --- | --- | --- |
| Primary (PQN, group + run date) | 6 | 12 |
| Median normalisation | 8 | 25 |
| Sum normalisation | 6 | 13 |
| Flagged samples removed | 6 | 13 |
| Sparse run date removed | 3 | 14 |
| No run-date covariate | 7 | 11 |

In plasma, 6 FDR hits exceeds the largest count seen in 200 permutations (2), so the empirical p is about 0.005 or lower; the plasma result halves when the sparse run date is removed. In CSF, 12 FDR hits equals the largest permuted count (at least one of 200 shuffles reached 12), so the empirical p is at least about 0.01; the nominal-hit counts (43 versus a permuted mean of 7.7, maximum 38) point the same way. The permutation keeps run date fixed and therefore tests chance only; it does not address confounding between group and the technical difference in section 4.1.

## 6. PLS-DA results

| | Plasma | CSF |
| --- | --- | --- |
| Metabolites used | 143 | 158 |
| Q2, 2 components (script 06) | 0.181 | 0.376 |
| Balanced accuracy (06) | 0.708 | 0.784 |
| Median Q2 under permuted labels (06) | -0.366 | -0.319 |
| Permutation p (06, 1,000 permutations) | 0.000999 | 0.000999 |
| Q2 / balanced accuracy, repeat without adjustment (06b) | 0.137 / 0.701 | 0.359 / 0.773 |
| Q2 / balanced accuracy, run-date adjusted inside CV (06b) | 0.032 / 0.672 | 0.372 / 0.765 |
| Permutation p, run-date adjusted (06b) | 0.003 | 0.000999 |
| VIP > 1 | 53 of 143 | 57 of 158 |

Q2 depends on the random fold split: plasma 0.181 versus 0.137 and CSF 0.376 versus 0.359 for the same settings, so differences of about 0.05 should not be interpreted. Cross-validated Q2 across 1 to 5 components peaked at 2 components in both tissues (plasma 0.199, CSF 0.389 in the 10-repeat table; see results/tables/step6_plsda_cv_*.csv). The p-values of PLS-DA scores against group are circular (the scores are built to separate the groups) and are not reported as evidence. Scores are associated with run date inside groups, for example plasma component 2 in Group 1 (Kruskal-Wallis p 1.8e-04) and CSF component 2 in both groups (p 8.1e-04 and 0.029) and component 1 in Group 2 (p 0.021). The highest VIP metabolites were nicotinamide, oxoproline, squalene, threonic acid and 2-ketoisocaproic acid in plasma, and xylulose, glycerol-alpha-phosphate, shikimic acid, alpha-ketoglutarate and dehydroabietic acid in CSF. These overlap strongly with the limma hits, which is expected because both methods use the same data and does not count as independent confirmation. The VIP > 1 cut-off is not a significance threshold (a third of variables exceed 1 by construction).

## 7. Plasma versus CSF

Of 142 plasma and 157 CSF metabolites in the limma tables, 114 are shared (103 matched by KEGG ID, 11 by name). Spearman rho of log2FC is -0.148 (p = 0.116); the direction agrees for 49 of 114 (43.0%; binomial p = 0.16). Direction agreement is 46% among the 24 metabolites with p < 0.05 in plasma, 41% among the 27 with p < 0.05 in CSF, and 38% (3 of 8) among those with p < 0.05 in both. The 8 metabolites nominal in both tissues:

| Metabolite | log2FC plasma | p plasma | log2FC CSF | p CSF | Same direction |
| --- | --- | --- | --- | --- | --- |
| alpha-ketoglutarate | 0.263 | 0.034 | 0.377 | 4.6e-05 | yes |
| sucrose | 0.739 | 0.024 | -0.586 | 0.043 | no |
| proline | -0.450 | 0.039 | -0.474 | 0.011 | yes |
| nicotinamide | 0.859 | 1.9e-05 | -0.212 | 0.046 | no |
| tocopherol alpha- | -0.267 | 0.0091 | 0.225 | 0.029 | no |
| ribitol | 0.502 | 0.043 | -0.225 | 0.012 | no |
| squalene | 0.637 | 5.1e-04 | -0.588 | 0.011 | no |
| glycerol-3-galactoside | -0.463 | 0.031 | -0.151 | 0.036 | yes |

With 24 plasma and 27 CSF nominal hits among 114 shared metabolites, about 5.7 metabolites would be nominal in both by chance; 8 were observed (this is a rough calculation from the reported counts, not a test). The robust metabolites of one tissue are mostly not significant in the other (for example nicotinamide, squalene and oxoproline in plasma; xylulose, glycerol-alpha-phosphate and shikimic acid in CSF). The data therefore support no shared signature, and opposite directions for nicotinamide and squalene could reflect compartment differences, noise, or the confounders in section 9; they cannot be distinguished here.

## 8. Pathway enrichment results

| | Plasma | CSF |
| --- | --- | --- |
| Metabolites with a KEGG ID / unique compound IDs | 126 / 124 | 140 / 138 |
| Background (in at least one human pathway) | 102 | 107 |
| Pathways tested | 69 | 59 |
| Hits: FDR < 0.05 / robust / nominal p < 0.05 | 6 / 6 / 24 | 8 / 8 / 34 |
| Pathways with BH p < 0.05 (any test) | 0 | 0 |

The FDR and robust definitions gave identical tables, so they are not independent. Leading nominal results (BH-adjusted p in the last column):

| Tissue | Test | Pathway | Members / hits | p | BH p |
| --- | --- | --- | --- | --- | --- |
| Plasma | ORA, nominal hits | Taurine and hypotaurine metabolism | 6 / 4 | 0.026 | 0.65 |
| Plasma | Rank test | Taurine and hypotaurine metabolism | 6 | 0.015 | 0.39 |
| CSF | ORA, FDR hits | Pentose and glucuronate interconversions | 10 / 3 | 0.026 | 0.86 |
| CSF | ORA, FDR hits | Citrate cycle (TCA cycle) | 5 / 2 | 0.044 | 0.86 |
| CSF | Rank test | Citrate cycle (TCA cycle) | 5 | 0.041 | 0.90 |

Pathway sizes are 3 to 12 measured members, so even a clustered set of hits cannot survive correction over 59 to 69 pathways with 6 to 8 hits; the analysis has low power by design, and a null result here is not evidence that pathways are unaffected. The hit metabolites per pathway are in results/tables/step7_ora_*.csv: the two CSF hits in the citrate cycle are alpha-ketoglutarate and citric acid, and the three in pentose and glucuronate interconversions are alpha-ketoglutarate, xylulose and gluconic acid (with the nominal p < 0.05 definition the citrate-cycle hits also include aconitic acid).

## 9. Limitations

1. **Total signal and processing.** Total signal separates the groups perfectly in both tissues, in opposite directions, with near-constant medians across run dates (section 4.1). Differences between groups can therefore partly reflect sample handling or processing and not biology. PQN reduces the global shift but not metabolite-specific artefacts.
2. **No clinical covariates.** Age, sex, BMI, medication and diagnosis details are not in the processed files, so none can be adjusted for. The study description states age and gender matching and that most subjects with severe depressive symptoms in the cohort are not under treatment (the sentence is cut off in the file), which would lessen but not remove these confounders; neither statement can be verified from the processed data. BMI and diet remain possible confounders for energy, lipid and amino-acid metabolites.
3. **Group definition.** Per the study description, depression status is based on the Beck Depression Inventory, a self-report symptom questionnaire, in a general-population sample, so the results describe a high-symptom versus control contrast and not necessarily a clinical diagnosis. Group 1 was treated as controls and Group 2 as the depression group as an assumption based on the labels "Score 0" and "Score 50" and the study description; the files do not define the Score. Subject numbering follows group in both tissues.
4. **Run date.** Run date dominates PC1 and is associated with group in plasma (Fisher exact p = 0.026; 140321: 8 versus 1; 140320: 18 versus 27) and not clearly in CSF (p = 0.31; 140319: 4 versus 1). limma adjusts for it, but coefficients for the sparsest run dates are noisy, and plasma hits fall from 6 to 3 without the sparse day.
5. **Sample size.** About 94 to 97 samples per tissue, and the two tissues were analysed as unpaired because pairing could not be established; no individual-level or paired inference is possible.
6. **PLS-DA.** Q2 varies by about 0.05 with the random fold split; the plasma model is close to zero Q2 after run-date adjustment (adjusting may also add noise through estimation of batch coefficients); the permutation test addresses chance, not confounding.
7. **Multiple hit definitions.** Three hit definitions and two tests were run for enrichment; all are reported, and none is significant after correction.
8. **Annotation and coverage.** About 18% (plasma 124 compound IDs to 102 in pathways) to 22% (CSF 138 to 107) of ID-matched metabolites have no human pathway, and 11 of the 114 shared metabolites were matched by name only. Untargeted GC-MS mostly covers primary metabolism. KEGG pathways overlap, so the enrichment tests are not independent.
9. **Possibly exogenous or artefactual metabolites.** A partial check against HMDB and the literature (2026-12-13) supports caution. Shikimic acid is described in [HMDB](https://test.hmdb.ca/metabolites/HMDB0003070) as an intermediate of plants and microorganisms, listed in blood and urine (CSF is not listed). Dehydroabietic acid is described in [HMDB](https://hmdb.ca/metabolites/HMDB0260088) as part of the human exposome ("not a naturally occurring metabolite", found in exposed individuals, listed in blood only). 3,6-anhydro-galactose is a component of red-algae polysaccharides such as agarose and is degraded by gut bacteria ([Pluvinage et al. 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC5849685), which does not address human production; that paper names the L-form in agarose, and the D-form in carrageenan is from general knowledge, not from the sources consulted). The pages consulted gave no information on the origin of hydroxylamine, aminomalonate or 3,6-anhydro-D-glucose, so their status is unresolved. These compounds are therefore more plausibly diet, microbiome, environmental exposure or analytical contamination than CNS metabolism. Because shikimic acid is among the strongest CSF hits (FDR 3.3e-04), part of the CSF signal may not be biological; a sensitivity analysis without these compounds has not been run.
10. **Near-duplicate removal.** Ten metabolite rows were removed across the two tissues (6 plasma, 4 CSF) with a post-hoc rule (r >= 0.999) added after the correlation output was seen; it only removes pairs that are essentially the same signal.
11. **Exploratory status.** No replication cohort was used; all findings are hypotheses.

## 10. Figures and tables

- results/figures/step2_qc_plasma.png and step2_qc_csf.png: QC plots; step2b_total_signal_by_group.png: total signal by group.
- step3_pca_plasma.png and step3_pca_csf.png: PCA.
- step4_volcano_plasma.png and step4_volcano_csf.png: volcano plots of the limma results.
- step5_concordance.png: plasma versus CSF log2FC for 114 shared metabolites.
- step6_plsda_scores_*.png, step6_plsda_permutation_*.png, step6_plsda_vip_*.png: PLS-DA. The scores plots separate groups by construction (supervised method) and are not evidence on their own; interpret them with Q2 and the permutation plots.
- step7_pathways_plasma.png and step7_pathways_csf.png: top 10 pathways by rank-test p (nominal); none is significant after BH correction.
- Tables in results/tables: step4_de_plasma.csv and step4_de_csf.csv (limma results), step5_cross_tissue_table.csv, step6_plsda_vip_*.csv, step6_plsda_cv_*.csv, step7_ora_*.csv, step7_ranktest_*.csv, and the text outputs step1 to step7 (*_output.txt, plus step6b_output.txt).

## 11. Reproducibility

Scripts (scripts/): 00_helpers_mwtab.R, 00_peek_matrices.R, 01_inspect_data.R, 01b_inspect_checks.R, 01c_pairing_and_dups.R, 02_preprocess.R, 02b_total_signal_diagnostics.R, 03_pca.R, 03b_near_duplicates.R, 04_differential.R, 05_cross_tissue.R, 06_plsda.R, 06b_plsda_batch_check.R, 07_pathway_enrichment.R, 99_session_info.R. Inputs: data/raw (mwTab files); processed matrices in data/processed (*_log2_PQN.csv, *_scaled_auto.csv, *_metadata.csv, *_annotation.csv, KEGG cache files). Results: results/tables and results/figures. Seed 42 in all scripts; one sessionInfo file per step. The KEGG files were downloaded on 2026-12-13 and are cached, so reruns use the same version. run_all.sh (project root) reruns the scripts in order, but it has not been tested end to end. 99_session_info.R writes results/tables/sessionInfo_all.txt and packages_used.txt (packages called with library(): limma 3.62.2 and pls 2.8.5, R 4.5.2).

## 12. Open items before publication

- Find out how the Score label relates to the BDI and whether the subjects can be linked across plasma and CSF (the Metabolomics Workbench entries or the investigators).
- Check the source publications of both studies for how groups were defined and whether medication or clinical data are available in the full Metabolomics Workbench entries.
- Rerun the CSF limma and PLS-DA without the likely exogenous compounds (shikimic acid, dehydroabietic acid, 3,6-anhydro sugars) as a sensitivity analysis, and check hydroxylamine, aminomalonate and 3,6-anhydro-D-glucose in HMDB or the literature.
- Optionally rerun run_all.sh end to end once (not yet done).
- Optional: leave-one-run-date-out limma, and a repeat of the cross-validation with more repeats to narrow the Q2 range.

## Appendix A. Data and code issues found and resolved

1. **Duplicate metabolite rows.** Some rows differed only by punctuation in the name (for example underscore versus comma in "butane-2_3-diol NIST"); after name normalisation they were duplicates (plasma 4, CSF 5 removed) and were collapsed before any statistics (step2_removed_duplicates.csv); the paired rows were near-identical but not exactly equal (r = 1.000, SD of the log10 difference up to 0.0013).
2. **CSF samples without data.** Three CSF samples listed in the factor table had no data (CSF_41, CSF_71, CSF_84) and were dropped; the group labels agreed between the data and factor tables for all samples kept (step1b).
3. **Near-duplicate metabolites.** Pairs with r >= 0.999 (plasma 6, CSF 4) are essentially the same signal (for example ornithine and ornithine 4tms, oleic and elaidic acid); one of each was removed in script 04 with a post-hoc rule added after the 03b output was seen, and the decisions are listed in step3b_output.txt and step4_output.txt for review.
4. **Total signal artefact.** Found in step 2b (section 4.1); handled with PQN and sensitivity analyses, and documented as a limitation because it cannot be adjusted statistically.
5. **PLS-DA run-date confounding.** Script 06 models do not include run date; script 06b tested and adjusted for it. The first version of the adjustment failed on a run date absent from a training fold (non-conformable arrays error in the CSF permutations) and was corrected so that unseen run dates receive no adjustment; the plasma numbers were identical before and after the fix.
6. **Enrichment first returned zero pathways.** The first version of script 07 matched no compound to any pathway because pathway identifiers were parsed incorrectly; it was rewritten to key on the 5-digit pathway number, to keep only compound IDs (C#####), and to restrict the background to metabolites in at least one human pathway.
7. **Q2 differs between runs.** Q2 for the same settings differs by up to about 0.05 between scripts 06 and 06b because of random fold assignment; both values are reported.
