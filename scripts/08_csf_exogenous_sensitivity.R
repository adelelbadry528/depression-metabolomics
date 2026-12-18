# ==============================================================================
# 08_csf_exogenous_sensitivity.R
# Sensitivity analysis: are the CSF results driven by compounds that are probably
# not endogenous? HMDB lists shikimic acid and dehydroabietic acid as plant /
# microbial / exposome compounds; 3,6-anhydro sugars are typical derivatisation
# or degradation artefacts in GC-MS.
# The compounds are removed BEFORE PQN normalisation, then limma (primary model)
# and PLS-DA (2 components, same CV as script 06) are rerun and compared.
# Output: results/tables/step8_*, results/figures/step8_*
# ==============================================================================
set.seed(42)
project_dir <- here::here()
source(file.path(project_dir, "scripts/00_helpers_mwtab.R"))
source(file.path(project_dir, "scripts/00_helpers_stats.R"))
out_txt <- file.path(project_dir, "results/tables/step8_output.txt")
if (file.exists(out_txt)) stop("Step 8 outputs already exist; not overwriting.")
sink(out_txt, split = TRUE)

EXO_PATTERN <- "shikimic|dehydroabietic|3,6-anhydro"
d <- load_clean(project_dir, "csf")
exo <- grep(EXO_PATTERN, rownames(d$num), ignore.case = TRUE, value = TRUE)
cat("CSF metabolites after clean-up:", nrow(d$num), "\nExcluded as likely exogenous / artefacts:\n")
print(exo)

X_full <- log2_pqn(d$num)
X_excl <- log2_pqn(d$num[!(rownames(d$num) %in% exo), ])
full <- fit_de(X_full, d$meta); excl <- fit_de(X_excl, d$meta)

# ---- limma comparison --------------------------------------------------------
sig_full <- full$metabolite[full$adj.P.Val < FDR_CUT]
sig_excl <- excl$metabolite[excl$adj.P.Val < FDR_CUT]
cat("\n=== limma (~ group + run date), FDR < 0.05 ===\n")
cat("All metabolites:", length(sig_full), "| without exogenous:", length(sig_excl), "\n")
cat("FDR hits that are themselves exogenous:", paste(intersect(sig_full, exo), collapse = ", "), "\n")
cat("Endogenous FDR hits kept:", length(intersect(setdiff(sig_full, exo), sig_excl)), "of", length(setdiff(sig_full, exo)), "\n")
cat("New FDR hits after exclusion:", paste(setdiff(sig_excl, sig_full), collapse = ", "), "\n")
m <- merge(full[, c("metabolite", "logFC", "P.Value", "adj.P.Val")],
           excl[, c("metabolite", "logFC", "P.Value", "adj.P.Val")], by = "metabolite", suffixes = c("_all", "_no_exogenous"))
cat("logFC correlation (shared metabolites):", round(cor(m$logFC_all, m$logFC_no_exogenous), 4), "\n")
m <- m[order(m$P.Value_no_exogenous), ]
cat("\nTop 15 without exogenous compounds:\n")
print(head(transform(m, logFC_all = round(logFC_all, 3), adj.P.Val_all = signif(adj.P.Val_all, 3),
                     logFC_no_exogenous = round(logFC_no_exogenous, 3),
                     adj.P.Val_no_exogenous = signif(adj.P.Val_no_exogenous, 3))[,
             c("metabolite", "logFC_all", "adj.P.Val_all", "logFC_no_exogenous", "adj.P.Val_no_exogenous")], 15),
      row.names = FALSE)
write.csv(m, file.path(project_dir, "results/tables/step8_csf_limma_with_without_exogenous.csv"), row.names = FALSE)

# ---- PLS-DA comparison (same metabolites as limma, 2 comps, 5-fold x 50 repeats) ----
y <- as.numeric(d$meta$group == "G2_Score50")
pf <- cv_pls_reps(X_full, y, reps = 50); set.seed(42); pe <- cv_pls_reps(X_excl, y, reps = 50)
res <- data.frame(dataset = c("all metabolites", "without exogenous"),
                  n_metabolites = c(ncol(X_full), ncol(X_excl)),
                  Q2_mean = round(c(mean(pf[, 1]), mean(pe[, 1])), 3),
                  Q2_2.5pct = round(c(quantile(pf[, 1], 0.025), quantile(pe[, 1], 0.025)), 3),
                  Q2_97.5pct = round(c(quantile(pf[, 1], 0.975), quantile(pe[, 1], 0.975)), 3),
                  BalancedAcc_mean = round(c(mean(pf[, 2]), mean(pe[, 2])), 3))
cat("\n=== PLS-DA, CSF (2 components, 5-fold CV, 50 repeats) ===\n"); print(res, row.names = FALSE)
write.csv(res, file.path(project_dir, "results/tables/step8_csf_plsda_with_without_exogenous.csv"), row.names = FALSE)

png(file.path(project_dir, "results/figures/step8_csf_exogenous_sensitivity.png"),
    width = 6.5, height = 6, units = "in", res = 150, type = "cairo")
col <- ifelse(m$adj.P.Val_no_exogenous < FDR_CUT, "#B2182B", "grey60")
plot(m$logFC_all, m$logFC_no_exogenous, pch = 19, col = col,
     xlab = "log2 fold change, all metabolites", ylab = "log2 fold change, without exogenous compounds",
     main = "CSF: limma with vs without likely exogenous compounds")
abline(0, 1, lty = 2)
legend("topleft", c("FDR < 0.05 without exogenous", "other"), col = c("#B2182B", "grey60"), pch = 19, bty = "n")
dev.off()
sink()
writeLines(capture.output(sessionInfo()), file.path(project_dir, "results/tables/sessionInfo_step8.txt"))
