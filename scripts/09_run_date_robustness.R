# ==============================================================================
# 09_run_date_robustness.R
# Run date (instrument batch) is associated with group in plasma. Two checks:
#  A. Leave-one-run-date-out limma: drop all samples of one run date at a time,
#     refit the primary model, and record which FDR hits survive.
#  B. PLS-DA cross-validation with 100 repeats (instead of 10) to give the
#     spread of Q2 and balanced accuracy, not only the mean.
# Output: results/tables/step9_*, results/figures/step9_*
# ==============================================================================
set.seed(42)
project_dir <- here::here()
source(file.path(project_dir, "scripts/00_helpers_mwtab.R"))
source(file.path(project_dir, "scripts/00_helpers_stats.R"))
out_txt <- file.path(project_dir, "results/tables/step9_output.txt")
if (file.exists(out_txt)) stop("Step 9 outputs already exist; not overwriting.")
sink(out_txt, split = TRUE)

cv_summary <- list(); lordo_plot <- list()
for (t in c("plasma", "csf")) {
  cat("\n", strrep("=", 70), "\n", toupper(t), "\n", strrep("=", 70), "\n", sep = "")
  d <- load_clean(project_dir, t); X <- log2_pqn(d$num); meta <- d$meta
  prim <- fit_de(X, meta)
  hits <- prim$metabolite[prim$adj.P.Val < FDR_CUT]
  cat("Primary model FDR hits:", length(hits), "\n")

  # ---- A. leave one run date out ----
  dates <- sort(unique(meta$run_date))
  rows <- list(); surv <- matrix(FALSE, length(hits), length(dates), dimnames = list(hits, dates))
  for (dt in dates) {
    keep <- meta$run_date != dt
    if (min(table(droplevels(meta$group[keep]))) < 3) next
    r <- fit_de(X, meta, keep)
    s <- r$metabolite[r$adj.P.Val < FDR_CUT]
    same <- sign(r$logFC[match(hits, r$metabolite)]) == sign(prim$logFC[match(hits, prim$metabolite)])
    surv[, as.character(dt)] <- hits %in% s & same
    rows[[length(rows) + 1]] <- data.frame(run_date_left_out = dt, n_samples_removed = sum(!keep),
                                           FDR_hits = length(s), primary_hits_kept = sum(hits %in% s & same))
  }
  lo <- do.call(rbind, rows)
  cat("\nA. Leave-one-run-date-out limma:\n"); print(lo, row.names = FALSE)
  surv <- surv[, as.character(lo$run_date_left_out), drop = FALSE]
  stab <- data.frame(metabolite = hits, logFC = round(prim$logFC[match(hits, prim$metabolite)], 3),
                     adj.P.Val = signif(prim$adj.P.Val[match(hits, prim$metabolite)], 3),
                     kept_in = rowSums(surv), of = ncol(surv))
  stab <- stab[order(-stab$kept_in, stab$adj.P.Val), ]
  cat("\nHow often each primary FDR hit stays significant (FDR < 0.05, same direction):\n")
  print(stab, row.names = FALSE)
  write.csv(lo,   file.path(project_dir, sprintf("results/tables/step9_lordo_%s.csv", t)), row.names = FALSE)
  write.csv(stab, file.path(project_dir, sprintf("results/tables/step9_lordo_hit_stability_%s.csv", t)), row.names = FALSE)
  lordo_plot[[t]] <- stab

  # ---- B. PLS-DA CV with 100 repeats ----
  y <- as.numeric(meta$group == "G2_Score50")
  cv <- cv_pls_reps(X, y, nc = 2, k = 5, reps = 100)
  cv_summary[[t]] <- data.frame(tissue = t, repeats = 100,
    Q2_mean = round(mean(cv[, 1]), 3), Q2_2.5pct = round(quantile(cv[, 1], 0.025), 3),
    Q2_97.5pct = round(quantile(cv[, 1], 0.975), 3), BalancedAcc_mean = round(mean(cv[, 2]), 3),
    BalancedAcc_2.5pct = round(quantile(cv[, 2], 0.025), 3), BalancedAcc_97.5pct = round(quantile(cv[, 2], 0.975), 3))
}
cvs <- do.call(rbind, cv_summary)
cat("\nB. PLS-DA, 2 components, 5-fold CV x 100 repeats (mean and 95% range over repeats):\n")
print(cvs, row.names = FALSE)
write.csv(cvs, file.path(project_dir, "results/tables/step9_plsda_cv100.csv"), row.names = FALSE)

png(file.path(project_dir, "results/figures/step9_lordo_hit_stability.png"),
    width = 9, height = 5.5, units = "in", res = 150, type = "cairo")
par(mfrow = c(1, 2), mar = c(4, 13, 3, 1))
for (t in names(lordo_plot)) {
  s <- lordo_plot[[t]]; s <- s[nrow(s):1, ]
  barplot(s$kept_in / s$of, names.arg = s$metabolite, horiz = TRUE, las = 1, cex.names = 0.75, xlim = c(0, 1),
          col = ifelse(s$logFC > 0, "#B2182B", "#2166AC"), xlab = "Fraction of runs still FDR < 0.05",
          main = sprintf("%s: leave one run date out", t))
}
dev.off()
sink()
writeLines(capture.output(sessionInfo()), file.path(project_dir, "results/tables/sessionInfo_step9.txt"))
