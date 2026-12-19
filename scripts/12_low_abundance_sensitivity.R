# ==============================================================================
# 12_low_abundance_sensitivity.R
# The processed BinBase data have no missing values: values below detection were
# replaced by the processing pipeline with low "replacement" intensities. Metabolites
# that are often near the detection limit therefore look measured when they are
# partly imputed. The deposited files do not mark which values were replaced, so
# this step uses intensity as a proxy:
#   - per metabolite, the median raw intensity (low median = often near the limit)
#   - metabolites in the lowest 20% and lowest 40% of median intensity are removed
#     BEFORE PQN normalisation, and the primary limma model is refitted.
# Output: results/tables/step12_*
# ==============================================================================
set.seed(42)
project_dir <- here::here()
source(file.path(project_dir, "scripts/00_helpers_mwtab.R"))
source(file.path(project_dir, "scripts/00_helpers_stats.R"))
out_txt <- file.path(project_dir, "results/tables/step12_output.txt")
if (file.exists(out_txt)) stop("Step 12 outputs already exist; not overwriting.")
sink(out_txt, split = TRUE)

all_rows <- list(); hit_rows <- list()
for (t in c("plasma", "csf")) {
  cat("\n", strrep("=", 70), "\n", toupper(t), "\n", strrep("=", 70), "\n", sep = "")
  d <- load_clean(project_dir, t)
  med <- apply(d$num, 1, median); pct <- setNames(round(100 * ecdf(med)(med)), names(med))
  prim <- fit_de(log2_pqn(d$num), d$meta)
  hits <- prim$metabolite[prim$adj.P.Val < FDR_CUT]
  cat("Metabolites:", nrow(d$num), "| primary FDR hits:", length(hits), "\n")
  res <- list(all = prim)
  for (cut in c(20, 40)) {
    keep <- med > quantile(med, cut / 100)
    r <- fit_de(log2_pqn(d$num[keep, ]), d$meta); res[[paste0("drop_low", cut)]] <- r
    s <- r$metabolite[r$adj.P.Val < FDR_CUT]
    in_kept <- hits[hits %in% r$metabolite]
    cat(sprintf("Drop lowest %d%% (%d metabolites left): %d FDR hits | primary hits still measured: %d, still FDR < 0.05: %d | new hits: %s\n",
                cut, sum(keep), length(s), length(in_kept), sum(in_kept %in% s),
                if (length(setdiff(s, hits))) paste(setdiff(s, hits), collapse = ", ") else "none"))
    all_rows[[length(all_rows) + 1]] <- data.frame(tissue = t, filter = paste0("drop lowest ", cut, "%"),
      metabolites = sum(keep), FDR_hits = length(s), primary_hits_measured = length(in_kept),
      primary_hits_still_FDR = sum(in_kept %in% s))
  }
  h <- data.frame(tissue = t, metabolite = hits, median_intensity = signif(med[hits], 3),
                  intensity_percentile = pct[hits], logFC = round(prim$logFC[match(hits, prim$metabolite)], 3),
                  adj.P.Val = signif(prim$adj.P.Val[match(hits, prim$metabolite)], 3),
                  adj.P.Val_drop_low20 = signif(res$drop_low20$adj.P.Val[match(hits, res$drop_low20$metabolite)], 3),
                  adj.P.Val_drop_low40 = signif(res$drop_low40$adj.P.Val[match(hits, res$drop_low40$metabolite)], 3))
  h <- h[order(h$intensity_percentile), ]
  cat("\nPrimary FDR hits with their intensity percentile (NA = removed by that filter):\n"); print(h[, -1], row.names = FALSE)
  hit_rows[[t]] <- h
}
write.csv(do.call(rbind, all_rows), file.path(project_dir, "results/tables/step12_low_abundance_summary.csv"), row.names = FALSE)
write.csv(do.call(rbind, hit_rows), file.path(project_dir, "results/tables/step12_hits_by_intensity.csv"), row.names = FALSE)
sink()
writeLines(capture.output(sessionInfo()), file.path(project_dir, "results/tables/sessionInfo_step12.txt"))
