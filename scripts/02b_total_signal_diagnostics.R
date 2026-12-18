# ==============================================================================
# 02b_total_signal_diagnostics.R
# Step 2b: why is total signal almost constant, yet different between groups?
# Diagnostics only. No statistics on individual metabolites beyond direction counts.
# ==============================================================================
set.seed(42)
project_dir <- here::here()  # project root (folder with the .Rproj / .here file)
source(file.path(project_dir, "scripts/00_helpers_mwtab.R"))
sink(file.path(project_dir, "results/tables/step2b_output.txt"), split = TRUE)

GROUP_COLS <- c("#4C72B0", "#C44E52")   # G1 (presumed controls), G2
files   <- c(plasma = "ST000062_plasma_mwtab.txt", csf = "ST000063_csf_mwtab.txt")
removed <- read.csv(file.path(project_dir, "results/tables/step2_removed_duplicates.csv"),
                    stringsAsFactors = FALSE)
cv <- function(v) sd(v) / mean(v)
pqn <- function(x) {
  ref <- apply(x, 1, median)
  f   <- apply(x, 2, function(s) median(s / ref))
  list(norm = sweep(x, 2, f, "/"), factors = f)
}
totals <- list()

for (t in names(files)) {
  cat("\n", strrep("=", 78), "\n", toupper(t), "\n", strrep("=", 78), "\n", sep = "")
  x    <- read_mwtab(file.path(project_dir, "data/raw", files[[t]]))
  meta <- read.csv(file.path(project_dir, sprintf("data/processed/%s_metadata.csv", t)),
                   stringsAsFactors = FALSE)
  stopifnot(identical(meta$sample, colnames(x$num)))
  meta$group <- factor(meta$group, levels = c("G1_Score0", "G2_Score50"))
  num_all <- x$num
  num <- num_all[!(rownames(num_all) %in% removed$removed_name[removed$tissue == t]), ]
  g1 <- meta$group == "G1_Score0"; g2 <- !g1

  # [1] Is the total (sum over all rows in the file) constant? Before vs after dedup
  tot_all <- colSums(num_all); tot <- colSums(num)
  cat("\n[1] Total signal per sample\n")
  cat("  Before dedup (all rows): min / max =", signif(min(tot_all), 7), "/",
      signif(max(tot_all), 7), "| CV =", signif(cv(tot_all), 3), "\n")
  cat("  After dedup            : min / max =", signif(min(tot), 7), "/",
      signif(max(tot), 7), "| CV =", signif(cv(tot), 3), "\n")

  # [2] How well does total signal separate the groups? (AUC = P(G2 total > G1 total))
  W   <- as.numeric(wilcox.test(tot[g2], tot[g1], exact = FALSE)$statistic)
  auc <- W / (sum(g1) * sum(g2))
  cat("\n[2] Group separation by total signal (after dedup)\n")
  cat("  Median total  G1:", signif(median(tot[g1]), 6), "| G2:", signif(median(tot[g2]), 6),
      "| ratio G2/G1:", round(median(tot[g2]) / median(tot[g1]), 4), "\n")
  cat("  AUC (1 = perfect separation, 0.5 = none):", round(auc, 3), "\n")

  # [3] Does the group difference persist inside each run date?
  cat("\n[3] Total signal by group within each run date\n")
  for (d in sort(unique(meta$run_date))) {
    i <- meta$run_date == d; n1 <- sum(i & g1); n2 <- sum(i & g2)
    p <- if (n1 >= 2 && n2 >= 2)
      signif(wilcox.test(tot[i & g2], tot[i & g1], exact = FALSE)$p.value, 3) else NA
    cat(sprintf("  %s: n(G1)=%d n(G2)=%d | median G1=%s | median G2=%s | Wilcoxon p=%s\n",
                d, n1, n2, signif(median(tot[i & g1]), 5), signif(median(tot[i & g2]), 5), p))
  }

  # [4] Direction of change across ALL metabolites (G2 vs G1), raw vs PQN
  lfc_fun <- function(M) rowMeans(log2(M[, g2, drop = FALSE])) - rowMeans(log2(M[, g1, drop = FALSE]))
  report  <- function(lfc, label) {
    k <- sum(lfc > 0); n <- length(lfc)
    cat(sprintf("  %-14s up in G2: %d of %d (%.1f%%) | median log2FC = %.4f | sign-test p = %s\n",
                label, k, n, 100 * k / n, median(lfc), signif(binom.test(k, n)$p.value, 3)))
  }
  cat("\n[4] Direction of mean log2 difference (G2 - G1) over all metabolites\n")
  report(lfc_fun(num), "no normalization")
  report(lfc_fun(pqn(num)$norm), "PQN")

  # [5] Which metabolites carry the difference in total signal (raw scale)?
  d_mean <- rowMeans(num[, g2, drop = FALSE]) - rowMeans(num[, g1, drop = FALSE])
  cat("\n[5] Contribution to the difference in mean total signal (G2 - G1)\n")
  cat("  Net difference:", round(sum(d_mean)), "| sum of increases:", round(sum(d_mean[d_mean > 0])),
      "| sum of decreases:", round(sum(d_mean[d_mean < 0])), "\n")
  top <- head(order(abs(d_mean), decreasing = TRUE), 8)
  print(data.frame(metabolite = rownames(num)[top],
                   mean_diff_G2_minus_G1 = round(d_mean[top]),
                   pct_of_group_mean = round(100 * d_mean[top] /
                     rowMeans(num[top, g1, drop = FALSE]), 1)), row.names = FALSE)

  totals[[t]] <- data.frame(total = tot, group = meta$group)
}

# Figure: total signal by group
png(file.path(project_dir, "results/figures/step2b_total_signal_by_group.png"),
    width = 9, height = 4.5, units = "in", res = 150, type = "cairo")
par(mfrow = c(1, 2), mar = c(4, 5, 3, 1))
for (t in names(totals)) {
  d <- totals[[t]]
  boxplot(total ~ group, data = d, col = GROUP_COLS, outline = FALSE,
          ylab = "Total signal (raw, after dedup)", xlab = "", main = toupper(t),
          names = c("Group 1\n(Score 0)", "Group 2\n(Score 50)"))
  stripchart(total ~ group, data = d, vertical = TRUE, method = "jitter",
             pch = 19, col = "#00000066", add = TRUE)
}
dev.off()

sink()
writeLines(capture.output(sessionInfo()), file.path(project_dir, "results/tables/sessionInfo_step2b.txt"))
