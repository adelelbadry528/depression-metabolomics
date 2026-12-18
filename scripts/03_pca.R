# ==============================================================================
# 03_pca.R
# Step 3a: PCA per tissue, with and without PQN normalization.
# Primary data: log2 + PQN + autoscaling (from Step 2). Comparison: log2 +
# autoscaling without PQN. Outlier flag rule (declared BEFORE looking at results):
# a sample is FLAGGED if its Hotelling T2 on PC1-PC2 exceeds the 99% limit.
# Flagged samples are not removed automatically.
# ==============================================================================
set.seed(42)
project_dir <- here::here()  # project root (folder with the .Rproj / .here file)
source(file.path(project_dir, "scripts/00_helpers_mwtab.R"))
dir.create(file.path(project_dir, "results/figures"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(project_dir, "results/tables"),  showWarnings = FALSE, recursive = TRUE)
sink(file.path(project_dir, "results/tables/step3_output.txt"), split = TRUE)

GROUP_COLS <- c(G1_Score0 = "#4C72B0", G2_Score50 = "#C44E52")  # G1 = presumed controls
DATE_COLS  <- c("#1b9e77", "#d95f02", "#7570b3")
files <- c(plasma = "ST000062_plasma_mwtab.txt", csf = "ST000063_csf_mwtab.txt")

# 99% Hotelling T2 ellipse for a two-column score matrix (F-based approximation)
hotelling_ellipse <- function(sc, level = 0.99, n = 200) {
  n_obs <- nrow(sc); S <- cov(sc); m <- colMeans(sc)
  crit  <- 2 * (n_obs - 1) / (n_obs - 2) * qf(level, 2, n_obs - 2)
  theta <- seq(0, 2 * pi, length.out = n); e <- eigen(S)
  pts <- cbind(cos(theta), sin(theta)) %*% diag(sqrt(e$values * crit)) %*% t(e$vectors)
  sweep(pts, 2, m, "+")
}

# Separation of a PC by group: AUC folded to >= 0.5 (0.5 = no separation)
auc_fold <- function(score, group) {
  W <- as.numeric(wilcox.test(score ~ group, exact = FALSE)$statistic)
  a <- W / (sum(group == levels(group)[1]) * sum(group == levels(group)[2]))
  max(a, 1 - a)
}

# Association of the first k PCs with group (Wilcoxon) and run date (Kruskal-Wallis)
assoc_table <- function(pc, meta, k = 5) {
  ve <- 100 * pc$sdev^2 / sum(pc$sdev^2)
  data.frame(PC = paste0("PC", 1:k), var_pct = round(ve[1:k], 1),
    group_AUC = round(sapply(1:k, function(i) auc_fold(pc$x[, i], meta$group)), 3),
    group_p   = signif(sapply(1:k, function(i)
      wilcox.test(pc$x[, i] ~ meta$group, exact = FALSE)$p.value), 3),
    rundate_p = signif(sapply(1:k, function(i)
      kruskal.test(pc$x[, i] ~ factor(meta$run_date))$p.value), 3))
}

plot_scores <- function(pc, meta, i, j, color_by, main) {
  sc <- pc$x[, c(i, j)]; ve <- 100 * pc$sdev^2 / sum(pc$sdev^2)
  e  <- hotelling_ellipse(sc)
  if (color_by == "group") {
    col <- GROUP_COLS[as.character(meta$group)]; pch <- 19
  } else {
    dates <- sort(unique(meta$run_date))
    col <- DATE_COLS[match(meta$run_date, dates)]
    pch <- ifelse(meta$group == "G1_Score0", 19, 17)
  }
  plot(sc, col = col, pch = pch, main = main, cex.main = 0.95,
       xlab = sprintf("PC%d (%.1f%%)", i, ve[i]), ylab = sprintf("PC%d (%.1f%%)", j, ve[j]),
       xlim = range(c(sc[, 1], e[, 1])), ylim = range(c(sc[, 2], e[, 2])))
  abline(h = 0, v = 0, col = "grey85"); lines(e, lty = 2)
  if (color_by == "group") {
    legend("topright", legend = c("Group 1 (Score 0)", "Group 2 (Score 50)"),
           col = GROUP_COLS, pch = 19, bty = "n", cex = 0.8)
  } else {
    legend("topright", legend = c(dates, "Group 1 (circle)", "Group 2 (triangle)"),
           col = c(DATE_COLS[seq_along(dates)], "black", "black"),
           pch = c(rep(15, length(dates)), 19, 17), bty = "n", cex = 0.8)
  }
}

assoc_all <- list()
for (tissue in names(files)) {
  cat("\n", strrep("=", 78), "\n", toupper(tissue), "\n", strrep("=", 78), "\n", sep = "")
  meta <- read.csv(file.path(project_dir, sprintf("data/processed/%s_metadata.csv", tissue)),
                   stringsAsFactors = FALSE)
  meta$group <- factor(meta$group, levels = c("G1_Score0", "G2_Score50"))
  X_pqn <- as.matrix(read.csv(file.path(project_dir, sprintf("data/processed/%s_scaled_auto.csv", tissue)),
                              row.names = 1, check.names = FALSE))
  stopifnot(identical(rownames(X_pqn), meta$sample))

  # Comparison matrix: same metabolites, log2 + autoscale, NO normalization
  raw <- read_mwtab(file.path(project_dir, "data/raw", files[[tissue]]))
  dd  <- dedup_metabolites(raw$num, raw$annot)
  X_none <- scale_mat(t(log2(dd$num))[meta$sample, colnames(X_pqn)], "auto")
  cat("Matrices:", nrow(X_pqn), "samples x", ncol(X_pqn), "metabolites (both versions)\n")

  pc_p <- prcomp(X_pqn,  center = FALSE, scale. = FALSE)
  pc_n <- prcomp(X_none, center = FALSE, scale. = FALSE)

  a_p <- assoc_table(pc_p, meta); a_n <- assoc_table(pc_n, meta)
  cat("\nPCA with PQN (primary): variance explained and association with group / run date\n"); print(a_p, row.names = FALSE)
  cat("\nPCA without normalization (comparison)\n"); print(a_n, row.names = FALSE)
  assoc_all[[tissue]] <- rbind(cbind(tissue = tissue, normalization = "PQN", a_p),
                               cbind(tissue = tissue, normalization = "none", a_n))

  # Outlier flag: Hotelling T2 on PC1-PC2 (primary data), 99% limit
  sc2 <- pc_p$x[, 1:2]; n_obs <- nrow(sc2)
  T2   <- mahalanobis(sc2, colMeans(sc2), cov(sc2))
  crit <- 2 * (n_obs - 1) / (n_obs - 2) * qf(0.99, 2, n_obs - 2)
  flag <- which(T2 > crit)
  cat("\nHotelling T2 99% limit:", round(crit, 2), "| samples flagged (NOT removed):", length(flag), "\n")
  if (length(flag) > 0)
    print(data.frame(sample = meta$sample[flag], group = meta$group[flag],
                     run_date = meta$run_date[flag], T2 = round(T2[flag], 2)), row.names = FALSE)

  # Top PC1 loadings (the sign of a PC is arbitrary)
  for (nm in c("PQN", "none")) {
    pc <- if (nm == "PQN") pc_p else pc_n
    l <- pc$rotation[, 1]; top <- order(abs(l), decreasing = TRUE)[1:8]
    cat("\nTop PC1 loadings,", nm, "\n")
    print(data.frame(metabolite = names(l)[top], loading = round(l[top], 3)), row.names = FALSE)
  }

  # Figure: 2 x 3 panels
  png(file.path(project_dir, sprintf("results/figures/step3_pca_%s.png", tissue)),
      width = 14, height = 8.5, units = "in", res = 150, type = "cairo")
  par(mfrow = c(2, 3), mar = c(4.5, 4.5, 3, 1))
  plot_scores(pc_p, meta, 1, 2, "group", sprintf("%s: PQN, PC1 vs PC2 (group)", toupper(tissue)))
  plot_scores(pc_p, meta, 1, 2, "date",  sprintf("%s: PQN, PC1 vs PC2 (run date)", toupper(tissue)))
  plot_scores(pc_p, meta, 1, 3, "group", sprintf("%s: PQN, PC1 vs PC3 (group)", toupper(tissue)))
  plot_scores(pc_n, meta, 1, 2, "group", sprintf("%s: no normalization, PC1 vs PC2 (group)", toupper(tissue)))
  plot_scores(pc_n, meta, 1, 2, "date",  sprintf("%s: no normalization, PC1 vs PC2 (run date)", toupper(tissue)))
  ve_p <- 100 * pc_p$sdev^2 / sum(pc_p$sdev^2); ve_n <- 100 * pc_n$sdev^2 / sum(pc_n$sdev^2)
  plot(1:10, ve_p[1:10], type = "b", pch = 19, ylim = c(0, max(ve_p[1], ve_n[1]) * 1.05),
       xlab = "Principal component", ylab = "Variance explained (%)", main = "Scree plot")
  lines(1:10, ve_n[1:10], type = "b", pch = 17, col = "grey50", lty = 2)
  legend("topright", legend = c("PQN", "no normalization"), pch = c(19, 17),
         col = c("black", "grey50"), lty = c(1, 2), bty = "n", cex = 0.8)
  dev.off()
}

write.csv(do.call(rbind, assoc_all), file.path(project_dir, "results/tables/step3_pc_associations.csv"), row.names = FALSE)
sink()
writeLines(capture.output(sessionInfo()), file.path(project_dir, "results/tables/sessionInfo_step3.txt"))
