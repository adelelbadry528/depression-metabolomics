# ==============================================================================
# 02_preprocess.R
# Step 2: deduplicate metabolites, QC diagnostics, PQN normalization, log2
# transform, autoscaling. Base R only. One tissue at a time (unpaired design).
# ==============================================================================
set.seed(42)
project_dir <- here::here()  # project root (folder with the .Rproj / .here file)
source(file.path(project_dir, "scripts/00_helpers_mwtab.R"))
dir.create(file.path(project_dir, "data/processed"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(project_dir, "results/figures"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(project_dir, "results/tables"),  showWarnings = FALSE, recursive = TRUE)
sink(file.path(project_dir, "results/tables/step2_output.txt"), split = TRUE)

# ---- Choices (change here, then re-run) --------------------------------------
NORM_METHOD <- "PQN"    # "PQN" or "none"
SCALING     <- "auto"   # "auto" (unit variance) or "pareto"
GROUP_COLS  <- c(G1_Score0 = "#4C72B0", G2_Score50 = "#C44E52")  # G1 = presumed controls
# ------------------------------------------------------------------------------

files <- c(plasma = "ST000062_plasma_mwtab.txt", csf = "ST000063_csf_mwtab.txt")
summary_rows <- list(); removed_rows <- list()

# Keep, for each comma/underscore collision, the row whose name has the comma
# (it matches the annotation table); then rename every row to its annotation name.
dedup_metabolites <- function(num, annot) {
  nm <- rownames(num); norm <- gsub(",", "_", nm, fixed = TRUE)
  drop <- character(0)
  for (d in unique(norm[duplicated(norm)])) {
    i <- which(norm == d); keep <- i[grepl(",", nm[i], fixed = TRUE)]
    if (length(keep) != 1) stop("Unexpected duplicate structure for: ", d)
    drop <- c(drop, nm[setdiff(i, keep)])
  }
  num <- num[!(nm %in% drop), , drop = FALSE]
  m <- match(gsub(",", "_", rownames(num), fixed = TRUE),
             gsub(",", "_", annot$metabolite_name, fixed = TRUE))
  if (anyNA(m) || anyDuplicated(m)) stop("Names cannot be matched one-to-one to the annotation table")
  rownames(num) <- annot$metabolite_name[m]
  list(num = num, dropped = drop, annot = annot[m, ])
}

# Probabilistic quotient normalization: divide each sample by the median of its
# quotients against the median reference profile.
pqn <- function(x) {
  ref <- apply(x, 1, median)
  f   <- apply(x, 2, function(s) median(s / ref))
  list(norm = sweep(x, 2, f, "/"), factors = f)
}

scale_mat <- function(X, method) {              # X: samples x metabolites
  Xc <- sweep(X, 2, colMeans(X)); s <- apply(X, 2, sd)
  if (method == "auto") sweep(Xc, 2, s, "/") else sweep(Xc, 2, sqrt(s), "/")
}

for (t in names(files)) {
  cat("\n", strrep("=", 78), "\n", toupper(t), "\n", strrep("=", 78), "\n", sep = "")
  x <- read_mwtab(file.path(project_dir, "data/raw", files[[t]]))

  # 1) Deduplicate metabolites
  dd  <- dedup_metabolites(x$num, x$annot)
  num <- dd$num; annot <- dd$annot
  cat("Metabolites:", nrow(x$num), "->", nrow(num), "| removed duplicates:\n")
  print(dd$dropped)
  removed_rows[[t]] <- data.frame(tissue = t, removed_name = dd$dropped)

  # 2) Sample metadata aligned to the data matrix (CSF: 3 samples without data are absent)
  ssf  <- x$ssf; ssf$group <- group_from_factor(ssf$factors)
  meta <- ssf[match(colnames(num), ssf$sample), ]
  stopifnot(!anyNA(meta$sample))
  meta$idx      <- as.integer(sub("^.*_", "", meta$subject))
  meta$run_date <- sub("^([0-9]{6}).*$", "\\1", meta$sample)
  meta$group    <- factor(meta$group, levels = c("G1_Score0", "G2_Score50"))
  cat("\nSamples with data:", ncol(num), "| per group:\n"); print(table(meta$group))

  # 3) Missing values / non-positive values (log2 needs > 0)
  cat("\nNA:", sum(is.na(num)), "| values <= 0:", sum(num <= 0, na.rm = TRUE),
      "| smallest value:", signif(min(num), 4), "\n")
  stopifnot(!anyNA(num), all(num > 0))

  # 4) Sample-level QC on raw intensities
  tot <- colSums(num)
  z   <- (log2(tot) - median(log2(tot))) / mad(log2(tot))
  cat("\nTotal signal per sample (raw): min / median / max =",
      signif(min(tot), 4), "/", signif(median(tot), 4), "/", signif(max(tot), 4), "\n")
  cat("Samples with |robust z| of log2 total signal > 3.5 (flagged, NOT removed):",
      sum(abs(z) > 3.5), "\n")
  if (any(abs(z) > 3.5)) print(data.frame(sample = meta$sample, group = meta$group,
                                          z = round(z, 2))[abs(z) > 3.5, ], row.names = FALSE)
  cat("Total signal differs by group? Wilcoxon p =",
      signif(wilcox.test(log2(tot) ~ meta$group, exact = FALSE)$p.value, 3), "\n")
  cat("Per-metabolite median intensity quantiles:\n")
  print(signif(quantile(apply(num, 1, median), c(0, .1, .25, .5, .75, .9, 1)), 4))

  # 5) Normalization diagnostics (PQN factors)
  pq <- pqn(num); f <- pq$factors
  cat("\nPQN dilution factors: min / median / max =",
      signif(min(f), 3), "/", signif(median(f), 3), "/", signif(max(f), 3),
      "| CV =", signif(sd(f) / mean(f), 3), "\n")
  cat("Spearman rho (log2 PQN factor vs log2 total signal):",
      signif(cor(log2(f), log2(tot), method = "spearman"), 3), "\n")
  cat("PQN factor differs by group? Wilcoxon p =",
      signif(wilcox.test(log2(f) ~ meta$group, exact = FALSE)$p.value, 3),
      "| by run date? Kruskal-Wallis p =",
      signif(kruskal.test(log2(f) ~ meta$run_date)$p.value, 3), "\n")

  # 6) Apply the chosen normalization, log2 transform, scaling
  normed <- if (NORM_METHOD == "PQN") pq$norm else num
  X_log2 <- t(log2(normed))                       # samples x metabolites
  X_sc   <- scale_mat(X_log2, SCALING)
  cat("\nAfter processing: ", nrow(X_log2), "samples x", ncol(X_log2), "metabolites",
      "| scaled means ~0:", all(abs(colMeans(X_sc)) < 1e-8),
      "| scaled SDs:", signif(range(apply(X_sc, 2, sd)), 3), "\n")

  # 7) Figures (base R): before / after normalization and total signal by run order
  ord  <- order(meta$run_date, meta$sample); cols <- GROUP_COLS[as.character(meta$group)]
  png(file.path(project_dir, sprintf("results/figures/step2_qc_%s.png", t)),
      width = 11, height = 10, units = "in", res = 150, type = "cairo")
  par(mfrow = c(3, 1), mar = c(3, 4.5, 3, 1))
  boxplot(log2(num)[, ord], col = cols[ord], xaxt = "n", outline = FALSE,
          ylab = "log2 intensity", main = sprintf("%s: raw intensities per sample (ordered by run date)", toupper(t)))
  abline(v = cumsum(table(meta$run_date[ord])) + 0.5, lty = 2)
  legend("topright", legend = c("Group 1 (Score 0)", "Group 2 (Score 50)"),
         fill = GROUP_COLS, bty = "n")
  boxplot(log2(normed)[, ord], col = cols[ord], xaxt = "n", outline = FALSE,
          ylab = "log2 intensity", main = sprintf("%s: after %s normalization", toupper(t), NORM_METHOD))
  abline(v = cumsum(table(meta$run_date[ord])) + 0.5, lty = 2)
  plot(seq_along(ord), log2(tot)[ord], col = cols[ord], pch = 19, xlab = "Sample (ordered by run date)",
       ylab = "log2 total signal (raw)", main = "Total signal across run order")
  abline(v = cumsum(table(meta$run_date[ord])) + 0.5, lty = 2)
  dev.off()

  # 8) Save processed objects (rows = samples, columns = metabolites)
  write.csv(X_log2, file.path(project_dir, sprintf("data/processed/%s_log2_%s.csv", t, NORM_METHOD)))
  write.csv(X_sc,   file.path(project_dir, sprintf("data/processed/%s_scaled_%s.csv", t, SCALING)))
  write.csv(meta,   file.path(project_dir, sprintf("data/processed/%s_metadata.csv", t)), row.names = FALSE)
  write.csv(annot,  file.path(project_dir, sprintf("data/processed/%s_annotation.csv", t)), row.names = FALSE)

  summary_rows[[t]] <- data.frame(tissue = t, n_samples = ncol(num),
                                  n_group1 = sum(meta$group == "G1_Score0"),
                                  n_group2 = sum(meta$group == "G2_Score50"),
                                  n_metabolites = nrow(num), norm = NORM_METHOD, scaling = SCALING)
}

write.csv(do.call(rbind, summary_rows), file.path(project_dir, "results/tables/step2_summary.csv"), row.names = FALSE)
write.csv(do.call(rbind, removed_rows), file.path(project_dir, "results/tables/step2_removed_duplicates.csv"), row.names = FALSE)
sink()
writeLines(capture.output(sessionInfo()), file.path(project_dir, "results/tables/sessionInfo_step2.txt"))
