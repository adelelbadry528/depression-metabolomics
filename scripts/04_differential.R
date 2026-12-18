# ==============================================================================
# 04_differential.R
# Step 4: differential analysis with limma, per tissue (unpaired design).
# Primary model : log2 + PQN, ~ group + run_date, eBayes(robust), BH correction.
# Robust metabolite = FDR < 0.05 in the primary model AND same direction with
# nominal p < 0.05 in four sensitivity analyses (rules declared before running).
# Near-duplicate rule (post-hoc extension, see project report): r >= 0.999 between
# two rows means the same measurement; keep the row with a KEGG ID, else higher median.
# Base R + limma. Fixed seed.
# ==============================================================================
set.seed(42)
suppressPackageStartupMessages(library(limma))
project_dir <- here::here()  # project root (folder with the .Rproj / .here file)
source(file.path(project_dir, "scripts/00_helpers_mwtab.R"))
dir.create(file.path(project_dir, "results/tables"),  showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(project_dir, "results/figures"), showWarnings = FALSE, recursive = TRUE)
sink(file.path(project_dir, "results/tables/step4_output.txt"), split = TRUE)

NEARDUP_R <- 0.999; FDR_CUT <- 0.05; B_PERM <- 200
files <- c(plasma = "ST000062_plasma_mwtab.txt", csf = "ST000063_csf_mwtab.txt")

no_id <- function(v) is.na(v) | trimws(v) %in% c("", "0", "-")

# Drop one row of every pair with r >= r_min (computed on log2 + PQN values)
drop_near_duplicates <- function(num, annot, r_min) {
  X <- t(log2(pqn(num)$norm)); R <- cor(X); ut <- which(upper.tri(R), arr.ind = TRUE)
  p <- data.frame(a = colnames(R)[ut[, 1]], b = colnames(R)[ut[, 2]], r = R[ut],
                  stringsAsFactors = FALSE)
  p <- p[p$r >= r_min, ]; p <- p[order(-p$r), ]
  med <- apply(num, 1, median)
  kegg_ok <- function(n) !no_id(annot$kegg_id[match(n, annot$metabolite_name)])
  dropped <- character(0); decisions <- list()
  for (i in seq_len(nrow(p))) {
    a <- p$a[i]; b <- p$b[i]
    if (a %in% dropped || b %in% dropped) next
    k <- if (kegg_ok(a) != kegg_ok(b)) { if (kegg_ok(a)) a else b } else if (med[a] >= med[b]) a else b
    d <- setdiff(c(a, b), k); dropped <- c(dropped, d)
    decisions[[length(decisions) + 1]] <- data.frame(kept = k, dropped = d, r = round(p$r[i], 5),
      kept_has_kegg = kegg_ok(k), dropped_has_kegg = kegg_ok(d), stringsAsFactors = FALSE)
  }
  list(num = num[!(rownames(num) %in% dropped), , drop = FALSE],
       decisions = if (length(decisions)) do.call(rbind, decisions) else NULL)
}

# Sample-wise normalization + log2; returns samples x metabolites
norm_log2 <- function(num, method) {
  Z <- switch(method,
    PQN    = pqn(num)$norm,
    median = sweep(num, 2, apply(num, 2, median), "/"),
    sum    = sweep(num, 2, colSums(num), "/") * mean(colSums(num)))
  t(log2(Z))
}

# Hotelling T2 outliers on the first k PCs (99% limit); input: scaled samples x metabolites
flag_samples <- function(Xsc, k) {
  sc <- prcomp(Xsc, center = FALSE, scale. = FALSE)$x[, 1:k, drop = FALSE]; n <- nrow(sc)
  T2 <- mahalanobis(sc, colMeans(sc), cov(sc)); crit <- k * (n - 1) / (n - k) * qf(0.99, k, n - k)
  rownames(Xsc)[T2 > crit]
}

perm_within_day <- function(g, d) {
  out <- g
  for (lv in unique(d)) { i <- which(d == lv); out[i] <- g[i][sample.int(length(i))] }
  out
}

# limma fit; returns the table for the Group 2 vs Group 1 coefficient (log2 fold change)
fit_de <- function(X, meta, covar_day = TRUE, keep = rep(TRUE, nrow(X))) {
  X <- X[keep, , drop = FALSE]; m <- meta[keep, , drop = FALSE]; m$group <- droplevels(m$group)
  des <- if (covar_day && length(unique(m$run_date)) > 1)
    model.matrix(~ group + factor(run_date), data = m) else model.matrix(~ group, data = m)
  fit <- eBayes(lmFit(t(X), des), robust = TRUE)
  tt  <- topTable(fit, coef = "groupG2_Score50", number = Inf, sort.by = "none", adjust.method = "BH")
  tt$metabolite <- rownames(tt); tt
}

for (t in names(files)) {
  cat("\n", strrep("=", 78), "\n", toupper(t), "\n", strrep("=", 78), "\n", sep = "")
  meta <- read.csv(file.path(project_dir, sprintf("data/processed/%s_metadata.csv", t)), stringsAsFactors = FALSE)
  meta$group <- factor(meta$group, levels = c("G1_Score0", "G2_Score50"))
  raw <- read_mwtab(file.path(project_dir, "data/raw", files[[t]]))
  dd  <- dedup_metabolites(raw$num, raw$annot); annot <- dd$annot
  num <- dd$num[, meta$sample]; stopifnot(identical(colnames(num), meta$sample))
  nd  <- drop_near_duplicates(num, annot, NEARDUP_R)
  cat("Metabolites: after name-based dedup =", nrow(num), "| after near-duplicate removal =", nrow(nd$num), "\n")
  cat("Near-duplicate decisions (review these):\n"); print(nd$decisions, row.names = FALSE)
  write.csv(nd$decisions, file.path(project_dir, sprintf("results/tables/step4_neardup_%s.csv", t)), row.names = FALSE)
  num <- nd$num

  # Flagged samples (primary-PCA data from Step 2) and sparse run dates
  Xsc <- as.matrix(read.csv(file.path(project_dir, sprintf("data/processed/%s_scaled_auto.csv", t)),
                            row.names = 1, check.names = FALSE))
  stopifnot(identical(rownames(Xsc), meta$sample))
  flagged <- union(flag_samples(Xsc, 2), flag_samples(Xsc, 3))
  tab <- table(meta$run_date, meta$group); sparse_days <- rownames(tab)[apply(tab, 1, min) < 3]
  cat("\nFlagged samples (T2 99% on PC1-2 or PC1-3):", length(flagged), "\n")
  print(meta[meta$sample %in% flagged, c("sample", "group", "run_date")], row.names = FALSE)
  cat("Sparse run dates (< 3 samples in a group):", if (length(sparse_days)) sparse_days else "none", "\n")

  X <- list(PQN = norm_log2(num, "PQN"), median = norm_log2(num, "median"), sum = norm_log2(num, "sum"))
  prim <- fit_de(X$PQN, meta)
  sens <- list(
    median_norm      = fit_de(X$median, meta),
    sum_norm         = fit_de(X$sum, meta),
    excl_flagged     = fit_de(X$PQN, meta, keep = !(meta$sample %in% flagged)),
    excl_sparse_day  = fit_de(X$PQN, meta, keep = !(meta$run_date %in% sparse_days)),
    no_day_covariate = fit_de(X$PQN, meta, covar_day = FALSE))

  req <- c("median_norm", "sum_norm", "excl_flagged", "excl_sparse_day")
  agree  <- sapply(req, function(s) sign(sens[[s]]$logFC) == sign(prim$logFC) & sens[[s]]$P.Value < 0.05)
  robust <- prim$adj.P.Val < FDR_CUT & apply(agree, 1, all)

  out <- data.frame(tissue = t, metabolite = prim$metabolite,
                    kegg_id = annot$kegg_id[match(prim$metabolite, annot$metabolite_name)],
                    logFC = prim$logFC, AveExpr = prim$AveExpr, P.Value = prim$P.Value,
                    adj.P.Val = prim$adj.P.Val, robust = robust, stringsAsFactors = FALSE)
  for (s in names(sens)) { out[[paste0("logFC_", s)]] <- sens[[s]]$logFC; out[[paste0("p_", s)]] <- sens[[s]]$P.Value }
  write.csv(out, file.path(project_dir, sprintf("results/tables/step4_de_%s.csv", t)), row.names = FALSE)

  cat("\nSamples in model:", nrow(meta), "| G1 =", sum(meta$group == "G1_Score0"), "| G2 =", sum(meta$group == "G2_Score50"), "\n")
  cat("Primary model (PQN, group + run date): FDR < 0.05:", sum(out$adj.P.Val < FDR_CUT),
      "| nominal p < 0.05:", sum(out$P.Value < 0.05), "| robust:", sum(robust), "of", nrow(out), "metabolites\n")
  cat("FDR < 0.05 counts in each sensitivity analysis:\n"); print(sapply(sens, function(d) sum(d$adj.P.Val < FDR_CUT)))
  cat("Among FDR < 0.05 in primary: up in Group 2 =", sum(out$logFC > 0 & out$adj.P.Val < FDR_CUT),
      "| down =", sum(out$logFC < 0 & out$adj.P.Val < FDR_CUT), "\n")
  cat("\nTop 15 by p-value (primary model):\n")
  print(out[order(out$P.Value), ][1:15, c("metabolite", "logFC", "P.Value", "adj.P.Val", "robust")],
        row.names = FALSE, digits = 3)

  # Calibration: shuffle group labels within run date (does NOT break confounding)
  set.seed(42)
  perm <- replicate(B_PERM, {
    m2 <- meta; m2$group <- perm_within_day(meta$group, meta$run_date)
    tt <- fit_de(X$PQN, m2); c(p05 = sum(tt$P.Value < 0.05), fdr05 = sum(tt$adj.P.Val < FDR_CUT)) })
  cat(sprintf("\nPermutation check (labels shuffled within run date, B = %d):\n  nominal p<0.05: mean %.1f, max %d (observed %d)\n  FDR<0.05      : mean %.2f, max %d (observed %d)\n",
              B_PERM, mean(perm["p05", ]), max(perm["p05", ]), sum(out$P.Value < 0.05),
              mean(perm["fdr05", ]), max(perm["fdr05", ]), sum(out$adj.P.Val < FDR_CUT)))

  # Volcano plot
  png(file.path(project_dir, sprintf("results/figures/step4_volcano_%s.png", t)),
      width = 7.5, height = 6, units = "in", res = 150, type = "cairo")
  col <- ifelse(out$robust, "#B2182B", ifelse(out$adj.P.Val < FDR_CUT, "#F4A582", "grey65"))
  plot(out$logFC, -log10(out$P.Value), pch = 19, col = col, xlab = "log2 fold change (Group 2 vs Group 1)",
       ylab = "-log10 p-value", main = sprintf("%s: limma, PQN, adjusted for run date", toupper(t)))
  abline(h = -log10(0.05), lty = 3, col = "grey50"); abline(v = 0, col = "grey85")
  lab <- order(out$P.Value)[1:8]
  text(out$logFC[lab], -log10(out$P.Value[lab]), out$metabolite[lab], pos = 3, cex = 0.6, xpd = NA)
  legend("topright", legend = c("Robust (FDR < 0.05 + all checks)", "FDR < 0.05, not robust", "Not significant"),
         col = c("#B2182B", "#F4A582", "grey65"), pch = 19, bty = "n", cex = 0.75)
  dev.off()
}
sink()
writeLines(capture.output(sessionInfo()), file.path(project_dir, "results/tables/sessionInfo_step4.txt"))
