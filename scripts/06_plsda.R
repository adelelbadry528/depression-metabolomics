# ==============================================================================
# 06_plsda.R
# Step 6: PLS-DA on log2 + PQN matrices (plasma and CSF separately).
#  - PLS-DA = PLS regression on a 0/1 response (pls package, kernel PLS).
#  - Auto (unit-variance) scaling is done INSIDE each CV fold (no data leakage).
#  - n_comp = 2 fixed a priori; CV for 1-5 components is a sensitivity check only.
#  - Performance: repeated stratified k-fold CV (Q2, balanced accuracy) +
#    label-permutation test on Q2.
#  - Same metabolite set as limma (step4_de_*.csv) so both methods are comparable.
#  - VIP is descriptive; the limma FDR results remain the statistical reference.
#  - Run date (batch) is checked against group and against the PLS-DA scores.
# ==============================================================================
set.seed(42)
suppressPackageStartupMessages(library(pls))
project_dir <- here::here()  # project root (folder with the .Rproj / .here file)
sink(file.path(project_dir, "results/tables/step6_output.txt"), split = TRUE)

# ---- Settings ----------------------------------------------------------------
tissues      <- c("plasma", "csf")
control_lab  <- "G1_Score0"      # coded 0
case_lab     <- "G2_Score50"     # coded 1
n_comp   <- 2
k_folds  <- 5
n_reps   <- 10
n_perm   <- 1000
# ------------------------------------------------------------------------------

load_tissue <- function(t) {
  X0 <- read.csv(file.path(project_dir, sprintf("data/processed/%s_log2_PQN.csv", t)),
                 check.names = FALSE, stringsAsFactors = FALSE)
  md <- read.csv(file.path(project_dir, sprintf("data/processed/%s_metadata.csv", t)),
                 stringsAsFactors = FALSE)
  X <- as.matrix(X0[, -1, drop = FALSE]); rownames(X) <- X0[[1]]
  stopifnot(all(rownames(X) %in% md$sample))
  md <- md[match(rownames(X), md$sample), ]                 # align metadata to matrix rows
  stopifnot(identical(md$sample, rownames(X)), all(md$group %in% c(control_lab, case_lab)))
  # keep the same metabolites as the limma analysis (step 4)
  de   <- read.csv(file.path(project_dir, sprintf("results/tables/step4_de_%s.csv", t)),
                   stringsAsFactors = FALSE)
  keep <- intersect(colnames(X), de$metabolite)
  cat(sprintf("[%s] matrix metabolites: %d | in step4 limma table: %d | used: %d\n",
              t, ncol(X), nrow(de), length(keep)))
  if (length(keep) < 0.9 * nrow(de)) stop("Metabolite names do not match step4 table; check names.")
  list(X = X[, keep, drop = FALSE], y = as.numeric(md$group == case_lab), md = md)
}

scale_pair <- function(Xtr, Xte) {                           # scale test with TRAIN mean/sd
  mu <- colMeans(Xtr); s <- apply(Xtr, 2, sd); s[s == 0] <- 1
  list(tr = sweep(sweep(Xtr, 2, mu), 2, s, "/"), te = sweep(sweep(Xte, 2, mu), 2, s, "/"))
}
fit_predict <- function(Xtr, ytr, Xte, nc) {
  sc  <- scale_pair(Xtr, Xte)
  fit <- plsr(y ~ X, ncomp = nc, method = "kernelpls", scale = FALSE,
              data = data.frame(y = ytr, X = I(sc$tr)))
  as.numeric(predict(fit, ncomp = nc, newdata = data.frame(X = I(sc$te))))
}
cv_pls <- function(X, y, nc, k, reps) {                      # repeated stratified k-fold CV
  n <- length(y); q2 <- bacc <- numeric(reps)
  for (r in seq_len(reps)) {
    fold <- integer(n)
    for (cl in c(0, 1)) { i <- which(y == cl); fold[i] <- sample(rep_len(seq_len(k), length(i))) }
    pred <- numeric(n)
    for (f in seq_len(k)) {
      te <- fold == f
      pred[te] <- fit_predict(X[!te, , drop = FALSE], y[!te], X[te, , drop = FALSE], nc)
    }
    q2[r]   <- 1 - sum((y - pred)^2) / sum((y - mean(y))^2)
    cls     <- as.numeric(pred > 0.5)
    bacc[r] <- mean(c(mean(cls[y == 1] == 1), mean(cls[y == 0] == 0)))
  }
  c(Q2 = mean(q2), BalancedAcc = mean(bacc))
}
vip_scores <- function(fit) {                                # standard VIP formula
  W <- fit$loading.weights; Tm <- fit$scores; Q <- fit$Yloadings
  ssy <- as.numeric(Q^2) * colSums(Tm^2)
  Wn  <- sweep(W^2, 2, colSums(W^2), "/")
  sqrt(nrow(W) * as.numeric(Wn %*% ssy) / sum(ssy))
}

for (tissue in tissues) {
  cat("\n==================== ", toupper(tissue), " ====================\n", sep = "")
  d <- load_tissue(tissue); X <- d$X; y <- d$y; md <- d$md
  if (anyNA(X)) stop("NA values in matrix.")
  cat("Samples:", nrow(X), "| controls (0):", sum(y == 0), "| cases (1):", sum(y == 1), "\n")
  cat("\nRun date x group (batch balance):\n"); print(table(md$run_date, md$group))
  k <- min(k_folds, min(table(y)))

  cv_tab <- t(sapply(1:5, function(nc) cv_pls(X, y, nc, k, n_reps)))
  cv_tab <- data.frame(n_comp = 1:5, round(cv_tab, 3))
  cat("\nCV performance by number of components:\n"); print(cv_tab, row.names = FALSE)
  write.csv(cv_tab, file.path(project_dir, sprintf("results/tables/step6_plsda_cv_%s.csv", tissue)), row.names = FALSE)

  obs  <- cv_pls(X, y, n_comp, k, n_reps)
  perm <- replicate(n_perm, cv_pls(X, sample(y), n_comp, k, 2)["Q2"])
  p_perm <- (1 + sum(perm >= obs["Q2"])) / (1 + n_perm)
  cat(sprintf("\nMain model (%d comps): Q2 = %.3f | balanced accuracy = %.3f\n", n_comp, obs["Q2"], obs["BalancedAcc"]))
  cat(sprintf("Permutation (%d perms): median permuted Q2 = %.3f | p = %s\n", n_perm, median(perm), signif(p_perm, 3)))

  Xs  <- scale(X)                                            # final model on all samples (descriptive)
  fit <- plsr(y ~ X, ncomp = n_comp, method = "kernelpls", scale = FALSE,
              data = data.frame(y = y, X = I(Xs)))
  sc  <- fit$scores
  cat("\nAssociation of PLS-DA scores with run date (Kruskal-Wallis p) and with group (Wilcoxon p):\n")
  for (j in 1:n_comp)
    cat(sprintf("  Comp %d: run_date p = %s | group p = %s\n", j,
                signif(kruskal.test(sc[, j] ~ factor(md$run_date))$p.value, 3),
                signif(wilcox.test(sc[, j] ~ y)$p.value, 3)))

  vip <- data.frame(metabolite = colnames(X), VIP = vip_scores(fit),
                    coef = as.numeric(coef(fit, ncomp = n_comp)))
  vip <- vip[order(-vip$VIP), ]
  cat("\nTop 15 VIP (descriptive only):\n"); print(head(vip, 15), row.names = FALSE)
  cat("Metabolites with VIP > 1:", sum(vip$VIP > 1), "of", nrow(vip), "\n")
  write.csv(vip, file.path(project_dir, sprintf("results/tables/step6_plsda_vip_%s.csv", tissue)), row.names = FALSE)

  ev <- explvar(fit)
  png(file.path(project_dir, sprintf("results/figures/step6_plsda_scores_%s.png", tissue)),
      width = 6.5, height = 6, units = "in", res = 150, type = "cairo")
  plot(sc[, 1], sc[, 2], pch = 19, col = ifelse(y == 1, "#B2182B", "#2166AC"),
       xlab = sprintf("Component 1 (%.1f%% of X variance)", ev[1]),
       ylab = sprintf("Component 2 (%.1f%% of X variance)", ev[2]),
       main = sprintf("PLS-DA scores, %s (CV Q2 = %.2f)", tissue, obs["Q2"]))
  legend("topright", legend = c(control_lab, case_lab), col = c("#2166AC", "#B2182B"), pch = 19, bty = "n")
  dev.off()

  png(file.path(project_dir, sprintf("results/figures/step6_plsda_permutation_%s.png", tissue)),
      width = 6.5, height = 5, units = "in", res = 150, type = "cairo")
  hist(perm, breaks = 40, col = "grey80", border = "white", xlab = "Q2 under permuted labels",
       main = sprintf("Permutation test, %s (p = %s)", tissue, signif(p_perm, 3)))
  abline(v = obs["Q2"], col = "#B2182B", lwd = 2)
  dev.off()

  top <- head(vip, 15)
  png(file.path(project_dir, sprintf("results/figures/step6_plsda_vip_%s.png", tissue)),
      width = 7, height = 6, units = "in", res = 150, type = "cairo")
  par(mar = c(4, 12, 3, 1))
  barplot(rev(top$VIP), names.arg = rev(top$metabolite), horiz = TRUE, las = 1, cex.names = 0.7,
          col = ifelse(rev(top$coef) > 0, "#B2182B", "#2166AC"), xlab = "VIP score",
          main = sprintf("Top 15 VIP, %s (red = higher in %s)", tissue, case_lab))
  abline(v = 1, lty = 2, col = "grey40")
  dev.off()
}
sink()
writeLines(capture.output(sessionInfo()), file.path(project_dir, "results/tables/sessionInfo_step6.txt"))
