# ==============================================================================
# 06b_plsda_batch_check.R
# Is the PLS-DA signal driven by run date (batch)?
#  (1) Within each group separately: are PLS-DA scores associated with run date?
#      (removes the group effect from the test).
#  (2) Repeat CV Q2 + permutation after removing run-date effects inside each CV fold
#      (batch coefficients estimated on the training fold only, from X ~ run_date + group).
# Caveat: the smallest run dates are tiny (plasma 140321: 8 vs 1; CSF 140319: 4 vs 1),
# so their batch coefficients are noisy.
# ==============================================================================
set.seed(42)
suppressPackageStartupMessages(library(pls))
project_dir <- here::here()  # project root (folder with the .Rproj / .here file)
sink(file.path(project_dir, "results/tables/step6b_output.txt"), split = TRUE)

tissues <- c("plasma", "csf"); control_lab <- "G1_Score0"; case_lab <- "G2_Score50"
n_comp <- 2; k_folds <- 5; n_reps <- 10; n_perm <- 1000

load_tissue <- function(t) {
  X0 <- read.csv(file.path(project_dir, sprintf("data/processed/%s_log2_PQN.csv", t)),
                 check.names = FALSE, stringsAsFactors = FALSE)
  md <- read.csv(file.path(project_dir, sprintf("data/processed/%s_metadata.csv", t)), stringsAsFactors = FALSE)
  X <- as.matrix(X0[, -1, drop = FALSE]); rownames(X) <- X0[[1]]
  md <- md[match(rownames(X), md$sample), ]
  stopifnot(identical(md$sample, rownames(X)))
  de <- read.csv(file.path(project_dir, sprintf("results/tables/step4_de_%s.csv", t)), stringsAsFactors = FALSE)
  X  <- X[, intersect(colnames(X), de$metabolite), drop = FALSE]
  list(X = X, y = as.numeric(md$group == case_lab), rd = factor(md$run_date), md = md)
}

# Remove run-date effects: coefficients from X ~ run_date + group on TRAIN only,
# then subtract the run-date part from both train and test.
adjust_rd <- function(Xtr, ytr, rdtr, Xte, rdte) {
  rdtr <- factor(as.character(rdtr)); lv <- levels(rdtr)      # levels seen in TRAIN only
  if (length(lv) < 2) return(list(tr = Xtr, te = Xte))        # nothing to adjust
  dummies <- function(r) {                                    # 0/1 columns for lv[-1]; unseen level -> all 0
    r <- as.character(r)
    matrix(sapply(lv[-1], function(l) as.numeric(r == l)), nrow = length(r))
  }
  Dtr <- dummies(rdtr); Dte <- dummies(rdte)
  mm  <- cbind(1, Dtr, ytr)                                   # intercept + batch dummies + group
  B   <- solve(crossprod(mm), crossprod(mm, Xtr))             # least-squares coefficients per metabolite
  bi  <- 2:(1 + ncol(Dtr))                                    # rows of B holding the batch coefficients
  list(tr = Xtr - Dtr %*% B[bi, , drop = FALSE], te = Xte - Dte %*% B[bi, , drop = FALSE])
}
scale_pair <- function(Xtr, Xte) {
  mu <- colMeans(Xtr); s <- apply(Xtr, 2, sd); s[s == 0] <- 1
  list(tr = sweep(sweep(Xtr, 2, mu), 2, s, "/"), te = sweep(sweep(Xte, 2, mu), 2, s, "/"))
}
fit_predict <- function(Xtr, ytr, rdtr, Xte, rdte, nc, adjust) {
  if (adjust) { a <- adjust_rd(Xtr, ytr, rdtr, Xte, rdte); Xtr <- a$tr; Xte <- a$te }
  sc  <- scale_pair(Xtr, Xte)
  fit <- plsr(y ~ X, ncomp = nc, method = "kernelpls", scale = FALSE, data = data.frame(y = ytr, X = I(sc$tr)))
  as.numeric(predict(fit, ncomp = nc, newdata = data.frame(X = I(sc$te))))
}
cv_pls <- function(X, y, rd, nc, k, reps, adjust) {
  n <- length(y); q2 <- bacc <- numeric(reps)
  for (r in seq_len(reps)) {
    fold <- integer(n)
    for (cl in c(0, 1)) { i <- which(y == cl); fold[i] <- sample(rep_len(seq_len(k), length(i))) }
    pred <- numeric(n)
    for (f in seq_len(k)) {
      te <- fold == f
      pred[te] <- fit_predict(X[!te, , drop = FALSE], y[!te], rd[!te], X[te, , drop = FALSE], rd[te], nc, adjust)
    }
    q2[r]   <- 1 - sum((y - pred)^2) / sum((y - mean(y))^2)
    cls     <- as.numeric(pred > 0.5)
    bacc[r] <- mean(c(mean(cls[y == 1] == 1), mean(cls[y == 0] == 0)))
  }
  c(Q2 = mean(q2), BalancedAcc = mean(bacc))
}

for (tissue in tissues) {
  cat("\n==================== ", toupper(tissue), " ====================\n", sep = "")
  d <- load_tissue(tissue); X <- d$X; y <- d$y; rd <- d$rd
  k <- min(k_folds, min(table(y)))

  # (1) Scores vs run date, within each group
  fit <- plsr(y ~ X, ncomp = n_comp, method = "kernelpls", scale = FALSE,
              data = data.frame(y = y, X = I(scale(X))))
  sc <- fit$scores
  cat("Scores vs run date WITHIN each group (Kruskal-Wallis p):\n")
  for (g in c(0, 1)) for (j in 1:n_comp) {
    i <- y == g
    cat(sprintf("  %s | Comp %d: p = %s (n = %d, run dates = %d)\n",
                ifelse(g == 0, control_lab, case_lab), j,
                signif(kruskal.test(sc[i, j] ~ droplevels(rd[i]))$p.value, 3), sum(i), nlevels(droplevels(rd[i]))))
  }

  # (2) CV Q2 with and without run-date adjustment (same seed state per run for fairness)
  for (adj in c(FALSE, TRUE)) {
    set.seed(42)
    obs  <- cv_pls(X, y, rd, n_comp, k, n_reps, adj)
    perm <- replicate(n_perm, cv_pls(X, sample(y), rd, n_comp, k, 2, adj)["Q2"])
    p    <- (1 + sum(perm >= obs["Q2"])) / (1 + n_perm)
    cat(sprintf("\nRun-date adjustment inside CV = %s: Q2 = %.3f | balanced accuracy = %.3f | median permuted Q2 = %.3f | perm p = %s\n",
                adj, obs["Q2"], obs["BalancedAcc"], median(perm), signif(p, 3)))
  }
}
sink()
writeLines(capture.output(sessionInfo()), file.path(project_dir, "results/tables/sessionInfo_step6b.txt"))
