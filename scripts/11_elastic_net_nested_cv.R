# ==============================================================================
# 11_elastic_net_nested_cv.R
# Classification with penalised logistic regression (elastic net, glmnet) and
# nested cross-validation, as a more conservative alternative to PLS-DA (step 6).
#  - Outer loop: stratified 5-fold CV, repeated 20 times -> out-of-fold AUC.
#  - Inner loop: cv.glmnet chooses lambda (and alpha from 0.1 / 0.5 / 0.9) on the
#    training folds only, so the test fold never influences tuning.
#  - Three models per tissue:
#      run_date_only : logistic regression on run date alone (how much the batch
#                      alone predicts group)
#      metabolites   : elastic net on log2 + PQN metabolites
#      metabolites_rd: same, after removing run-date means within the training
#                      folds (test samples adjusted with training-fold means)
#  - Permutation test: labels shuffled within run date (keeps the batch
#    structure), 100 permutations x 2 repeats -> null AUC distribution.
#  - Feature stability: how often each metabolite gets a non-zero coefficient.
# Output: results/tables/step11_*, results/figures/step11_*
# ==============================================================================
set.seed(42)
suppressPackageStartupMessages({ library(glmnet); library(pROC) })
project_dir <- here::here()
source(file.path(project_dir, "scripts/00_helpers_mwtab.R"))
source(file.path(project_dir, "scripts/00_helpers_stats.R"))
out_txt <- file.path(project_dir, "results/tables/step11_output.txt")
if (file.exists(out_txt)) stop("Step 11 outputs already exist; not overwriting.")
sink(out_txt, split = TRUE)

K_OUT <- 5; REPS <- 20; N_PERM <- 100; ALPHAS <- c(0.1, 0.5, 0.9)

strat_folds <- function(y, k) {
  f <- integer(length(y))
  for (cl in unique(y)) { i <- which(y == cl); f[i] <- sample(rep_len(seq_len(k), length(i))) }
  f
}
# centre each metabolite within run date using training samples only
rd_adjust <- function(Xtr, Xte, rd_tr, rd_te) {
  for (d in unique(rd_tr)) {
    mu <- colMeans(Xtr[rd_tr == d, , drop = FALSE])
    Xtr[rd_tr == d, ] <- sweep(Xtr[rd_tr == d, , drop = FALSE], 2, mu)
    if (any(rd_te == d)) Xte[rd_te == d, ] <- sweep(Xte[rd_te == d, , drop = FALSE], 2, mu)
  }
  list(tr = Xtr, te = Xte)
}
fit_enet <- function(Xtr, ytr) {   # inner CV over alpha and lambda
  inner <- strat_folds(ytr, 5)
  fits <- lapply(ALPHAS, function(a) cv.glmnet(Xtr, ytr, family = "binomial", alpha = a,
                                               foldid = inner, type.measure = "deviance"))
  best <- which.min(sapply(fits, function(f) min(f$cvm)))
  list(fit = fits[[best]], alpha = ALPHAS[best])
}
run_cv <- function(X, y, rd, model, reps, collect = FALSE) {
  aucs <- numeric(reps); sel <- setNames(numeric(ncol(X)), colnames(X)); n_fits <- 0; alphas <- c()
  oof_all <- NULL
  for (r in seq_len(reps)) {
    fold <- strat_folds(y, K_OUT); pred <- numeric(length(y))
    for (f in seq_len(K_OUT)) {
      te <- fold == f
      if (model == "run_date_only") {
        d <- data.frame(y = y, rd = factor(rd))
        m <- glm(y ~ rd, data = d[!te, ], family = binomial)
        nd <- d[te, , drop = FALSE]; nd$rd <- factor(nd$rd, levels = levels(d$rd))
        pred[te] <- predict(m, newdata = nd, type = "response")
      } else {
        Xtr <- X[!te, , drop = FALSE]; Xte <- X[te, , drop = FALSE]
        if (model == "metabolites_rd") { a <- rd_adjust(Xtr, Xte, rd[!te], rd[te]); Xtr <- a$tr; Xte <- a$te }
        e <- fit_enet(Xtr, y[!te])
        pred[te] <- as.numeric(predict(e$fit, newx = Xte, s = "lambda.min", type = "response"))
        if (collect) {
          b <- as.matrix(coef(e$fit, s = "lambda.min"))[-1, 1]
          sel <- sel + (b != 0); n_fits <- n_fits + 1; alphas <- c(alphas, e$alpha)
        }
      }
    }
    aucs[r] <- as.numeric(auc(roc(y, pred, quiet = TRUE, direction = "<")))
    if (collect && r == 1) oof_all <- pred
  }
  list(auc = aucs, sel = if (n_fits) sel / n_fits else NULL, alphas = alphas, oof = oof_all)
}
perm_within <- function(y, d) { out <- y; for (lv in unique(d)) { i <- which(d == lv); out[i] <- y[i][sample.int(length(i))] }; out }

summary_rows <- list(); stab_rows <- list(); roc_store <- list()
for (t in c("plasma", "csf")) {
  cat("\n", strrep("=", 70), "\n", toupper(t), "\n", strrep("=", 70), "\n", sep = "")
  d <- load_clean(project_dir, t); X <- log2_pqn(d$num); meta <- d$meta
  y <- as.numeric(meta$group == "G2_Score50"); rd <- as.character(meta$run_date)
  cat("Samples:", length(y), "(", sum(y == 0), "controls /", sum(y == 1), "cases ) | metabolites:", ncol(X), "\n")
  for (model in c("run_date_only", "metabolites", "metabolites_rd")) {
    set.seed(42)
    res <- run_cv(X, y, rd, model, REPS, collect = model != "run_date_only")
    row <- data.frame(tissue = t, model = model, AUC_mean = round(mean(res$auc), 3),
                      AUC_2.5pct = round(quantile(res$auc, 0.025), 3), AUC_97.5pct = round(quantile(res$auc, 0.975), 3),
                      perm_null_median = NA, perm_p = NA)
    if (model != "run_date_only") {
      set.seed(7)
      null <- replicate(N_PERM, mean(run_cv(X, perm_within(y, rd), rd, model, 2)$auc))
      row$perm_null_median <- round(median(null), 3)
      row$perm_p <- signif((1 + sum(null >= mean(res$auc))) / (1 + N_PERM), 3)
      cat(sprintf("Chosen alpha (outer folds): %s\n", paste(names(table(res$alphas)), table(res$alphas), sep = ":", collapse = "  ")))
      st <- sort(res$sel, decreasing = TRUE)
      stab_rows[[paste(t, model)]] <- data.frame(tissue = t, model = model, metabolite = names(st),
                                                 selection_frequency = round(st, 3))
      roc_store[[paste(t, model)]] <- list(y = y, pred = res$oof)
    }
    cat(sprintf("%-15s AUC %.3f (95%% range %.3f-%.3f)%s\n", model, row$AUC_mean, row$AUC_2.5pct, row$AUC_97.5pct,
                if (is.na(row$perm_p)) "" else sprintf(" | permutation null median %.3f, p = %s", row$perm_null_median, row$perm_p)))
    summary_rows[[length(summary_rows) + 1]] <- row
  }
  s <- stab_rows[[paste(t, "metabolites_rd")]]
  cat("\nMost often selected metabolites (run-date-adjusted model, fraction of", K_OUT * REPS, "outer fits):\n")
  print(head(s[, c("metabolite", "selection_frequency")], 15), row.names = FALSE)
}
sm <- do.call(rbind, summary_rows); rownames(sm) <- NULL
cat("\n=== Summary ===\n"); print(sm, row.names = FALSE)
write.csv(sm, file.path(project_dir, "results/tables/step11_elastic_net_summary.csv"), row.names = FALSE)
write.csv(do.call(rbind, stab_rows), file.path(project_dir, "results/tables/step11_selection_frequency.csv"), row.names = FALSE)

png(file.path(project_dir, "results/figures/step11_elastic_net_roc.png"), width = 10, height = 5, units = "in", res = 150, type = "cairo")
par(mfrow = c(1, 2))
for (t in c("plasma", "csf")) {
  plot(NULL, xlim = c(1, 0), ylim = c(0, 1), xlab = "Specificity", ylab = "Sensitivity",
       main = sprintf("%s: elastic net, out-of-fold ROC (repeat 1)", t))
  abline(1, -1, lty = 2, col = "grey60")
  cols <- c(metabolites = "#2166AC", metabolites_rd = "#B2182B")
  for (m in names(cols)) {
    r <- roc_store[[paste(t, m)]]; rc <- roc(r$y, r$pred, quiet = TRUE, direction = "<")
    lines(rc$specificities, rc$sensitivities, col = cols[m], lwd = 2)
  }
  a <- sm[sm$tissue == t, ]
  legend("bottomright", bty = "n", col = cols, lwd = 2,
         legend = sprintf("%s (mean AUC %.2f)", c("metabolites", "run-date adjusted"), a$AUC_mean[match(names(cols), a$model)]))
}
dev.off()
sink()
writeLines(capture.output(sessionInfo()), file.path(project_dir, "results/tables/sessionInfo_step11.txt"))
