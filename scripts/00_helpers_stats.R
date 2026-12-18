# 00_helpers_stats.R
# Shared statistics helpers for the follow-up analyses (scripts 08-10).
# Same rules and code as scripts 04 (limma) and 06 (PLS-DA), so results are comparable.
# Requires 00_helpers_mwtab.R to be sourced first.

NEARDUP_R <- 0.999; FDR_CUT <- 0.05
mw_files <- c(plasma = "ST000062_plasma_mwtab.txt", csf = "ST000063_csf_mwtab.txt")
no_id <- function(v) is.na(v) | trimws(v) %in% c("", "0", "-")

# Drop one row of every pair with r >= r_min (log2 + PQN values); keep the row
# with a KEGG ID, otherwise the one with the higher median (as in script 04)
drop_near_duplicates <- function(num, annot, r_min = NEARDUP_R) {
  X <- t(log2(pqn(num)$norm)); R <- cor(X); ut <- which(upper.tri(R), arr.ind = TRUE)
  p <- data.frame(a = colnames(R)[ut[, 1]], b = colnames(R)[ut[, 2]], r = R[ut], stringsAsFactors = FALSE)
  p <- p[p$r >= r_min, ]; p <- p[order(-p$r), ]
  med <- apply(num, 1, median)
  kegg_ok <- function(n) !no_id(annot$kegg_id[match(n, annot$metabolite_name)])
  dropped <- character(0)
  for (i in seq_len(nrow(p))) {
    a <- p$a[i]; b <- p$b[i]
    if (a %in% dropped || b %in% dropped) next
    k <- if (kegg_ok(a) != kegg_ok(b)) { if (kegg_ok(a)) a else b } else if (med[a] >= med[b]) a else b
    dropped <- c(dropped, setdiff(c(a, b), k))
  }
  num[!(rownames(num) %in% dropped), , drop = FALSE]
}

# Raw intensities (metabolites x samples) after the step-4 clean-up, plus metadata and annotation
load_clean <- function(project_dir, t) {
  meta <- read.csv(file.path(project_dir, sprintf("data/processed/%s_metadata.csv", t)), stringsAsFactors = FALSE)
  meta$group <- factor(meta$group, levels = c("G1_Score0", "G2_Score50"))
  raw <- read_mwtab(file.path(project_dir, "data/raw", mw_files[[t]]))
  dd  <- dedup_metabolites(raw$num, raw$annot)
  num <- dd$num[, meta$sample]; stopifnot(identical(colnames(num), meta$sample))
  list(num = drop_near_duplicates(num, dd$annot), meta = meta, annot = dd$annot)
}

# log2 + PQN, samples x metabolites
log2_pqn <- function(num) t(log2(pqn(num)$norm))

# limma, primary model ~ group + run_date, robust eBayes, BH
fit_de <- function(X, meta, keep = rep(TRUE, nrow(X))) {
  X <- X[keep, , drop = FALSE]; m <- meta[keep, , drop = FALSE]; m$group <- droplevels(m$group)
  des <- if (length(unique(m$run_date)) > 1) model.matrix(~ group + factor(run_date), data = m) else
    model.matrix(~ group, data = m)
  fit <- limma::eBayes(limma::lmFit(t(X), des), robust = TRUE)
  tt  <- limma::topTable(fit, coef = "groupG2_Score50", number = Inf, sort.by = "none", adjust.method = "BH")
  tt$metabolite <- rownames(tt); tt
}

# PLS-DA with auto-scaling inside each fold; repeated stratified k-fold CV (as in script 06)
scale_pair <- function(Xtr, Xte) {
  mu <- colMeans(Xtr); s <- apply(Xtr, 2, sd); s[s == 0] <- 1
  list(tr = sweep(sweep(Xtr, 2, mu), 2, s, "/"), te = sweep(sweep(Xte, 2, mu), 2, s, "/"))
}
fit_predict <- function(Xtr, ytr, Xte, nc) {
  sc  <- scale_pair(Xtr, Xte)
  fit <- pls::plsr(y ~ X, ncomp = nc, method = "kernelpls", scale = FALSE, data = data.frame(y = ytr, X = I(sc$tr)))
  as.numeric(predict(fit, ncomp = nc, newdata = data.frame(X = I(sc$te))))
}
cv_pls_reps <- function(X, y, nc = 2, k = 5, reps = 10) {   # returns one row per repeat
  n <- length(y); out <- matrix(NA, reps, 2, dimnames = list(NULL, c("Q2", "BalancedAcc")))
  for (r in seq_len(reps)) {
    fold <- integer(n)
    for (cl in c(0, 1)) { i <- which(y == cl); fold[i] <- sample(rep_len(seq_len(k), length(i))) }
    pred <- numeric(n)
    for (f in seq_len(k)) { te <- fold == f; pred[te] <- fit_predict(X[!te, , drop = FALSE], y[!te], X[te, , drop = FALSE], nc) }
    cls <- as.numeric(pred > 0.5)
    out[r, ] <- c(1 - sum((y - pred)^2) / sum((y - mean(y))^2),
                  mean(c(mean(cls[y == 1] == 1), mean(cls[y == 0] == 0))))
  }
  out
}
