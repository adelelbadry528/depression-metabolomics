# ==============================================================================
# 01c_pairing_and_dups.R
# Step 1c: (a) is the subject index determined by the group label?
#          (b) are comma/underscore duplicates a constant scale factor apart?
#          (c) data-driven test of plasma-CSF pairing (permutation test)
#          (d) is run date balanced across groups?
# Descriptive/diagnostic only. Fixed seed for the permutation test.
# ==============================================================================
set.seed(42)
project_dir <- here::here()  # project root (folder with the .Rproj / .here file)
source(file.path(project_dir, "scripts/00_helpers_mwtab.R"))
out_dir <- file.path(project_dir, "results/tables")
sink(file.path(out_dir, "step1c_output.txt"), split = TRUE)

files <- c(plasma = "ST000062_plasma_mwtab.txt", csf = "ST000063_csf_mwtab.txt")
D <- lapply(files, function(f) read_mwtab(file.path(project_dir, "data/raw", f)))
idx_of <- function(s) as.integer(sub("^.*_", "", s))
for (t in names(D)) {
  D[[t]]$ssf$group <- group_from_factor(D[[t]]$ssf$factors)
  D[[t]]$ssf$idx   <- idx_of(D[[t]]$ssf$subject)
}

# (a) Is the numeric index of the subject ID determined by the group?
cat("\n[a] Subject index <= 50 versus group (factor table, all samples)\n")
for (t in names(D)) {
  cat("\n", toupper(t), "\n")
  print(table(index_le_50 = D[[t]]$ssf$idx <= 50, group = D[[t]]$ssf$group))
}

# (b) Duplicate pairs: constant ratio on the log10 scale?
cat("\n[b] Duplicate metabolite pairs: log10(first) - log10(second) across samples\n")
for (t in names(D)) {
  num <- D[[t]]$num; nm <- rownames(num); norm <- gsub(",", "_", nm, fixed = TRUE)
  cat("\n", toupper(t), "\n")
  for (d in unique(norm[duplicated(norm)])) {
    i <- which(norm == d)
    r <- log10(num[i[1], ]) - log10(num[i[2], ])
    cat(sprintf("  %-34s mean diff = %7.4f | SD of diff = %.4f\n",
                paste0(nm[i[1]], " vs ", nm[i[2]]), mean(r), sd(r)))
  }
}

# (c) Pairing test: if Plasma_n and CSF_n are the same person, metabolites should
# covary between the two fluids beyond what chance matching gives.
# Steps: log10, keep one row per (comma->underscore) name, centre each metabolite
# within group (so group effects cannot create correlation), compute the median
# Pearson r over shared metabolites, compare to 1000 within-group permutations.
cat("\n[c] Pairing permutation test\n")
prep <- function(num) {
  nm <- gsub(",", "_", rownames(num), fixed = TRUE)
  num <- num[!duplicated(nm), , drop = FALSE]
  rownames(num) <- nm[!duplicated(nm)]
  log10(num)
}
lp <- prep(D$plasma$num); lc <- prep(D$csf$num)
shared <- intersect(rownames(lp), rownames(lc))
p  <- D$plasma$ssf[D$plasma$ssf$sample %in% colnames(lp), ]
cs <- D$csf$ssf[D$csf$ssf$sample %in% colnames(lc), ]
pairs <- merge(p, cs, by = "idx", suffixes = c("_p", "_c"))
pairs <- pairs[pairs$group_p == pairs$group_c, ]
cat("Shared metabolites:", length(shared), "| matched index pairs:", nrow(pairs), "\n")

center_within <- function(M, g) {
  for (lv in unique(g)) { i <- g == lv; M[, i] <- M[, i] - rowMeans(M[, i, drop = FALSE]) }
  M
}
Xp <- center_within(lp[shared, pairs$sample_p], pairs$group_p)
Xc <- center_within(lc[shared, pairs$sample_c], pairs$group_p)
stat <- function(Xp, Xc)
  median(vapply(seq_len(nrow(Xp)), function(i) cor(Xp[i, ], Xc[i, ]), numeric(1)))
perm_within <- function(g) {
  k <- seq_along(g)
  for (lv in unique(g)) { i <- which(g == lv); k[i] <- sample(i) }
  k
}
obs  <- stat(Xp, Xc)
B    <- 1000
null <- replicate(B, stat(Xp, Xc[, perm_within(pairs$group_p)]))
cat(sprintf("Observed median r: %.4f\n", obs))
cat(sprintf("Null (permuted) median r: mean = %.4f | 95th percentile = %.4f | max = %.4f\n",
            mean(null), quantile(null, 0.95), max(null)))
cat(sprintf("Empirical p-value: %.4f (B = %d)\n", (1 + sum(null >= obs)) / (B + 1), B))

# (d) Run date (first 6 digits of the sample ID) versus group, samples WITH data only
cat("\n[d] Run date x group (samples with data) and Fisher exact test\n")
for (t in names(D)) {
  s <- D[[t]]$ssf[D[[t]]$ssf$sample %in% colnames(D[[t]]$num), ]
  s$run_date <- sub("^([0-9]{6}).*$", "\\1", s$sample)
  tb <- table(s$run_date, s$group)
  cat("\n", toupper(t), "\n"); print(tb)
  cat("Fisher exact p-value:", signif(fisher.test(tb)$p.value, 3), "\n")
}

sink()
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_step1c.txt"))
