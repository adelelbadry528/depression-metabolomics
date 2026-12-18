# ==============================================================================
# 03b_near_duplicates.R
# Step 3b: find metabolite rows that look like the same compound measured twice
# (same name stem, e.g. "isothreonic acid" and "isothreonic acid 1", and r >= 0.95).
# PROPOSAL ONLY: nothing is removed here. Rule declared before seeing the output:
# keep the row with a KEGG ID; if tied, keep the row with the higher median.
# ==============================================================================
set.seed(42)
project_dir <- here::here()  # project root (folder with the .Rproj / .here file)
sink(file.path(project_dir, "results/tables/step3b_output.txt"), split = TRUE)

# Strip trailing " NIST", " minor<n>" and " <n>" suffixes (repeatedly) and normalise commas
stem_of <- function(x) {
  x <- gsub(",", "_", x, fixed = TRUE)
  trimws(gsub("( NIST| minor[0-9]*| [0-9]+)+$", "", x))
}
no_id <- function(v) is.na(v) | trimws(v) %in% c("", "0", "-")

for (t in c("plasma", "csf")) {
  cat("\n", strrep("=", 78), "\n", toupper(t), "\n", strrep("=", 78), "\n", sep = "")
  X <- as.matrix(read.csv(file.path(project_dir, sprintf("data/processed/%s_log2_PQN.csv", t)),
                          row.names = 1, check.names = FALSE))          # samples x metabolites
  annot <- read.csv(file.path(project_dir, sprintf("data/processed/%s_annotation.csv", t)),
                    colClasses = "character", check.names = FALSE)
  R  <- cor(X); ut <- which(upper.tri(R), arr.ind = TRUE)
  pairs <- data.frame(a = colnames(R)[ut[, 1]], b = colnames(R)[ut[, 2]], r = R[ut],
                      stringsAsFactors = FALSE)
  pairs$same_stem <- stem_of(pairs$a) == stem_of(pairs$b)

  cat("Metabolite pairs with r >= 0.95:", sum(pairs$r >= 0.95),
      "| r >= 0.99:", sum(pairs$r >= 0.99), "\n")

  cat("\nPairs with the SAME NAME STEM (any r):\n")
  same <- pairs[pairs$same_stem, ]; same <- same[order(-same$r), ]
  if (nrow(same) == 0) cat("  none\n") else print(same[, c("a", "b", "r")], row.names = FALSE, digits = 4)

  cat("\nTop 15 pairs by r regardless of name (to see what else is highly correlated):\n")
  top <- pairs[order(-pairs$r), ][1:15, ]
  print(top[, c("a", "b", "r", "same_stem")], row.names = FALSE, digits = 4)

  # Proposal for same-stem pairs with r >= 0.95
  cand <- same[same$r >= 0.95, ]
  if (nrow(cand) > 0) {
    med <- apply(X, 2, median)
    kegg_ok <- function(n) !no_id(annot$kegg_id[match(n, annot$metabolite_name)])
    keep <- character(nrow(cand)); drop <- character(nrow(cand))
    for (i in seq_len(nrow(cand))) {
      a <- cand$a[i]; b <- cand$b[i]
      k <- if (kegg_ok(a) != kegg_ok(b)) { if (kegg_ok(a)) a else b } else { if (med[a] >= med[b]) a else b }
      keep[i] <- k; drop[i] <- setdiff(c(a, b), k)
    }
    cat("\nPROPOSED (not applied): keep / drop\n")
    print(data.frame(pair = paste(cand$a, "|", cand$b), r = round(cand$r, 4),
                     keep = keep, drop = drop), row.names = FALSE)
  }
}
sink()
writeLines(capture.output(sessionInfo()), file.path(project_dir, "results/tables/sessionInfo_step3b.txt"))
