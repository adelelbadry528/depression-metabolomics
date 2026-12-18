# Peek at every table/matrix file under data/ and results/tables/ (structure only, no analysis)
project_dir <- here::here()  # project root (folder with the .Rproj / .here file)
setwd(project_dir)

cat("=== Files ===\n")
files <- list.files(c("data", "results/tables"), recursive = TRUE, full.names = TRUE,
                    pattern = "\\.(csv|tsv|txt|rds|RData)$", ignore.case = TRUE)
print(file.info(files)[, "size", drop = FALSE])

peek <- function(d, f) {
  cat("\n--------------------------------------------------\n", f, "\n", sep = "")
  cat("dim:", nrow(d), "rows x", ncol(d), "cols\n")
  cat("first 8 col names:", paste(head(names(d), 8), collapse = " | "), "\n")
  cat("last 5 col names :", paste(tail(names(d), 5), collapse = " | "), "\n")
  cat("col classes (first 8):", paste(sapply(head(d, 1)[, seq_len(min(8, ncol(d))), drop = FALSE], class), collapse = ", "), "\n")
  cat("NA count (whole table):", sum(is.na(d)), "\n")
  # show low-cardinality columns (likely group / batch / metadata) with their counts
  for (nm in names(d)) {
    u <- unique(d[[nm]])
    if (length(u) > 1 && length(u) <= 6) { cat("\n[", nm, "]\n", sep = ""); print(table(d[[nm]], useNA = "ifany")) }
  }
  cat("\nTop-left corner:\n"); print(d[seq_len(min(4, nrow(d))), seq_len(min(6, ncol(d)))])
}

for (f in files) {
  d <- tryCatch({
    if (grepl("\\.rds$", f, ignore.case = TRUE)) readRDS(f)
    else if (grepl("\\.(csv)$", f, ignore.case = TRUE)) read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
    else if (grepl("\\.(tsv|txt)$", f, ignore.case = TRUE)) read.delim(f, check.names = FALSE, stringsAsFactors = FALSE)
    else NULL
  }, error = function(e) NULL)
  if (!is.null(d) && (is.data.frame(d) || is.matrix(d))) peek(as.data.frame(d), f)
}
