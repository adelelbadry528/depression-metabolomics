# ==============================================================================
# 01_inspect_data.R
# Step 1: Descriptive inspection of ST000062 (plasma) and ST000063 (CSF).
# No filtering, no normalization, no statistics. We only describe what is there.
# Language: base R only (no extra packages), so the parsing is fully transparent.
# ==============================================================================
set.seed(42)  # fixed seed (not needed for inspection, kept for consistency)

project_dir <- here::here()  # project root (folder with the .Rproj / .here file)
raw_dir     <- file.path(project_dir, "data/raw")
out_dir     <- file.path(project_dir, "results/tables")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

files <- c(plasma = "ST000062_plasma_mwtab.txt",
           csf    = "ST000063_csf_mwtab.txt")

# Save everything printed to the console into a text file as well
sink(file.path(out_dir, "step1_inspection_output.txt"), split = TRUE)

# --- Helper functions ---------------------------------------------------------

# Lines between "<name>_START" (or ":START") and "<name>_END" (or ":END")
get_block <- function(lines, name) {
  s <- grep(paste0("^", name, "(_|:)START"), lines)
  e <- grep(paste0("^", name, "(_|:)END"),   lines)
  if (length(s) == 0 || length(e) == 0) return(NULL)
  lines[(s[1] + 1):(e[1] - 1)]
}

# Parse the data block: a "Samples" row, a "Factors" row, then one row per metabolite
parse_data_block <- function(block) {
  block <- block[nzchar(block)]
  block <- block[!grepl("UNITS", block)]            # drop the units line if inside
  rows  <- strsplit(block, "\t", fixed = TRUE)
  first <- vapply(rows, function(r) r[1], character(1))
  samples <- rows[[which(first == "Samples")[1]]][-1]
  factors <- rows[[which(first == "Factors")[1]]][-1]
  met_rows <- rows[!(first %in% c("Samples", "Factors"))]
  raw <- vapply(met_rows, function(r) {
    v <- r[-1]; length(v) <- length(samples); v    # pad short rows with NA
  }, character(length(samples)))
  raw <- t(raw)
  rownames(raw) <- vapply(met_rows, function(r) r[1], character(1))
  colnames(raw) <- samples
  list(raw = raw, factors = factors)
}

# Parse the SUBJECT_SAMPLE_FACTORS lines (subject ID, sample ID, factor string)
parse_ssf <- function(lines) {
  x <- grep("^SUBJECT_SAMPLE_FACTORS", lines, value = TRUE)
  p <- strsplit(x, "\t", fixed = TRUE)
  data.frame(subject = vapply(p, function(r) r[2], character(1)),
             sample  = vapply(p, function(r) r[3], character(1)),
             factors = vapply(p, function(r) r[4], character(1)),
             stringsAsFactors = FALSE)
}

# --- Inspect each file --------------------------------------------------------
res <- list()
for (tissue in names(files)) {
  cat("\n", strrep("=", 78), "\n", toupper(tissue), " : ", files[[tissue]],
      "\n", strrep("=", 78), "\n", sep = "")
  lines <- readLines(file.path(raw_dir, files[[tissue]]), warn = FALSE)
  cat("Total lines:", length(lines), "\n")

  # 1) Which sections does the file contain?
  starts <- grep("(_|:)START[[:space:]]*$", lines)
  cat("\nSections found (START markers):\n")
  print(sub("(_|:)START[[:space:]]*$", "", lines[starts]))

  # 2) Header / metadata fields (study, subject, collection, analysis, MS, ...)
  cat("\nMetadata lines (truncated to 250 characters):\n")
  meta <- grep("^(PR|ST|SU|CO|TR|SP|CH|AN|MS):", lines, value = TRUE)
  cat(substr(meta, 1, 250), sep = "\n")

  # 3) Sample/subject factors
  ssf <- parse_ssf(lines)
  cat("\nSUBJECT_SAMPLE_FACTORS rows:", nrow(ssf), "\n")
  cat("Unique subject IDs:", length(unique(ssf$subject)),
      "| Unique sample IDs:", length(unique(ssf$sample)), "\n")
  cat("\nFirst 6 rows of sample factors:\n")
  print(head(ssf, 6), row.names = FALSE)
  cat("\nCounts per factor string (all groups):\n")
  print(sort(table(ssf$factors), decreasing = TRUE))

  # 4) Data matrix
  blk <- get_block(lines, "MS_METABOLITE_DATA")
  if (is.null(blk)) blk <- get_block(lines, "NMR_METABOLITE_DATA")
  if (is.null(blk)) {
    cat("\nNo MS/NMR metabolite data block found. Check the section list above.\n")
    next
  }
  d   <- parse_data_block(blk)
  num <- suppressWarnings(matrix(as.numeric(d$raw), nrow = nrow(d$raw),
                                 dimnames = dimnames(d$raw)))
  cat("\nData matrix (rows = metabolites, columns = samples):",
      nrow(num), "x", ncol(num), "\n")
  cat("Factor row, counts per value in data block:\n")
  print(table(d$factors))
  cat("\nMissing values (NA/blank) in matrix:", sum(is.na(num)),
      "of", length(num), sprintf("(%.2f%%)", 100 * mean(is.na(num))), "\n")
  cat("Zeros:", sum(num == 0, na.rm = TRUE), "\n")
  cat("Non-numeric entries that are not blank/NA:",
      sum(is.na(num) & !(is.na(d$raw) | d$raw %in% c("", "NA"))), "\n")
  cat("Value range (min / median / max):",
      signif(range(num, na.rm = TRUE)[1], 4), "/",
      signif(median(num, na.rm = TRUE), 4), "/",
      signif(range(num, na.rm = TRUE)[2], 4), "\n")
  cat("\nFirst 15 and last 5 metabolite names:\n")
  print(head(rownames(num), 15)); print(tail(rownames(num), 5))

  # 5) Do sample IDs in the data block match the factor table?
  cat("\nSamples in data matrix:", ncol(num),
      "| in factor table:", nrow(ssf),
      "| in both:", length(intersect(colnames(num), ssf$sample)), "\n")

  # 6) Metabolite annotation table (identifiers)
  mblk <- get_block(lines, "METABOLITES")
  if (!is.null(mblk)) {
    cat("\nMETABOLITES annotation table: ", length(mblk) - 1, "rows. Header + 3 rows:\n")
    cat(substr(head(mblk, 4), 1, 250), sep = "\n")
  }
  res[[tissue]] <- list(num = num, ssf = ssf)
}

# --- Cross-tissue check: same people in plasma and CSF? -----------------------
if (all(c("plasma", "csf") %in% names(res))) {
  cat("\n", strrep("=", 78), "\nPLASMA vs CSF overlap\n", strrep("=", 78), "\n", sep = "")
  ps <- res$plasma$ssf; cs <- res$csf$ssf
  cat("Shared subject IDs:", length(intersect(ps$subject, cs$subject)), "\n")
  cat("Shared sample IDs :", length(intersect(ps$sample,  cs$sample)),  "\n")
  cat("Shared metabolite names:",
      length(intersect(rownames(res$plasma$num), rownames(res$csf$num))), "\n")
}

sink()
writeLines(capture.output(sessionInfo()),
           file.path(out_dir, "sessionInfo_step1.txt"))  # package/version record
