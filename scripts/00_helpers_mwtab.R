# ==============================================================================
# 00_helpers_mwtab.R
# Reusable functions to read Metabolomics Workbench mwTab text files (base R only).
# ==============================================================================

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
  block <- block[!grepl("UNITS", block)]
  rows  <- strsplit(block, "\t", fixed = TRUE)
  first <- vapply(rows, function(r) r[1], character(1))
  samples <- rows[[which(first == "Samples")[1]]][-1]
  factors <- rows[[which(first == "Factors")[1]]][-1]
  met_rows <- rows[!(first %in% c("Samples", "Factors"))]
  raw <- vapply(met_rows, function(r) {
    v <- r[-1]; length(v) <- length(samples); v
  }, character(length(samples)))
  raw <- t(raw)
  rownames(raw) <- vapply(met_rows, function(r) r[1], character(1))
  colnames(raw) <- samples
  list(raw = raw, factors = factors)
}

# Parse SUBJECT_SAMPLE_FACTORS lines: subject ID, sample ID, factor string
parse_ssf <- function(lines) {
  x <- grep("^SUBJECT_SAMPLE_FACTORS", lines, value = TRUE)
  p <- strsplit(x, "\t", fixed = TRUE)
  data.frame(subject = vapply(p, function(r) r[2], character(1)),
             sample  = vapply(p, function(r) r[3], character(1)),
             factors = trimws(vapply(p, function(r) r[4], character(1))),
             stringsAsFactors = FALSE)
}

# Read one mwTab file into a list of tidy pieces
read_mwtab <- function(path) {
  lines <- readLines(path, warn = FALSE)
  ssf   <- parse_ssf(lines)
  d     <- parse_data_block(get_block(lines, "MS_METABOLITE_DATA"))
  num   <- suppressWarnings(matrix(as.numeric(d$raw), nrow = nrow(d$raw),
                                   dimnames = dimnames(d$raw)))
  annot <- read.delim(text = get_block(lines, "METABOLITES"), sep = "\t",
                      quote = "", colClasses = "character", fill = TRUE,
                      check.names = FALSE, na.strings = character(0))
  list(ssf = ssf, num = num, data_factors = trimws(d$factors), annot = annot)
}

# Map the factor string to a short group label (ASSUMPTION: meaning not yet confirmed)
group_from_factor <- function(f) {
  ifelse(grepl("Group 1", f), "G1_Score0",
         ifelse(grepl("Group 2", f), "G2_Score50", NA_character_))
}

# ---- Added in Step 3: preprocessing helpers (same code as in 02_preprocess.R) ----
# Keep, for each comma/underscore collision, the row whose name has the comma
# (matches the annotation table); rename every row to its annotation name.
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

# Probabilistic quotient normalization
pqn <- function(x) {
  ref <- apply(x, 1, median)
  f   <- apply(x, 2, function(s) median(s / ref))
  list(norm = sweep(x, 2, f, "/"), factors = f)
}

# Scaling of a samples x metabolites matrix: "auto" (unit variance) or "pareto"
scale_mat <- function(X, method) {
  Xc <- sweep(X, 2, colMeans(X)); s <- apply(X, 2, sd)
  if (method == "auto") sweep(Xc, 2, s, "/") else sweep(Xc, 2, sqrt(s), "/")
}
