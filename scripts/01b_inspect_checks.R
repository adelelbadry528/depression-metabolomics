# ==============================================================================
# 01b_inspect_checks.R
# Step 1b: targeted checks raised by Step 1 (labels, missing samples, duplicate
# names, annotation coverage, plasma-CSF pairing, run-date batches).
# Descriptive only. No filtering, no statistics.
# ==============================================================================
set.seed(42)
project_dir <- here::here()  # project root (folder with the .Rproj / .here file)
source(file.path(project_dir, "scripts/00_helpers_mwtab.R"))
out_dir <- file.path(project_dir, "results/tables")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
sink(file.path(out_dir, "step1b_checks_output.txt"), split = TRUE)

files <- c(plasma = "ST000062_plasma_mwtab.txt", csf = "ST000063_csf_mwtab.txt")
D <- lapply(files, function(f) read_mwtab(file.path(project_dir, "data/raw", f)))
for (t in names(D)) D[[t]]$ssf$group <- group_from_factor(D[[t]]$ssf$factors)

for (t in names(D)) {
  x <- D[[t]]; num <- x$num; ssf <- x$ssf; annot <- x$annot
  cat("\n", strrep("=", 78), "\n", toupper(t), "\n", strrep("=", 78), "\n", sep = "")

  # CHECK 1: do group labels in the factor table match the labels in the data block?
  m <- merge(ssf[, c("sample", "factors")],
             data.frame(sample = colnames(num), data_factor = x$data_factors),
             by = "sample")
  cat("\n[1] Samples in both tables:", nrow(m),
      "| factor label identical in both:", sum(m$factors == m$data_factor), "\n")

  # CHECK 2: samples listed in the factor table but absent from the data matrix
  miss <- ssf[!(ssf$sample %in% colnames(num)), ]
  cat("\n[2] Samples in factor table without data:", nrow(miss), "\n")
  if (nrow(miss) > 0) print(miss, row.names = FALSE)
  cat("Samples with data but not in factor table:",
      length(setdiff(colnames(num), ssf$sample)), "\n")

  # CHECK 3: near-duplicate metabolite names (comma vs underscore)
  nm <- rownames(num); norm <- gsub(",", "_", nm, fixed = TRUE)
  dups <- unique(norm[duplicated(norm)])
  cat("\n[3] Metabolite names that collide after comma->underscore:", length(dups), "\n")
  for (d in dups) {
    idx <- which(norm == d)
    cat("  ", paste(nm[idx], collapse = "  |  "))
    if (length(idx) == 2) {
      a <- num[idx[1], ]; b <- num[idx[2], ]
      cat("  -> values identical:", isTRUE(all.equal(a, b)),
          "| Pearson r (log10):", round(cor(log10(a), log10(b), use = "complete.obs"), 4))
    }
    cat("\n")
  }
  cat("Names in data matrix not in annotation table:",
      length(setdiff(nm, annot$metabolite_name)),
      "| after comma->underscore:",
      length(setdiff(norm, gsub(",", "_", annot$metabolite_name, fixed = TRUE))), "\n")
  cat("Names in annotation table not in data matrix:",
      length(setdiff(annot$metabolite_name, nm)), "\n")
  cat("Annotation table rows:", nrow(annot), "| data matrix rows:", nrow(num), "\n")

  # CHECK 4: identifier coverage (needed for pathway enrichment)
  is_missing <- function(v) is.na(v) | trimws(v) %in% c("", "0", "-")
  cat("\n[4] Identifier coverage in annotation table (non-missing):\n")
  for (col in intersect(c("kegg_id", "pubchem_id", "inchi_key"), names(annot)))
    cat("  ", col, ":", sum(!is_missing(annot[[col]])), "of", nrow(annot), "\n")
  cat("  Names containing 'unknown':", sum(grepl("unknown", nm, ignore.case = TRUE)),
      "| containing 'NIST':", sum(grepl("NIST", nm)),
      "| containing 'minor':", sum(grepl("minor", nm)), "\n")

  # CHECK 6: run-date prefix of the sample ID versus group (possible batch effect)
  ssf$run_date <- sub("^([0-9]{6}).*$", "\\1", ssf$sample)
  cat("\n[6] Run-date prefix (first 6 digits of sample ID) x group:\n")
  print(table(ssf$run_date, ssf$group, useNA = "ifany"))
  D[[t]]$ssf <- ssf
}

# CHECK 5: are plasma and CSF from the same people? (index in subject ID vs group)
cat("\n", strrep("=", 78), "\n[5] PLASMA vs CSF pairing test\n", strrep("=", 78), "\n", sep = "")
idx_of <- function(s) as.integer(sub("^.*_", "", s))
p <- D$plasma$ssf; cs <- D$csf$ssf
p$idx <- idx_of(p$subject); cs$idx <- idx_of(cs$subject)
cat("Plasma index range:", range(p$idx), "| unique:", length(unique(p$idx)), "\n")
cat("CSF    index range:", range(cs$idx), "| unique:", length(unique(cs$idx)), "\n")
pm <- merge(p[, c("idx", "group")], cs[, c("idx", "group")],
            by = "idx", suffixes = c("_plasma", "_csf"))
cat("Shared index values:", nrow(pm), "\n")
cat("Group label agreement (rows = plasma, columns = CSF):\n")
print(table(plasma = pm$group_plasma, csf = pm$group_csf))
cat("Agreeing pairs:", sum(pm$group_plasma == pm$group_csf), "of", nrow(pm),
    "(about half would agree by chance if the indices were unrelated)\n")

sink()
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_step1b.txt"))
