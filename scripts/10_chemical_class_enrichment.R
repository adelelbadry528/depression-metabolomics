# ==============================================================================
# 10_chemical_class_enrichment.R
# Chemical-class enrichment as a complement to KEGG pathway analysis (step 7),
# which has low power here (pathways of 3-12 measured metabolites).
# Idea as in ChemRICH (Barupal & Fiehn 2017): test whether the p-values of the
# metabolites in a chemical class are smaller than expected (Kolmogorov-Smirnov
# test against the uniform distribution), class by class, no background set needed.
# Classes: KEGG BRITE "Compounds with biological roles" (br08001), level B
# (e.g. "Organic acids / Carboxylic acids"); downloaded once and cached.
# Input: limma primary-model results from step 4 (results/tables/step4_de_*.csv).
# Output: results/tables/step10_*, results/figures/step10_*
# ==============================================================================
set.seed(42)
project_dir <- here::here()
out_txt <- file.path(project_dir, "results/tables/step10_output.txt")
if (file.exists(out_txt)) stop("Step 10 outputs already exist; not overwriting.")
MIN_SIZE <- 3; FDR_CUT <- 0.05

f_brite <- file.path(project_dir, "data/processed/kegg_brite_br08001.txt")
if (!file.exists(f_brite)) {
  writeLines(readLines("https://rest.kegg.jp/get/br:br08001"), f_brite)
  cat("KEGG BRITE br08001 downloaded on", format(Sys.Date()), "\n")
}
sink(out_txt, split = TRUE)

# ---- Parse BRITE hierarchy: compound -> "A / B" class -------------------------
br <- readLines(f_brite)
A <- B <- NA_character_; rows <- list()
for (ln in br) {
  lev <- substr(ln, 1, 1)
  if (lev == "A") { A <- trimws(sub("^A", "", ln)); B <- NA }
  else if (lev == "B") B <- trimws(sub("\\s*\\[Fig\\]$", "", sub("^B", "", ln)))
  else if (lev == "D" && grepl("^D\\s+C[0-9]{5}", ln))
    rows[[length(rows) + 1]] <- c(kegg_id = sub("^D\\s+(C[0-9]{5}).*", "\\1", ln),
                                  class = paste(A, if (is.na(B)) "" else B, sep = " / "))
}
cls <- unique(as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE))
cat("BRITE br08001:", length(unique(cls$kegg_id)), "compounds in", length(unique(cls$class)), "classes\n")

all_res <- list()
for (t in c("plasma", "csf")) {
  cat("\n", strrep("=", 70), "\n", toupper(t), "\n", strrep("=", 70), "\n", sep = "")
  de <- read.csv(file.path(project_dir, sprintf("results/tables/step4_de_%s.csv", t)), stringsAsFactors = FALSE)
  de$kegg_id <- trimws(de$kegg_id)
  m <- merge(de[!is.na(de$kegg_id) & grepl("^C[0-9]{5}$", de$kegg_id), c("metabolite", "kegg_id", "logFC", "P.Value")],
             cls, by = "kegg_id")
  cat("Metabolites with a KEGG ID:", sum(grepl("^C[0-9]{5}$", de$kegg_id)), "| assigned to a BRITE class:",
      length(unique(m$metabolite)), "\n")
  res <- do.call(rbind, lapply(split(m, m$class), function(s) {
    s <- s[!duplicated(s$metabolite), ]
    if (nrow(s) < MIN_SIZE) return(NULL)
    data.frame(tissue = t, class = s$class[1], size = nrow(s),
               n_up = sum(s$logFC > 0), n_down = sum(s$logFC < 0),
               median_logFC = round(median(s$logFC), 3),
               n_nominal_p05 = sum(s$P.Value < 0.05),
               p = suppressWarnings(ks.test(s$P.Value, "punif", alternative = "greater")$p.value),
               metabolites = paste(s$metabolite[order(s$P.Value)], collapse = "; "),
               stringsAsFactors = FALSE)
  }))
  res$FDR <- p.adjust(res$p, "BH")
  res <- res[order(res$p), ]
  res$p <- signif(res$p, 3); res$FDR <- signif(res$FDR, 3)
  cat("Classes tested (>=", MIN_SIZE, "metabolites):", nrow(res), "| FDR < 0.05:", sum(res$FDR < FDR_CUT), "\n\n")
  print(head(res[, c("class", "size", "n_up", "n_down", "median_logFC", "n_nominal_p05", "p", "FDR")], 12), row.names = FALSE)
  all_res[[t]] <- res
}
out <- do.call(rbind, all_res)
write.csv(out, file.path(project_dir, "results/tables/step10_chemical_class_enrichment.csv"), row.names = FALSE)

png(file.path(project_dir, "results/figures/step10_chemical_classes.png"),
    width = 11, height = 6, units = "in", res = 150, type = "cairo")
par(mfrow = c(1, 2), mar = c(4, 19, 3, 1))
for (t in names(all_res)) {
  r <- head(all_res[[t]], 10); r <- r[nrow(r):1, ]
  barplot(-log10(r$p), names.arg = sprintf("%s (n=%d)", sub("^[^/]+/ ", "", r$class), r$size), horiz = TRUE,
          las = 1, cex.names = 0.75, col = ifelse(r$median_logFC > 0, "#B2182B", "#2166AC"),
          xlab = "-log10 KS p-value", main = sprintf("%s: chemical classes", t))
  abline(v = -log10(0.05), lty = 2, col = "grey40")
}
dev.off()
sink()
writeLines(capture.output(sessionInfo()), file.path(project_dir, "results/tables/sessionInfo_step10.txt"))
