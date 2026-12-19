# ==============================================================================
# 13_chemrich_structure.R
# Structure-based chemical set enrichment, following the idea of ChemRICH
# (Barupal & Fiehn, Sci Rep 2017): metabolites are grouped by chemical structure
# similarity instead of database pathways, and each group is tested with a
# Kolmogorov-Smirnov test on the limma p-values (no background set needed).
#   1. Structures: PubChem SDF records for the PubChem CIDs in the deposited
#      annotation (downloaded once, cached in data/processed/).
#   2. Similarity: atom-pair fingerprints (ChemmineR), Tanimoto coefficient.
#   3. Groups: average-linkage clustering of 1 - Tanimoto, cut at 0.6
#      (members are on average >= 0.4 similar); groups of >= 3 metabolites tested.
#   4. Per tissue: KS test of the primary-model p-values (step 4) per group, BH.
# Output: results/tables/step13_*, results/figures/step13_*
# ==============================================================================
set.seed(42)
suppressPackageStartupMessages(library(ChemmineR))
project_dir <- here::here()
out_txt <- file.path(project_dir, "results/tables/step13_output.txt")
if (file.exists(out_txt)) stop("Step 13 outputs already exist; not overwriting.")
CUT_H <- 0.6; MIN_SIZE <- 3

# ---- 1. PubChem structures (cached) -------------------------------------------------
ann <- unique(rbind(read.csv(file.path(project_dir, "data/processed/plasma_annotation.csv"), stringsAsFactors = FALSE),
                    read.csv(file.path(project_dir, "data/processed/csf_annotation.csv"), stringsAsFactors = FALSE)))
ann$pubchem_id <- suppressWarnings(as.integer(ann$pubchem_id))
cid_map <- unique(ann[!is.na(ann$pubchem_id) & ann$pubchem_id > 0, c("metabolite_name", "pubchem_id")])
f_sdf <- file.path(project_dir, "data/processed/pubchem_structures.sdf")
if (!file.exists(f_sdf)) {
  cids <- unique(cid_map$pubchem_id); out <- character(0)
  for (b in split(cids, ceiling(seq_along(cids) / 50))) {
    url <- paste0("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/", paste(b, collapse = ","), "/SDF")
    out <- c(out, readLines(url, warn = FALSE)); Sys.sleep(0.5)
  }
  writeLines(out, f_sdf)
  cat("PubChem structures downloaded on", format(Sys.Date()), "\n")
}
sink(out_txt, split = TRUE)
sdf <- read.SDFset(f_sdf)
sdf <- sdf[validSDF(sdf)]
cid_of <- as.integer(sapply(SDFset2list(sdf), function(x) x$datablock[["PUBCHEM_COMPOUND_CID"]]))
cid(sdf) <- as.character(cid_of)
cat("Metabolites with a PubChem CID:", nrow(cid_map), "| structures read:", length(sdf), "\n")

# ---- 2-3. Similarity and structure groups --------------------------------------------
fp <- desc2fp(sdf2ap(sdf))
sim <- sapply(seq_along(fp), function(i) fpSim(fp[i], fp, sorted = FALSE, method = "Tanimoto"))
dimnames(sim) <- list(cid(sdf), cid(sdf))
hc <- hclust(as.dist(1 - sim), method = "average")
grp <- cutree(hc, h = CUT_H)
cid_map$group <- grp[as.character(cid_map$pubchem_id)]
cat("Structure groups:", length(unique(grp)), "| with >= ", MIN_SIZE, " metabolites: ",
    sum(table(cid_map$group[!duplicated(cid_map$metabolite_name)]) >= MIN_SIZE), "\n", sep = "")

# ---- 4. Enrichment per tissue ----------------------------------------------------------
all_res <- list()
for (t in c("plasma", "csf")) {
  cat("\n", strrep("=", 70), "\n", toupper(t), "\n", strrep("=", 70), "\n", sep = "")
  de <- read.csv(file.path(project_dir, sprintf("results/tables/step4_de_%s.csv", t)), stringsAsFactors = FALSE)
  m <- merge(de[, c("metabolite", "logFC", "P.Value")], cid_map, by.x = "metabolite", by.y = "metabolite_name")
  m <- m[!is.na(m$group) & !duplicated(m$metabolite), ]
  cat("Metabolites tested in step 4:", nrow(de), "| with a structure group:", nrow(m), "\n")
  res <- do.call(rbind, lapply(split(m, m$group), function(s) {
    if (nrow(s) < MIN_SIZE) return(NULL)
    s <- s[order(s$P.Value), ]
    data.frame(tissue = t, group = s$group[1], size = nrow(s), n_up = sum(s$logFC > 0), n_down = sum(s$logFC < 0),
               median_logFC = round(median(s$logFC), 3), n_nominal_p05 = sum(s$P.Value < 0.05),
               p = suppressWarnings(ks.test(s$P.Value, "punif", alternative = "greater")$p.value),
               metabolites = paste(s$metabolite, collapse = "; "), stringsAsFactors = FALSE)
  }))
  res$FDR <- p.adjust(res$p, "BH"); res <- res[order(res$p), ]
  res$p <- signif(res$p, 3); res$FDR <- signif(res$FDR, 3)
  cat("Groups tested:", nrow(res), "| FDR < 0.05:", sum(res$FDR < 0.05), "\n\n")
  show <- head(res, 10); show$metabolites <- substr(show$metabolites, 1, 70)
  print(show[, c("size", "n_up", "n_down", "median_logFC", "p", "FDR", "metabolites")], row.names = FALSE)
  all_res[[t]] <- res
}
out <- do.call(rbind, all_res)
write.csv(out, file.path(project_dir, "results/tables/step13_chemrich_structure_groups.csv"), row.names = FALSE)
write.csv(cid_map[order(cid_map$group), ], file.path(project_dir, "results/tables/step13_structure_group_members.csv"), row.names = FALSE)

png(file.path(project_dir, "results/figures/step13_chemrich_structure.png"), width = 11, height = 5, units = "in", res = 150, type = "cairo")
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
for (t in names(all_res)) {
  r <- all_res[[t]]
  plot(r$median_logFC, -log10(r$p), pch = 21, cex = sqrt(r$size), bg = ifelse(r$FDR < 0.05, "#B2182B", "grey75"),
       xlab = "Median log2 fold change in the group", ylab = "-log10 KS p-value",
       main = sprintf("%s: structure groups (size = number of metabolites)", t))
  abline(v = 0, lty = 3); abline(h = -log10(0.05), lty = 2, col = "grey50")
  top <- head(r[r$p < 0.05, ], 5)
  if (nrow(top)) text(top$median_logFC, -log10(top$p), sub(";.*", "", top$metabolites), pos = 3, cex = 0.7)
}
dev.off()
sink()
writeLines(capture.output(sessionInfo()), file.path(project_dir, "results/tables/sessionInfo_step13.txt"))
