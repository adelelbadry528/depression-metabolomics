# ==============================================================================
# 07_pathway_enrichment.R
# Step 7: KEGG pathway enrichment of the limma results (plasma and CSF separately).
#  (A) Over-representation analysis (ORA, one-sided hypergeometric test).
#      Background = metabolites measured in that tissue with a KEGG COMPOUND ID (C#####)
#      AND belonging to >= 1 human KEGG pathway.
#      Hit definitions: FDR < 0.05 | 'robust' flag from step 4 | nominal p < 0.05 (exploratory).
#  (B) Threshold-free check: Wilcoxon rank-sum on -log10(p) of pathway members vs the rest.
# Pathways: KEGG reference pathways that exist for human, excluding overview maps (011xx/012xx).
# Pathways need >= 3 background members. BH correction across pathways (per tissue, per test).
# Caveats: KEGG pathways overlap (tests are not independent); GC-MS covers mostly
# primary metabolism; direction of change is not used.
# ==============================================================================
set.seed(42)
project_dir <- here::here()  # project root (folder with the .Rproj / .here file)
out <- function(rel) file.path(project_dir, rel)
sink(out("results/tables/step7_output.txt"), split = TRUE)
min_size <- 3; min_hits <- 3

# ---- KEGG data (downloaded once, then cached for reproducibility) ----
f_link <- out("data/processed/kegg_compound_pathway.tsv")
f_hsa  <- out("data/processed/kegg_human_pathways.tsv")
if (!file.exists(f_link) || !file.exists(f_hsa)) {
  options(timeout = 180)
  writeLines(readLines("https://rest.kegg.jp/link/pathway/compound"), f_link)
  writeLines(readLines("https://rest.kegg.jp/list/pathway/hsa"), f_hsa)
  cat("KEGG files downloaded on", format(Sys.Date()), "\n")
}
lk <- read.delim(f_link, header = FALSE, col.names = c("cpd", "path"),
                 quote = "", stringsAsFactors = FALSE)
hs <- read.delim(f_hsa, header = FALSE, col.names = c("id", "name"),
                 quote = "", stringsAsFactors = FALSE)
cat("Raw link lines:", nrow(lk), "| example:", lk$cpd[1], "->", lk$path[1], "\n")
cat("Raw human-pathway lines:", nrow(hs), "| example:", hs$id[1], "=", hs$name[1], "\n")

# Key = the 5-digit pathway number, whatever the prefix (path:map / path:hsa / hsa / map)
lk$cpd  <- sub("^.*:", "", lk$cpd)
lk$num  <- sub("^.*([0-9]{5})$", "\\1", lk$path)
hs$num  <- sub("^.*([0-9]{5})$", "\\1", hs$id)
hs$name <- sub(" - Homo sapiens.*$", "", hs$name)
lk <- lk[lk$num %in% hs$num & !grepl("^01[12]", lk$num), ]   # human pathways, no overview maps
pw <- split(lk$cpd, lk$num)
pw_name <- setNames(hs$name, hs$num)
cat("KEGG human pathways used:", length(pw), "| compounds linked:", length(unique(lk$cpd)), "\n")
if (length(pw) == 0) stop("No KEGG pathways parsed; check the raw examples printed above.")

has_id <- function(v) !(is.na(v) | trimws(v) %in% c("", "0", "-"))

# ORA for one set of hit IDs (one-sided hypergeometric test)
ora <- function(hit_ids, universe, hit_names) {
  res <- lapply(names(pw), function(p) {
    mem <- intersect(pw[[p]], universe)
    if (length(mem) < min_size) return(NULL)
    h <- intersect(mem, hit_ids)
    pv <- phyper(length(h) - 1, length(mem), length(universe) - length(mem),
                 length(hit_ids), lower.tail = FALSE)
    data.frame(pathway_id = p, pathway = pw_name[[p]], size = length(mem), hits = length(h),
               p = pv, hit_metabolites = paste(hit_names[h], collapse = "; "),
               stringsAsFactors = FALSE)
  })
  res <- do.call(rbind, res)
  if (is.null(res)) return(NULL)
  res$padj <- p.adjust(res$p, "BH")
  res[order(res$p), ]
}

# Threshold-free test: are pathway members ranked higher by -log10(p) than the rest?
rank_test <- function(score, universe) {
  res <- lapply(names(pw), function(p) {
    mem <- intersect(pw[[p]], universe)
    if (length(mem) < min_size || length(mem) == length(universe)) return(NULL)
    pv <- wilcox.test(score[mem], score[setdiff(universe, mem)], alternative = "greater")$p.value
    data.frame(pathway_id = p, pathway = pw_name[[p]], size = length(mem), p = pv,
               stringsAsFactors = FALSE)
  })
  res <- do.call(rbind, res)
  if (is.null(res)) return(NULL)
  res$padj <- p.adjust(res$p, "BH")
  res[order(res$p), ]
}

for (t in c("plasma", "csf")) {
  cat("\n==================== ", toupper(t), " ====================\n", sep = "")
  d <- read.csv(out(sprintf("results/tables/step4_de_%s.csv", t)), stringsAsFactors = FALSE)
  d <- d[has_id(d$kegg_id), ]
  d$kegg <- sub("^cpd:", "", trimws(d$kegg_id))
  n_id <- nrow(d)
  d <- d[grepl("^C[0-9]{5}$", d$kegg) & !duplicated(d$kegg), ]   # compound IDs only (drops D##### drug IDs)
  cat("Metabolites with a KEGG ID:", n_id, "| unique compound IDs (C#####):", nrow(d), "\n")

  nm <- setNames(d$metabolite, d$kegg)
  universe <- d$kegg[d$kegg %in% unique(unlist(pw))]            # measured AND in >= 1 human pathway
  score <- setNames(-log10(d$P.Value), d$kegg)[universe]
  cat("Background (measured and in >= 1 human pathway):", length(universe), "\n")
  if (length(universe) < 10) stop("Background too small; check ID matching.")

  defs <- list(
    "FDR<0.05"        = intersect(d$kegg[which(d$adj.P.Val < 0.05)], universe),
    "robust (step 4)" = intersect(d$kegg[d$robust %in% TRUE], universe),
    "nominal p<0.05"  = intersect(d$kegg[which(d$P.Value < 0.05)], universe))

  all_res <- list()
  for (dn in names(defs)) {
    hits <- defs[[dn]]
    cat(sprintf("\n--- ORA, hits = %s: %d hits in background (of %d) ---\n",
                dn, length(hits), length(universe)))
    if (length(hits) < min_hits) { cat("Fewer than", min_hits, "hits: ORA skipped.\n"); next }
    r <- ora(hits, universe, nm)
    if (is.null(r)) { cat("No testable pathways.\n"); next }
    cat("Pathways tested:", nrow(r),
        "| BH padj < 0.05:", sum(r$padj < 0.05),
        "| nominal p < 0.05:", sum(r$p < 0.05), "\n")
    print(head(r[, c("pathway", "size", "hits", "p", "padj")], 8), row.names = FALSE)
    all_res[[dn]] <- cbind(definition = dn, r)
  }
  if (length(all_res))
    write.csv(do.call(rbind, all_res), out(sprintf("results/tables/step7_ora_%s.csv", t)),
              row.names = FALSE)

  cat("\n--- Threshold-free rank test (all background metabolites) ---\n")
  rt <- rank_test(score, universe)
  if (is.null(rt)) { cat("No testable pathways.\n"); next }
  cat("Pathways tested:", nrow(rt), "| BH padj < 0.05:", sum(rt$padj < 0.05), "\n")
  print(head(rt[, c("pathway", "size", "p", "padj")], 8), row.names = FALSE)
  write.csv(rt, out(sprintf("results/tables/step7_ranktest_%s.csv", t)), row.names = FALSE)

  top <- head(rt, 10)
  png(out(sprintf("results/figures/step7_pathways_%s.png", t)),
      width = 8, height = 5.5, units = "in", res = 150, type = "cairo")
  par(mar = c(4.5, 16, 3, 1))
  barplot(rev(-log10(top$p)), names.arg = rev(sprintf("%s (n=%d)", top$pathway, top$size)),
          horiz = TRUE, las = 1, cex.names = 0.7, col = "grey60",
          xlab = "-log10(nominal p), rank test",
          main = sprintf("Top 10 KEGG pathways, %s (exploratory; see BH padj)", t))
  abline(v = -log10(0.05), lty = 2, col = "#B2182B")
  dev.off()
}
sink()
writeLines(capture.output(sessionInfo()), out("results/tables/sessionInfo_step7.txt"))
