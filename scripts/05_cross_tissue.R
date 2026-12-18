# ==============================================================================
# 05_cross_tissue.R
# Step 5a: how do plasma and CSF compare? Concordance of the limma results
# (Group 2 vs Group 1, log2 + PQN, adjusted for run date) across shared metabolites.
# Matching key: KEGG ID when present, otherwise the exact metabolite name.
# Caveat: the tests below treat metabolites as independent, which is optimistic
# because many metabolites are correlated. Unpaired design: no claim about individuals.
# ==============================================================================
set.seed(42)
project_dir <- here::here()  # project root (folder with the .Rproj / .here file)
sink(file.path(project_dir, "results/tables/step5_output.txt"), split = TRUE)

read_de <- function(t) read.csv(file.path(project_dir, sprintf("results/tables/step4_de_%s.csv", t)),
                                stringsAsFactors = FALSE)
has_id  <- function(v) !(is.na(v) | trimws(v) %in% c("", "0", "-"))
add_key <- function(d) {
  d$key <- ifelse(has_id(d$kegg_id), paste0("K:", trimws(d$kegg_id)), paste0("N:", d$metabolite)); d
}
p  <- add_key(read_de("plasma")); cs <- add_key(read_de("csf"))
cat("Rows sharing a key inside one tissue (first kept): plasma", sum(duplicated(p$key)),
    "| CSF", sum(duplicated(cs$key)), "\n")
p <- p[!duplicated(p$key), ]; cs <- cs[!duplicated(cs$key), ]

cols  <- c("key", "metabolite", "logFC", "P.Value", "adj.P.Val", "robust")
all_m <- merge(p[, cols], cs[, cols], by = "key", all = TRUE, suffixes = c("_p", "_c"))
m     <- all_m[!is.na(all_m$logFC_p) & !is.na(all_m$logFC_c), ]
cat("Metabolites measured: plasma", nrow(p), "| CSF", nrow(cs), "| shared:", nrow(m),
    "(matched by KEGG:", sum(grepl("^K:", m$key)), "| by name:", sum(grepl("^N:", m$key)), ")\n")

# Overall concordance of effect sizes
ct    <- cor.test(m$logFC_p, m$logFC_c, method = "spearman", exact = FALSE)
agree <- sign(m$logFC_p) == sign(m$logFC_c)
bt    <- binom.test(sum(agree), nrow(m))
cat(sprintf("\nSpearman rho of log2FC (plasma vs CSF): %.3f (p = %s)\n", ct$estimate, signif(ct$p.value, 3)))
cat(sprintf("Same direction: %d of %d (%.1f%%) | binomial p vs 50%% = %s\n",
            sum(agree), nrow(m), 100 * mean(agree), signif(bt$p.value, 3)))

sub_report <- function(idx, label)
  cat(sprintf("  %-20s n = %3d | same direction = %3d (%.0f%%)\n", label, sum(idx),
              sum(idx & agree), 100 * sum(idx & agree) / max(sum(idx), 1)))
cat("\nDirection agreement within subsets of shared metabolites:\n")
sub_report(m$P.Value_p < 0.05, "p<0.05 in plasma")
sub_report(m$P.Value_c < 0.05, "p<0.05 in CSF")
sub_report(m$P.Value_p < 0.05 & m$P.Value_c < 0.05, "p<0.05 in both")

# Robust hits of either tissue, shown in both tissues (NA = not measured in that tissue)
nm <- ifelse(is.na(all_m$metabolite_p), all_m$metabolite_c, all_m$metabolite_p)
r  <- which(all_m$robust_p %in% TRUE | all_m$robust_c %in% TRUE)
tab <- data.frame(metabolite = nm[r], logFC_plasma = round(all_m$logFC_p[r], 3),
                  p_plasma = signif(all_m$P.Value_p[r], 3), logFC_csf = round(all_m$logFC_c[r], 3),
                  p_csf = signif(all_m$P.Value_c[r], 3),
                  robust_plasma = all_m$robust_p[r] %in% TRUE, robust_csf = all_m$robust_c[r] %in% TRUE)
cat("\nRobust metabolites of either tissue, with their result in the other tissue:\n")
print(tab[order(pmin(tab$p_plasma, tab$p_csf, na.rm = TRUE)), ], row.names = FALSE)

# Metabolites nominal (p < 0.05) in BOTH tissues
b <- m[m$P.Value_p < 0.05 & m$P.Value_c < 0.05, ]
cat("\nNominal p < 0.05 in both tissues:", nrow(b), "\n")
if (nrow(b) > 0)
  print(data.frame(metabolite = b$metabolite_p, logFC_plasma = round(b$logFC_p, 3),
                   p_plasma = signif(b$P.Value_p, 3), logFC_csf = round(b$logFC_c, 3),
                   p_csf = signif(b$P.Value_c, 3), same_direction = sign(b$logFC_p) == sign(b$logFC_c)),
        row.names = FALSE)

# Figure
png(file.path(project_dir, "results/figures/step5_concordance.png"),
    width = 7, height = 6.5, units = "in", res = 150, type = "cairo")
isr <- (m$robust_p %in% TRUE) | (m$robust_c %in% TRUE)
plot(m$logFC_p, m$logFC_c, pch = 19, col = ifelse(isr, "#B2182B", "grey60"),
     xlab = "log2 fold change in plasma (Group 2 vs Group 1)",
     ylab = "log2 fold change in CSF (Group 2 vs Group 1)",
     main = sprintf("Shared metabolites (n = %d), Spearman rho = %.2f", nrow(m), ct$estimate))
abline(h = 0, v = 0, col = "grey85"); abline(0, 1, lty = 2, col = "grey60")
if (nrow(b) > 0) text(b$logFC_p, b$logFC_c, b$metabolite_p, pos = 3, cex = 0.55, xpd = NA)
legend("topleft", legend = c("Robust in plasma or CSF", "Other"), col = c("#B2182B", "grey60"),
       pch = 19, bty = "n", cex = 0.8)
dev.off()

write.csv(all_m, file.path(project_dir, "results/tables/step5_cross_tissue_table.csv"), row.names = FALSE)
sink()
writeLines(capture.output(sessionInfo()), file.path(project_dir, "results/tables/sessionInfo_step5.txt"))
