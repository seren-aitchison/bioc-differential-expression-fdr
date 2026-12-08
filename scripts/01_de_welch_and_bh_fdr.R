suppressPackageStartupMessages(library(ggplot2))

dir.create("results", showWarnings = FALSE)
set.seed(42)

n_genes <- 400L
n_per_grp <- 18L
grp_a <- matrix(rnorm(n_genes * n_per_grp, mean = 6.0, sd = 0.8), nrow = n_genes, ncol = n_per_grp)
grp_b <- matrix(rnorm(n_genes * n_per_grp, mean = 6.0, sd = 0.8), nrow = n_genes, ncol = n_per_grp)
grp_b[1:35, ] <- grp_b[1:35, ] + 1.35
grp_b[36:60, ] <- grp_b[36:60, ] - 1.25

log2_fc <- rowMeans(grp_b) - rowMeans(grp_a)
p_vals <- vapply(seq_len(n_genes), function(i) {
stats::t.test(grp_b[i, ], grp_a[i, ], var.equal = FALSE)$p.value
}, numeric(1))
fdr <- stats::p.adjust(p_vals, method = "BH")

de_df <- data.frame(
gene = sprintf("GENE_%03d", seq_len(n_genes)),
log2_fc = round(log2_fc, 4),
p_value = p_vals,
fdr = fdr,
neg_log10_fdr = round(-log10(pmax(fdr, 1e-16)), 3),
significant_fdr05 = fdr < 0.05 & abs(log2_fc) >= 0.8,
stringsAsFactors = FALSE
)
de_df <- de_df[order(de_df$fdr, -abs(de_df$log2_fc)), ]
write.csv(de_df, "results/de_bh_fdr_results.csv", row.names = FALSE)

p <- ggplot(de_df, aes(x = log2_fc, y = neg_log10_fdr, color = significant_fdr05)) +
geom_point(alpha = 0.75, size = 2.0) +
geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey45") +
labs(
title = "Differential Expression Volcano & BH FDR Control",
subtitle = sprintf("Significant hits (FDR < 0.05 & |log2FC| >= 0.8): %d / %d", sum(de_df$significant_fdr05), nrow(de_df)),
x = "Log2 Fold Change (Group B vs. Group A)",
y = "-log10(BH FDR)",
color = "Sig. Hit"
) +
theme_minimal(base_size = 11)

ggsave("results/de_volcano_fdr.png", plot = p, width = 7.8, height = 4.8, dpi = 300)
