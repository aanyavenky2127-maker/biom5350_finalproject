# =============================================================================
# 05_figure.R — Display item of merit (Figure 1).
#
#   Panel A: lineage-adjusted WT - mutant gene effect for p53-bound vs unbound
#            genes (Test 1), with the Wilcoxon p-value.
#   Panel B: volcano plot of the per-gene linear models for p53-bound genes
#            (Test 2), with positive controls and top hits labelled.
#
# Inputs  : results/tables/gene_level_differences.csv, test1_summary.csv,
#           per_gene_results.csv (all from 04)
# Outputs : results/figures/figure1.png (300 dpi) and figure1.pdf
#
# Run from the repository root:   Rscript scripts/05_figure.R
# =============================================================================
suppressPackageStartupMessages({ library(tidyverse); library(ggrepel); library(patchwork) })

FDR_CUTOFF <- 0.10
N_TOP_LABELS <- 10  # label this many top bound genes besides the controls
Y_CAP <- 15         # -log10 values above this are drawn at the cap (as triangles) so the
                    # very strong controls do not squash every other gene against the x-axis
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)

gene_diff <- read_csv("results/tables/gene_level_differences.csv", show_col_types = FALSE)
test1     <- read_csv("results/tables/test1_summary.csv", show_col_types = FALSE) %>%
  filter(measure == "diff_lineage_adj")
per_gene  <- read_csv("results/tables/per_gene_results.csv", show_col_types = FALSE)

theme_set(theme_classic(base_size = 10))
col_bound <- "#C0392B"; col_unbound <- "grey60"

# ---- Panel A -------------------------------------------------------------------------
n_lab <- gene_diff %>% count(group) %>% mutate(lab = paste0(group, "\n(n = ", format(n, big.mark = ","), ")"))
pA <- gene_diff %>%
  left_join(n_lab, by = "group") %>%
  mutate(lab = fct_relevel(lab, n_lab$lab[n_lab$group == "Unbound"])) %>%
  ggplot(aes(lab, diff_lineage_adj, fill = group)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_violin(colour = NA, alpha = 0.35, scale = "width") +
  geom_boxplot(width = 0.18, outlier.size = 0.3, outlier.alpha = 0.3) +
  scale_fill_manual(values = c("p53-bound" = col_bound, "Unbound" = col_unbound), guide = "none") +
  coord_cartesian(ylim = quantile(gene_diff$diff_lineage_adj, c(0.005, 0.995), na.rm = TRUE)) +
  labs(title = "A  p53-bound genes vs all other genes",
       subtitle = sprintf("Wilcoxon p %s;  median shift = %.3f",
                          ifelse(test1$wilcox_p < 2.2e-16, "< 2.2e-16",
                                 paste("=", signif(test1$wilcox_p, 2))), test1$HL_shift),
       x = NULL, y = "Gene effect difference\n(TP53-WT minus TP53-mutant, within lineage)")

# ---- Panel B -------------------------------------------------------------------------
vol <- per_gene %>% filter(p53_bound | is_control) %>%
  mutate(padj = coalesce(fdr, p.value),     # controls that are not bound have no FDR; use p
         sig = !is.na(fdr) & fdr < FDR_CUTOFF,
         y = pmin(-log10(padj), Y_CAP), capped = -log10(padj) > Y_CAP,
         kind = case_when(is_control ~ "Positive control",
                          sig        ~ sprintf("p53-bound, FDR < %.2f", FDR_CUTOFF),
                          TRUE       ~ "p53-bound, n.s."))
top <- vol %>% filter(sig, !is_control) %>% arrange(fdr) %>% head(N_TOP_LABELS)
labs_df <- bind_rows(filter(vol, is_control), top)

pB <- ggplot(vol, aes(estimate, y)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_hline(yintercept = -log10(FDR_CUTOFF), linetype = "dotted", colour = "grey40") +
  geom_point(aes(colour = kind, shape = capped), size = 1.8, alpha = 0.8) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17), guide = "none") +
  geom_text_repel(data = labs_df, aes(label = gene), size = 2.8, max.overlaps = 30,
                  min.segment.length = 0, seed = 1) +
  scale_colour_manual(values = c("Positive control" = "#2471A3",
                                 setNames(col_bound, sprintf("p53-bound, FDR < %.2f", FDR_CUTOFF)),
                                 "p53-bound, n.s." = "grey55"), name = NULL) +
  labs(title = "B  Each p53-bound gene (effect ~ TP53 status + lineage)",
       subtitle = "Right: knockout helps TP53-WT cells grow  |  Left: more essential in TP53-WT",
       x = "TP53-WT minus TP53-mutant gene effect (lineage-adjusted)",
       y = sprintf("-log10(FDR)  (controls: -log10 p)\ntriangles: > %d, drawn at %d", Y_CAP, Y_CAP)) +
  theme(legend.position = "bottom")

fig <- pA + pB + plot_layout(widths = c(1, 1.6))
ggsave("results/figures/figure1.png", fig, width = 10, height = 4.6, dpi = 300)
ggsave("results/figures/figure1.pdf", fig, width = 10, height = 4.6)
cat("Saved results/figures/figure1.png and .pdf\n")
