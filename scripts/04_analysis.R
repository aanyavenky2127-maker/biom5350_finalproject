# =============================================================================
# 04_analysis.R — Do p53-bound genes behave differently in TP53-WT vs TP53-mutant
#                 cancer cell lines in DepMap CRISPR screens?
#
# CRISPR gene effect (Chronos): 0 = knockout has no effect on growth,
#   negative = cells need the gene (knockout slows growth),
#   positive = knockout makes cells grow faster (gene restrains growth).
# If p53 restrains growth through its target genes, knocking out those targets
# should help TP53-WT cells (working p53) more than TP53-mutant cells (where
# p53 cannot activate them anyway). So for p53-bound genes we expect
# WT - mutant gene effect > 0 more often than for other genes.
#
# Confounding: TP53 status differs a lot between cancer types (lineages), and
# gene effects also differ between lineages. So we only compare WT and mutant
# lines WITHIN the same lineage:
#   Test 1 (all genes): within-lineage WT - mutant difference, averaged over
#           lineages -> Wilcoxon test, p53-bound vs unbound genes.
#   Test 2 (each bound gene): linear model  effect ~ tp53 + lineage,
#           Benjamini-Hochberg FDR across the bound genes.
#
# Inputs  : data/raw/CRISPRGeneEffect.csv, data/raw/CRISPRInferredCommonEssentials.csv,
#           data/processed/tp53_status.csv (03), data/processed/gene_binding_counts.tsv (02)
# Outputs : results/tables/gene_level_differences.csv  (Test 1 input, all genes)
#           results/tables/test1_summary.csv
#           results/tables/per_gene_results.csv         (Test 2, bound genes)
#           results/tables/positive_controls.csv
#           results/tables/lineages_used.csv
#
# Run from the repository root:   Rscript scripts/04_analysis.R
# =============================================================================
suppressPackageStartupMessages({ library(tidyverse); library(broom) })
set.seed(5350)

# ---- Parameters -----------------------------------------------------------------
MIN_PER_GROUP <- 3   # a lineage is used only if it has >= 3 WT AND >= 3 mutant lines
EXCLUDE_COMMON_ESSENTIALS <- TRUE  # essential in nearly all lines -> uninformative here
FDR_CUTOFF <- 0.10
# Positive controls and the sign we expect for (WT - mutant):
#   TP53, CDKN1A (p21), ZMAT3: knockout helps WT cells   -> positive
#   MDM2, PPM1D, USP7: hold p53 in check, so more needed in WT cells -> negative
CONTROLS <- tribble(~gene, ~expected,
                    "TP53", "positive", "CDKN1A", "positive", "ZMAT3", "positive",
                    "MDM2", "negative", "PPM1D", "negative", "USP7", "negative")

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
strip_id <- function(x) sub(" \\(.*\\)$", "", x)   # "TP53 (7157)" -> "TP53"

# ---- 1. Load data -------------------------------------------------------------------
cat("Reading CRISPR gene effect matrix (a few hundred MB, takes ~1 min)...\n")
ge <- read_csv("data/raw/CRISPRGeneEffect.csv", show_col_types = FALSE, progress = FALSE,
               name_repair = "minimal")   # first column header is blank in DepMap files
names(ge)[1] <- "ModelID"                 # first column holds cell line IDs
names(ge) <- c("ModelID", strip_id(names(ge)[-1]))
ge_mat <- as.matrix(ge[, -1]); rownames(ge_mat) <- ge$ModelID
cat("Gene effect matrix:", nrow(ge_mat), "cell lines x", ncol(ge_mat), "genes\n")

status  <- read_csv("data/processed/tp53_status.csv", show_col_types = FALSE)
binding <- read_tsv("data/processed/gene_binding_counts.tsv", show_col_types = FALSE)
bound_genes <- readLines("data/processed/p53_bound_genes.txt")
ce <- read_csv("data/raw/CRISPRInferredCommonEssentials.csv", show_col_types = FALSE)[[1]] %>% strip_id()

# ---- 2. Choose lineages with enough WT and mutant lines ---------------------------------
lineages <- status %>% filter(!is.na(tp53), ModelID %in% rownames(ge_mat)) %>%
  count(OncotreeLineage, tp53) %>%
  pivot_wider(names_from = tp53, values_from = n, values_fill = 0) %>%
  filter(WT >= MIN_PER_GROUP, Mutant >= MIN_PER_GROUP) %>%
  arrange(desc(WT + Mutant))
write_csv(lineages, "results/tables/lineages_used.csv")
cat("Lineages used:", nrow(lineages), "| lines:", sum(lineages$WT), "WT,", sum(lineages$Mutant), "mutant\n")

lines_used <- status %>% filter(OncotreeLineage %in% lineages$OncotreeLineage, !is.na(tp53),
                                ModelID %in% rownames(ge_mat))

# ---- 3. Gene universe ------------------------------------------------------------------
# Genes that are in DepMap AND in our protein-coding TSS file (so "unbound" is meaningful).
universe <- intersect(colnames(ge_mat), binding$gene)
if (EXCLUDE_COMMON_ESSENTIALS) universe <- setdiff(universe, ce)
cat("Genes tested:", length(universe), "of which p53-bound:", sum(universe %in% bound_genes), "\n")

# ---- 4. Test 1: within-lineage WT - mutant difference for every gene ------------------------
# For each lineage: mean(WT lines) - mean(mutant lines), per gene.
# Then a weighted average over lineages (weight = number of lines in the lineage).
per_lineage <- map(lineages$OncotreeLineage, function(l) {
  wt  <- lines_used$ModelID[lines_used$OncotreeLineage == l & lines_used$tp53 == "WT"]
  mt  <- lines_used$ModelID[lines_used$OncotreeLineage == l & lines_used$tp53 == "Mutant"]
  colMeans(ge_mat[wt, universe, drop = FALSE], na.rm = TRUE) -
    colMeans(ge_mat[mt, universe, drop = FALSE], na.rm = TRUE)
})
diff_mat <- do.call(cbind, per_lineage)            # genes x lineages
w <- lineages$WT + lineages$Mutant
w_mat <- matrix(w, nrow(diff_mat), ncol(diff_mat), byrow = TRUE) * !is.na(diff_mat)
diff_adj <- rowSums(diff_mat * w_mat, na.rm = TRUE) / rowSums(w_mat)

# Unadjusted version (all WT vs all mutant, ignoring lineage) as a sensitivity check
wt_all <- lines_used$ModelID[lines_used$tp53 == "WT"]; mt_all <- lines_used$ModelID[lines_used$tp53 == "Mutant"]
diff_raw <- colMeans(ge_mat[wt_all, universe], na.rm = TRUE) - colMeans(ge_mat[mt_all, universe], na.rm = TRUE)

gene_diff <- tibble(gene = universe, diff_lineage_adj = diff_adj, diff_unadjusted = diff_raw) %>%
  left_join(binding, by = "gene") %>%
  mutate(group = if_else(gene %in% bound_genes, "p53-bound", "Unbound"))
write_csv(gene_diff, "results/tables/gene_level_differences.csv")

# Wilcoxon rank-sum test: are differences larger for p53-bound genes?
# conf.int = TRUE gives the Hodges-Lehmann shift (typical bound - unbound difference).
run_wilcox <- function(col) {
  wt <- wilcox.test(gene_diff[[col]][gene_diff$group == "p53-bound"],
                    gene_diff[[col]][gene_diff$group == "Unbound"], conf.int = TRUE)
  tibble(measure = col,
         n_bound = sum(gene_diff$group == "p53-bound"), n_unbound = sum(gene_diff$group == "Unbound"),
         median_bound = median(gene_diff[[col]][gene_diff$group == "p53-bound"], na.rm = TRUE),
         median_unbound = median(gene_diff[[col]][gene_diff$group == "Unbound"], na.rm = TRUE),
         HL_shift = unname(wt$estimate), ci_low = wt$conf.int[1], ci_high = wt$conf.int[2],
         wilcox_p = wt$p.value)
}
test1 <- bind_rows(run_wilcox("diff_lineage_adj"), run_wilcox("diff_unadjusted"))
write_csv(test1, "results/tables/test1_summary.csv")
cat("\nTest 1 (p53-bound vs unbound genes):\n"); print(test1, width = Inf)

# Dose-response check: median difference by number of cell lines in which the gene is bound
cat("\nMedian lineage-adjusted difference by number of cell lines bound (0-3):\n")
print(gene_diff %>% group_by(n_lines_bound) %>%
        summarise(n_genes = n(), median_diff = median(diff_lineage_adj, na.rm = TRUE)))

# ---- 5. Test 2: one linear model per p53-bound gene ------------------------------------------
# effect ~ tp53 + lineage, with "Mutant" as reference -> the tp53WT coefficient is the
# lineage-adjusted WT - mutant difference for that gene.
long_data <- function(g) {
  tibble(ModelID = lines_used$ModelID, effect = ge_mat[lines_used$ModelID, g]) %>%
    left_join(select(lines_used, ModelID, tp53, OncotreeLineage), by = "ModelID") %>%
    mutate(tp53 = factor(tp53, levels = c("Mutant", "WT")))
}
fit_gene <- function(g) {
  tidy(lm(effect ~ tp53 + OncotreeLineage, data = long_data(g))) %>%
    filter(term == "tp53WT") %>% transmute(gene = g, estimate, std.error, statistic, p.value)
}
test_genes <- union(intersect(bound_genes, universe), intersect(CONTROLS$gene, colnames(ge_mat)))
per_gene <- map_dfr(test_genes, fit_gene) %>%
  mutate(p53_bound = gene %in% bound_genes,
         is_control = gene %in% CONTROLS$gene,
         common_essential = gene %in% ce)
# FDR only across the p53-bound genes we set out to test (controls are checks, not discoveries)
per_gene$fdr <- NA_real_
idx <- per_gene$p53_bound & per_gene$gene %in% universe
per_gene$fdr[idx] <- p.adjust(per_gene$p.value[idx], method = "BH")
per_gene <- arrange(per_gene, fdr, p.value)
write_csv(per_gene, "results/tables/per_gene_results.csv")

cat("\nTest 2: bound genes with FDR <", FDR_CUTOFF, ":\n")
print(per_gene %>% filter(fdr < FDR_CUTOFF) %>% select(gene, estimate, p.value, fdr), n = 30)

# ---- 6. Positive controls: did the pipeline recover the known biology? ---------------------
controls <- CONTROLS %>% left_join(per_gene, by = "gene") %>%
  mutate(observed = if_else(estimate > 0, "positive", "negative"),
         as_expected = observed == expected & p.value < 0.05)
write_csv(controls, "results/tables/positive_controls.csv")
cat("\nPositive controls (expected sign, observed estimate, p):\n")
print(select(controls, gene, expected, estimate, p.value, as_expected, p53_bound))
