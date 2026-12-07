# =============================================================================
# tests/make_toy_data.R — Small FAKE dataset with the same file formats as the
# real inputs, so the pipeline (scripts 02-05) can be tested in seconds without
# downloading anything. Results from toy data mean nothing biologically.
#
# Usage (from the repository root):
#   bash tests/run_toy_test.sh
# =============================================================================
suppressPackageStartupMessages(library(tidyverse))
set.seed(1)
raw <- commandArgs(trailingOnly = TRUE)[1]; if (is.na(raw)) raw <- "data/raw"
dir.create(raw, recursive = TRUE, showWarnings = FALSE)

# ---- Genes: 400 protein-coding genes on chr1-3 + a few non-coding ones -------
controls <- c("TP53", "CDKN1A", "ZMAT3", "MDM2", "PPM1D", "USP7")
targets  <- c("CDKN1A", "MDM2", "ZMAT3", "BBC3", "RRM2B", "SESN1", "TP53I3", "GADD45A", "PPM1D")
genes <- c(controls, setdiff(targets, controls), sprintf("GENE%03d", 1:385))
n <- length(genes)
tss <- tibble(gene = genes, chr = sample(paste0("chr", 1:3), n, TRUE),
              strand = sample(c("+", "-"), n, TRUE), tss = sample(1e5:5e7, n))
gtf_line <- function(chr, start, end, strand, name, type)
  sprintf('%s\tHAVANA\tgene\t%d\t%d\t.\t%s\t.\tgene_id "ENSG_%s"; gene_type "%s"; gene_name "%s"; level 2;',
          chr, start, end, strand, name, type, name)
gtf <- with(tss, gtf_line(chr, ifelse(strand == "+", tss, tss - 20000), ifelse(strand == "+", tss + 20000, tss),
                          strand, gene, "protein_coding"))
gtf <- c("##description: toy", gtf, gtf_line("chr1", 100, 5000, "+", "LNC1", "lncRNA"),
         sub("\tgene\t", "\ttranscript\t", gtf[2]))
con <- gzfile(file.path(raw, "gencode.v44.basic.annotation.gtf.gz"), "w"); writeLines(gtf, con); close(con)

# ---- p53 peaks: 40 "true" targets bound in most lines + random noise peaks -----
true_bound <- c(setdiff(targets, "PPM1D"), sample(genes[16:n], 32))
for (id in c("SRX2060919", "SRX2060922", "SRX2060925")) {
  hit <- tss %>% filter(gene %in% true_bound) %>% filter(runif(n()) < 0.85)
  noise <- tibble(chr = sample(paste0("chr", 1:3), 60, TRUE), tss = sample(1e5:5e7, 60))
  pk <- bind_rows(hit %>% transmute(chr, s = tss + sample(-2000:2000, n(), TRUE)),
                  noise %>% transmute(chr, s = tss)) %>%
    mutate(e = s + 300, name = paste0(id, ".10_peak_", row_number()), score = 300, strand = ".",
           fe = 5, p = 30, q = 25, summit = 150)
  write_tsv(pk, file.path(raw, paste0(id, ".10.bed")), col_names = FALSE)
}

# ---- DepMap: 150 cell lines, 4 lineages, TP53 status, gene effects -------------
nl <- 150
model <- tibble(ModelID = sprintf("ACH-%06d", 1:nl),
                CellLineName = c("HCT116", "MCF7", "SJSA-1", "SW480", sprintf("LINE%d", 5:nl)),
                OncotreeLineage = sample(c("Bowel", "Breast", "Lung", "Bone"), nl, TRUE))
is_wt <- c(TRUE, TRUE, TRUE, FALSE, runif(nl - 4) < 0.4)
write_csv(model, file.path(raw, "Model.csv"))

mut <- bind_rows(
  tibble(ModelID = model$ModelID[!is_wt], HugoSymbol = "TP53", ProteinChange = "p.R273H",
         AF = 0.9, LikelyLoF = "False", Hotspot = "True"),
  tibble(ModelID = model$ModelID[3], HugoSymbol = "TP53", ProteinChange = "p.R273H",
         AF = 0.1, LikelyLoF = "False", Hotspot = "False"),          # SJSA-like ambiguous call
  tibble(ModelID = model$ModelID, HugoSymbol = "KRAS", ProteinChange = "p.G12D",
         AF = 0.5, LikelyLoF = "False", Hotspot = "False"))           # every line was sequenced
write_csv(mut, file.path(raw, "OmicsSomaticMutations.csv"))

eff <- matrix(rnorm(nl * n, 0, 0.15), nl, n, dimnames = list(model$ModelID, genes))
eff[, "GENE001"] <- eff[, "GENE001"] - 1.5                            # a common essential
wt_shift <- function(g, d) eff[is_wt, g] <<- eff[is_wt, g] + d
for (g in intersect(true_bound, genes)) wt_shift(g, 0.08)            # bound genes: + in WT
wt_shift("TP53", 0.6); wt_shift("CDKN1A", 0.3); wt_shift("ZMAT3", 0.2)
wt_shift("MDM2", -0.8); wt_shift("PPM1D", -0.4); wt_shift("USP7", -0.2)
eff[sample(length(eff), 50)] <- NA                                    # a few missing values
colnames(eff) <- paste0(genes, " (", seq_len(n), ")")
out <- as_tibble(eff) %>% mutate(` ` = model$ModelID, .before = 1)
names(out)[1] <- ""                                                   # DepMap leaves this blank
write_csv(out, file.path(raw, "CRISPRGeneEffect.csv"), na = "")
write_csv(tibble(Essentials = "GENE001 (16)"), file.path(raw, "CRISPRInferredCommonEssentials.csv"))
cat("Toy data written to", raw, "\n")
