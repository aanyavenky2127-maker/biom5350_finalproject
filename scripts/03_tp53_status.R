# =============================================================================
# 03_tp53_status.R — Label each DepMap CRISPR-screened cell line TP53-WT or mutant.
#
# Rule (a decision we justify in the write-up):
#   Mutant = has >= 1 TP53 mutation flagged LikelyLoF (truncating/frameshift/
#            splice) OR Hotspot (recurrent cancer missense, e.g. R175H, R273H).
#   WT     = has mutation calls in DepMap but NO TP53 mutation of any kind.
#   NA     = has a TP53 mutation that is neither LoF nor hotspot (unclear
#            effect), or has no mutation data at all -> excluded from tests.
#
# Inputs  : data/raw/Model.csv, data/raw/OmicsSomaticMutations.csv,
#           data/raw/CRISPRGeneEffect.csv (only its first column, the cell line IDs)
# Outputs : data/processed/tp53_status.csv  (ModelID, cell line name, lineage, tp53)
#           results/tables/tp53_status_by_lineage.csv
#
# Run from the repository root:   Rscript scripts/03_tp53_status.R
# =============================================================================
suppressPackageStartupMessages(library(tidyverse))

raw <- "data/raw"; out <- "data/processed"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

# Helper: stop with a clear message if DepMap renamed a column in this release
need_cols <- function(df, cols, file) {
  missing <- setdiff(cols, names(df))
  if (length(missing) > 0)
    stop(file, " is missing column(s): ", paste(missing, collapse = ", "),
         "\nColumns present: ", paste(names(df), collapse = ", "))
}
# Helper: DepMap stores flags as True/False text or as logicals; make them logical
as_flag <- function(x) toupper(as.character(x)) %in% c("TRUE", "T", "1", "YES")

# ---- 1. Cell lines that have a CRISPR screen ---------------------------------
# Row names of the gene-effect matrix are ModelIDs (e.g. ACH-000971).
# We only need column 1, so use the fast UNIX `cut` instead of loading the whole
# matrix; [-1] drops the header line.
screened <- system2("cut", c("-d,", "-f1", file.path(raw, "CRISPRGeneEffect.csv")), stdout = TRUE)[-1]
screened <- gsub('"', "", screened)
cat("CRISPR-screened cell lines:", length(screened), "\n")

# ---- 2. Cell line metadata (name, lineage) -----------------------------------
model <- read_csv(file.path(raw, "Model.csv"), show_col_types = FALSE)
need_cols(model, c("ModelID", "CellLineName", "OncotreeLineage"), "Model.csv")

# ---- 3. TP53 mutations ------------------------------------------------------
# Read every column as text: avoids type-guessing warnings in this very wide file.
# (Flags are converted with as_flag(), allele fractions with as.numeric() below.)
mut <- read_csv(file.path(raw, "OmicsSomaticMutations.csv"), show_col_types = FALSE,
                col_types = cols(.default = col_character()), name_repair = "unique_quiet")
need_cols(mut, c("ModelID", "HugoSymbol", "LikelyLoF", "Hotspot"), "OmicsSomaticMutations.csv")
# Some releases list several sequencing runs per model; keep the default one if flagged.
if ("IsDefaultEntryForModel" %in% names(mut)) mut <- filter(mut, as_flag(IsDefaultEntryForModel))

has_mut_data <- unique(mut$ModelID)          # lines that were sequenced at all
tp53 <- mut %>% filter(HugoSymbol == "TP53") %>%
  mutate(damaging = as_flag(LikelyLoF) | as_flag(Hotspot),
         # keep the protein change (e.g. p.R273H) so calls can be checked by eye
         label = if ("ProteinChange" %in% names(.)) ProteinChange else NA_character_,
         af    = if ("AF" %in% names(.)) suppressWarnings(as.numeric(AF)) else NA_real_)

tp53_by_line <- tp53 %>% group_by(ModelID) %>%
  summarise(any_damaging  = any(damaging),
            tp53_variants = paste(unique(na.omit(label)), collapse = ";"),
            max_AF        = if (all(is.na(af))) NA_real_ else max(af, na.rm = TRUE),
            .groups = "drop")

# ---- 4. Assign status to every screened line ---------------------------------
status <- tibble(ModelID = screened) %>%
  left_join(select(model, ModelID, CellLineName, OncotreeLineage), by = "ModelID") %>%
  left_join(tp53_by_line, by = "ModelID") %>%
  mutate(tp53 = case_when(
    !(ModelID %in% has_mut_data) ~ NA_character_,   # no sequencing data -> unknown
    any_damaging %in% TRUE       ~ "Mutant",
    is.na(any_damaging)          ~ "WT",           # sequenced, no TP53 mutation
    TRUE                         ~ NA_character_   # only non-damaging TP53 variants
  ))

cat("\nTP53 status of screened lines:\n"); print(table(status$tp53, useNA = "ifany"))

# ---- 5. Spot-check well-known lines against the literature --------------------
# Expected: HCT116, MCF7, A549, U2OS = WT; SW480, MDA-MB-231, HT-29 = mutant.
# SJSA-1 is TP53-WT in the literature, but DepMap has reported a low-allele-
# fraction R273H call for it; check max_AF here and mention it in the write-up.
# DepMap writes names with spaces/dashes ("HCT 116"), so compare names with
# everything except letters and digits removed ("HCT116").
squash <- function(x) toupper(gsub("[^A-Za-z0-9]", "", x))
check <- c("HCT116", "MCF7", "A549", "U2OS", "SJSA1", "SW480", "MDAMB231", "HT29")
cat("\nSpot check (expected WT: HCT116 MCF7 A549 U2OS SJSA-1; mutant: SW480 MDA-MB-231 HT-29):\n")
print(status %>% filter(squash(CellLineName) %in% check) %>%
        select(CellLineName, ModelID, tp53, tp53_variants, max_AF), n = Inf)

# ---- 6. Save --------------------------------------------------------------------
write_csv(select(status, ModelID, CellLineName, OncotreeLineage, tp53, tp53_variants, max_AF),
          file.path(out, "tp53_status.csv"))
status %>% filter(!is.na(tp53)) %>% count(OncotreeLineage, tp53) %>%
  pivot_wider(names_from = tp53, values_from = n, values_fill = 0) %>%
  arrange(desc(WT + Mutant)) %>%
  write_csv("results/tables/tp53_status_by_lineage.csv")
cat("\nSaved data/processed/tp53_status.csv and results/tables/tp53_status_by_lineage.csv\n")
