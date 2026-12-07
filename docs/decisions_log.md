# Decisions log

This log lists every analysis choice, the alternatives considered and why each was picked. Fill in the **My reasoning** lines in your own words. Graders check that a human understands and owns these choices.

## Scope

**Original proposal:** four data types (ChIP-seq, RNA-seq, ENCODE H3K27ac, DepMap) plus an ML model.

**TA feedback (date: ____):** too broad; focus on one question with at most two data types.

**Revised question:** are genes bound by p53 after Nutlin treatment more important for restraining growth in TP53-WT than in TP53-mutant DepMap lines? RNA-seq induction, enhancer context and a predictive model move to future directions.

My reasoning:

## 1. Peak source: ChIP-Atlas instead of GEO

GEO GSE86164 provides only hg19 bigWig signal files, with no peak calls. ChIP-Atlas re-processed the same SRA runs with one uniform pipeline (Bowtie2 → MACS2) on hg38. This means no peak calling or liftOver is needed, and the build matches GENCODE.

My reasoning:

## 2. Peak threshold: q < 1e-10

- The default q < 1e-05 gives more than 30,000 peaks in MCF7 Nutlin, which suggests many weak or noisy sites.
- q < 1e-10 is stricter but still keeps the classic targets (checked in step 2).
- Sensitivity check: re-run with `PEAK_Q="05"` in scripts 01 and 02.

My reasoning:

## 3. Peak-to-gene rule: peak within 2.5 kb of the TSS

This follows Andrysik et al. 2017. A larger window (e.g. 50 kb) catches distal enhancers but adds many false assignments.

My reasoning:

## 4. "Bound" = bound in at least 2 of the 3 cell lines

The ChIP-seq has one sample per condition and no replicates. Agreement across cell lines therefore serves as a reproducibility filter. The dose-response table in step 4 (median difference for genes bound in 0, 1, 2 or 3 lines) checks whether this cutoff matters.

My reasoning:

## 5. TP53 status definition

- **Mutant:** LikelyLoF or Hotspot.
- **WT:** sequenced, with no TP53 mutation.
- **Ambiguous lines are excluded**, because a missense of unknown effect could be either.
- **Check:** spot-check known lines (HCT116, MCF7 and A549 should be WT; SW480 and MDA-MB-231 should be mutant).
- **SJSA-1:** WT in the literature, but DepMap has reported a low-allele-fraction R273H call. Note how it was classified, including its AF.

My reasoning:

## 6. Lineage handling

TP53 mutation frequency varies by cancer type, and so do gene effects. Comparing WT and mutant lines within the same lineage stops lineage differences from looking like TP53 effects. Only lineages with at least 3 lines in each group are used.

My reasoning:

## 7. Common-essential genes excluded

These genes are essential in nearly every line. Their WT − mutant difference is about 0 and tells us nothing about p53.

My reasoning:

## 8. Statistics

- **Test 1:** Wilcoxon rank-sum test (non-parametric; gene-effect differences are not normally distributed).
- **Test 2:** one linear model per bound gene, with Benjamini–Hochberg FDR < 0.10, applied only across the bound genes. Testing about 100–400 genes rather than about 18,000 keeps the multiple-testing burden small.

My reasoning:

## 9. DepMap release: 26Q3

This is the latest release. It fixes a library batch-correction bug present through 26Q1. All files come from the same release, as the DepMap guide advises.

My reasoning:

## Papers read and discussions

| Date | What (paper, office hours, TA email) | What I took from it |
|---|---|---|
| | | |
