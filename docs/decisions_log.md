# Decisions log

This log lists every analysis choice, the alternatives considered, and why each was picked.

## Scope

**Original proposal:** four data types (ChIP-seq, RNA-seq, ENCODE H3K27ac, DepMap) plus an ML model.

**TA feedback:** too broad; focus on one question with at most two data types.

**Revised question:** are genes bound by p53 after Nutlin treatment more important for restraining growth in TP53-WT than in TP53-mutant DepMap lines? RNA-seq induction, enhancer context, and a predictive model move to future directions.

<span style='font-size:medium'>**My reasoning:**</span><span style='font-size:medium'> For the revised question, data from ChIP-seq and DepMap would be enough, as they help by telling us which genes p53 binds and whether they affect growth, respectively.</span>

## <span style='font-size:large'>1\. Peak source: ChIP-Atlas instead of GEO</span>

GEO GSE86164 provides only hg19 bigWig signal files, with no peak calls. ChIP-Atlas re-processed the same SRA runs with one uniform pipeline (Bowtie2 → MACS2) on hg38. This means no peak calling or liftOver is needed, and the build matches GENCODE.

**My reasoning:** For GEO, peaks have to be called manually, then they need to be converted with liftOver. This includes many middleman steps, which could increase the chances of making mistakes. So, using ChIP-Atlas is safe, since it has one standard pipeline and lines up the peaks and genes neatly.

## <span style='font-size:large'>2\. Peak threshold: q &lt; 1e-10</span>

- The default q < 1e-05 gives more than 30,000 peaks in MCF7 Nutlin, which suggests many weak or noisy sites.
- q < 1e-10 is stricter but still keeps the classic targets (checked in step 2).
- Sensitivity check: re-run with `PEAK_Q="05"` in scripts 01 and 02.

**My reasoning:** If we go too low, the cutoff means will be too strict. If we go too loose, then random peaks could be called. Therefore, 1e-10 was a middle ground.

## <span style='font-size:large'>3\. Peak-to-gene rule: peak within 2.5 kb of the TSS</span>

This follows Andrysik et al. 2017. A larger window (e.g. 50 kb) catches distal enhancers but adds many false assignments.

**My reasoning**: Since it's taken from the paper, the choice is self-justified. We want the peaks to be close to the gene that it controls the gene, and with a wide window, one peak could be near several genes. 

## <span style='font-size:large'>4\. "Bound" = bound in at least 2 of the 3 cell lines</span>

The ChIP-seq has one sample per condition and no replicates. Agreement across cell lines therefore serves as a reproducibility filter. The dose-response table in step 4 (median difference for genes bound in 0, 1, 2, or 3 lines) checks whether this cutoff matters.

**My reasoning:** A peak that shows up in 2 or 3 different cell lines is less likely to be random. The conclusion doesn't depend on this cutoff.

## <span style='font-size:large'>5\. TP53 status definition</span>

- **Mutant:** LikelyLoF or Hotspot.
- **WT:** sequenced, with no TP53 mutation.
- **Ambiguous lines are excluded** because a missense mutation of unknown effect could be either.
- **Check:** spot-check known lines (HCT116, MCF7, and A549 should be WT; HT-29 and MDA-MB-231 should be mutant).
- **SJSA-1:** WT in the literature, but DepMap has reported a low-allele-fraction R273H call. Note how it was classified, including its AF. WT in 26Q3, no TP53 call.

**My reasoning:** The mutation breaks the protein. Both Hotspot and LikelyLoF inactivate p53. Calling harmless missense variants as mutant could put working p53 lines in the wrong group, so it is better not to include them.

## <span style='font-size:large'>6\. Lineage handling</span>

TP53 mutation frequency varies by cancer type, and so do gene effects. Comparing WT and mutant lines within the same lineage stops lineage differences from looking like TP53 effects. Only lineages with at least 3 lines in each group are used.

**My reasoning:** Simple comparison of WT and mutant p53 genes rarely covers the cell lines within the cancer types. Comparing lineages works here.

## <span style='font-size:large'>7\. Common-essential genes excluded</span>

These genes are essential in nearly every line. Their WT − mutant difference is about 0 and tells us nothing about p53.

**My reasoning:** Difference near 0 says nothing about p53, and would induce noise. 

## <span style='font-size:large'>8\. Statistics</span>

- **Test 1:** Wilcoxon rank-sum test (non-parametric; gene-effect differences are not normally distributed).
- **Test 2:** one linear model per bound gene, with Benjamini–Hochberg FDR < 0.10, applied only across the bound genes. Testing about 100–400 genes rather than about 18,000 keeps the multiple-testing burden small.

**My reasoning:** Wilcoxon test compares ranks rather than means, whereas linear model works by estimating the TP53 effect; BH controls how many false positives are expected among the others.

## <span style='font-size:large'>9\. DepMap release: 26Q3</span>

This is the latest release. It fixes a library batch-correction bug present through 26Q1. All files come from the same release, as the DepMap guide advises.

**My reasoning:** Recording the latest release in the name makes the analysis reproducible.

