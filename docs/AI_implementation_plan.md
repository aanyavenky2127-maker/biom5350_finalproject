# Implementation plan

This plan was developed with Claude (Anthropic). This file records what was planned, what changed and why, and decisions taken. The original AI history is 50+ pages long, so I asked Claude to consolidate it keeping all the important decisions asked and made. Thank you for your understanding!

## 1\. Choosing the project

- **What AI did:** read the course specifications and the three project guides (GEO, T2D GWAS, DepMap), then ran a literature and data search to compare four candidate ideas.
- **Proposal submitted (Feasibility Review):** do p53 ChIP-seq binding, Nutlin-induced RNA-seq expression, and ENCODE H3K27ac chromatin predict which p53 target genes act as growth suppressors in DepMap CRISPR screens? The plan included a logistic regression model.
- **Data check:** confirmed on GEO that GSE86164 (p53 ChIP-seq) has only hg19 bigWig files, not peaks, and that ChIP-Atlas provides MACS2 peak calls for the same samples on hg38.

## 2\. Re-scoping after TA feedback

- **TA feedback:** too large in scope (four data types). Focus on one question using at most two data types. Propose the other analyses as future directions.
- **Revised question:** are genes bound by p53 after Nutlin treatment more important for restraining growth in TP53-wild-type than in TP53-mutant cancer cell lines in DepMap?
- **Data kept:** p53 ChIP-seq peaks (ChIP-Atlas) and DepMap CRISPR screens.
- **Moved to future directions:** Nutlin RNA-seq (GSE86221), ENCODE H3K27ac, the predictive model.

## 3. Pipeline plan

| Step | Script | What it does | Course topic |
|---|---|---|---|
| 1 | `01_download.sh` | Download ChIP-Atlas peaks (q < 1e-10), GENCODE v44, DepMap 26Q3; check md5 checksums | UNIX, public databases |
| 2 | `02_p53_bound_genes.sh` | Peaks within 2.5 kb of a protein-coding TSS (`bedtools window`); "bound" = bound in ≥ 2 of 3 cell lines | ChIP-seq, bedtools |
| 3 | `03_tp53_status.R` | Label each cell line TP53-WT or mutant from DepMap mutation calls; spot-check known lines | R |
| 4 | `04_analysis.R` | Test 1: Wilcoxon, bound vs unbound genes, WT − mutant difference within lineages. Test 2: per-gene `lm(effect ~ TP53 status + lineage)` with BH FDR. Positive controls. | CRISPR screens, statistics, multiple testing |
| 5 | `05_figure.R` | Figure 1: box plot (A) and volcano plot (B) | R / ggplot2 |

**Positive controls planned in advance:** TP53, CDKN1A and ZMAT3 should have WT − mutant > 0; MDM2, PPM1D and USP7 should have WT − mutant < 0.

## 4\. Decisions taken

My reasoning for each decision is in `docs/decisions_log.md`.

| Decision | Choice | Alternatives considered |
| :------------------------------------------- | :------------------------------------------------------- | :---------------------------------------------------- |
| Peak source | ChIP-Atlas hg38 peaks | Call peaks myself from GEO hg19 bigWigs |
| Peak threshold | q &lt; 1e-10 | q &lt; 1e-05 (&gt;30,000 peaks in MCF7), q &lt; 1e-20 |
| Peak-to-gene window | 2.5 kb of TSS (Andrysik 2017) | Nearest gene; 50 kb |
| "Bound" definition | ≥ 2 of 3 cell lines | Any line; all 3 lines |
| TP53 mutant | LikelyLoF or Hotspot; unclear variants excluded | Any TP53 mutation |
| Lineage | Compare within lineages with ≥ 3 WT and ≥ 3 mutant lines | Ignore lineage (kept as a sensitivity check) |
| Common-essential genes | Excluded | Keep |
| DepMap release | 26Q3 (latest) | Older releases |
| Extra exploratory test (absolute difference) | Not added | Add as exploratory |

## 5. Problems met during implementation and how they were solved

- **No internet in the AI's workspace:** the code was tested on a small fake dataset (`tests/`), then run on real data on CoCalc.
- **GitHub SSH:** generated an SSH key on CoCalc and added it to my GitHub account.
- **DepMap blocked the script with a "verify you are human" check:** I downloaded the DepMap file index in my browser and uploaded it. The script was updated to explain this step, and the README documents it.
- **Spot check missed known cell lines** because DepMap writes names like "HCT 116": fixed by comparing names with spaces and dashes removed.
- **Figure 1B unreadable** because the controls had −log10 p up to 150: the y-axis was capped at 15, with capped points drawn as triangles.

## 6. Outcome

- All 6 positive controls behaved as expected.
- **Test 1 was not significant (p = 0.30).**
- **Test 2:** 52 of 423 bound genes reached FDR &lt; 0.10, split into 25 positive and 27 negative.
- Interpretation and future directions are in the write-up.
