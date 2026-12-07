# Do p53-bound genes restrain growth only when p53 works? (BIOM/CIS/MTR 5350 final project)

## Question

After the drug Nutlin switches p53 on, p53 binds near hundreds of genes. **Are the genes that p53 binds more important for holding back growth in TP53-wild-type cancer cell lines than in TP53-mutant lines?**

The project combines two data types:

1. **p53 ChIP-seq peaks** from Nutlin-treated HCT116, MCF7 and SJSA cells. These tell us which genes p53 binds.
2. **DepMap CRISPR knockout screens** in about 1,000 cancer cell lines. These tell us how each gene's knockout changes growth.

**Reading the CRISPR gene effect (Chronos score):**
- **0:** knocking the gene out has no effect.
- **Negative:** the cells need the gene.
- **Positive:** knocking it out makes cells grow faster, so the gene restrains growth.

If p53 restrains growth through the genes it binds, knocking those genes out should help TP53-WT cells more than TP53-mutant cells. In other words, the WT minus mutant difference should be positive.

## Data

| Data | Source | Notes |
|---|---|---|
| p53 ChIP-seq peaks, Nutlin 10 µM, 12 h | [ChIP-Atlas](https://chip-atlas.org) reprocessing of GEO [GSE86164](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE86164) (Andrysik et al. 2017) | SRX2060919 (HCT116), SRX2060922 (MCF7), SRX2060925 (SJSA). hg38, MACS2, q < 1e-10. GEO itself provides only hg19 bigWig signal, so ChIP-Atlas peaks avoid re-processing. |
| Gene annotation | [GENCODE v44 basic](https://www.gencodegenes.org/human/release_44.html) (hg38) | Protein-coding gene TSSs |
| CRISPR gene effect, cell line metadata, mutations, common essentials | [DepMap Public 26Q3](https://depmap.org/portal/data_page/) | `CRISPRGeneEffect.csv`, `Model.csv`, `OmicsSomaticMutations.csv`, `CRISPRInferredCommonEssentials.csv` |

`scripts/01_download.sh` downloads all of these. It checks the DepMap md5 checksums and writes `data/raw/download_log.tsv`. The download is about 1.1 GB. Data files are not stored in git.

**One manual step for DepMap.** depmap.org puts a "verify you are human" browser check in front of its file index, so a script usually cannot fetch it. If `01_download.sh` stops and says so:
1. Open <https://depmap.org/portal/api/download/files> in a web browser and complete the check if one appears. A CSV of about 600 KB downloads.
2. Upload it to `data/raw/` and rename it `depmap_file_index.csv`.
3. Re-run `bash run_all.sh`. The large DepMap files then download directly from Google Cloud Storage, and their md5 checksums are verified.

The download links in that index expire after a few weeks, so fetch a fresh index whenever you re-run.

## How to run

**Requirements**
- bash and curl
- bedtools (v2.31.1 used)
- R (4.3 used) with the packages tidyverse, broom, ggrepel and patchwork

```bash
git clone https://github.com/<your-username>/p53-depmap.git
cd p53-depmap
bash run_all.sh            # runs scripts 01 -> 05 in order (~10 min, mostly downloading)
```

Or step by step, from the repository root:

| Step | Command | What it does | Main outputs |
|---|---|---|---|
| 1 | `bash scripts/01_download.sh` | Download all inputs | `data/raw/` |
| 2 | `bash scripts/02_p53_bound_genes.sh` | Find genes with a p53 peak ≤ 2.5 kb from the TSS in each cell line, then keep those bound in ≥ 2 of 3 lines | `data/processed/p53_bound_genes.txt`, `gene_binding_counts.tsv`, `binding_summary.tsv` |
| 3 | `Rscript scripts/03_tp53_status.R` | Label each screened cell line TP53-WT or mutant | `data/processed/tp53_status.csv` |
| 4 | `Rscript scripts/04_analysis.R` | Test 1: bound vs unbound genes (Wilcoxon). Test 2: per-gene linear models with FDR. Positive controls. | `results/tables/*.csv` |
| 5 | `Rscript scripts/05_figure.R` | Figure 1 (display item) | `results/figures/figure1.png`, `.pdf` |

**Quick check without downloading:** `bash tests/run_toy_test.sh` runs steps 2–5 on a small fake dataset in a temporary folder. It only confirms that the code runs; the toy results mean nothing biologically.

## Methods in brief

1. **p53-bound genes.** For each cell line, a protein-coding gene counts as bound if a p53 Nutlin peak lies within 2,500 bp of its TSS (`bedtools window -w 2500 -u`; window from Andrysik et al. 2017). A gene is called p53-bound if it is bound in at least 2 of the 3 cell lines. The ChIP-seq has no biological replicates, so agreement across cell lines stands in for reproducibility.
2. **TP53 status.**
   - **Mutant:** at least one TP53 mutation flagged `LikelyLoF` or `Hotspot` in DepMap.
   - **WT:** sequenced, with no TP53 mutation.
   - **Excluded:** lines with only other TP53 variants, or with no mutation data.
3. **Lineage confounding.** TP53 mutation rates differ by cancer type, and so do gene effects. We therefore compare WT and mutant lines only *within* lineages that have at least 3 WT and at least 3 mutant lines.
4. **Test 1 (main question).** For each gene, compute the WT − mutant mean gene effect within each lineage, then take the weighted average across lineages. A Wilcoxon rank-sum test compares p53-bound vs unbound genes. The Hodges–Lehmann shift gives the effect size. Common-essential genes are excluded.
5. **Test 2 (which genes).** For each p53-bound gene, fit `lm(effect ~ TP53_status + lineage)`, then apply a Benjamini–Hochberg FDR across the bound genes.
6. **Positive controls.**
   - Expected WT − mutant > 0: TP53, CDKN1A, ZMAT3.
   - Expected WT − mutant < 0: MDM2, PPM1D, USP7.

   See `results/tables/positive_controls.csv`.

All tunable choices (peak threshold, window, 2-of-3 rule, minimum lines per lineage, FDR cutoff) are set as parameters at the top of each script.

## Repository layout

```
p53-depmap/
├── README.md
├── run_all.sh                  # runs the whole pipeline
├── scripts/
│   ├── 01_download.sh
│   ├── 02_p53_bound_genes.sh
│   ├── 03_tp53_status.R
│   ├── 04_analysis.R
│   └── 05_figure.R
├── tests/                      # toy data + test runner (no downloads needed)
├── data/raw/                   # downloaded inputs (not in git)
├── data/processed/             # intermediate files (not in git)
├── results/tables/             # analysis outputs
├── results/figures/            # figure1.png / figure1.pdf
└── docs/                       # decisions log; AI plan and chat history
```

## References

- Andrysik Z, et al. Identification of a core TP53 transcriptional program with highly distributed tumor suppressive activity. *Genome Res* 27:1645–1657 (2017).
- Boutelle AM, et al. Integrative multiomic approaches reveal ZMAT3 and p21 as conserved hubs in the p53 tumor suppression network. *Cell Death Differ* 32:1954–1969 (2025).
- Zou Z, et al. ChIP-Atlas 3.0: a data-mining suite to explore chromosome architecture together with large-scale regulome data. *Nucleic Acids Res* 52:W45–W53 (2024).
- Tsherniak A, et al. Defining a cancer dependency map. *Cell* 170:564–576 (2017).
- Dempster JM, et al. Chronos: a cell population dynamics model of CRISPR experiments that improves inference of gene fitness effects. *Genome Biol* 22:343 (2021).
- Quinlan AR, Hall IM. BEDTools: a flexible suite of utilities for comparing genomic features. *Bioinformatics* 26:841–842 (2010).
