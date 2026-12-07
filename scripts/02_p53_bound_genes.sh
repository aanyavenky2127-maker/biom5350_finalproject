#!/usr/bin/env bash
# =============================================================================
# 02_p53_bound_genes.sh — Which genes does p53 bind after Nutlin treatment?
#
# Logic:
#   1. Make a BED file of transcription start sites (TSSs) for protein-coding
#      genes from GENCODE (hg38).
#   2. For each cell line's p53 peak file, keep genes with >= 1 peak within
#      WINDOW bp of the TSS (bedtools window -u).
#   3. Call a gene "p53-bound" if it is bound in >= MIN_LINES of the 3 cell lines.
#      Requiring agreement across cell lines keeps reproducible p53 targets and
#      drops one-off peaks (the samples have no biological replicates).
#
# Inputs  : data/raw/<SRX>.10.bed (from 01), data/raw/gencode.v44.basic.annotation.gtf.gz
# Outputs : data/processed/
#   - tss_protein_coding.bed      one TSS per protein-coding gene
#   - <SRX>.bound_genes.txt       genes bound in each cell line
#   - p53_bound_genes.txt         final list (bound in >= MIN_LINES lines)
#   - gene_binding_counts.tsv     gene -> number of cell lines bound (0-3)
#   - binding_summary.tsv         peaks and bound genes per cell line
#
# Run from the repository root:   bash scripts/02_p53_bound_genes.sh
# Requires: bedtools (v2.31 used), awk, gzip
# =============================================================================
set -euo pipefail

# ---- Parameters ---------------------------------------------------------------
WINDOW=2500   # bp either side of the TSS; the 2.5 kb rule follows Andrysik et al. 2017
MIN_LINES=2   # bound in at least this many of the 3 cell lines
PEAK_Q="10"   # must match 01_download.sh
declare -A CELL=( ["SRX2060919"]="HCT116" ["SRX2060922"]="MCF7" ["SRX2060925"]="SJSA" )
SAMPLES=("SRX2060919" "SRX2060922" "SRX2060925")

RAW="data/raw"; OUT="data/processed"
mkdir -p "$OUT"
GTF="$RAW/gencode.v44.basic.annotation.gtf.gz"

# ---- 1. TSS of each protein-coding gene ----------------------------------------
# GTF columns: 1 chrom, 3 feature, 4 start, 5 end, 7 strand, 9 attributes.
# TSS = gene start on the + strand, gene end on the - strand.
# BED is 0-based, so the 1-bp interval for position p is (p-1, p).
# We keep the main chromosomes only (chr1-22, X, Y).
echo "== Building TSS file"
zcat "$GTF" | awk -F'\t' 'BEGIN{OFS="\t"}
  $3=="gene" && $9 ~ /gene_type "protein_coding"/ && $1 ~ /^chr([0-9]+|X|Y)$/ {
    match($9, /gene_name "[^"]+"/); name = substr($9, RSTART+11, RLENGTH-12)
    tss = ($7=="+") ? $4 : $5
    print $1, tss-1, tss, name, ".", $7 }' \
  | sort -k1,1 -k2,2n > "$OUT/tss_protein_coding.bed"
echo "  protein-coding genes: $(cut -f4 "$OUT/tss_protein_coding.bed" | sort -u | wc -l)"

# ---- 2. Genes with a p53 peak near the TSS, per cell line -------------------------
printf "cell_line\tsample\tn_peaks\tn_bound_genes\n" > "$OUT/binding_summary.tsv"
for id in "${SAMPLES[@]}"; do
  # ChIP-Atlas files are narrowPeak (10 columns); bedtools only needs the first 3.
  cut -f1-3 "$RAW/${id}.${PEAK_Q}.bed" > "$OUT/${id}.peaks.bed"
  # -w: look WINDOW bp up- and downstream of each TSS; -u: report each gene once
  bedtools window -a "$OUT/tss_protein_coding.bed" -b "$OUT/${id}.peaks.bed" -w "$WINDOW" -u \
    | cut -f4 | sort -u > "$OUT/${id}.bound_genes.txt"
  n_peaks=$(wc -l < "$OUT/${id}.peaks.bed"); n_genes=$(wc -l < "$OUT/${id}.bound_genes.txt")
  printf "%s\t%s\t%s\t%s\n" "${CELL[$id]}" "$id" "$n_peaks" "$n_genes" >> "$OUT/binding_summary.tsv"
done
cat "$OUT/binding_summary.tsv"

# ---- 3. Count in how many cell lines each gene is bound -------------------------------
# Genes never bound get 0, so the table covers every protein-coding gene.
cut -f4 "$OUT/tss_protein_coding.bed" | sort -u > "$OUT/all_genes.tmp"
cat "$OUT"/SRX*.bound_genes.txt | sort | uniq -c | awk '{print $2"\t"$1}' > "$OUT/counts.tmp"
awk 'BEGIN{OFS="\t"; print "gene","n_lines_bound"}
     NR==FNR {n[$1]=$2; next}
     {print $1, ($1 in n) ? n[$1] : 0}' "$OUT/counts.tmp" "$OUT/all_genes.tmp" > "$OUT/gene_binding_counts.tsv"
rm "$OUT/all_genes.tmp" "$OUT/counts.tmp"

awk -v m="$MIN_LINES" 'NR>1 && $2>=m {print $1}' "$OUT/gene_binding_counts.tsv" > "$OUT/p53_bound_genes.txt"
echo "== p53-bound genes (bound in >= $MIN_LINES of 3 lines): $(wc -l < "$OUT/p53_bound_genes.txt")"

# ---- 4. Sanity check: classic p53 targets should be on the list ----------------------
echo "== Known p53 targets present? (expect most of these)"
for g in CDKN1A MDM2 BBC3 ZMAT3 RRM2B SESN1 TP53I3 GADD45A; do
  if grep -qx "$g" "$OUT/p53_bound_genes.txt"; then echo "  $g: yes"; else echo "  $g: no"; fi
done
