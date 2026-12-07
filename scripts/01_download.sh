#!/usr/bin/env bash
# =============================================================================
# 01_download.sh — Download every input file used by the pipeline.
#
# Inputs  : none (everything comes from public URLs)
# Outputs : data/raw/
#   - SRX2060919.10.bed, SRX2060922.10.bed, SRX2060925.10.bed
#       p53 ChIP-seq peaks (Nutlin-treated HCT116, MCF7, SJSA; GEO GSE86164,
#       Andrysik et al. 2017) re-processed by ChIP-Atlas on hg38 (MACS2, q < 1e-10)
#   - gencode.v44.basic.annotation.gtf.gz   gene annotation (hg38) to get TSSs
#   - CRISPRGeneEffect.csv, Model.csv, OmicsSomaticMutations.csv,
#     CRISPRInferredCommonEssentials.csv    DepMap Public 26Q3
#   - download_log.tsv                      what was downloaded, when, md5
#
# Run from the repository root:   bash scripts/01_download.sh
# Re-running is safe: files that already exist are skipped.
# Disk needed: ~1 GB (the DepMap gene-effect matrix is the largest file).
# =============================================================================
set -euo pipefail

# ---- Parameters (change here, not further down) -----------------------------
# ChIP-Atlas peak-call threshold: "05" = q<1e-05, "10" = q<1e-10, "20" = q<1e-20.
# We use 10: stricter than the default 05 to reduce noise (the MCF7 Nutlin
# sample has >30,000 peaks at 05), but not so strict that weaker real sites vanish.
PEAK_Q="10"
# p53 ChIP-seq, Nutlin-treated samples (SRA experiment IDs from GEO GSE86164)
CHIP_SAMPLES=("SRX2060919" "SRX2060922" "SRX2060925")   # HCT116, MCF7, SJSA
GENCODE_URL="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.basic.annotation.gtf.gz"
DEPMAP_RELEASE="DepMap Public 26Q3"
DEPMAP_FILES=("CRISPRGeneEffect.csv" "Model.csv" "OmicsSomaticMutations.csv" "CRISPRInferredCommonEssentials.csv")
DEPMAP_INDEX_URL="https://depmap.org/portal/api/download/files"   # CSV: release,release_date,filename,url,md5_hash

RAW="data/raw"
mkdir -p "$RAW"
LOG="$RAW/download_log.tsv"
[[ -f "$LOG" ]] || printf "file\tsource\tdate\tmd5\n" > "$LOG"

# download URL OUTFILE : fetch a file unless it already exists
download () {
  local url="$1" out="$2"
  if [[ -s "$out" ]]; then
    echo "  [skip] $out already exists"
  else
    echo "  [get ] $out"
    curl -L --fail --retry 3 -o "$out.part" "$url"
    mv "$out.part" "$out"
    printf "%s\t%s\t%s\t%s\n" "$(basename "$out")" "${url%%\?*}" "$(date -u +%F)" "$(md5sum "$out" | cut -d' ' -f1)" >> "$LOG"
  fi
}

# ---- 1. p53 ChIP-seq peaks from ChIP-Atlas -----------------------------------
echo "== ChIP-Atlas p53 peaks (hg38, q < 1e-${PEAK_Q})"
for id in "${CHIP_SAMPLES[@]}"; do
  download "https://chip-atlas.dbcls.jp/data/hg38/eachData/bed${PEAK_Q}/${id}.${PEAK_Q}.bed" "$RAW/${id}.${PEAK_Q}.bed"
done

# ---- 2. GENCODE gene annotation (hg38, same build as the peaks) --------------
echo "== GENCODE v44 basic annotation"
download "$GENCODE_URL" "$RAW/$(basename "$GENCODE_URL")"

# ---- 3. DepMap files ----------------------------------------------------------
# DepMap publishes an index of all files with a download URL and md5 checksum.
# We look up each file for the pinned release, download it, and check the md5.
echo "== DepMap ($DEPMAP_RELEASE)"
INDEX="$RAW/depmap_file_index.csv"
is_index () { head -1 "$1" 2>/dev/null | grep -q '^release,'; }   # real index starts with this header

# depmap.org sits behind a "verify you are human" browser check (Cloudflare), so
# a script often receives that web page instead of the index. Throw such a page away.
if [[ -f "$INDEX" ]] && ! is_index "$INDEX"; then rm "$INDEX"; fi
if [[ ! -f "$INDEX" ]]; then
  curl -sL --retry 2 -o "$INDEX.part" "$DEPMAP_INDEX_URL" || true
  if is_index "$INDEX.part"; then mv "$INDEX.part" "$INDEX"; else rm -f "$INDEX.part"; fi
fi

if [[ ! -f "$INDEX" ]]; then
  # No index: fine if the user already placed the four files by hand, otherwise explain.
  missing=0; for f in "${DEPMAP_FILES[@]}"; do [[ -s "$RAW/$f" ]] || missing=1; done
  if [[ $missing -eq 0 ]]; then
    echo "  [warn] DepMap files present but no index -> md5 check skipped"
    echo "Done. Files in $RAW:"; ls -lh "$RAW"; exit 0
  fi
  cat >&2 <<EOF

ERROR: depmap.org blocked the automated download with a browser check.
Do this once, by hand:
  1. In a web browser, open  $DEPMAP_INDEX_URL
     (complete the check if one appears). It downloads a CSV of ~600 KB.
  2. Upload that CSV to  $RAW/  and name it  depmap_file_index.csv
  3. Re-run:  bash scripts/01_download.sh
     (the large DepMap files then download directly from Google storage)
Or download ${DEPMAP_FILES[*]}
for '$DEPMAP_RELEASE' from https://depmap.org/portal/data_page/ into $RAW/.
EOF
  exit 1
fi

for f in "${DEPMAP_FILES[@]}"; do
  # Index columns: release,release_date,filename,url,md5_hash.
  # The URL may contain commas in theory, so take url = fields 4..NF-1, md5 = last field.
  line=$(awk -F',' -v rel="$DEPMAP_RELEASE" -v fn="$f" '$1==rel && $3==fn {print; exit}' "$RAW/depmap_file_index.csv")
  if [[ -z "$line" ]]; then
    echo "ERROR: $f not found for '$DEPMAP_RELEASE' in the DepMap index." >&2; exit 1
  fi
  url=$(echo "$line" | awk -F',' '{u=$4; for(i=5;i<NF;i++) u=u","$i; print u}')
  md5=$(echo "$line" | awk -F',' '{print $NF}' | tr -d '\r')
  download "$url" "$RAW/$f"
  # Verify the file is intact
  got=$(md5sum "$RAW/$f" | cut -d' ' -f1)
  if [[ "$got" != "$md5" ]]; then
    echo "ERROR: md5 mismatch for $f (expected $md5, got $got). Delete it and re-run." >&2; exit 1
  fi
  echo "  [ok  ] md5 verified for $f"
done

echo "Done. Files in $RAW:"; ls -lh "$RAW"
