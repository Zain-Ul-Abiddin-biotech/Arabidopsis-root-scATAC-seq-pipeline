#!/usr/bin/env bash
# ============================================================================
# 02_build_fragments_chromap.sh   — STEP 2 of 5  (ATAC fragment pipeline)
# ----------------------------------------------------------------------------
# WHAT IT DOES
#   Aligns the 3 FASTQ reads from step 1 with chromap (--preset atac) and
#   writes a Signac-ready fragments file:  <SAMPLE>_fragments.tsv.gz (+ .tbi)
#
# WHY chromap
#   chromap is a light, pure-CPU aligner purpose-built for 10x ATAC: it does
#   alignment + barcode correction + fragment generation in one pass, no GPU,
#   runs comfortably on an 8-core box. (cellranger-arc is the paper-exact
#   alternative but is far heavier and license-gated — see note at bottom.)
#
# INSTALL — chromap + samtools + htslib live in the atac-frag env from step 1:
#   micromamba create -n atac-frag -c bioconda -c conda-forge \
#              sra-tools chromap samtools htslib
#
# INPUTS (already present):
#   - genome FASTA  : data_raw/ref/Arabidopsis_thaliana.TAIR10.dna.toplevel.fa
#   - chromap index : data_raw/ref/TAIR10.chromap.index   (prebuilt; rebuilt if missing)
#   - ARC whitelist : data_raw/ref/atac_whitelist.txt     (barcode correction)
#
# RUN
#   bash 02_build_fragments_chromap.sh
#
# TO RUN A DIFFERENT SAMPLE: change SAMPLE in the CONFIG block only.
# ============================================================================
set -euo pipefail

# ------------------------------- CONFIG -------------------------------------
SAMPLE="Control1"                 # <-- must match the sample name used in step 1
PROJECT="/home/zain/Desktop/Project"
REF="$PROJECT/data_raw/ref"
GENOME="$REF/Arabidopsis_thaliana.TAIR10.dna.toplevel.fa"
INDEX="$REF/TAIR10.chromap.index"
WL="$REF/atac_whitelist.txt"      # 10x ARC v1 ATAC barcode whitelist (uncompressed)
ATAC="$PROJECT/data_raw/atac_fastq"       # where step 1 wrote the FASTQ
OUT="$PROJECT/data_raw/atac_fragments"    # fragments destination
THREADS=8
# ----------------------------------------------------------------------------

# self-activate the atac-frag tool env
ATAC_FRAG_BIN="/home/zain/.claude-science/conda/envs/atac-frag/bin"
if [ -x "$ATAC_FRAG_BIN/chromap" ]; then
  export PATH="$ATAC_FRAG_BIN:$PATH"
else
  echo "ERROR: atac-frag env not found at $ATAC_FRAG_BIN"
  echo "  Create it:  micromamba create -n atac-frag -c bioconda -c conda-forge sra-tools chromap samtools htslib"
  exit 1
fi

mkdir -p "$OUT"
d="$ATAC/$SAMPLE"
R1="$d/${SAMPLE}_S1_L001_R1_001.fastq.gz"
R2="$d/${SAMPLE}_S1_L001_R2_001.fastq.gz"   # barcode read
R3="$d/${SAMPLE}_S1_L001_R3_001.fastq.gz"
for f in "$R1" "$R2" "$R3"; do
  [ -f "$f" ] || { echo "ERROR: missing $f  (run step 1 first)"; exit 1; }
done

# ---- build the chromap index once (skip if present) ------------------------
if [ ! -f "$INDEX" ]; then
  echo "===== building chromap index (one time) ====="
  chromap -i -r "$GENOME" -o "$INDEX"
fi

# ---- barcode whitelist (optional but recommended) --------------------------
wl_arg=""
if [ -f "$WL" ]; then
  wl_arg="--barcode-whitelist $WL"
else
  echo "NOTE: whitelist $WL not found -> proceeding WITHOUT barcode correction."
fi

# ---- align -> fragments ----------------------------------------------------
echo "===== chromap: $SAMPLE ====="
chromap --preset atac -t "$THREADS" \
  -x "$INDEX" -r "$GENOME" \
  -1 "$R1" -2 "$R3" -b "$R2" \
  $wl_arg \
  -o "$OUT/${SAMPLE}_fragments.tsv"

# ---- bgzip + tabix -> Signac-ready -----------------------------------------
bgzip -f "$OUT/${SAMPLE}_fragments.tsv"
tabix -p bed "$OUT/${SAMPLE}_fragments.tsv.gz"

echo ""
echo "STEP 2 DONE:"
ls -lh "$OUT/${SAMPLE}_fragments.tsv.gz"*
echo ">>> Next: 03_peak_calling_macs2.sh"

# ============================================================================
# PATH B (paper-exact, optional): cellranger-arc 2.0.2
#   Needs the GEX FASTQ too + a free 10x license (time-signed download link).
#     cellranger-arc mkref --config=TAIR10.config     # non_nuclear: [Mt, Pt]
#     cellranger-arc count --id=$SAMPLE --reference=TAIR10 \
#          --libraries=${SAMPLE}_libraries.csv --localcores=8 --localmem=20
#   -> outs/atac_fragments.tsv.gz
# ============================================================================
