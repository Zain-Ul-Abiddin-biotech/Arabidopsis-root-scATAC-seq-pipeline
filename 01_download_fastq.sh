#!/usr/bin/env bash
# ============================================================================
# 01_download_fastq.sh   — STEP 1 of 5  (ATAC fragment pipeline)
# ----------------------------------------------------------------------------
# WHAT IT DOES
#   Downloads one 10x multiome scATAC library from SRA and writes the THREE
#   FASTQ reads that chromap needs, named in cellranger-arc convention:
#     R1 = genomic (50bp)   R2 = 16bp CELL BARCODE   R3 = genomic (50bp)
#
# WHY SRA (not ENA fastq)
#   ENA's hosted _1/_2 files DROP the 16bp barcode read -> cells can't be
#   assigned. The SRA .sra keeps every read; fasterq-dump --include-technical
#   recovers the barcode read. This is essential for single-cell ATAC.
#
# INSTALL (one time) — recreate the tool env if it was removed:
#   micromamba create -n atac-frag -c bioconda -c conda-forge \
#              sra-tools chromap samtools htslib
#
# RUN
#   bash 01_download_fastq.sh
#
# TO RUN A DIFFERENT SAMPLE: change SAMPLE and SRR in the CONFIG block only.
# ============================================================================
set -euo pipefail

# ------------------------------- CONFIG -------------------------------------
SAMPLE="Control1"                 # <-- sample name (used for output folder + file prefix)
SRR="SRR24921616"                 # <-- SRA run accession for THIS sample
PROJECT="/home/zain/Desktop/Project"
OUT="$PROJECT/data_raw/atac_fastq"        # FASTQ destination
THREADS=8
#   Sample -> SRR map for this study (for reference):
#     Control1 = SRR24921616   Control2 = SRR24921615
#     Case1    = SRR24921614   Case2    = SRR24921613
# ----------------------------------------------------------------------------

# self-activate the atac-frag tool env so prefetch/fasterq-dump are on PATH
ATAC_FRAG_BIN="/home/zain/.claude-science/conda/envs/atac-frag/bin"
if [ -x "$ATAC_FRAG_BIN/fasterq-dump" ]; then
  export PATH="$ATAC_FRAG_BIN:$PATH"
else
  echo "ERROR: atac-frag env not found at $ATAC_FRAG_BIN"
  echo "  Create it:  micromamba create -n atac-frag -c bioconda -c conda-forge sra-tools chromap samtools htslib"
  exit 1
fi

mkdir -p "$OUT/$SAMPLE" "$OUT/sra"
cd "$OUT"

# ---- STAGE 0: GATE — confirm the 16bp barcode read exists (seconds) --------
echo "===== STAGE 0: barcode-read check for $SRR ====="
fasterq-dump --split-files --include-technical -X 8 -O /tmp/bc_check "$SRR" || true
for f in /tmp/bc_check/${SRR}*; do
  len=$(sed -n '2p' "$f" | tr -d '\n' | wc -c)
  echo "  $(basename "$f") : read length = ${len} bp"
done
echo ">>> Expect THREE files ~50/~16/~50 bp. If only two ~50bp reads -> barcode"
echo "    missing, STOP (Ctrl-C). Sleeping 12s..."
sleep 12
rm -rf /tmp/bc_check

# ---- STAGE 1: download + dump all reads ------------------------------------
echo "===== STAGE 1: download $SAMPLE ($SRR) ====="
prefetch --max-size 40g -O "$OUT/sra" "$SRR"
fasterq-dump --split-files --include-technical --threads "$THREADS" \
             -O "$OUT/$SAMPLE" "$OUT/sra/$SRR/$SRR.sra"

# ---- STAGE 2: identify reads by length and rename to cellranger-arc names ---
# The SHORT read (<=30bp) is the barcode -> R2; the two long reads -> R1, R3.
cd "$OUT/$SAMPLE"
declare -a longs=(); short=""
for f in ${SRR}_*.fastq; do
  L=$(sed -n '2p' "$f" | tr -d '\n' | wc -c)
  if [ "$L" -le 30 ]; then short="$f"; else longs+=("$f"); fi
done
gzip -f "${longs[0]}" && mv "${longs[0]}.gz" "${SAMPLE}_S1_L001_R1_001.fastq.gz"
gzip -f "$short"      && mv "${short}.gz"     "${SAMPLE}_S1_L001_R2_001.fastq.gz"
gzip -f "${longs[1]}" && mv "${longs[1]}.gz" "${SAMPLE}_S1_L001_R3_001.fastq.gz"
cd "$OUT"; rm -rf "$OUT/sra/$SRR"

echo ""
echo "STEP 1 DONE. FASTQ for $SAMPLE:"
ls -lh "$OUT/$SAMPLE/${SAMPLE}_S1_L001_R"*_001.fastq.gz
echo ">>> Next: 02_build_fragments_chromap.sh"
