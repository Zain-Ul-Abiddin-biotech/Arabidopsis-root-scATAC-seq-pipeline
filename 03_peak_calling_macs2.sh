#!/usr/bin/env bash
# ============================================================================
# 03_peak_calling_macs2.sh   — STEP 3 of 5  (ATAC fragment pipeline)
# ----------------------------------------------------------------------------
# WHAT IT DOES
#   Calls accessible-chromatin peaks from the fragments file (step 2) with
#   MACS2, tuned for Arabidopsis + ATAC cut-site counting. Output:
#     <SAMPLE>_peaks.narrowPeak   (BED6+4, used later by Signac FRiP/FeatureMatrix)
#
# WHY these MACS2 settings for plant ATAC
#   -f BED           : treat each fragment END as a Tn5 cut site
#   -g 1.19e8        : Arabidopsis effective genome size (~119 Mb), NOT hs/mm
#   --nomodel        : ATAC has no ChIP shifting model to build
#   --shift -100 --extsize 200 : centre a 200bp window on each cut site
#   --keep-dup all   : duplicates already handled upstream; keep signal
#   -q 0.05          : FDR cutoff
#
# NOTE ON MACS2 vs MACS3
#   Installed here is MACS2 2.2.9.1 (env: macs). MACS3 uses the SAME options
#   above and the SAME output; if you prefer MACS3, `pip install macs3` and
#   replace `macs2` with `macs3` — nothing else changes.
#
# INSTALL — MACS2 is in the `macs` conda env:
#   micromamba create -n macs -c bioconda -c conda-forge macs2
#
# RUN
#   bash 03_peak_calling_macs2.sh
#
# TO RUN A DIFFERENT SAMPLE: change SAMPLE in the CONFIG block only.
# ============================================================================
set -euo pipefail

# ------------------------------- CONFIG -------------------------------------
SAMPLE="Control1"                 # <-- must match the sample name used earlier
PROJECT="/home/zain/Desktop/Project"
FRAG="$PROJECT/data_raw/atac_fragments/${SAMPLE}_fragments.tsv.gz"
OUT="$PROJECT/atac_seq/$SAMPLE/macs2"     # peak output folder
GENOME_SIZE="1.19e8"              # Arabidopsis effective genome size
QVAL="0.05"
MACS2_BIN="/home/zain/.claude-science/conda/envs/macs/bin/macs2"
# ----------------------------------------------------------------------------

[ -x "$MACS2_BIN" ] || { echo "ERROR: macs2 not at $MACS2_BIN. Create env: micromamba create -n macs -c bioconda -c conda-forge macs2"; exit 1; }
[ -f "$FRAG" ] || { echo "ERROR: fragments not found: $FRAG (run step 2 first)"; exit 1; }
mkdir -p "$OUT"

echo "===== MACS2 peak calling: $SAMPLE ====="
# MACS2 reads the fragments file directly as BED (each line = one fragment,
# both ends are Tn5 cut sites). gzip is fine — MACS2 auto-detects it.
"$MACS2_BIN" callpeak \
  -t "$FRAG" \
  -f BED \
  -g "$GENOME_SIZE" \
  --nomodel --shift -100 --extsize 200 \
  --keep-dup all \
  -q "$QVAL" \
  -n "$SAMPLE" \
  --outdir "$OUT" \
  2> "$OUT/${SAMPLE}_macs2.log"

echo ""
echo "STEP 3 DONE. Peaks:"
np="$OUT/${SAMPLE}_peaks.narrowPeak"
ls -lh "$np"
echo "  peaks called: $(wc -l < "$np")"
echo ">>> Next: 04_fragment_qc_fragtk.sh"
