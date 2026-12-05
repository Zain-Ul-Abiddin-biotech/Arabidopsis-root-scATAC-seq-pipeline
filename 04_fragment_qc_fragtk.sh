#!/usr/bin/env bash
# ============================================================================
# 04_fragment_qc_fragtk.sh   — STEP 4 of 5  (ATAC fragment pipeline)
# ----------------------------------------------------------------------------
# WHAT IT DOES
#   Runs fragtk QC on the fragments file (step 2) to compute per-barcode
#   fragment-level quality metrics (fragment counts, TSS/gene-body enrichment
#   from the GTF). Output: <SAMPLE>_fragtk_qc.tsv  (one row per barcode)
#   This TSV feeds the Signac script (step 5) as an extra QC table.
#
# WHY fragtk (not just Signac)
#   fragtk is a fast Rust tool that reads the fragments.tsv.gz directly and
#   summarises barcode quality WITHOUT loading everything into R first — handy
#   for a quick pass/fail read before the heavier Signac object is built.
#   It does NOT align or build fragments (that was step 2, chromap); it only
#   QCs an existing fragments file.
#
# INSTALL — fragtk is a prebuilt Rust binary in the project:
#   /home/zain/Desktop/Project/installers/fragtk/bin/fragtk    (v1.6.0)
#   To rebuild from source (needs rust+cargo+cmake, e.g. env `rusttools`):
#     cargo install --path <fragtk_src> --root <dest>
#
# RUN
#   bash 04_fragment_qc_fragtk.sh
#
# TO RUN A DIFFERENT SAMPLE: change SAMPLE in the CONFIG block only.
# ============================================================================
set -euo pipefail

# ------------------------------- CONFIG -------------------------------------
SAMPLE="Control1"                 # <-- must match the sample name used earlier
PROJECT="/home/zain/Desktop/Project"
FRAG="$PROJECT/data_raw/atac_fragments/${SAMPLE}_fragments.tsv.gz"
GTF="$PROJECT/data_raw/ref/Arabidopsis_thaliana.TAIR10.57.gtf.gz"
OUT="$PROJECT/atac_seq/$SAMPLE"
FRAGTK="/home/zain/Desktop/Project/installers/fragtk/bin/fragtk"
# ----------------------------------------------------------------------------

[ -x "$FRAGTK" ] || { echo "ERROR: fragtk not at $FRAGTK"; exit 1; }
[ -f "$FRAG" ]   || { echo "ERROR: fragments not found: $FRAG (run step 2 first)"; exit 1; }
[ -f "$GTF" ]    || { echo "ERROR: GTF not found: $GTF"; exit 1; }
mkdir -p "$OUT"

OUTFILE="$OUT/${SAMPLE}_fragtk_qc.tsv"
echo "===== fragtk qc: $SAMPLE ====="
# -f fragments  -g GTF (gene annotation for enrichment)  -o output table
"$FRAGTK" qc -f "$FRAG" -g "$GTF" -o "$OUTFILE"

echo ""
echo "STEP 4 DONE. Per-barcode QC table:"
ls -lh "$OUTFILE"
echo "  barcodes summarised: $(( $(wc -l < "$OUTFILE") - 1 ))"
echo ">>> Next: 05_signac_analysis.R"
