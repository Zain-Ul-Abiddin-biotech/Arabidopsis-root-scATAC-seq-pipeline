# scATAC-seq Quality Control Report
**Sample:** Control1
**Date:** 2026-07-11
**Signac version:** 1.17.1
**Seurat version:** 5.5.1

## 1. Cell Counts
- Cells before QC: **6684**
- Cells after QC : **2361**
- Retention rate : **35.3%**
  - Target: >70%
  - Status: ✗ FAIL

## 2. QC Metrics (post‑filtering)
### TSS enrichment 
- Median: **1.17** (Q1 = 1.07, Q3 = 1.32)
  - Target: >1.5
  - Status: ✗ FAIL

### Nucleosome signal
- Median: **0.83** (Q1 = 0.7, Q3 = 0.95)
  - Target: <1.5
  - Status: ✓ PASS

### nCount_peaks (fragments in peaks)
- Median: **2535** (Q1 = 1669, Q3 = 4060)

### Minimum number of cells after QC
- Your cells: **2361**
  - Target: >500
  - Status: ✓ PASS

## 3. Overall Quality Assessment
**Overall verdict:** ✗ DATA QUALITY IS SUBOPTIMAL

### Recommendations
- Retention is below 70%. Consider relaxing QC thresholds or check sample quality.
- TSS enrichment is low. This usually indicates poor transposition or degraded chromatin. Check your nuclei isolation and library prep.


## 4. Output Files
- **Seurat object (final):** `control1_atac_final.rds`
- **Cell table (CSV):** `control1_atac_cells.csv`
- **QC plots:** `QC_violin.png`, `QC_density.png`
- **UMAP plots:** `UMAP_clusters.png`, `UMAP_celltype.png`
- **Marker plots:** `markers_featureplot.png`
- **Coverage plots:** `coverage_topDACR.png`, `coverage_WOX5.png`

## 5. Troubleshooting
If you need to improve QC, refer to the **scATAC_QC_troubleshooting.md** guide. Key steps:
- Verify chromosome naming in fragment file and GTF.
- Check fragment size distribution for nucleosome ladder.
- Adjust MACS2 parameters (`--shift`, `--extsize`).
- Modify QC thresholds based on data distributions (see violin plots).
- Ensure `fragtk` is installed for efficient QC.

---
**Report generated:** 2026-07-11 23:47:42.035616
**Pipeline script:** `06_signac_atacqc_analysis.R`
**Output directory:** /home/zain/Desktop/Project/atac_seq/control1
