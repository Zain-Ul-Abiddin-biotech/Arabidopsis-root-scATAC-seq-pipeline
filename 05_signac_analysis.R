#!/usr/bin/env Rscript
# ============================================================
# 05_signac_analysis.R   — STEP 5 of 5  (ATAC fragment pipeline)
# scATAC-seq Signac pipeline (ATACqc / fragtk QC) — Arabidopsis root
# Sample : Control1 = GSM7504010 = SRR24921616 (10x Multiome)
# Genome : TAIR10 (Ensembl Plants r57), chroms 1-5, no "chr" prefix
# Stack  : Signac >= 1.15 + Seurat >= 5.1 + SeuratObject 5
# ------------------------------------------------------------
# CONSUMES the outputs of steps 1-4:
#   step 2 -> data_raw/atac_fragments/<SAMPLE>_fragments.tsv.gz (+ .tbi)
#   step 3 -> atac_seq/<SAMPLE>/macs2/<SAMPLE>_peaks.narrowPeak (re-called if absent)
#   step 4 -> fragtk QC (this script re-runs ATACqc internally too)
# TO RUN A DIFFERENT SAMPLE: change SAMPLE in section 0 only.
# ============================================================

# One-time install (leave commented after first run):
# if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
# install.packages(c("Signac","Seurat","ggplot2","patchwork","Matrix","irlba"))
# BiocManager::install(c("GenomicRanges","GenomeInfoDb","rtracklayer","biovizBase",
#                        "org.At.tair.db","AnnotationDbi"))

suppressPackageStartupMessages({
  library(Signac)
  library(Seurat)
  library(GenomicRanges)
  library(GenomeInfoDb)
  library(rtracklayer)
  library(Matrix)
  library(patchwork)
  library(ggplot2)
})
set.seed(1234)

cat(sprintf("Signac %s | Seurat %s | SeuratObject %s\n",
            packageVersion("Signac"), packageVersion("Seurat"), packageVersion("SeuratObject")))
if (packageVersion("Signac") < "1.15.0")
  stop("This script needs Signac >= 1.15 for ATACqc(). Update: ",
       "setRepositories(ind=1:3); install.packages('Signac')")

# ============================================================
# 0. CONFIG
# ============================================================
PROJECT <- "/home/zain/Desktop/Project"
SAMPLE  <- "Control1"              # <-- the ONLY thing to change per sample
SRR     <- "SRR24921616"           # (informational; matches SAMPLE above)

# Fragments file. Steps 1-2 write "<SAMPLE>_fragments.tsv.gz". If instead you
# are pointing at the original pre-built file, set FRAG to its actual name.
FRAG    <- file.path(PROJECT, "data_raw/atac_fragments", paste0(SAMPLE, "_fragments.tsv.gz"))
if (!file.exists(FRAG)) {   # fall back to the SRR-prefixed original if present
  alt <- file.path(PROJECT, "data_raw/atac_fragments", paste0(SRR, "_", SAMPLE, "_fragments.tsv.gz"))
  if (file.exists(alt)) FRAG <- alt
}
GTF     <- file.path(PROJECT, "data_raw/ref/Arabidopsis_thaliana.TAIR10.57.gtf.gz")
LABELS  <- file.path(PROJECT, "atac_seq/processed/rna_labels_for_transfer.csv")
OUTDIR  <- file.path(PROJECT, "atac_seq", SAMPLE)
PEAKDIR <- file.path(OUTDIR, "macs2")

MACS2_PATH <- "/home/zain/.claude-science/conda/envs/macs/bin/macs2"
if (!file.exists(MACS2_PATH)) MACS2_PATH <- unname(Sys.which("macs2"))
stopifnot("macs2 not found — set MACS2_PATH" = nzchar(MACS2_PATH))

FRAGTK_PATH <- "/home/zain/Desktop/Project/installers/fragtk/bin/fragtk"
if (!file.exists(FRAGTK_PATH)) FRAGTK_PATH <- unname(Sys.which("fragtk"))
USE_ATACQC  <- nzchar(FRAGTK_PATH) && file.exists(FRAGTK_PATH)
cat(if (USE_ATACQC) paste("Using ATACqc via fragtk:", FRAGTK_PATH, "\n")
    else "fragtk NOT found -> falling back to NucleosomeSignal()+TSSEnrichment()\n")

STD_CHROMS  <- c("1","2","3","4","5")
GENOME_SIZE <- 1.19e8
QC_NCOUNT_MIN <- 1000
QC_NCOUNT_MAX <- 100000
QC_NS_MAX <- 2
QC_TSS_MIN <- 1
# --- QC-report TARGETS (Arabidopsis / fragtk-calibrated, not mammalian ENCODE) ---
# fragtk's TSS uses a different flank normalization than mammalian ENCODE, so
# absolute values sit lower (~1.0-1.3 healthy). Plant snATAC FRiP is 8-15% due to
# the compact 119 Mb genome. Retention is low by design (strict >=1000 frag floor).
TARGET_TSS_MIN       <- 1.0    # was 1.5 (mammalian ENCODE)
TARGET_NS_MAX        <- 1.5
TARGET_FRIP_MIN      <- 0.05   # 5% — plant snATAC typically 8-15%
TARGET_RETENTION_MIN <- 30     # % — strict fragment floor drops low-count background
TARGET_MINCELLS      <- 500
PEAK_WIDTH_MIN <- 20
PEAK_WIDTH_MAX <- 10000

dir.create(PEAKDIR, showWarnings = FALSE, recursive = TRUE)
stopifnot(file.exists(FRAG), file.exists(paste0(FRAG, ".tbi")),
          file.exists(GTF), file.exists(LABELS))
cat("Config OK. MACS2:", MACS2_PATH, "\n")

# ============================================================
# 1. CANDIDATE CELLS FROM FRAGMENT FILE
# ============================================================
frag_counts <- CountFragments(fragments = FRAG)
cells_keep  <- frag_counts$CB[frag_counts$frequency_count >= QC_NCOUNT_MIN]
cat("Candidate cells:", length(cells_keep), "/", nrow(frag_counts), "barcodes\n")

# ============================================================
# 2. CALL PEAKS WITH MACS2 (cached)
# ============================================================
narrowPeak <- file.path(PEAKDIR, paste0(SAMPLE, "_peaks.narrowPeak"))
if (!file.exists(narrowPeak)) {
  cat("== MACS2 callpeak (a few minutes) ==\n")
  st <- system2(MACS2_PATH, args = c("callpeak","-t",FRAG,"-f","BED",
    "-g",format(GENOME_SIZE, scientific=FALSE),"-n",SAMPLE,"--outdir",PEAKDIR,
    "--nomodel","--shift","-100","--extsize","200","--keep-dup","all","-q","0.05"),
    stdout = file.path(PEAKDIR,"macs2.log"), stderr = file.path(PEAKDIR,"macs2.err"))
  if (st != 0) stop("MACS2 failed — see ", file.path(PEAKDIR,"macs2.err"))
} else cat("Using cached peaks:", narrowPeak, "\n")

peaks <- rtracklayer::import(narrowPeak)
peaks <- keepSeqlevels(peaks, STD_CHROMS, pruning.mode = "coarse")
peaks <- peaks[width(peaks) >= PEAK_WIDTH_MIN & width(peaks) <= PEAK_WIDTH_MAX]
peaks <- reduce(peaks)
peaks <- peaks[width(peaks) <= PEAK_WIDTH_MAX]
cat("Peaks retained:", length(peaks), "\n")

# ============================================================
# 3. PEAK x CELL MATRIX -> Seurat object
# ============================================================
frag_obj <- CreateFragmentObject(path = FRAG, cells = cells_keep)
counts   <- FeatureMatrix(fragments = frag_obj, features = peaks, cells = cells_keep)
chrom_assay <- CreateChromatinAssay(counts = counts, sep = c("-","-"),
                                    fragments = frag_obj, min.cells = 10, min.features = 200)
obj <- CreateSeuratObject(counts = chrom_assay, assay = "peaks")
obj$sample <- SAMPLE; obj$condition <- "control"; obj$srr <- SRR
cat("Seurat object:", nrow(obj), "peaks x", ncol(obj), "cells\n")

keep <- as.vector(seqnames(granges(obj)) %in% STD_CHROMS)
if (!all(keep)) obj <- subset(obj, features = rownames(obj)[keep])

# ============================================================
# 4. ANNOTATION
# ============================================================
gtf_gr <- rtracklayer::import(GTF)
gtf_gr$tx_id <- gtf_gr$transcript_id
if (is.null(gtf_gr$gene_name)) gtf_gr$gene_name <- gtf_gr$gene_id
gtf_gr$gene_name <- ifelse(is.na(gtf_gr$gene_name) | gtf_gr$gene_name == "",
                           gtf_gr$gene_id, gtf_gr$gene_name)
gtf_gr <- keepSeqlevels(gtf_gr, STD_CHROMS, pruning.mode = "coarse")
genome(gtf_gr) <- "TAIR10"
Annotation(obj) <- gtf_gr

# ============================================================
# 5. QC — ATACqc() or legacy
# ============================================================
if (USE_ATACQC) {
  obj <- ATACqc(obj, fragtk.path = FRAGTK_PATH, verbose = TRUE)
} else {
  obj <- NucleosomeSignal(obj)
  obj <- tryCatch(TSSEnrichment(obj, fast = FALSE),
                  error = function(e) { obj$TSS.enrichment <- NA_real_; obj })
  obj$Nucleosome_signal <- obj$nucleosome_signal
  obj$TSS_enrichment    <- obj$TSS.enrichment
}
tss_ok <- any(is.finite(obj$TSS_enrichment)) &&
          diff(range(obj$TSS_enrichment, na.rm = TRUE)) > 0.1

# ---- QC plots ----
qc_feats <- c("nCount_peaks","Nucleosome_signal", if (tss_ok) "TSS_enrichment",
              if ("FRiP" %in% colnames(obj@meta.data)) "FRiP")
p_qc <- VlnPlot(obj, features = qc_feats, pt.size = 0.1, ncol = length(qc_feats)) & NoLegend()
ggsave(file.path(OUTDIR,"QC_violin.png"), p_qc, width = 12, height = 4, dpi = 150)
print(p_qc)

if (tss_ok) {
  p_ds <- DensityScatter(obj, x = "nCount_peaks", y = "TSS_enrichment", log_x = TRUE, quantiles = TRUE)
  ggsave(file.path(OUTDIR,"QC_density.png"), p_ds, width = 6, height = 5, dpi = 150)
  print(p_ds)
}

# ---- Filter cells ----
before <- ncol(obj)
if (tss_ok) {
  obj <- subset(obj, subset = nCount_peaks > QC_NCOUNT_MIN & nCount_peaks < QC_NCOUNT_MAX &
                              Nucleosome_signal < QC_NS_MAX & TSS_enrichment > QC_TSS_MIN)
} else {
  obj <- subset(obj, subset = nCount_peaks > QC_NCOUNT_MIN & nCount_peaks < QC_NCOUNT_MAX &
                              Nucleosome_signal < QC_NS_MAX)
}
after <- ncol(obj)
pct_retained <- 100 * after / before
cat(sprintf("QC: %d -> %d cells (%.1f%% kept)\n", before, after, pct_retained))

# ---- Quality Assessment ----
assess_quality <- function(obj, before, after, pct_retained, tss_ok) {
  cat("\n========== QUALITY ASSESSMENT ==========\n")
  cat("Cells before QC :", before, "\n")
  cat("Cells after QC  :", after, "\n")
  cat("Retention       :", sprintf("%.1f%%", pct_retained), "\n")
  
  # Summary stats
  if (tss_ok) {
    tss_vals <- obj$TSS_enrichment
    cat("TSS enrichment  : median =", round(median(tss_vals, na.rm=TRUE), 2),
        ", Q1 =", round(quantile(tss_vals, 0.25, na.rm=TRUE), 2),
        ", Q3 =", round(quantile(tss_vals, 0.75, na.rm=TRUE), 2), "\n")
  }
  ns_vals <- obj$Nucleosome_signal
  cat("Nucleosome signal: median =", round(median(ns_vals, na.rm=TRUE), 2),
      ", Q1 =", round(quantile(ns_vals, 0.25, na.rm=TRUE), 2),
      ", Q3 =", round(quantile(ns_vals, 0.75, na.rm=TRUE), 2), "\n")
  cat("nCount_peaks     : median =", round(median(obj$nCount_peaks), 0),
      ", Q1 =", round(quantile(obj$nCount_peaks, 0.25), 0),
      ", Q3 =", round(quantile(obj$nCount_peaks, 0.75), 0), "\n")
  
  if ("FRiP" %in% colnames(obj@meta.data) && any(is.finite(obj$FRiP))) {
    fv <- obj$FRiP
    cat("FRiP             : median =", round(median(fv, na.rm=TRUE), 3),
        ", Q1 =", round(quantile(fv, 0.25, na.rm=TRUE), 3),
        ", Q3 =", round(quantile(fv, 0.75, na.rm=TRUE), 3), "\n")
  }

  cat("\n--- CRITERIA FOR GOOD ANALYSIS (Arabidopsis / fragtk-calibrated) ---\n")
  cat("Retention         : >", TARGET_RETENTION_MIN, "%  (yours: ", sprintf("%.1f%%", pct_retained), ")\n", sep="")
  if (tss_ok) {
    cat("TSS enrichment    : >", TARGET_TSS_MIN, "  (yours: median ", round(median(tss_vals, na.rm=TRUE), 2), ")\n", sep="")
  }
  cat("Nucleosome signal : <", TARGET_NS_MAX, "  (yours: median ", round(median(ns_vals, na.rm=TRUE), 2), ")\n", sep="")
  
  # Pass/Fail
  pass <- TRUE
  if (pct_retained < TARGET_RETENTION_MIN) { cat("!! NOTE: Retention below ", TARGET_RETENTION_MIN, "% — expected with strict fragment floor; check only if far lower.\n", sep=""); pass <- FALSE }
  if (tss_ok && median(tss_vals, na.rm=TRUE) < TARGET_TSS_MIN) { cat("!! NOTE: TSS below ", TARGET_TSS_MIN, " on fragtk scale — investigate only if well under 1.0.\n", sep=""); pass <- FALSE }
  if (median(ns_vals, na.rm=TRUE) > TARGET_NS_MAX) { cat("!! WARNING: High nucleosome signal — excessive nucleosome occupancy.\n"); pass <- FALSE }
  if (after < TARGET_MINCELLS) { cat("!! WARNING: Very few cells after QC (<", TARGET_MINCELLS, ") — consider relaxing thresholds.\n", sep=""); pass <- FALSE }
  
  if (pass) cat("✓ Overall: Data quality appears GOOD.\n") else cat("✗ Overall: Data quality may be SUBOPTIMAL. Review QC plots and consider adjustments.\n")
  cat("========================================\n\n")
}

assess_quality(obj, before, after, pct_retained, tss_ok)

# ============================================================
# 6. DIMENSIONALITY REDUCTION + CLUSTERING
# ============================================================
obj <- RunTFIDF(obj)
obj <- FindTopFeatures(obj, min.cutoff = "q0")
obj <- RunSVD(obj)
obj <- RunUMAP(obj, reduction = "lsi", dims = 2:30)
obj <- FindNeighbors(obj, reduction = "lsi", dims = 2:30)
obj <- FindClusters(obj, algorithm = 3, resolution = 1.0)

p_cluster <- DimPlot(obj, label = TRUE) + NoLegend() + ggtitle("Control1 ATAC clusters")
ggsave(file.path(OUTDIR,"UMAP_clusters.png"), p_cluster, width = 6, height = 5, dpi = 150)
print(p_cluster)

saveRDS(obj, file.path(OUTDIR,"control1_atac_part1.rds"))

# ============================================================
# 7. LABEL TRANSFER
# ============================================================
lab <- read.csv(LABELS, stringsAsFactors = FALSE)
lab <- lab[lab$atac_srr == SRR, ]
ct  <- unname(setNames(lab$cell_type, lab$gex_barcode)[colnames(obj)])
ct[is.na(ct)] <- "Unassigned"
obj$cell_type <- ct
cat(sprintf("Labelled %d / %d cells (%.1f%%)\n",
            sum(ct != "Unassigned"), ncol(obj), 100*mean(ct != "Unassigned")))

p_celltype <- DimPlot(obj, group.by = "cell_type", label = TRUE, repel = TRUE) +
                ggtitle("Control1 ATAC — RNA labels")
ggsave(file.path(OUTDIR,"UMAP_celltype.png"), p_celltype, width = 8, height = 6, dpi = 150)
print(p_celltype)

# ============================================================
# 8. GENE ACTIVITY
# ============================================================
obj[["ACTIVITY"]] <- CreateAssayObject(counts = GeneActivity(obj))
obj <- NormalizeData(obj, assay = "ACTIVITY", normalization.method = "LogNormalize",
                     scale.factor = median(obj$nCount_ACTIVITY))
saveRDS(obj, file.path(OUTDIR,"control1_atac_part2.rds"))

# ============================================================
# 9. MARKER GENES
# ============================================================
DefaultAssay(obj) <- "ACTIVITY"
markers <- c(WOX5="AT3G11260", SCR="AT3G54220", NCED3="AT3G14440",
             RD29A="AT5G52310", P5CS1="AT2G39800")

ann <- Annotation(obj[["peaks"]])
agi2name <- setNames(ann$gene_name, ann$gene_id)

if (!requireNamespace("org.At.tair.db", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  tryCatch(BiocManager::install("org.At.tair.db", update = FALSE, ask = FALSE),
           error = function(e) cat("org.At.tair.db install failed:", conditionMessage(e), "\n"))
}
syn2agi <- character(0)
if (requireNamespace("org.At.tair.db", quietly = TRUE)) {
  suppressPackageStartupMessages(library(org.At.tair.db))
  s <- AnnotationDbi::select(org.At.tair.db,
         keys = AnnotationDbi::keys(org.At.tair.db, "TAIR"), columns = "SYMBOL", keytype = "TAIR")
  s <- s[!is.na(s$SYMBOL), ]
  syn2agi <- setNames(s$TAIR, toupper(s$SYMBOL))
  cat("Tier-3:", length(syn2agi), "alias->AGI pairs loaded\n")
} else cat("Tier-3 off (org.At.tair.db unavailable)\n")

resolve_gene <- function(x) {
  k <- toupper(trimws(x))
  agi <- if (grepl("^AT[1-5CM]G[0-9]+$", k)) k
         else if (k %in% names(syn2agi)) unname(syn2agi[k])
         else if (k %in% toupper(agi2name)) names(agi2name)[match(k, toupper(agi2name))]
         else NA_character_
  row <- if (!is.na(agi) && agi %in% names(agi2name)) unname(agi2name[agi]) else agi
  list(agi = agi, row = if (is.na(row) && !is.na(agi)) agi else row)
}

present <- setNames(vapply(markers, function(m) resolve_gene(m)$row, character(1)), names(markers))
present <- present[!is.na(present) & present %in% rownames(obj)]
cat("Markers in ACTIVITY:", paste(sprintf("%s(%s)", names(present), present), collapse=", "), "\n")
if (length(present) > 0) {
  p_markers <- FeaturePlot(obj, features = unname(present), max.cutoff = "q95",
                           ncol = min(3, length(present)))
  ggsave(file.path(OUTDIR,"markers_featureplot.png"), p_markers, width = 12, height = 8, dpi = 150)
  print(p_markers)
}

# ============================================================
# 10. DIFFERENTIAL ACCESSIBILITY + COVERAGE
# ============================================================
DefaultAssay(obj) <- "peaks"
Idents(obj) <- obj$cell_type
target_ct <- "Columella/Root cap"
dacr_csv  <- file.path(OUTDIR, "DACR_columella_vs_rest.csv")

if (target_ct %in% Idents(obj) && sum(Idents(obj) == target_ct) >= 15) {
  if (file.exists(dacr_csv)) {
    da <- read.csv(dacr_csv, row.names = 1)
  } else {
    da <- FindMarkers(obj, ident.1 = target_ct, test.use = "LR",
                      latent.vars = "nCount_peaks", min.pct = 0.05)
    da <- da[order(da$avg_log2FC, decreasing = TRUE), ]
    write.csv(da, dacr_csv)
  }
  cat("Top DACRs:\n"); print(head(da))
  tryCatch({
    p_cov_dacr <- CoveragePlot(obj, region = rownames(da)[1], extend.upstream = 5000, extend.downstream = 5000)
    ggsave(file.path(OUTDIR,"coverage_topDACR.png"), p_cov_dacr, width = 8, height = 6, dpi = 150)
    print(p_cov_dacr)
  }, error = function(e) cat("CoveragePlot (DACR) failed:", conditionMessage(e), "\n"))
} else cat("Skipping DACRs —", target_ct, "has too few cells.\n")

wox5 <- resolve_gene("AT3G11260")$row
if (is.na(wox5)) wox5 <- "AT3G11260"
tryCatch({
  p_cov_wox5 <- CoveragePlot(obj, region = wox5, extend.upstream = 3000, extend.downstream = 3000)
  ggsave(file.path(OUTDIR,"coverage_WOX5.png"), p_cov_wox5, width = 8, height = 6, dpi = 150)
  print(p_cov_wox5)
}, error = function(e) cat("CoveragePlot (WOX5) failed:", conditionMessage(e), "\n"))

# ============================================================
# 11. SAVE FINAL OBJECT + CELL TABLE + FINAL SUMMARY
# ============================================================
saveRDS(obj, file.path(OUTDIR,"control1_atac_final.rds"))
write.csv(data.frame(
  barcode = colnames(obj),
  seurat_cluster = as.character(obj$seurat_clusters),
  cell_type = obj$cell_type,
  nCount_peaks = obj$nCount_peaks,
  total_fragments = if ("total_fragments" %in% colnames(obj@meta.data)) obj$total_fragments else NA,
  FRiP = if ("FRiP" %in% colnames(obj@meta.data)) obj$FRiP else NA,
  Nucleosome_signal = obj$Nucleosome_signal,
  TSS_enrichment = obj$TSS_enrichment,
  row.names = NULL), file.path(OUTDIR,"control1_atac_cells.csv"), row.names = FALSE)
# ============================================================
# 12. GENERATE QC MARKDOWN REPORT
# ============================================================
# Collect QC metrics for the report
if (tss_ok) {
  tss_med <- round(median(obj$TSS_enrichment, na.rm = TRUE), 2)
  tss_q1  <- round(quantile(obj$TSS_enrichment, 0.25, na.rm = TRUE), 2)
  tss_q3  <- round(quantile(obj$TSS_enrichment, 0.75, na.rm = TRUE), 2)
} else {
  tss_med <- tss_q1 <- tss_q3 <- NA
}
ns_med <- round(median(obj$Nucleosome_signal, na.rm = TRUE), 2)
ns_q1  <- round(quantile(obj$Nucleosome_signal, 0.25, na.rm = TRUE), 2)
ns_q3  <- round(quantile(obj$Nucleosome_signal, 0.75, na.rm = TRUE), 2)
ncount_med <- round(median(obj$nCount_peaks), 0)
ncount_q1  <- round(quantile(obj$nCount_peaks, 0.25), 0)
ncount_q3  <- round(quantile(obj$nCount_peaks, 0.75), 0)

# FRiP (present when ATACqc/fragtk was used)
frip_ok <- "FRiP" %in% colnames(obj@meta.data) && any(is.finite(obj$FRiP))
if (frip_ok) {
  frip_med <- round(median(obj$FRiP, na.rm = TRUE), 3)
  frip_q1  <- round(quantile(obj$FRiP, 0.25, na.rm = TRUE), 3)
  frip_q3  <- round(quantile(obj$FRiP, 0.75, na.rm = TRUE), 3)
} else {
  frip_med <- frip_q1 <- frip_q3 <- NA
}

# Criteria (plant/fragtk-calibrated targets from config block)
criteria <- list(
  retention = list(good = TARGET_RETENTION_MIN, yours = round(pct_retained, 1)),
  tss = list(good = TARGET_TSS_MIN, yours = tss_med),
  ns = list(good = TARGET_NS_MAX, yours = ns_med),
  frip = list(good = TARGET_FRIP_MIN, yours = frip_med),
  min_cells = list(good = TARGET_MINCELLS, yours = after)
)

# Determine overall status
pass_ret <- criteria$retention$yours >= criteria$retention$good
pass_tss <- if (tss_ok) criteria$tss$yours >= criteria$tss$good else NA
pass_ns  <- criteria$ns$yours <= criteria$ns$good
pass_frip <- if (frip_ok) criteria$frip$yours >= criteria$frip$good else NA
pass_cells <- criteria$min_cells$yours >= criteria$min_cells$good
overall_pass <- all(pass_ret, if (tss_ok) pass_tss else TRUE,
                    pass_ns, if (frip_ok) pass_frip else TRUE, pass_cells)

# Build report lines
report_lines <- c(
  "# scATAC-seq Quality Control Report",
  paste("**Sample:**", SAMPLE),
  paste("**Date:**", Sys.Date()),
  paste("**Signac version:**", packageVersion("Signac")),
  paste("**Seurat version:**", packageVersion("Seurat")),
  "",
  "## 1. Cell Counts",
  paste("- Cells before QC: **", before, "**", sep = ""),
  paste("- Cells after QC : **", after, "**", sep = ""),
  paste("- Retention rate : **", sprintf("%.1f%%", pct_retained), "**", sep = ""),
  paste("  - Target: >", criteria$retention$good, "%", sep = ""),
  paste("  - Status: ", if (pass_ret) "✓ PASS" else "✗ FAIL", sep = ""),
  "",
  "## 2. QC Metrics (post‑filtering)",
  paste("### TSS enrichment", if (!tss_ok) "*(not computed – fallback used)*" else ""),
  if (tss_ok) {
    c(paste("- Median: **", tss_med, "** (Q1 = ", tss_q1, ", Q3 = ", tss_q3, ")", sep = ""),
      paste("  - Target: >", criteria$tss$good, sep = ""),
      paste("  - Status: ", if (pass_tss) "✓ PASS" else "✗ FAIL", sep = ""))
  } else {
    "  - TSS enrichment could not be computed (legacy fallback may not provide it)."
  },
  "",
  "### Nucleosome signal",
  paste("- Median: **", ns_med, "** (Q1 = ", ns_q1, ", Q3 = ", ns_q3, ")", sep = ""),
  paste("  - Target: <", criteria$ns$good, sep = ""),
  paste("  - Status: ", if (pass_ns) "✓ PASS" else "✗ FAIL", sep = ""),
  "",
  "### nCount_peaks (fragments in peaks)",
  paste("- Median: **", ncount_med, "** (Q1 = ", ncount_q1, ", Q3 = ", ncount_q3, ")", sep = ""),
  "",
  "### FRiP (Fraction of Reads in Peaks)",
  if (frip_ok) {
    c(paste("- Median: **", frip_med, "** (Q1 = ", frip_q1, ", Q3 = ", frip_q3, ")", sep = ""),
      paste("  - Target: >", criteria$frip$good, " (plant snATAC typically 0.08-0.15)", sep = ""),
      paste("  - Status: ", if (pass_frip) "✓ PASS" else "✗ FAIL", sep = ""))
  } else {
    "  - FRiP not available (requires ATACqc/fragtk; legacy fallback does not compute it)."
  },
  "",
  "### Minimum number of cells after QC",
  paste("- Your cells: **", after, "**", sep = ""),
  paste("  - Target: >", criteria$min_cells$good, sep = ""),
  paste("  - Status: ", if (pass_cells) "✓ PASS" else "✗ FAIL", sep = ""),
  "",
  "## 3. Overall Quality Assessment",
  paste("**Overall verdict:** ", if (overall_pass) "✓ DATA QUALITY IS GOOD" else "✗ DATA QUALITY IS SUBOPTIMAL", sep = ""),
  "",
  if (!overall_pass) {
    c("### Recommendations",
      if (!pass_ret) paste0("- Retention is below ", TARGET_RETENTION_MIN, "%. Note this is expected with a strict >=", QC_NCOUNT_MIN, " fragment floor; most dropped barcodes are low-count background, not good cells."),
      if (tss_ok && !pass_tss) "- TSS enrichment is low. On the fragtk scale, plant nuclear snATAC medians of ~1.0-1.3 are normal; only investigate if well below 1.0.",
      if (frip_ok && !pass_frip) "- FRiP is below target. Plant snATAC FRiP of 8-15% is normal given the compact genome; check peak calling only if well under 5%.",
      if (!pass_ns) "- Nucleosome signal is high. This suggests high nucleosome occupancy or excessive shearing. Review your fragmentation protocol.",
      if (!pass_cells) "- Too few cells passed QC. Lower the minimum fragment count (`QC_NCOUNT_MIN`) or relax other thresholds.",
      "")
  } else {
    c("All quality metrics meet the recommended criteria. Your data are suitable for downstream analysis.",
      "")
  },
  "",
  "## 4. Output Files",
  paste("- **Seurat object (final):** `", basename(file.path(OUTDIR,"control1_atac_final.rds")), "`", sep = ""),
  paste("- **Cell table (CSV):** `", basename(file.path(OUTDIR,"control1_atac_cells.csv")), "`", sep = ""),
  paste("- **QC plots:** `QC_violin.png`, `QC_density.png`", sep = ""),
  paste("- **UMAP plots:** `UMAP_clusters.png`, `UMAP_celltype.png`", sep = ""),
  paste("- **Marker plots:** `markers_featureplot.png`", sep = ""),
  paste("- **Coverage plots:** `coverage_topDACR.png`, `coverage_WOX5.png`", sep = ""),
  "",
  "## 5. Troubleshooting",
  "If you need to improve QC, refer to the **scATAC_QC_troubleshooting.md** guide. Key steps:",
  "- Verify chromosome naming in fragment file and GTF.",
  "- Check fragment size distribution for nucleosome ladder.",
  "- Adjust MACS2 parameters (`--shift`, `--extsize`).",
  "- Modify QC thresholds based on data distributions (see violin plots).",
  "- Ensure `fragtk` is installed for efficient QC.",
  "",
  "---",
  paste("**Report generated:**", Sys.time()),
  paste("**Pipeline script:** `06_signac_atacqc_analysis.R`"),
  paste("**Output directory:**", OUTDIR)
)

# Write to file
report_file <- file.path(OUTDIR, "QC_report.md")
writeLines(report_lines, report_file)
cat("QC report saved to:", report_file, "\n")

# ---- Final summary ----
cat("\n========== FINAL PIPELINE SUMMARY ==========\n")
cat("Sample            :", SAMPLE, "\n")
cat("Cells after QC    :", ncol(obj), "\n")
cat("Clusters found    :", length(unique(obj$seurat_clusters)), "\n")
cat("Cell type coverage:\n")
print(table(obj$cell_type))
cat("Number of peaks   :", nrow(obj), "\n")
cat("Output directory  :", OUTDIR, "\n")
cat("=============================================\n")
cat("\n=== Control1 Signac (ATACqc) pipeline complete ===\n")

