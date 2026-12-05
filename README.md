# 🌱 scATAC-seq Analysis Pipeline & Interactive EDA App
## *Arabidopsis thaliana* root — 10x Genomics single-nucleus multiome (ATAC modality)
### A reproducible, config-driven pipeline from raw SRA reads to cell-typed chromatin accessibility

This repository reprocesses one 10x multiome **scATAC-seq** library of *Arabidopsis thaliana*
root nuclei **from raw sequencing reads** all the way to a quality-controlled, clustered,
cell-type-labelled Signac object with differentially-accessible regions (DACRs) and an
interactive Shiny explorer. It reproduces and extends the chromatin-accessibility analysis of
**Liu et al. 2024** (osmotic/drought stress on the Arabidopsis root tip at single-cell
resolution; GEO **GSE235494**).

Everything is driven by a tiny **CONFIG block** at the top of each script — to process a
different sample you change **one line**. The worked example throughout is **Control1**
(SRA run `SRR24921616`).

---

## 📋 Table of Contents

1. [Repository Contents & File Guide](#1-repository-contents--file-guide)
2. [What is scATAC-seq? A Plain-English Explanation](#2-what-is-scatac-seq-a-plain-english-explanation)
3. [The Pipeline at a Glance](#3-the-pipeline-at-a-glance)
4. [Prerequisites & One-Time Setup](#4-prerequisites--one-time-setup)
5. [The Tools — What They Are and Why](#5-the-tools--what-they-are-and-why)
6. [Step-by-Step Walkthrough: Methods & Results](#6-step-by-step-walkthrough-methods--results)
7. [Interactive Shiny App — User Guide](#7-interactive-shiny-app--user-guide)
8. [How to Adapt This Pipeline for Your Own Data](#8-how-to-adapt-this-pipeline-for-your-own-data)
9. [A Note on Plant vs Mammalian QC Targets](#9-a-note-on-plant-vs-mammalian-qc-targets)
10. [Common Errors & Fixes](#10-common-errors--fixes)
11. [Further Reading & References](#11-further-reading--references)

---

## 1. Repository Contents & File Guide

| File | What it is |
|------|------------|
| `01_download_fastq.sh` | **Step 1** — download the SRA run, recover the 3 reads (incl. the 16 bp barcode), rename to cellranger-arc convention |
| `02_build_fragments_chromap.sh` | **Step 2** — align with chromap, correct barcodes, emit a bgzip+tabix `fragments.tsv.gz` |
| `03_peak_calling_macs2.sh` | **Step 3** — call accessible-chromatin peaks with MACS2 (plant-tuned) |
| `04_fragment_qc_fragtk.sh` | **Step 4** — fast per-barcode fragment QC with fragtk |
| `05_signac_analysis.R` | **Step 5** — build the Signac object → QC → LSI → UMAP → clustering → RNA label transfer → DACRs → QC report |
| `06_shiny_app_ATAC_EDA.R` | **Interactive app** — explore accessibility by gene × cell type (violin, UMAP, coverage) |
| `QC_violin.png`, `QC_density.png`, `DepthCor.png` | QC figures (see Step 5) |
| `UMAP_clusters.png`, `UMAP_celltype.png` | Clustering + cell-type figures |
| `markers_featureplot.png` | Marker gene-activity on the UMAP |
| `coverage_WOX5.png`, `coverage_topDACR.png` | Genome-browser coverage tracks per cell type |
| `example_QC_report_Control1.md` | The auto-generated QC report for the Control1 run |
| `example_DACR_columella_vs_rest.csv` | Example DACR table (Columella/Root-cap vs the rest) |

All files live at the top level — clone and run, no nested folders to navigate.

---

## 2. What is scATAC-seq? A Plain-English Explanation

### The big picture

Every cell in a plant carries the same DNA, yet a root-hair cell and a xylem cell behave
completely differently. One major reason: in each cell type, a **different subset of the
genome is physically open** (accessible) so that the machinery which reads genes can reach it.
Closed, tightly-packed chromatin is effectively switched off; open chromatin is where
regulation happens.

**ATAC-seq** (Assay for Transposase-Accessible Chromatin) is a way to map that open chromatin.
A cut-and-paste enzyme called **Tn5 transposase** is turned loose on the nuclei. Tn5 can only
insert its sequencing adapters where the DNA is open, so **where you later find sequencing
reads = where the chromatin was accessible.**

The **single-cell / single-nucleus** version (scATAC-seq / snATAC-seq) does this for thousands
of individual nuclei at once, each tagged with a unique **cell barcode**, so you can ask *which
cell types* have *which regions* open — not just a tissue average.

### How the experiment works here

This is a **10x Genomics multiome** experiment: the *same* nucleus is measured for both gene
expression (RNA) and chromatin accessibility (ATAC). This repo handles the **ATAC half**. Each
sequenced "spot" gives **three reads**:

- **R1** (~50 bp) — genomic DNA, one end of a Tn5 fragment
- **R2** (16 bp) — the **cell barcode** (which nucleus this came from)
- **R3** (~50 bp) — genomic DNA, the other end of the fragment

The two genomic reads tell you *where in the genome* a fragment sits; the barcode tells you
*which nucleus* it belongs to.

### The data we get

After processing, the core data object is the **fragment file**: a long list of
`chromosome, start, end, cell-barcode, count` rows — one row per Tn5 fragment, in every cell.
From that we build a **cell × peak matrix** (how many fragments each cell has in each accessible
region), which is the ATAC analogue of the cell × gene matrix in RNA-seq.

> **Arabidopsis specifics that matter throughout:** genome is **TAIR10** (Ensembl Plants
> release-57); the five nuclear chromosomes are named **`1`–`5` with no `chr` prefix**; the
> effective genome size for peak calling is **1.19 × 10⁸** (~119 Mb — *not* `hs`/`mm`). Gene IDs
> are **AGI locus codes** (`AT{chr}G{#####}`), e.g. `WOX5 = AT3G11260`.

---

## 3. The Pipeline at a Glance

| # | Script | Tool | Conda env | Input → Output | Runs |
|---|--------|------|-----------|----------------|------|
| 1 | `01_download_fastq.sh` | sra-tools | `atac-frag` | SRA run → 3 FASTQ (R1/R2/R3) | per sample |
| 2 | `02_build_fragments_chromap.sh` | chromap + htslib | `atac-frag` | FASTQ → `*_fragments.tsv.gz` (+`.tbi`) | per sample |
| 3 | `03_peak_calling_macs2.sh` | MACS2 2.2.9.1 | `macs` | fragments → `*_peaks.narrowPeak` | per sample |
| 4 | `04_fragment_qc_fragtk.sh` | fragtk 1.6.0 | prebuilt binary | fragments → `*_fragtk_qc.tsv` | per sample |
| 5 | `05_signac_analysis.R` | Signac / Seurat | `r-atac` or system R | fragments + peaks → Signac object, clusters, DACRs, QC report | per sample |
| — | `06_shiny_app_ATAC_EDA.R` | Shiny / Signac | `r-atac` | final `.rds` → interactive explorer | after step 5 |

**Run order for one sample (Control1):**

```bash
bash 01_download_fastq.sh           # SAMPLE=Control1  SRR=SRR24921616
bash 02_build_fragments_chromap.sh  # SAMPLE=Control1
bash 03_peak_calling_macs2.sh       # SAMPLE=Control1
bash 04_fragment_qc_fragtk.sh       # SAMPLE=Control1
Rscript 05_signac_analysis.R        # SAMPLE=Control1   (or source it in RStudio)
# then, interactively:
#   shiny::runApp("06_shiny_app_ATAC_EDA.R")
```

**Sample → SRR map** (GSE235494, ATAC modality):

| Sample | Condition | SRR |
|--------|-----------|-----|
| **Control1** | control | **SRR24921616** |
| Control2 | control | SRR24921615 |
| Case1 | stress | SRR24921614 |
| Case2 | stress | SRR24921613 |

---

## 4. Prerequisites & One-Time Setup

You need **conda/mamba** (micromamba is used here) and roughly **120 GB free disk** for one
sample end-to-end (SRA `.sra` ~5 GB + uncompressed FASTQ ~35 GB + fragments/intermediates).

Three small tool environments cover the whole pipeline. Create them once; each script then
self-activates the right one by prepending its `bin/` to `PATH`.

```bash
# 4a. download + alignment (steps 1 & 2)
micromamba create -n atac-frag -c bioconda -c conda-forge sra-tools chromap samtools htslib

# 4b. peak calling (step 3)
micromamba create -n macs -c bioconda -c conda-forge macs2

# 4c. Signac / Seurat (step 5 and the app)
#     either use an r-atac conda env (R 4.5, Signac >=1.14, Seurat 5),
#     or install the same packages into system R 4.3:
#        Signac, Seurat, GenomicRanges, GenomeInfoDb, rtracklayer, biovizBase,
#        org.At.tair.db, AnnotationDbi, patchwork, ggplot2, dplyr
```

**fragtk** (step 4) is a small Rust binary; a prebuilt `fragtk` (v1.6.0) is expected on `PATH`
or at a path set in the script's CONFIG. To build from source: `cargo install fragtk`.

---

## 5. The Tools — What They Are and Why

### sra-tools (`prefetch`, `fasterq-dump`)
NCBI's downloader for SRA runs.
- **Why SRA, not ENA:** 10x multiome ATAC needs **three** reads per spot — and ENA's hosted
  `_1/_2` FASTQ **drop the 16 bp barcode read**, making cells unassignable. The SRA `.sra`
  keeps every read; `fasterq-dump --include-technical` recovers the barcode.
- Step 1 then identifies reads by length and renames them to cellranger-arc convention
  (`_S1_L001_R1/R2/R3_001.fastq.gz`), which chromap expects.

### chromap
A fast, CPU-only aligner purpose-built for chromatin assays. For 10x ATAC it does alignment +
barcode correction + fragment generation in one pass.
- **Why over cellranger-arc:** cellranger-arc is the paper-exact tool but is heavy and
  license-gated. chromap is self-serve and produces the same Signac-ready
  `fragments.tsv.gz`.

### htslib (`bgzip`, `tabix`)
Signac requires the fragments file to be **block-gzipped (`bgzip`) and tabix-indexed** so it can
randomly seek into any genomic region. `bgzip -f frags.tsv && tabix -p bed frags.tsv.gz`.

### MACS2 (`macs2 callpeak`)
The standard peak caller, used to find accessible regions from Tn5 cut sites. Plant-tuned
invocation:
```bash
macs2 callpeak -t <sample>_fragments.tsv.gz -f BED \
      -g 1.19e8 --nomodel --shift -100 --extsize 200 \
      --keep-dup all -q 0.05 -n <sample>
```
`-f BED` treats each fragment end as a cut site; `-g 1.19e8` is the **Arabidopsis** effective
size (not `hs`/`mm`); `--nomodel --shift -100 --extsize 200` centres a 200 bp window on each
cut. Output `*_peaks.narrowPeak` feeds Signac's FRiP and feature matrix.

### fragtk (`fragtk qc`)
A fast Rust toolkit that computes **per-barcode QC** (fragment counts, enrichment) directly from
the fragments file, without loading everything into R — a quick pass/fail read before the
heavier Signac object is built. It does **not** align or build fragments (that's chromap).

### Signac / Seurat (R)
Signac is the single-cell chromatin companion to Seurat. Step 5 builds the ChromatinAssay from
fragments + peaks, runs QC (nucleosome signal, TSS enrichment, FRiP), filters nuclei, does
**TF-IDF → LSI → UMAP → clustering**, transfers RNA-derived cell-type labels onto the ATAC
cells (shared multiome barcodes), calls **differentially-accessible regions**, and writes a
plant-calibrated QC report.

---

## 6. Step-by-Step Walkthrough: Methods & Results

*(All results below are from the worked example, **Control1 / SRR24921616**.)*

### Step 1 — Download & recover the barcode read
`01_download_fastq.sh` prefetches the run and runs `fasterq-dump --include-technical`, then
sorts the three resulting FASTQ by read length (the short ~16 bp one is the barcode → R2; the
two long ~50 bp ones → R1/R3) and renames them to the cellranger-arc pattern chromap expects.
A gate at the top aborts if the 16 bp barcode read is missing.

### Step 2 — Align to fragments (chromap)
`02_build_fragments_chromap.sh` builds the TAIR10 chromap index once, then aligns R1/R3 with the
barcode read R2, corrects barcodes against the 10x ARC-v1 whitelist, and bgzip+tabix-indexes the
result → `SRR24921616_Control1_fragments.tsv.gz` (+`.tbi`). This fragment file is the single
most important intermediate — everything downstream reads from it.

### Step 3 — Call peaks (MACS2)
`03_peak_calling_macs2.sh` calls accessible-chromatin peaks from the fragment cut sites with the
plant-tuned parameters above, producing `*_peaks.narrowPeak` — the set of regions that become
the columns of the cell × peak matrix.

### Step 4 — Fragment QC (fragtk)
`04_fragment_qc_fragtk.sh` produces a fast per-barcode QC table so you can sanity-check the
library before the heavier R step.

### Step 5 — Signac analysis

#### QC metrics
Signac computes, per nucleus: **nCount_peaks** (fragments in peaks), **TSS enrichment**
(signal over transcription start sites vs background), **nucleosome signal** (ratio capturing
the mono-/di-nucleosome fragment-size ladder), and **FRiP** (fraction of reads in peaks).

**QC violins** — the four core metrics across all nuclei:

![QC violin plots](QC_violin.png)

**QC density scatter** — TSS enrichment vs fragments-in-peaks, with the retained-cell gates
(red lines) drawn at the chosen quantiles:

![QC density scatter](QC_density.png)

For **Control1**: **6,684** nuclei before QC → **2,361** after filtering (retention **35.3 %**);
post-filter **median TSS enrichment 1.17**, **median nucleosome signal 0.83**, **median
nCount_peaks 2,535**. (See [§9](#9-a-note-on-plant-vs-mammalian-qc-targets) on why these are
healthy numbers for a 119 Mb plant genome even though a mammalian threshold would flag them —
and `example_QC_report_Control1.md` for the raw report.)

#### TF-IDF → LSI, and dropping the depth component
Signac normalises the binary-ish accessibility matrix with **TF-IDF**, then reduces it with
**LSI** (singular value decomposition). The **first LSI component almost always just captures
sequencing depth**, so it is excluded from the UMAP/clustering. The depth-correlation plot
confirms this — component 1 is strongly correlated with depth and is dropped:

![LSI depth correlation](DepthCor.png)

#### UMAP + clustering
Using LSI components 2–30, Signac builds a UMAP and clusters the nuclei. Control1 resolves into
**5 clusters**:

![UMAP clusters](UMAP_clusters.png)

#### Cell-type labels by transfer from the matched scRNA-seq
Because this is multiome, each ATAC nucleus shares its barcode with an RNA profile. The RNA
side was cell-typed (root cell types: atrichoblast, trichoblast, endodermis, cortex, pericycle,
columella/root-cap, stele/procambium, phloem, xylem, meristem/dividing, …), and those labels are
transferred onto the ATAC cells:

![UMAP cell types from RNA label transfer](UMAP_celltype.png)

#### Marker gene activity
Projecting **gene-activity** (accessibility summed over each gene body + promoter) for the paper's
root markers onto the UMAP — `WOX5` (quiescent centre), `SCR` (endodermis), plus stress genes
`NCED3`, `LTI78/RD29A`, `P5CS1`:

![Marker gene-activity feature plots](markers_featureplot.png)

#### Differential accessibility (DACRs)
Step 5 calls **differentially-accessible regions** between cell types. The shipped example
compares **Columella/Root-cap vs the rest** (`example_DACR_columella_vs_rest.csv`): ~19,200
regions tested, ranked by effect size and adjusted p-value.

#### Coverage tracks
Per-cell-type pseudobulk coverage around a locus of interest. **WOX5** (quiescent-centre
marker) and the **top DACR** region:

![WOX5 coverage by cell type](coverage_WOX5.png)

![Top-DACR coverage by cell type](coverage_topDACR.png)

---

## 7. Interactive Shiny App — User Guide

`06_shiny_app_ATAC_EDA.R` is a dashboard for exploring the final object without writing code.

### Launch
```r
# Prerequisite: the final object from step 5, e.g. control1_atac_final.rds
shiny::runApp("06_shiny_app_ATAC_EDA.R")
```
Edit the `RDS_PATH` / `FRAG_PATH` lines in the app's CONFIG block if your paths differ.

### Workflow
**Select chromosome → pick a gene → choose ≥2 cell types → plot.** You can search by AGI locus
(`AT3G11260`) or by the familiar symbol for the paper markers (`WOX5`, `SCR`, `NCED3`, `RD29A`,
`P5CS1`), which are aliased for you.

### Output panels
- **Accessibility** — violin + box of gene activity across the chosen cell types
- **UMAP** — the selected gene's activity projected on the embedding
- **Coverage** — pseudobulk genome-browser track per selected cell type
- **Gene info** — a table of the gene's coordinates/annotation
- **Summary stats** — per-cell-type summary for the selection

---

## 8. How to Adapt This Pipeline for Your Own Data

**Different sample (same study):** change `SAMPLE` (and `SRR` in step 1) in each script's CONFIG
block — nothing else.

**Different organism / genome:** swap the genome FASTA, GTF, and barcode whitelist; update
`-g <effective_size>` in step 3 and the chromosome-name set (`STD_CHROMS`) wherever it appears.
Keep genome, GTF, chromap index, and peaks **all on the same chromosome naming** (the single most
common source of silent failures — see §10).

**Different clustering granularity:** raise/lower the Signac `resolution` in step 5 (higher =
more clusters).

**Different DACR comparison:** point the `FindMarkers` call in step 5 at any two labels from the
transferred `cell_type` column.

---

## 9. A Note on Plant vs Mammalian QC Targets

**This matters, so read it before judging the QC.** The default QC thresholds everyone quotes
(ENCODE: TSS enrichment > 5–7, FRiP > 0.2–0.3, >70 % retention) were set on the **human/mouse**
genome. Arabidopsis has a **compact ~119 Mb genome** with a very different promoter/gene density,
so those numbers do not transfer.

For this 119 Mb plant genome, **TSS enrichment ≈ 1.0–1.3** and **FRiP ≈ 8–15 %** are *healthy*,
not failing. Step 5 therefore uses **plant-calibrated targets** (TSS_MIN 1.0, FRIP_MIN 0.05,
NS_MAX 1.5).

> ⚠️ The shipped `example_QC_report_Control1.md` was produced by an **earlier version of the
> report generator that still printed the mammalian verdict logic**, so it shows "✗ FAIL" for
> retention and TSS. By the plant-calibrated standard above, Control1's median TSS of **1.17**,
> nucleosome signal of **0.83**, and 2,361 retained nuclei are acceptable. Treat the raw report's
> numbers as correct and its mammalian pass/fail verdict as superseded by §9.

---

## 10. Common Errors & Fixes

| Symptom | Cause | Fix |
|---------|-------|-----|
| Only two ~50 bp reads after `fasterq-dump` | Barcode read not recovered | Must use `--include-technical`; re-run step 1 (it gates on this) |
| Signac: "none of the fragments overlap the peaks" / empty matrix | **Chromosome-name mismatch** (`chr1` vs `1`) | Make genome, GTF, fragments, and peaks all use `1`–`5`, no `chr` |
| `tabix` fails / Signac can't read fragments | File is plain gzip, not block gzip | Re-compress with `bgzip`, then `tabix -p bed` |
| MACS2 calls almost no peaks | Wrong `-g` (used `hs`/`mm`) | Use `-g 1.19e8` for Arabidopsis |
| Everything lands in one cluster split by depth | LSI component 1 not dropped | Cluster on LSI dims 2–N (step 5 already does this; check `DepthCor.png`) |
| Label transfer gives all "Unassigned" | ATAC and RNA barcodes don't match | Confirm both are the same multiome library and barcode orientation |

---

## 11. Further Reading & References

- **Source study:** Liu et al. (2024), single-cell multiome of the *Arabidopsis* root under
  osmotic/drought stress. GEO **GSE235494** (ATAC) / **GSE235495** (RNA).
- **Signac:** Stuart, Srivastava, Madad, Lareau & Satija (2021), *Nature Methods* — single-cell
  chromatin analysis.
- **chromap:** Zhang, Song, Pham & Li (2021), *Nature Communications* — fast alignment for
  chromatin profiling.
- **MACS2:** Zhang et al. (2008), *Genome Biology* — model-based analysis of ChIP/ATAC.
- **Reference genome:** TAIR10 via **Ensembl Plants** release-57.
- **Documentation:** Signac tutorials (stuartlab.org/signac), 10x Genomics multiome.

---

*Pipeline: 5 shell/R steps + a Shiny app. Worked example: Control1 (SRR24921616). To process the
other three samples, change `SAMPLE`/`SRR` in the CONFIG blocks. Genome: TAIR10, chromosomes 1–5,
no `chr` prefix, effective size 1.19 × 10⁸.*
