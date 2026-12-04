# QC and T-cell signature annotation results

**Run date:** 2026-12-03  
**Status:** QC and approved marker-signature annotation completed. At the time this stage report was first produced, work paused before pseudobulk as requested. Donor-level aggregation, differential expression, and figure generation were subsequently completed; rerun the complete workflow with `bash run_pipeline.sh`.  
**Reproducible command:** `python -S scripts/2_qc_pseudobulk.py`

## Input and checks

The input was the processed GEO object `Data/raw/GSE205393_sc_BM_T_humans.RDS.gz`, a Seurat object. The pipeline selected the RNA `counts` layer, a sparse `dgCMatrix` with genes/features in rows and cell barcodes in columns (26,188 × 75,753). It confirmed the count-layer barcode order matched the Seurat metadata, and that stored values were finite, nonnegative integers. It calculated cell metrics by traversing the compressed sparse columns, one library at a time; it did not create dense or per-library matrix copies. Temporary per-library metrics were released after each library. No raw counts were normalized, scaled, or log transformed.

The analysis cohort was 9 MM and 3 healthy bone-marrow donors. Sixteen target libraries were present: T7, T8, T10, and T11 each had two library partitions, which were combined in donor summaries and are not independent replicates. The five MGUS/SMM donors in the combined object were excluded from this comparison.

## Cell QC and selection

For target-cohort cells, total raw RNA UMIs and detected genes were calculated from counts. Cells were retained for cell QC when total RNA UMIs were at least 200 and fewer than 2,500 and mitochondrial UMI fraction was below 10%. Detected genes were reported, not used as an additional cutoff. No target cell was removed by the mitochondrial threshold after the UMI rule.

| Stage | Cells |
|---|---:|
| Target MM/healthy cells before QC | 56,612 |
| After total RNA UMI threshold | 23,980 |
| After mitochondrial threshold; QC retained | 23,980 |
| QC-retained cells passing T-lineage gate | 10,934 |
| T-lineage cells with one unique author-signature top state | 10,794 |
| T-lineage cells with tied top signature; left unassigned | 140 |

The T-lineage gate required detection of at least 2 of TRAC, CD3D, CD3E, and CD247. Only QC-passing cells were evaluated for this gate and state annotation. Per-library retained counts are below; see the TSV files for full QC medians and per-donor totals.

| Library | Donor | Group | Cells before QC | QC retained | T-lineage candidates | Unique state assigned | Unassigned ties |
|---|---|---|---:|---:|---:|---:|---:|
| HD2 | HD2 | Healthy | 3,975 | 818 | 588 | 577 | 11 |
| HD3 | HD3 | Healthy | 7,492 | 657 | 317 | 297 | 20 |
| HD4 | HD4 | Healthy | 5,842 | 1,747 | 1,132 | 1,124 | 8 |
| T10A | T10 | MM | 2,770 | 1,776 | 951 | 928 | 23 |
| T10B | T10 | MM | 2,500 | 1,365 | 753 | 732 | 21 |
| T11A | T11 | MM | 2,350 | 1,302 | 452 | 448 | 4 |
| T11B | T11 | MM | 2,424 | 1,387 | 478 | 475 | 3 |
| T12 | T12 | MM | 4,193 | 3,895 | 1,799 | 1,792 | 7 |
| T2 | T2 | MM | 7,559 | 1,092 | 777 | 750 | 27 |
| T4 | T4 | MM | 3,955 | 935 | 482 | 481 | 1 |
| T5 | T5 | MM | 2,312 | 670 | 197 | 197 | 0 |
| T7A | T7 | MM | 1,765 | 1,468 | 518 | 518 | 0 |
| T7B | T7 | MM | 1,415 | 1,013 | 360 | 356 | 4 |
| T8A | T8 | MM | 2,275 | 2,105 | 708 | 706 | 2 |
| T8B | T8 | MM | 3,154 | 2,860 | 1,084 | 1,078 | 6 |
| T9 | T9 | MM | 2,631 | 890 | 338 | 335 | 3 |

All 9 MM and all 3 healthy donors exceed the approved minimum of 100 QC-passing T-lineage cells. The donor-level candidate counts (MM / healthy) are T2 777, T4 482, T5 197, T7 878, T8 1,792, T9 338, T10 1,704, T11 930, T12 1,799 / HD2 588, HD3 317, HD4 1,132.

## Author-provided T-cell signature use

The author-provided Supplementary Data 1 is a cluster marker/signature table, not a barcode-level annotation map. The approved reproducible rule used its genes with positive author `avg_log2FC` and adjusted p-value <0.05. Each T-lineage cell was scored for each author state as the fraction of that state's significant positive markers detected. A cell received the unique highest-scoring state; zero-score cells or tied top scores were unassigned. This produces heuristic signature-based state labels and does not reproduce the authors' original clustering or per-cell annotations.

All 16 author signatures had feature coverage: 12 had exact matches for every listed marker; 4 were partially matched (CD8 GZMB 99.6%, CD8 GZMK PRF1 96.8%, CD8 TOX 95.8%, and gd-like T 99.7%). In this cohort, unique assignments occurred for four states: CD4 effector GZMK (8,166 cells), CD4 EM (2,142), Double negative (476), and CD4 CM (10). Remaining signature states had no unique top assignments. Ties (140) were retained in the cell-level audit output but are not assigned a state.

## Gene identifiers, resources, and limitations

Feature names in the count layer were gene symbols. Mapping through `org.Hs.eg.db` 3.22.0 yielded 15,692 unique symbol-to-Ensembl mappings; 10,496 of the 26,188 source features were unmapped, ambiguous, or duplicate Ensembl mappings. The exact statuses are in `Results/Tables/feature_id_map.tsv`. This mapping yield is a material limitation to resolve and review before pseudobulk gene rows are finalized; unmapped/ambiguous features were not silently renamed or merged.

In the verified end-to-end rerun, peak process-tree PSS was 4.734 GiB and peak R RSS was 4.736 GiB. The R process exited after the QC/annotation stage, releasing the loaded source object and count matrix. This was below the explicitly approved 6,000,000,000-byte retry ceiling, while exceeding the initial 5 GB decimal target by a small amount (about 5.08 GB decimal at peak). At the original QC checkpoint, downstream analysis had not yet been run; donor aggregation, differential expression, PCA, volcano plot, and the composite figure were subsequently completed and are reported in the downstream results documents.

## Output files

- `Results/Tables/cell_qc_annotation.tsv`: per-cell QC metrics, filter flags, T-lineage gate result, marker-signature state/score and tie status.
- `Results/Tables/cell_qc_summary_by_library.tsv`: pre/post QC and T-cell counts by library, plus median metrics.
- `Results/Tables/cell_qc_summary_by_donor.tsv`: donor-level counts with split libraries combined and 100-cell eligibility.
- `Results/Tables/cell_state_counts_by_donor.tsv`: state counts per donor, including tied top scores.
- `Results/Tables/author_signature_gene_coverage.tsv`: matched marker counts for each author state.
- `Results/Tables/feature_id_map.tsv`: source feature-to-stable-ID mapping and mapping status.
- `Results/Tables/qc_annotation_status.txt`: machine-readable input, thresholds, donor counts, memory, and stage status.

At the original QC checkpoint, the next stage was donor-level raw-count aggregation after review of these QC/annotation results and stable-ID mapping yield. Those downstream stages have since been approved and completed. Current pseudobulk and differential-expression outputs are described in `Docs/GSE205393_DIFFERENTIAL_EXPRESSION_RESULTS.md`; the canonical rerun command is `bash run_pipeline.sh` from the repository root.
