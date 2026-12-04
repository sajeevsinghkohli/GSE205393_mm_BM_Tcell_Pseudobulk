# Author-provided cell annotation search: GSE205393

**Reviewed:** 2026-12-03  
**Question:** Does the author provide a per-cell annotation file that identifies T cells in the downloaded human object, and can its labels be matched to the object’s cell barcodes?  
**Outcome:** No matching author-provided per-cell barcode annotation file was found in the GEO supplements or linked publication supplements reviewed. Following explicit user approval, the pipeline downloads Supplementary Data 1 as a marker-signature source and uses it to annotate T-lineage cells heuristically. QC, annotation, pseudobulk, differential expression, and figure generation are complete and reproducible through `bash run_pipeline.sh`.

## Sources and checks

1. **GEO supplementary directory for GSE205393**  
   <https://ftp.ncbi.nlm.nih.gov/geo/series/GSE205nnn/GSE205393/suppl/> lists only `GSE205393_sc_BM_T_humans.RDS.gz` and `GSE205393_sc_BM_T_mice.RDS.gz`. No separate barcode-to-cell-type table is listed. The downloaded human Seurat object's metadata were inspected during the earlier metadata-only preflight: the columns are `orig.ident`, `nCount_RNA`, `nFeature_RNA`, `origin`, `percent.mt`, `clonotype_id`, `cdr3s_aa`, `clonotype`, `RNA_snn_res.0.5`, `seurat_clusters`, and `RNA_snn_res.1`. There is no explicit cell-type/identity annotation column. The cluster columns are numeric cluster assignments.
2. **Linked publication**  
   Botta et al., *Nature Communications* (2023), DOI [10.1038/s41467-023-41562-6](https://doi.org/10.1038/s41467-023-41562-6), [PMC10511411](https://pmc.ncbi.nlm.nih.gov/articles/PMC10511411/). The paper describes a mixed sorted input containing T cells, NK cells, monocytes, and B cells, and reports that T-cell clusters were annotated using expression of marker genes. The publication’s data availability statement points to GEO; no cell-barcode annotation download or analysis-code repository is linked there. Public GitHub repository searches for the accession, DOI, and article topic returned no repository result; this is not an exhaustive search of private or unindexed code.
3. **Publisher supplementary files**  
   The article XML lists Supplementary Data 1–5 and Source Data. The publisher’s “Description of Additional Supplementary Files” PDF (MOESM4) describes these as cluster gene signatures, clone/cluster percentages by patient, mouse clone/cluster distributions, and differential-expression results. We inspected the workbook structure of Supplementary Data 1–5 and the separate Source Data workbook. None contains cell barcodes or a cell-by-cell label mapping.

## What the author supplements contain

- **Supplementary Data 1 (MOESM5):** 4,080 rows with columns `p_val`, `avg_log2FC`, `pct.1`, `pct.2`, `p_val_adj`, `cluster`, and `gene`. The `cluster` field contains author-named T-cell states (for example, CD4 naïve); the rows are marker/signature results, not per-cell labels. Retrieved publisher file SHA-256: `8b5ed5da6c2f05b88925d29af8cd19cafd15ac0f55126bad3567aaa7e34e3b80`.
- **Supplementary Data 2–4 (MOESM6–8):** patient-level percentages by clone type and cluster (or mouse equivalents); these do not identify individual cell barcodes.
- **Supplementary Data 5 (MOESM9):** 656 gene-level differential-expression rows; it has no cell or barcode field.
- **Source Data (MOESM10):** figure source values across 13 sheets (figures 1–5 and selected supplementary figures/gating strategy); no cell/barcode header or barcode-like values were present. Retrieved publisher file SHA-256: `15f62f8ab25487f77a4da7b47ba28517e37fceebd5b0fb31e631e36bf9deb1e8`.

The Supplementary Data 1 workbook is stored under `Data/raw/` because it is a direct pipeline input, not because it is a barcode annotation map. The download stage checksum-validates and reuses it; the QC stage reads the signature table and records marker coverage. The exact publisher URL for Supplementary Data 1 is <https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-023-41562-6/MediaObjects/41467_2023_41562_MOESM5_ESM.xlsx>; the Source Data workbook is <https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-023-41562-6/MediaObjects/41467_2023_41562_MOESM10_ESM.xlsx>.

## Approved pipeline integration and current status

The user explicitly approved the author T-cell cluster marker signatures for annotation, along with a T-lineage gate. `scripts/2_qc_pseudobulk.py` now selects the processed RNA `counts` layer, applies the approved QC rules, requires at least two detected genes among TRAC, CD3D, CD3E, and CD247, then scores the author's positive significant markers by the fraction detected for each state. A unique top state is assigned; zero-score or tied top states remain unassigned. It does not use numeric Seurat cluster IDs as cell-type labels. This is a reproducible heuristic that uses the author's marker signatures, but does not reproduce the authors' original clustering or their barcode-level state assignments.

QC and signature annotation completed on 2026-12-03. Of 56,612 MM/healthy cells, 23,980 passed UMI and mitochondrial thresholds; 10,934 passed the T-lineage gate; 10,794 had one unique author-signature top state and 140 tied cells remain unassigned. Detailed outputs and limitations are reported in `Docs/GSE205393_QC_ANNOTATION_RESULTS.md`. The stable-ID crosswalk produced 15,692 unique mappings and 10,496 unmapped, ambiguous, or duplicate mappings; only unique mappings enter pseudobulk. Subsequent donor-level aggregation, PyDESeq2 differential expression, and four-panel figure generation are documented in the linked reports.
