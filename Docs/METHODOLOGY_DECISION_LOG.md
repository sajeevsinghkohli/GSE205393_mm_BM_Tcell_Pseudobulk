# Methodology decision log

This log records the current approved analysis choices, reasons, and material departures from the initial project idea. The detailed proposal and implementation are in [`GSE205393_ANALYSIS_PLAN.md`](GSE205393_ANALYSIS_PLAN.md); dataset and annotation evidence are in [`DATASET_SELECTION_AUDIT.md`](DATASET_SELECTION_AUDIT.md) and [`AUTHOR_ANNOTATION_AUDIT.md`](AUTHOR_ANNOTATION_AUDIT.md).

## Final analysis decisions

| Topic | Implemented decision | Rationale / evidence |
|---|---|---|
| Primary dataset | Use GSE205393 processed human bone-marrow T-cell study for primary MM-versus-healthy contrast; retain GSE246342 as an audited but unused candidate. | GSE205393 offers 9 MM and 3 healthy bone-marrow donor profiles in the processed human object. GSE246342 has too few suitable healthy/MM donors and material tissue/treatment/timepoint confounding for the intended contrast. |
| Included donors | MM: T2, T4, T5, T7, T8, T9, T10, T11, T12 (n=9); Healthy: HD2, HD3, HD4 (n=3). | Donor identities were audited in the combined Seurat metadata. MGUS and SMM donors are excluded. |
| Expression input | Use the deposited processed Seurat RDS raw RNA counts and the paper's Supplementary Data 1 signature workbook; no FASTQ, TCR, or unrelated supplementary files. | Count layer is sparse, feature-by-barcode, and stores raw integer UMIs. The signature workbook is needed for the approved heuristic state annotation but does not give barcode-level labels. |
| Cell QC | Retain cells with total RNA UMIs >=200 and <2,500 and mitochondrial UMI fraction <10%. Calculate detected genes but do not use a separate detected-gene threshold. | User-approved thresholds, recorded in `scripts/2_qc_pseudobulk.py`. |
| T-cell identification | Require at least 2 detected markers among TRAC, CD3D, CD3E, CD247. Score author significant positive marker signatures for state labels; unique maximum only, ties/zero-score unassigned. | Mixed population lacks barcode-level author annotations. This approved reproducible marker heuristic gates broad T-lineage cells; it does not recreate original author clustering. All gated T-lineage cells, including state ties, enter primary pseudobulk. |
| Donor inclusion | Require >=100 QC-passing T-lineage cells per donor. | User-approved minimum; all 12 selected donors pass. |
| Feature identifiers | Map source gene symbols to unique Ensembl identifiers using org.Hs.eg.db; exclude unresolved, ambiguous, and duplicated mappings, preserving a mapping audit. | Stable identifiers are needed for cross-library alignment and gene-level reporting. 15,692 of 26,188 source features map uniquely. |
| Pseudobulk | Sum raw, unnormalized counts across retained cells by biological donor, combining multiple libraries within donor. | Donor is the independent biological replicate; cells and split libraries are not independent replicates. Count totals reconcile to selected retained-cell totals. |
| DE model | PyDESeq2 0.7.0 negative-binomial Wald analysis, `~ condition`, Healthy reference, MM versus Healthy contrast; one CPU. | Groups are independent, with 9 MM and 3 Healthy donors and no donor paired across conditions; no donor block is appropriate for this design. |
| DE prefilter | Retain genes with raw count >=10 in at least 2 donor profiles. | Final user-approved threshold supersedes an earlier plan for a 3-profile minimum. 8,737 of 15,692 genes pass. |
| Significance/reporting | BH-adjusted *p* <0.05; retain every tested gene in results. Report absolute log2FC >=1 flag and additionally count genes with absolute log2FC >=2. | User-approved thresholds and complete output requirement. Independent filtering disabled; Cook filtering enabled, so seven retained result rows have missing test p-values/adjusted p-values and are not significant. |
| Covariates | Do not adjust for sex, age, batch, treatment, or other covariates in the current model. | The user explicitly approved proceeding without adjustment. Donor-level covariates and reliable demographic-label crosswalks are unavailable; no supported adjusted design can be verified. Potential confounding is a stated limitation. |
| Figure | One four-panel Figure 1: donor QC bars, donor-level PCA, volcano plot, predefined immune-panel heatmap; save PNG and PDF. | User-approved display specification. Visual transformations do not alter DE count input or tested thresholds. |
| Workflow | `bash run_pipeline.sh` executes download/reuse, QC/annotation, donor pseudobulk, PyDESeq2, and figure generation with fail-fast and expected-output checks. | Complete pipeline was executed from the repository root on 2026-12-04; all 21 expected outputs regenerated. |
| Publication | Do not publish to GitHub yet. | Explicit user instruction. The current README consequently does not invent a clone URL. |

## Approved departures from the initial GSE246342 question

The initial scientific question targeted GSE246342. The broader GEO and linked-publication audit identified insufficient comparable healthy donors and confounding by tissue, treatment, and timepoint for a defensible primary donor-level MM-versus-healthy comparison. Specifically, the seven GSE246342 T-cell GEX libraries correspond to four MM donors and one unique healthy donor; the healthy BM and PBMC libraries belong to the same person. Thus BM-only selection is 4 MM versus 1 healthy donor, with three MM samples post-CAR-T, while the pretreatment BM comparison is 1 versus 1. The publication-wide cohort size does not represent donors with matrices in this GEO series. No GSE246342 expression matrices were downloaded or analyzed. At the user's request, the search was broadened and GSE205393 was recommended and approved. This changes the accession, but retains the biological question as a bone-marrow MM-versus-healthy T-lineage comparison. The decision and sample inventories are documented in [`DATASET_SELECTION_AUDIT.md`](DATASET_SELECTION_AUDIT.md).

The processed GSE205393 object is mixed-cell and contains no author-provided barcode-level T-cell annotations. The author Supplementary Data 1 file contains cluster marker signatures only. Following explicit user approval, a transparent CD3 marker gate plus author-signature scoring was implemented. State labels are descriptive heuristic labels; primary inference pools the broad gated T-lineage compartment.

## Current result snapshot

- 12 donors: 9 MM and 3 Healthy; all 12 pass the >=100 retained T-lineage-cell criterion.
- QC: 56,612 target MM/Healthy cells before filters; 23,980 pass UMI and mitochondrial QC; 10,934 pass the T-lineage marker gate.
- Pseudobulk: 12 donor rows by 15,692 uniquely mapped Ensembl genes.
- DE: 8,737 genes tested; 1,531 have BH FDR <0.05 (765 higher and 766 lower in MM); 219 significant genes have absolute log2FC >=2.
- Predefined panel: 17 of 19 requested genes were uniquely mapped/tested. GZMK and PRF1 are significant lower in MM; IFNGR1 is significant higher. PDCD1 and IFNGR2 are unavailable because their mapping is ambiguous. Nonsignificant results are not evidence of equivalence.
- No covariate adjustment was performed. Y-linked top hits make unmeasured sex composition a material alternative explanation.

See [`GSE205393_DIFFERENTIAL_EXPRESSION_RESULTS.md`](GSE205393_DIFFERENTIAL_EXPRESSION_RESULTS.md), [`GSE205393_QC_ANNOTATION_RESULTS.md`](GSE205393_QC_ANNOTATION_RESULTS.md), and `Results/Tables/` for complete outputs and additional qualifications.
