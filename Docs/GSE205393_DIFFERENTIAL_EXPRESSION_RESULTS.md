# Donor-level pseudobulk differential expression results

**Run date:** 2026-12-03  
**Status:** Differential expression completed with the user's explicit approval. The four-panel PCA/volcano/QC/immune-panel figure was assembled in a subsequent approved step and is awaiting review; public GitHub release remains pending. The DE model was not adjusted for sex, age, batch, treatment, or other covariates because verified donor-level covariates and a donor crosswalk were unavailable.  
**Reproduce:** `python scripts/3_pseudobulk_aggregate.py` followed by `python scripts/4_differential_expression.py` (aggregation can also be repeated with its R helper, `Rscript scripts/3_pseudobulk_aggregate.R`).

## Biological question and analysis unit

The analysis asks whether broad bone-marrow T-lineage cells from active multiple myeloma (MM) donors differ in expression from healthy donor T cells. The independent donor is the statistical unit. The 12 profiles are 9 MM donors (T2, T4, T5, T7, T8, T9, T10, T11, T12) and 3 healthy donors (HD2, HD3, HD4). A/B libraries from T7, T8, T10, and T11 were combined within donor. No donor is represented in both conditions, so this is an unpaired comparison; a paired/donor-blocked model was not used.

QC retained T-lineage cell counts were: HD2 588, HD3 317, HD4 1,132; T2 777, T4 482, T5 197, T7 878, T8 1,792, T9 338, T10 1,704, T11 930, and T12 1,799. Every donor met the approved 100-cell minimum. The QC criteria and marker-signature annotation are detailed in [`GSE205393_QC_ANNOTATION_RESULTS.md`](GSE205393_QC_ANNOTATION_RESULTS.md).

## Pseudobulk validation

The saved count matrix has 12 donor rows by 15,692 uniquely mapped Ensembl gene columns. It contains nonnegative integer raw counts. Metadata rows match count-matrix sample IDs and order, with one unique donor and one condition per row; the observed design is 9 MM and 3 Healthy. Per-donor pseudobulk count totals match the corresponding retained-cell raw count totals in [`../Results/Tables/pseudobulk_count_totals_audit.tsv`](../Results/Tables/pseudobulk_count_totals_audit.tsv). Counts were summed without normalization, scaling, or log transformation before aggregation.

## Differential-expression method

- Input: [`../Results/Tables/pseudobulk_counts.tsv`](../Results/Tables/pseudobulk_counts.tsv) and [`../Results/Tables/pseudobulk_counts_metadata.tsv`](../Results/Tables/pseudobulk_counts_metadata.tsv).
- Tested genes: retain a gene if its raw count is at least 10 in at least 2 donor profiles. This is the user's final instruction and supersedes the earlier proposal of a minimum of 3 profiles.
- Filter: 15,692 uniquely mapped genes before the low-expression filter; 8,737 genes tested.
- Software/model: PyDESeq2 0.7.0, one CPU, negative-binomial model, design `~ condition`, Healthy reference, contrast MM versus Healthy. The checked design-matrix columns were `Intercept` and `condition[T.MM]`.
- Estimation/testing: median-ratio size factors, dispersion estimation, Wald test, and Benjamini–Hochberg adjusted p-values. Independent filtering was disabled so every low-expression-filter-passing gene remains in the table. Cook's outlier filtering was enabled; 7 tested genes have missing p-values/adjusted p-values after that filter and remain in the all-gene output.
- Significance: adjusted p-value <0.05. The approved large-effect flag is absolute log2 fold change >=1; the user additionally requested a count of significant genes with absolute log2 fold change >=2.
- Effect direction: positive log2 fold change means higher estimated expression in MM; negative means lower in MM.

Because the groups are independent, the design is not paired and has no donor blocking term. No covariates were added. A follow-up confounder audit confirmed why adjustment is not currently defensible: the GEO family SOFT records for the selected GSMs provide tissue/cell-source metadata, but no donor-level sex, age, treatment, or sequencing run/batch. The linked paper's supplementary Table S1 (MOESM1) reports age and sex for the full 22-person cohort under labels Healthy1–4, MGUS/SMM1–8, and MM1–10, but no verified crosswalk connects those labels to the GEO/Seurat donor IDs analyzed here (HD2–HD4 and T2/T4/T5/T7–T12). The table also has missing values. Thus no Table S1 demographic value was attached to a pseudobulk donor, and no adjusted model was fit. The paper's Harmony batch removal applies to PCA coordinates for cell integration/clustering; it is not a batch covariate for this raw-count donor-level model.

## Main results

| Metric | Result |
|---|---:|
| Independent donors | 12 |
| MM / Healthy donors | 9 / 3 |
| Genes before expression filter | 15,692 |
| Genes tested | 8,737 |
| Genes with adjusted p-value <0.05 | 1,531 |
| Significant higher in MM | 765 |
| Significant lower in MM | 766 |
| Significant and absolute log2FC >=1 | 1,206 |
| Significant and absolute log2FC >=2 | 219 |
| Rows with missing adjusted p-value after Cook's filtering | 7 |

### Top significant genes higher in MM

Ranked by adjusted p-value within the significant positive-log2FC set.

| Gene | log2FC | Adjusted p-value | Brief interpretation |
|---|---:|---:|---|
| PER1 | 2.774 | 3.37e-10 | Circadian-clock regulator; context-dependent transcriptional association. |
| RELB | 3.570 | 5.21e-10 | Noncanonical NF-kappa-B transcription factor. |
| BTG1 | 1.736 | 5.21e-10 | Transcriptional regulator associated with cell-cycle restraint. |
| RPS4Y1 | 25.886 | 5.21e-10 | Y-linked ribosomal protein; large signal may reflect donor sex composition. |
| DDX3Y | 23.091 | 9.34e-08 | Y-linked RNA helicase; large signal may reflect donor sex composition. |
| OSER1 | 1.477 | 1.78e-07 | Osmotic-stress response-associated gene; mechanism is not resolved here. |
| MCM6 | 2.547 | 1.91e-07 | DNA replication licensing/helicase complex component. |
| PELI1 | 2.532 | 3.47e-07 | Signaling ubiquitin ligase involved in innate/inflammatory pathways. |
| PIK3R1 | 1.761 | 3.75e-07 | Regulatory subunit of class I PI3K signaling. |
| USP36 | 1.767 | 6.04e-07 | Deubiquitinating enzyme with roles in ribosome biogenesis and protein regulation. |

### Top significant genes lower in MM

Ranked by adjusted p-value within the significant negative-log2FC set.

| Gene | log2FC | Adjusted p-value | Brief interpretation |
|---|---:|---:|---|
| PLEK | -2.914 | 7.54e-10 | Pleckstrin, a signaling/phospholipid-binding protein expressed in hematopoietic cells. |
| CD160 | -3.096 | 1.04e-07 | Immune receptor found on subsets of cytotoxic and innate-like lymphocytes. |
| UQCRHL | -2.581 | 1.91e-07 | Mitochondrial respiratory-chain component. |
| CX3CR1 | -3.788 | 1.73e-06 | Chemokine receptor associated with trafficking of effector lymphocytes. |
| KRCC1 | -2.294 | 2.24e-06 | Less-characterized protein; no specific T-cell interpretation assigned. |
| DDIT4 | -1.171 | 2.28e-06 | Stress-response regulator linked to mTOR signaling. |
| SLC25A20 | -2.676 | 2.41e-06 | Mitochondrial carnitine/acylcarnitine transporter. |
| FGR | -2.533 | 2.57e-06 | Src-family kinase with hematopoietic signaling roles. |
| ARL6IP5 | -1.150 | 3.23e-06 | ER-associated protein; specific T-cell implications are not inferred. |
| TRDV1 | -4.205 | 3.23e-06 | T-cell receptor delta variable segment, potentially reflecting gamma-delta T-cell representation. |

These annotations are concise gene-level context, not pathway enrichment or causal interpretation. The complete numerical results, including every tested gene and nonsignificant rows, are in [`../Results/Tables/differential_expression_all_genes.tsv`](../Results/Tables/differential_expression_all_genes.tsv). The same complete result set sorted by adjusted p-value is in [`../Results/Tables/differential_expression_ranked.tsv`](../Results/Tables/differential_expression_ranked.tsv). Directional top tables are in [`../Results/Tables/top_10_significant_up_in_MM.tsv`](../Results/Tables/top_10_significant_up_in_MM.tsv) and [`../Results/Tables/top_10_significant_down_in_MM.tsv`](../Results/Tables/top_10_significant_down_in_MM.tsv).

## Predefined immune gene panel

The requested panel contains 19 genes: exhaustion-associated (PDCD1, TIGIT, LAG3, HAVCR2, TOX), cytotoxicity (GZMB, GZMK, PRF1, NKG7, GNLY), memory-associated (IL7R, CCR7, TCF7, SELL), and interferon-response (STAT1, IRF1, IFNGR1, IFNGR2, JAK1). Seventeen genes had unique stable Ensembl mappings and were tested. PDCD1 and IFNGR2 were excluded because their feature-to-Ensembl mapping was ambiguous; they were not classified as low expression.

| Gene | log2FC (MM vs Healthy) | Adjusted p-value | Result |
|---|---:|---:|---|
| TIGIT | -1.284 | 0.08055 | Not significant |
| LAG3 | 0.290 | 0.64841 | Not significant |
| HAVCR2 | -0.427 | 0.69094 | Not significant |
| TOX | -0.504 | 0.45914 | Not significant |
| GZMB | -0.816 | 0.35113 | Not significant |
| GZMK | -1.652 | 0.02696 | Significant lower in MM |
| PRF1 | -2.223 | 3.91e-06 | Significant lower in MM |
| NKG7 | -0.814 | 0.15671 | Not significant |
| GNLY | -0.232 | 0.84034 | Not significant |
| IL7R | -0.550 | 0.38238 | Not significant |
| CCR7 | 0.262 | 0.77200 | Not significant |
| TCF7 | -0.053 | 0.95698 | Not significant |
| SELL | -0.491 | 0.62196 | Not significant |
| STAT1 | -0.395 | 0.53285 | Not significant |
| IRF1 | 0.219 | 0.54558 | Not significant |
| IFNGR1 | 1.766 | 0.00215 | Significant higher in MM |
| JAK1 | 0.376 | 0.46040 | Not significant |

Full panel statistics and mapping status are in [`../Results/Tables/predefined_immune_gene_panel.tsv`](../Results/Tables/predefined_immune_gene_panel.tsv).

## Interpretation and limitations

- The 9:3 group imbalance and only three healthy donors make dispersion and effect estimates unstable. Results should be treated as exploratory and require independent validation.
- The broad T-lineage pseudobulk pools marker-defined T-cell states. Differences may reflect a change in within-state expression, state proportions, or both; this is not a state-specific analysis.
- Marker-signature cell-state assignments are heuristic because no author barcode-level cell annotations were available. Stable-ID mapping discarded 10,496 of 26,188 source features because the mapping was unmapped, ambiguous, or duplicated.
- Donor age and sex appear in the author supplement only under labels that cannot be linked reliably to the 12 analyzed donors; donor-level batch/run and treatment metadata are unavailable in GEO. No covariate adjustment was possible from the verified metadata. The strong RPS4Y1 and DDX3Y signals make sex composition an important alternative explanation, but sex must not be assigned to donors from expression or from an unverified label mapping. The current results are not corrected for sex, age, treatment, or batch.
- If an author-provided crosswalk and donor-level covariates are found, reassess covariate completeness and condition overlap, then verify full rank and residual degrees of freedom before fitting any adjusted model. If a technical batch is perfectly confounded with disease status, its effect cannot be separated from condition in this cohort; integrated Harmony coordinates cannot resolve that identifiability problem.
- GEO does not expose complete clinical metadata for all donors. Findings should not be generalized to relapsed, treated, or other-tissue disease without further data.
- Seven Cook-filtered rows have no p-value/adjusted p-value and are retained in the output table; they are not counted as significant.
- No PCA, volcano plot, violin plot, pathway enrichment, or additional contrast was run in this stage.

## Output files

- `Results/Tables/differential_expression_all_genes.tsv`: all 8,737 tested genes with stable ID, symbol, base mean, log2FC, standard error, Wald statistic, p-value, adjusted p-value, significance, direction, and effect flags.
- `Results/Tables/differential_expression_ranked.tsv`: all tested genes ordered by adjusted p-value, with missing adjusted p-values last.
- `Results/Tables/top_10_significant_up_in_MM.tsv` and `top_10_significant_down_in_MM.tsv`: top ten significant genes for each direction.
- `Results/Tables/predefined_immune_gene_panel.tsv`: requested immune panel and mapping/test status.

## Four-panel figure assembled after differential expression

The reproducible figure script is `scripts/5_make_composite_figure.py`. It reads saved QC, pseudobulk, and DE outputs without refitting the model. The composite is saved as `Results/Figures/Figure1_four_panel_composite.png` (400 dpi) and `Results/Figures/Figure1_four_panel_composite.pdf`; the build details and omissions are in `Results/Tables/figure_build_summary.json`.

The panel summary is: (A) QC counts aggregated by independent donor, 56,612 cells before and 23,980 retained after QC across 12 donors; (B) PCA on the top 500 variable genes among 13,302 variable genes, PC1 58.1% and PC2 14.2%; (C) 8,730 genes with finite adjusted p-values plotted, with 606 higher and 600 lower in MM meeting both FDR < 0.05 and absolute log2FC >= 1; and (D) 17 of 19 requested immune genes plotted after stable-ID mapping. PDCD1 and IFNGR2 were absent or ambiguous in the tested feature mapping.

The PCA and volcano panels visualize the approved unadjusted donor-level `~ condition` model. Donor sex/age could not be linked reliably to the analyzed IDs, and donor-level batch/treatment covariates were unavailable; potential confounding remains unresolved. Panel D uses log2 normalized counts followed by gene-wise z-scores for display only. The figure is exploratory and does not establish causation or within-cell-state differential expression.
- `Results/Tables/deseq2_sample_statistics.tsv`: donor metadata and size factors.
- `Results/Tables/differential_expression_summary.json` and `.txt`: machine-readable and text run summaries.
- Pseudobulk inputs, metadata, gene annotation, and reconciliation audit are listed in `Results/Tables/`.
