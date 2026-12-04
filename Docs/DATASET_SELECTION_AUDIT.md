# Dataset selection audit: GSE246342 and GSE205393

**Audit date:** 2026-12-03  
**Scope:** GEO series/sample metadata, GEO supplementary-file listings, and the linked publication for the initially proposed GSE246342 cohort, followed by comparison with the selected GSE205393 cohort. No GSE246342 expression matrices or FASTQ files were downloaded or analyzed. GSE205393 processed expression data were subsequently acquired and analyzed in the separate approved pipeline documented in the current analysis plan and result reports.

## Sources checked

- [GSE246342 GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246342)
- [GSE246342 family SOFT metadata](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246342/soft/GSE246342_family.soft.gz)
- [GSE246342 supplementary directory](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246342/suppl/) and its `filelist.txt`
- Linked publication: Ledergor et al., “CD4+ CAR T-cell exhaustion associated with early relapse of multiple myeloma after BCMA CAR T-cell therapy,” *Blood Advances* (2024), [PubMed 38574299](https://pubmed.ncbi.nlm.nih.gov/38574299/), [PMC11319832](https://pmc.ncbi.nlm.nih.gov/articles/PMC11319832/), DOI [10.1182/bloodadvances.2023012416](https://doi.org/10.1182/bloodadvances.2023012416)
- Related GEO SuperSeries: [GSE274187](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE274187), which contains GSE246342 and sibling subseries [GSE274185](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE274185)

## Final selection decision

The requested donor-level MM-versus-healthy analysis was **not performed on GSE246342**. Its seven listed T-cell GEX libraries represent four unique MM donors and **one unique healthy donor**: the two healthy libraries are bone marrow and PBMC from the same individual. A comparable bone-marrow-only selection is 4 MM versus 1 healthy donor, with three MM samples collected after CAR-T; the pretreatment bone-marrow contrast is only 1 versus 1. Thus the series cannot provide the requested minimum of three independent donors in each condition, and the available selections mix disease status with treatment/timepoint or tissue. The paper-wide participant counts do not replace the donor-resolved GSE246342 matrix inventory. No GSE246342 expression data were downloaded. The approved analysis instead used GSE205393 bone-marrow data (9 MM and 3 healthy donors); see [`GSE205393_ANALYSIS_PLAN.md`](GSE205393_ANALYSIS_PLAN.md) and the corresponding result reports.

## Finding in brief

GSE246342 is a subset of a longitudinal BCMA CAR-T study, not a balanced untreated MM-versus-healthy cohort. Its listed T-cell gene-expression count matrices cover **4 identifiable MM donors and 1 identifiable healthy donor**. The seven T-cell GEX libraries are five MM libraries from four donors and two control libraries from the same donor. The donor with two tissue libraries is not two replicates. The study publication reports 15 MM patients and five healthy participants overall, but the GSE246342 matrix/sample inventory does not expose donor-resolved expression matrices for those full numbers.

For the scientifically cleanest comparison in this accession, use pretreatment BM T cells from MM donor 01 and BM T cells from healthy donor 01. That is **1 donor versus 1 donor**, so it cannot support reliable inferential PyDESeq2 testing. Using all BM MM samples gives **4 versus 1 donors**, but three MM samples are post-treatment; treatment/timepoint is mixed with disease status. No selection from GSE246342 meets the requested minimum of three independent donors per group.

## T-cell gene-expression matrices listed for GSE246342

GEO sample titles and characteristics identify the following seven T-cell gene-expression libraries. T1/T2/T3/T4/T5/T42/T43 are study library labels, not donor identifiers.

| GSM | Study library | Individual / group | Source tissue | GEO timepoint | Matrix availability in supplementary listing | Candidate use |
|---|---|---|---|---|---|---|
| GSM7867490 | T1_GEX | MM patient 01 | Bone marrow | Baseline, before CAR-T | Yes: `GSM7867490_T1_matrix.mtx.gz` plus barcodes/features in `GSE246342_RAW.tar` | Pretreatment BM; one MM donor |
| GSM7867492 | T2_GEX | MM patient 01 | PBMC | Baseline, before CAR-T | Yes: `GSM7867492_T2_matrix.mtx.gz` plus barcodes/features in `GSE246342_RAW.tar` | Pretreatment PBMC; same MM donor as T1 |
| GSM7867494 | T3_GEX | MM patient 02 | Bone marrow | 180 days post-treatment | Yes: series-level `GSE246342_T3_matrix.mtx.gz` plus T3 barcodes/features | Post-treatment; exclude from primary disease-status comparison |
| GSM7867497 | T4_GEX | MM patient 03 | Bone marrow | 270 days post-treatment | Yes: series-level `GSE246342_T4_matrix.mtx.gz` plus T4 barcodes/features | Post-treatment; exclude from primary disease-status comparison |
| GSM7867500 | T5_GEX | MM patient 04 | Bone marrow | 30 days post-treatment | Yes: `GSM7867500_T5_matrix.mtx.gz` plus barcodes/features in `GSE246342_RAW.tar` | Post-treatment; exclude from primary disease-status comparison |
| GSM7867502 | T42_GEX | Healthy donor 01 | Bone marrow | Healthy control | Yes: `GSM7867502_T42_matrix.mtx.gz` plus barcodes/features in `GSE246342_RAW.tar` | BM control; one identifiable healthy donor |
| GSM7867504 | T43_GEX | Healthy donor 01 | PBMC | Healthy control | Yes: `GSM7867504_T43_matrix.mtx.gz` plus barcodes/features in `GSE246342_RAW.tar` | PBMC control; same healthy donor as T42 |

The file list gives compressed matrix sizes of roughly 20–70 MB each. T3/T4 have separate series-level matrix/barcode/feature files. The full `GSE246342_RAW.tar` is about 358 MB and contains processed 10x files, not FASTQ files. The direct matrix/barcode/feature files are suitable candidates for a low-storage workflow, pending validation that the matrix values are raw integer UMI counts. No need is apparent to download the full tar when only approved sample files are required.

## Other GSE246342 sample records

| GSM(s) | Record type | Individual / tissue / time | Why not a T-cell GEX replicate |
|---|---|---|---|
| GSM7867491, GSM7867493, GSM7867496, GSM7867499, GSM7867501, GSM7867503, GSM7867505 | TCR/VDJ libraries paired with T1/T2/T3/T4/T5/T42/T43 | Same donor, tissue, and timepoints as the corresponding T-cell GEX records | TCR libraries/contig annotations are not gene-expression count matrices for this analysis |
| GSM7867495, GSM7867498 | Surface-protein/ADT records paired with T3/T4 | MM patients 02/03, BM, 180/270 days post-treatment | Not gene-expression matrices; no independent donors |
| GSM7867506 | M1_GEX | MM patient 01, BM, baseline; non-B/non-T cells | Gene-expression matrix exists, but wrong cell population for the T-cell question |
| GSM7867507 | M2_GEX | MM patient 01, PBMC, baseline; non-B/non-T cells | Gene-expression matrix exists, but wrong cell population for the T-cell question |

The two non-B/non-T matrices should not be added to the T-cell pseudobulk. The series feature-reference file describes surface-protein reagents; it is not a substitute for per-cell T-cell subtype annotations.

## Cell populations, tissues, and timepoints

- GEO describes the T-cell samples as sorted CD45+ CD19− CD3+ cells. The non-B/non-T samples were sorted CD45+ CD19− CD3−. Thus, the seven T-cell GEX libraries are already sample-level T-cell populations.
- The publication resolved 14 T-cell states, including CD4/CD8, naïve, effector, regulatory, and cycling/exhaustion-related states. The listed GSE246342 expression matrix files do not include a cell-by-cell state annotation table. They support analysis of the sorted T-cell population as a whole; subtype-specific pseudobulk would require cell-level annotations not listed in these supplementary files.
- T-cell tissues represented are BM and PBMC. MM patient 01 and healthy donor 01 each have both tissues; MM patients 02–04 have BM only. Do not pool BM and PBMC.
- MM timepoints represented among T-cell GEX matrices are baseline for patient 01, 30 days post-treatment for patient 04, 180 days post-treatment for patient 02, and 270 days post-treatment for patient 03. Healthy donor 01 is labeled “Healthy control.”
- The publication describes healthy controls as participants undergoing hip-replacement surgery for isolated osteoarthritis. GEO labels one individual, `Healthy_donor_01`, with BM and PBMC libraries. GEO metadata do not say that these are pooled samples from all five publication controls or provide separable cell-level donor labels for them. Count only one identifiable donor from the submitted metadata.

## Publication cohort and relationship to GEO

The paper reports 15 MM patients with 78 longitudinal samples and five healthy participants; it also reports 690,939 analyzed T cells and 227,420 non-B/non-T cells. It describes BM and blood collection before and after anti-BCMA CAR-T treatment, when samples were available. The public record for GSE246342 lists the smaller sample set above. The difference means the publication's total cohort size must not be substituted for GSE246342's matrix-level donor count.

The linked SuperSeries GSE274187 also contains sibling GSE274185. That sibling lists T-cell expression CSVs for MM patient 04 at a nominal −30-day timepoint and MM patient 11 at a nominal −14-day timepoint (two PBMC T-cell records for patient 11), plus non-B/non-T files for patients 02/03. Patient 04 is already represented as a donor in GSE246342, so this adds at most one new identifiable MM donor (patient 11), not new healthy donors. These CSV files are outside GSE246342 and their count semantics were not checked; do not combine them without a separate review and approval.

## Confounding and statistical suitability

| Restriction | Available donors | Main issue |
|---|---:|---|
| BM, all listed T-cell GEX | MM 4; healthy 1 | Three MM donors are post-CAR-T; treatment/timepoint differs by group, and the control group has one donor. |
| BM, pretreatment only | MM 1; healthy 1 | Biologically comparable tissue and treatment state, but no replication for inferential DE. |
| PBMC, baseline/control | MM 1; healthy 1 | Same donors each have one PBMC library; no replication. |
| Mixed BM and PBMC | MM 4; healthy 1 | Tissue composition is imbalanced and tissue libraries from one donor are not independent. |

The article's larger set may permit a stronger contrast if donor-level pretreatment BM matrices for at least three MM and three healthy donors can be located. The GEO files reviewed here do not establish that those matrices are available in a processed, donor-resolved form. The article's prior single-cell DGE used MAST with detected-gene count as a covariate and FDR correction; that is not a donor-level pseudobulk analysis. The planned pseudobulk analysis must treat donors as replicates, rather than treating the many cells as replicates.

## Proposed direction for the project

1. Do not fit a disease-versus-healthy PyDESeq2 model using GSE246342 alone.
2. Prefer a processed cohort with donor-resolved raw UMI counts from pretreatment MM BM T cells and healthy BM T cells, with at least three independent donors in each group (more is preferable). Verify that the sample-level data actually match the group counts before committing to it.
3. First investigate whether the publication's full 15-patient/five-control data are available as processed donor-level matrices and annotations. If not, consider another public cohort only after the user approves a scope change.
4. If restricted to GSE246342, frame this as a descriptive/pilot pseudobulk and QC demonstration, report the 1-versus-1 pretreatment comparison without inferential p-values, and agree on a different display item. Do not describe it as a statistically powered disease-status test.

Historical provisional status at the time this section was written: no matrix acquisition, pseudobulk aggregation, or differential expression had yet been performed. Those stages were subsequently approved and completed using GSE205393; see the final decision and implementation records at the top of this file.

## Broadened search: GSE205393 and GSE232988

**Review date:** 2026-12-03. This section records public GEO metadata, supplementary file listings, and linked-publication details. Expression matrices were not downloaded or inspected.

### GSE205393: closest biological match, pending object validation

- GEO series: [GSE205393](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205393), “Single cell sequencing of bone marrow infiltrating T lymphocytes in mice and humans affected by monoclonal gammopathies.” The record describes 17 human BM aspirates: 9 MM, 3 healthy, 3 MGUS, and 2 SMM; it also includes eight mouse samples, which are outside the human comparison.
- Linked paper: Botta et al., “Large T cell clones expressing immune checkpoints increase during multiple myeloma evolution and predict treatment resistance,” *Nature Communications* (2023), [PubMed 37730678](https://pubmed.ncbi.nlm.nih.gov/37730678/), [PMC10511411](https://pmc.ncbi.nlm.nih.gov/articles/PMC10511411/), DOI [10.1038/s41467-023-41562-6](https://doi.org/10.1038/s41467-023-41562-6). The paper reports a larger 22-person human sequencing cohort (4 healthy, 4 MGUS, 4 SMM, 10 newly diagnosed MM). GEO has 17 human sample records, and its 17 records—not the paper total—set the maximum public cohort N for this proposal.
- GEO supplementary directory lists `GSE205393_sc_BM_T_humans.RDS.gz` at 681 MB and a separate mouse RDS at 373 MB. Human raw data are not uploaded because of privacy concerns. The human file is one combined processed object rather than separate count-matrix files for each donor. At the time of the original public-data audit, its contents were unverified; the later metadata-only preflight is documented in the addendum below. Count-layer semantics and sparsity remain unverified.
- Human GSMs and provisional primary selection:

| GEO GSM | GEO title | Proposed use |
|---|---|---|
| GSM6211314 | T2 [T lymphocytes] | MM; provisional inclusion |
| GSM6211315 | T4 [T lymphocytes] | MM; provisional inclusion |
| GSM6211316 | T5 [T lymphocytes] | MM; provisional inclusion |
| GSM6211317 | T7 [T lymphocytes] | MM; provisional inclusion |
| GSM6211318 | T8 [T lymphocytes] | MM; provisional inclusion |
| GSM6211319 | T9 [T lymphocytes] | MM; provisional inclusion |
| GSM6211320 | T10 [T lymphocytes] | MM; provisional inclusion |
| GSM6211321 | T11 [T lymphocytes] | MM; provisional inclusion |
| GSM6211322 | T12 [T lymphocytes] | MM; provisional inclusion |
| GSM6211323 | HD2 [T lymphocytes] | Healthy; provisional inclusion |
| GSM6211324 | HD3 [T lymphocytes] | Healthy; provisional inclusion |
| GSM6211325 | HD4 [T lymphocytes] | Healthy; provisional inclusion |
| GSM6211326 | MGUS34661 [T lymphocytes] | Exclude from primary contrast |
| GSM6211327 | MGUS35162 [T lymphocytes] | Exclude from primary contrast |
| GSM6211328 | MGUS36784 [T lymphocytes] | Exclude from primary contrast |
| GSM6211329 | SMM34800 [T lymphocytes] | Exclude from primary contrast |
| GSM6211330 | SMM36142 [T lymphocytes] | Exclude from primary contrast |

  GEO series-level counts and sample title patterns support a provisional 9-MM/3-healthy selection, but sample-level characteristics do not provide a full diagnosis-to-donor crosswalk. Verify each selected GSM's donor, condition, tissue, and uniqueness in the processed object before using it.
- Tissue and population: human records describe bone marrow and T lymphocytes. The paper describes FACS sorting a mixture that included CD3+ T cells, CD56+ NK cells, CD300e+ monocytes, and CD19+ B cells; it then identifies 16 T-cell subsets. The submitted object must be checked for published cell labels. Proposed primary analysis is all broad T cells, excluding non-T populations, not 16 separate subtype tests.
- The paper reports 10x 5′ single-cell RNA/TCR sequencing, Cell Ranger 6.0, and Seurat 4.0. Its reported cell QC is mitochondrial expression <10% and at least 200 but fewer than 2,500 mRNA counts per cell. It reports sample viability >90% and a BM hemodilution assessment. Apply the published cell thresholds only if the RDS contains relevant cells/metrics and has not already been filtered. No added doublet rule is proposed.
- GEO GSM-level treatment, age/sex, and sequencing-batch metadata are incomplete. The paper calls the MM cases active/newly diagnosed; do not state treatment-naive status without a donor-resolved source. Batch/condition balance and clinical covariates remain unresolved.
- **Provisional group size:** MM n=9, healthy n=3; all BM; one donor pseudobulk per unique donor. This meets the requested three-donor minimum in each group but is small and imbalanced. Use as exploratory, not powered/confirmatory.

### GSE232988: higher donor count, but unsorted marrow

- GEO series: [GSE232988](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE232988). GEO describes 123 whole-BM aspirate mononuclear-cell donors: 31 healthy volunteers, 32 active MM, 28 MGUS, and 32 SMM. The linked 2025 paper is “Immunophenotypic changes in the tumor and tumor microenvironment during progression to multiple myeloma,” *PLOS Genetics*, [PubMed 41056512](https://pubmed.ncbi.nlm.nih.gov/41056512/), DOI [10.1371/journal.pgen.1011848](https://doi.org/10.1371/journal.pgen.1011848).
- GEO lists per-sample processed 10x `raw_feature_bc_matrix.h5` files, `GSE232988_Integrated_processed_data.h5ad.gz` (about 4.20 GB), and `GSE232988_RAW.tar` (about 5.35 GB). The H5AD and tar exceed the requested disk cap and are excluded. The 31 healthy plus 32 MM per-sample H5 files total about 2.82 GB if retained together; a streaming workflow would download, process, and delete one sample at a time.
- All selected samples are BM, and the sample design supplies 32 MM and 31 healthy donor records. However, these are unsorted marrow mononuclear cells. No small annotation file for the per-cell T-cell identities was found in the GEO supplementary listing. Selecting T cells would need a separately validated marker/annotation rule. Treatment/demographic metadata are incomplete, and experiment-ID balance should be checked before modeling.
- This option has much stronger nominal donor replication but a less direct T-cell input and greater cell-annotation work. Do not switch to it without approving that tradeoff.

### Recommendation across candidates

1. **Preferred pending validation:** GSE205393 with the 9 active-MM and 3 healthy BM T-cell records above. It best matches the requested population/tissue and clears the three-donor minimum, but depends on confirming exact GSM-to-donor mapping, raw integer counts, cell annotation, and memory use from the combined RDS.
2. **Alternative:** GSE232988 if the combined RDS fails the raw-count/resource gate and the user approves marker-based T-cell identification in unsorted BM. It has 32 MM and 31 healthy donor samples but more potential annotation and clinical/batch uncertainty.
3. **Do not pool accessions.** GSE246342 or another cohort must not be pooled into the primary DE model because study/accession processing is confounded with condition and sampling design.

## Historical processed-object metadata preflight (2026-12-03; superseded)

The user later approved downloading the selected processed data and then approved the QC stage. The combined human RDS was downloaded and validated; a metadata-only preflight was run with a 4 GiB R RSS stop guard. This preflight did not extract expression layers or calculate/apply cell QC.

- The object is a Seurat object with 26,188 features and 75,753 cells. Metadata fields include `orig.ident`, `nCount_RNA`, `nFeature_RNA`, `origin`, `percent.mt`, clonotype fields, and numeric clustering fields (`RNA_snn_res.0.5`, `seurat_clusters`, `RNA_snn_res.1`). There is no explicit per-cell cell-type/identity/annotation or predicted-cell-type field.
- The linked publication's methods describe FACS sorting a mixture of T cells, NK cells, monocytes, and B cells. This means the object is a mixed-cell input, despite GEO's “T lymphocytes” sample titles. Numeric clusters do not establish T-cell identity. Under the user's instruction, processing stopped before QC.
- Object metadata map to 9 MM IDs (T2, T4, T5, T7, T8, T9, T10, T11, T12) and 3 healthy IDs (HD2, HD3, HD4). A/B partitions for T7, T8, T10, and T11 map to the same donor and must never count as independent replicates. These are donor/status labels, not confirmation that each donor has at least 100 QC-passing T cells.
- The metadata-only mixed-cell inventory is in `Results/Tables/preflight_cells_by_library.tsv` and `preflight_donors.tsv`; status is recorded in `preflight_status.txt`. Peak R RSS was 3.82 GiB. The raw count layer, stable feature IDs, integer/nonnegative properties, and cell-level QC metrics were not validated or applied.

**Status at that historical checkpoint:** A trustworthy per-cell T-cell annotation source or an explicitly approved cell-identification method was required before cell QC and donor pseudobulk. In later approved stages, the user authorized a CD3-marker gate plus author-signature scoring; the completed heuristic method and its limitations are documented in `AUTHOR_ANNOTATION_AUDIT.md` and `GSE205393_QC_ANNOTATION_RESULTS.md`. The early “stop” statements in this subsection describe that checkpoint and are superseded by the later completed pipeline.


## Final implemented cohort and project naming (2026-12-04)

The selected comparison is GSE205393 human bone marrow: MM donor IDs T2, T4, T5, T7, T8, T9, T10, T11, T12 (n=9) and healthy donor IDs HD2, HD3, HD4 (n=3). GSE246342 was excluded because only one unique healthy donor is represented; its second healthy record is a second tissue library from that donor. The project directory and current-result documents name GSE205393 to match the data actually analyzed. Historical GSE246342 findings remain here because they explain the approved cohort change.
