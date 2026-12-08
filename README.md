# GSE205393 bone-marrow T-cell pseudobulk analysis in multiple myeloma

**Course:** BIOM/CIS/MTR 5350, Fall 2026  
**Analysis unit:** independent human donor  
**Status:** the approved exploratory comparison and reproducible pipeline have been run; the four-panel figure is available below. GitHub publication has not been done.

## Biological background

Multiple myeloma (MM) is a plasma-cell malignancy that develops in the bone marrow, where T cells participate in antitumor immunity and may change in abundance, state, and transcriptional activity during disease. Single-cell RNA sequencing can describe cellular heterogeneity, but cells from one person are not independent biological replicates. This project therefore sums raw counts across QC-retained T-lineage cells within each donor and compares donor-level profiles. The initial GSE246342 candidate is retained only as a documented dataset-selection audit; its one unique healthy donor was insufficient for the planned donor-level comparison.

## Question and hypothesis

**Question:** Among human bone-marrow T-lineage cells, are donor-level gene-expression profiles different between people with active multiple myeloma and healthy donors?

**Exploratory hypothesis:** the MM and healthy donor groups differ in expression of some genes, including genes related to T-cell activation, cytotoxicity, memory, exhaustion, or interferon response. This is a group-level, non-causal hypothesis. The analysis does not identify within-cell-state effects and does not establish that MM caused an observed difference.

## Dataset and cohort choice

The primary analysis uses the processed human bone-marrow Seurat object from [GSE205393](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205393), linked to Botta et al. (2023). The initially proposed [GSE246342](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246342) was audited but not used for expression analysis: its GEO matrix inventory represents **four identifiable MM donors and one unique healthy donor**. The healthy donor has two libraries (bone marrow and PBMC), which are repeated tissues from the same person and do not make two biological replicates. The BM-only comparison is therefore 4 MM versus 1 healthy donor; three of the four MM donors were sampled after CAR-T, while pretreatment BM provides only 1 versus 1. No selection supports the requested minimum of three independent donors per group or a well-replicated disease contrast. Although the linked publication reports a larger overall cohort, those totals are not represented by donor-resolved GSE246342 matrices. No GSE246342 expression matrix was downloaded or analyzed. The full evidence and final selection rationale are in [`Docs/DATASET_SELECTION_AUDIT.md`](Docs/DATASET_SELECTION_AUDIT.md).

GEO lists 17 human bone-marrow aspirates in the combined object: 9 MM, 3 healthy, 3 MGUS, and 2 smoldering MM (SMM). The primary comparison includes the 9 MM donors T2, T4, T5, T7, T8, T9, T10, T11, and T12, and the 3 healthy donors HD2, HD3, and HD4. MGUS and SMM are excluded. All included samples are bone marrow. The paper reports larger participant totals than the GEO human matrix inventory; the analysis uses the donors identifiable in the deposited object, not the publication-wide totals. The donor-level covariates and crosswalk limitations are described below and in the audit.

The processed data are provided as one combined, gzip-compressed Seurat RDS file rather than separate donor matrices. It contains the selected donors and the excluded MGUS/SMM samples, so the download cannot be restricted to only the 12 comparison donors. The pipeline also downloads the original paper's Supplementary Data 1 workbook, which provides cluster marker signatures. This workbook is a gene-signature source, not a barcode-level annotation file. No FASTQ or TCR-sequencing files are downloaded. The raw files are ignored by Git and are fetched automatically on the first pipeline run, then checksum-validated and reused if already complete.

## Analysis workflow

The canonical run is the ordered set of standalone scripts launched by [`run_pipeline.sh`](run_pipeline.sh). Processing is CPU-only, and large source data are handled through the sparse Seurat count layer with sample/library-wise processing.

1. **Acquire and validate data — [`scripts/1_download_data.py`](scripts/1_download_data.py).** Fetch the combined processed human RDS and author marker-signature workbook into `Data/raw/`. Stream downloads to temporary files, verify expected byte counts and SHA-256 checksums, read gzip/XLSX content fully, validate RDS readability with R, and reuse matching local files. No FASTQ, TCR, or unrelated supplementary files are requested.
2. **Cell QC and annotation — [`scripts/2_qc_pseudobulk.py`](scripts/2_qc_pseudobulk.py).** Inspect the raw RNA counts as a sparse feature-by-cell matrix, calculate per-cell total RNA UMIs, detected genes, and mitochondrial UMI fraction, and apply the approved thresholds: total UMIs **at least 200 and below 2,500**, followed by mitochondrial fraction **below 10%**. Detected genes are recorded but do not define a separate filter. The T-lineage gate requires at least 2 detected markers among **TRAC, CD3D, CD3E, and CD247**. Author marker signatures are used to assign a unique top state where possible; ties and zero-score cells are left without a state label. The primary analysis retains all QC-passing T-lineage candidates, including tied state assignments; it does not restrict the analysis to one marker-defined state. Each donor must contribute at least 100 retained T-lineage cells.
3. **Aggregate raw counts by donor — [`scripts/3_pseudobulk_aggregate.py`](scripts/3_pseudobulk_aggregate.py) and its R helper [`scripts/3_pseudobulk_aggregate.R`](scripts/3_pseudobulk_aggregate.R).** Sum unnormalized, unscaled, unlogged raw counts over retained T-lineage cells. Library partitions from the same donor are combined. Features are aligned and reported using unique Ensembl gene identifiers; ambiguous, unmapped, or duplicate symbol mappings are explicitly excluded. The scripts verify count/metadata identity, integer nonnegative counts, and per-donor count-total reconciliation.
4. **Differential expression — [`scripts/4_differential_expression.py`](scripts/4_differential_expression.py).** The independent donor is the replicate. The final cohort has 9 MM and 3 healthy donors, with no donor paired across conditions, so PyDESeq2 fits the unpaired negative-binomial design `~ condition`, using Healthy as the reference and testing MM versus Healthy. Genes are retained if they have at least 10 raw counts in at least 2 donor profiles. PyDESeq2 estimates median-ratio size factors and dispersions and performs a Wald test; Benjamini–Hochberg adjusted p-values are used. Significance is adjusted *p* < 0.05. The script preserves every tested gene in its output. Cook's filtering is enabled, independent filtering is disabled; seven tested rows have missing test p-values/adjusted p-values after Cook's filtering and are retained as missing rather than called significant. The large-effect flag is absolute log2 fold change at least 1; a separate count at least 2 is also reported.
5. **Assemble exploratory visualization — [`scripts/5_make_composite_figure.py`](scripts/5_make_composite_figure.py).** Generate Figure 1 from the saved QC, donor-level count, DE, and gene-panel outputs. Panel A shows pre/post-QC cell numbers by donor; B shows donor-level PCA using the 500 most variable genes (or all available variable genes if fewer), with size-factor-normalized counts transformed as log2(count + 1) and centered for PCA; C shows the DE volcano plot using FDR < 0.05 and absolute log2 fold change at least 1 for colored highlights; D displays the predefined immune-gene panel after log2 normalization and row-wise z-score scaling. These transformations are for visualization only; the DE model uses raw integer counts.

### Why pseudobulk?

Summing counts within donor makes the donor, rather than each individual cell, the independent replicate for differential expression. This avoids treating thousands of correlated cells from a small number of people as independent observations, a source of inflated false discoveries in single-cell differential-expression analyses. Pseudobulk here estimates a broad T-lineage group difference: it combines within-state expression changes with differences in the mixture of T-cell states. It is not a cell-state-specific analysis.

## Results summary

The executed comparison contains **12 independent donors (9 MM, 3 healthy)**. After QC, **23,980 of 56,612** target-cohort cells passed the count and mitochondrial filters, and **10,934** passed the T-lineage gate. All 12 donors exceeded the minimum of 100 retained T-lineage cells. The pseudobulk matrix contains **12 donor profiles × 15,692 uniquely mapped Ensembl genes**. The low-expression rule retained **8,737 genes for testing**.

At adjusted *p* < 0.05, **1,531 genes** were significant: **765 higher** and **766 lower** in MM. Of these, **1,206** also had absolute log2 fold change at least 1 and **219** had absolute log2 fold change at least 2. These are exploratory results from an unbalanced, small cohort and should not be treated as validated biomarkers or causal effects. The ten strongest results in each direction, numerical gene-level statistics, and interpretation notes are in [`Docs/GSE205393_DIFFERENTIAL_EXPRESSION_RESULTS.md`](Docs/GSE205393_DIFFERENTIAL_EXPRESSION_RESULTS.md) and the tables listed below.

The predefined 19-gene panel had 17 genes uniquely mapped and tested. **GZMK** (log2FC −1.652, adjusted *p* = 0.02696) and **PRF1** (−2.223, 3.91 × 10⁻⁶) were lower in MM; **IFNGR1** (1.766, 0.00215) was higher in MM. The other 14 tested panel genes did not meet the FDR threshold; this is not evidence that their expression is equivalent between groups. **PDCD1** and **IFNGR2** could not be uniquely mapped to Ensembl identifiers and were unavailable for testing, rather than tested nonsignificant.

The top upregulated results include the Y-linked genes **RPS4Y1** and **DDX3Y**. Their large effects make unmeasured sex composition a particular alternative explanation; the project does not assign sex to donors from these expression results. No sex, age, batch, treatment, or other donor covariate was included in the model.

## Figure 1

![Four-panel exploratory summary of donor-level T-cell pseudobulk analysis: A, cells before and after QC by donor; B, donor-level PCA; C, MM-versus-healthy volcano plot; D, normalized immune-gene panel heatmap.](Results/Figures/Figure1_four_panel_composite.png)

Download the vector version: [Figure1_four_panel_composite.pdf](Results/Figures/Figure1_four_panel_composite.pdf). The exact plotted gene counts, PCA variance, omitted values, and visualization rules are recorded in [`Results/Tables/figure_build_summary.json`](Results/Tables/figure_build_summary.json). In Panel C, 606 genes are highlighted higher and 600 lower in MM under the combined FDR/effect-size rule. The PCA uses 500 of 13,302 variable genes; PC1 explains 58.1% and PC2 14.2% of variance. The heatmap includes 17 of the 19 requested genes.

## Repository structure

```text
.
├── README.md
├── run_pipeline.sh
├── requirements.txt                 # resolved Python 3.12 dependency set
├── .gitignore
├── Data/
│   └── raw/                         # downloaded/ignored; contains the combined RDS and marker workbook
├── scripts/
│   ├── 1_download_data.py
│   ├── 2_qc_pseudobulk.py
│   ├── 3_pseudobulk_aggregate.py
│   ├── 3_pseudobulk_aggregate.R
│   ├── 4_differential_expression.py
│   └── 5_make_composite_figure.py
├── notebook/                        # supporting workflow notebooks; not needed to run the pipeline
├── environment/
│   ├── SETUP.md
│   ├── requirements.in
│   └── requirements.lock.txt
├── Docs/
│   ├── GSE205393_ANALYSIS_PLAN.md
│   ├── METHODOLOGY_DECISION_LOG.md
│   ├── DATASET_SELECTION_AUDIT.md
│   ├── AUTHOR_ANNOTATION_AUDIT.md
│   ├── GSE205393_QC_ANNOTATION_RESULTS.md
│   ├── GSE205393_DIFFERENTIAL_EXPRESSION_RESULTS.md
│   ├── AI_PROMPT_HISTORY.md
│   └── Final Project for BIOM535.docx  # uploaded course report
└── Results/
    ├── Figures/
    │   ├── Figure1_four_panel_composite.png
    │   └── Figure1_four_panel_composite.pdf
    └── Tables/                      # QC, annotation, pseudobulk, DE, and figure audit outputs
```

The active executable pipeline code is in lowercase `scripts/`; the initially created, empty uppercase `Scripts/` placeholder was removed. `Data/raw/` contents are intentionally excluded from version control and are recreated by the downloader. The notebooks document stages and inspection but are not the execution source of truth.

The submitted course report is included at [`Docs/Final Project for BIOM535.docx`](<Docs/Final Project for BIOM535.docx>).

### Main output files

**QC and annotation**

- `cell_qc_annotation.tsv`: per-cell QC metrics, donor/library/condition identity, T-lineage gate, and marker-signature assignment.
- `cell_qc_summary_by_library.tsv`, `cell_qc_summary_by_donor.tsv`: cell counts and QC summaries; repeated donor libraries are combined in donor summaries.
- `cell_state_counts_by_donor.tsv`, `author_signature_gene_coverage.tsv`: marker-state counts and source-signature coverage.
- `feature_id_map.tsv`: input-symbol to Ensembl mapping and explicit mapping status; `qc_annotation_status.txt`: run summary and validation status.

**Pseudobulk**

- `pseudobulk_cell_manifest.tsv`: selected cell-to-library/donor/condition map.
- `pseudobulk_counts.tsv`, `pseudobulk_counts_metadata.tsv`: raw donor-by-gene count matrix and matching sample metadata.
- `pseudobulk_counts_gene_annotation.tsv`: gene-symbol annotation for stable Ensembl IDs.
- `pseudobulk_count_totals_audit.tsv`: verifies donor pseudobulk totals against retained mapped cell counts.

**Differential expression and figure**

- `differential_expression_all_genes.tsv`: all 8,737 tested genes with identifier, symbol, base mean, log2 fold change, standard error, Wald statistic, *p*, adjusted *p*, and flags.
- `differential_expression_ranked.tsv`: same complete results ranked by adjusted *p*-value.
- `top_10_significant_up_in_MM.tsv`, `top_10_significant_down_in_MM.tsv`: ten strongest significant genes in each direction.
- `predefined_immune_gene_panel.tsv`: requested panel, mapping/testing status, estimates, and significance fields.
- `deseq2_sample_statistics.tsv`: donor metadata and fitted size factors.
- `differential_expression_summary.json` and `.txt`: machine-readable and human-readable design and result summaries.
- `figure_build_summary.json`: PCA, volcano, heatmap, exclusions, and plotting audit details.

Additional `preflight_*` TSV/TXT files preserve earlier GEO inventory records; they are not required to execute the current pipeline.

## Environment and installation

The verified execution environment is CPython **3.12.13** with the pinned packages in [`requirements.txt`](requirements.txt), including PyDESeq2 0.7.0, NumPy 2.5.5, pandas 3.1.2, SciPy 1.18.1, Matplotlib 3.11.2, and scikit-learn 1.9.1. The pipeline also requires R **4.5.2** and R packages SeuratObject 5.4.0, Matrix 1.7.6, readxl 1.5.0, AnnotationDbi 1.72.0, and org.Hs.eg.db 3.22.0. Python packages are fully pinned; R package installation commands are recorded below, but this repository does not currently contain an `renv.lock` file.

Install [uv](https://docs.astral.sh/uv/) and R/Rscript, then from the repository root run:

```bash
uv python install 3.12.13
ENV_DIR="${ENV_DIR:-$HOME/.venvs/gse205393-py312}"
uv venv --python 3.12.13 "$ENV_DIR"
uv pip sync --python "$ENV_DIR/bin/python" requirements.txt

Rscript --vanilla -e 'install.packages(c("SeuratObject", "Matrix", "readxl", "BiocManager"))'
Rscript --vanilla -e 'BiocManager::install(c("AnnotationDbi", "org.Hs.eg.db"), ask=FALSE, update=FALSE)'
```

The full-run command from the repository root is:

```bash
bash run_pipeline.sh
```

The runner finds its own repository root, changes to it, and selects Python in this order: an explicit `PYTHON` override, repository `.venv/bin/python`, the documented `$HOME/.venvs/gse205393-py312/bin/python`, or `python3.12` on `PATH`. It then verifies Python 3.12 and required packages, checks the R dependencies, constrains numerical libraries to one CPU thread, runs each stage in order, exits immediately on error, and checks that all 21 required nonempty outputs were regenerated. Set `PYTHON=/path/to/python3.12` or `RSCRIPT=/path/to/Rscript` when using custom locations. Do not run individual stages out of order unless their prerequisite outputs already exist.

### Clone and run

**There is now a public GitHub repository**, as requested; therefore a real clone command can be supplied. The clone-and-run commands will be:

```bash
git clone https://github.com/sajeevsinghkohli/GSE205393_mm_BM_Tcell_Pseudobulk.git
cd GSE205393_mm_BM_Tcell_Pseudobulk
# Then run the environment installation commands above and:
bash run_pipeline.sh
```

From its root, run the installation commands above and then `bash run_pipeline.sh`. The runner selects the documented Python 3.12 environment automatically when it is installed at its documented location; set `PYTHON` explicitly only if using a custom environment. The first run automatically downloads the two approved processed/annotation files; subsequent runs revalidate their checksums and reuse them, avoiding repeat downloads.

## Reproducibility, resource use, and limitations

The end-to-end pipeline was run from the repository root on 2026-12-04 with the documented Python 3.12 environment. All five stages completed, existing source files were reused after checksum checks, and all 21 expected nonempty tables/figures were regenerated. The source acquisition uses no raw FASTQ. Recorded data usage was about **682 MiB** in `Data/raw/` and **14 MiB** in `Results/` (about 696 MiB combined, excluding the environment). The run is CPU-only and limits numerical libraries to one thread. Peak process-tree proportional set size during QC was **4.733 GiB**, with R peak RSS **4.736 GiB**; this is below the approved 6,000,000,000-byte retry ceiling but slightly above the original 5 GB RAM target. End-to-end wall-clock time was not recorded, so no runtime estimate is claimed.

Key limitations:

- **Small, imbalanced cohort:** 9 MM versus 3 healthy donors limits precision and makes the results exploratory. Nonsignificance is not evidence of equivalence.
- **Potential confounding is unresolved:** the model is unadjusted. The available GEO/sample metadata lack verified donor-level sex, age, treatment, and sequencing batch/run values. The paper supplement's demographic labels could not be crosswalked reliably to the analyzed donor IDs. Batch or sex effects cannot be separated from condition without suitable metadata and overlap.
- **Cell composition and annotation:** the combined dataset contains mixed cell populations and did not provide barcode-level author annotations. A CD3-marker gate and author-signature scoring were used as approved heuristics. The broad T-lineage pseudobulk can reflect both state proportions and within-state expression; it is not a state-specific analysis.
- **Identifier mapping:** only 15,692 of 26,188 source features mapped uniquely to Ensembl identifiers; unresolved and duplicate mappings were excluded and are documented.
- **Cohort and clinical scope:** all analyzed samples are bone marrow, but treatment status is not confirmed per donor. The findings should not be generalized to other tissues, treatment settings, or disease stages without further data.
- **Exploratory inference:** no causal, pathway-enrichment, or independent validation claim is made. Strong Y-linked signals could reflect sex composition and should not be interpreted as MM biology without donor metadata.

## AI use and human oversight

AI assistance was used to inspect public GEO/publication materials, draft and revise code and documentation, and help implement the user-approved workflow. The user reviewed and explicitly approved the cohort choice, QC thresholds, marker-based annotation approach, donor-level model, and analysis stages. AI-generated suggestions did not replace the recorded data checks or the user's methodological decisions. See [`Docs/AI_PROMPT_HISTORY.md`](Docs/AI_PROMPT_HISTORY.md), [`Docs/GSE205393_ANALYSIS_PLAN.md`](Docs/GSE205393_ANALYSIS_PLAN.md), and [`Docs/METHODOLOGY_DECISION_LOG.md`](Docs/METHODOLOGY_DECISION_LOG.md); the data and annotation audits are linked above. Interpretations remain subject to human scientific review. In addition, the report itself was fully written by the student independently and the research question and specific methodological prompts as can be seen in the prompt summaries, methodological decisions and entire JSON .chat files all in the above repository were formulated by the student independently with inspiration from the types of specific prompts present in modules 39 and 40 from the BIOM5350 class and from prior knowledge on conducting scRNA sequencing analysis. No analysis decisions were made by the agent without first consulting the student and all specifics regarding dataset use, sample selection, QC, processing, statistics, etc. were specified by the student as can be seen in the aforementioned documentation. In addition, code was subsequently commented by the student based on understanding of each of the principal coding functions/independent understanding and notes made by the student can be seen across the files in the scripts folder for enhanced readability of the overarching workflow. 

## References

1. Botta C, Perez C, Larrayoz M, Puig N, Cedena MT, et al. Large T cell clones expressing immune checkpoints increase during multiple myeloma evolution and predict treatment resistance. *Nature Communications*. 2023;14. [doi:10.1038/s41467-023-41562-6](https://doi.org/10.1038/s41467-023-41562-6). GEO: [GSE205393](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205393). The author T-cell cluster marker signatures used here are from this paper's Supplementary Data 1 (MOESM5); they are not barcode-level cell labels.
2. Edgar R, Domrachev M, Lash AE. Gene Expression Omnibus: NCBI gene expression and hybridization array data repository. *Nucleic Acids Research*. 2002;30(1):207–210. [doi:10.1093/nar/30.1.207](https://doi.org/10.1093/nar/30.1.207).
3. Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*. 2014;15:550. [doi:10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8).
4. Muzellec B, Teleńczuk M, Cabeli V, Andreux M. PyDESeq2: a Python package for bulk RNA-seq differential expression analysis. *Bioinformatics*. 2023;39(9):btad547. [doi:10.1093/bioinformatics/btad547](https://doi.org/10.1093/bioinformatics/btad547).
5. Squair JW, Gautier M, Kathe C, Anderson MA, James ND, et al. Confronting false discoveries in single-cell differential expression. *Nature Communications*. 2021;12:5692. [doi:10.1038/s41467-021-25960-2](https://doi.org/10.1038/s41467-021-25960-2).
6. GEO record for the originally considered dataset: [GSE246342](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246342); it was not used for the primary analysis after the documented cohort/design audit.

The 19-gene immune panel categories and symbols were specified by the project; no external curated gene-set database was used. The original study's Supplementary Data 1 is cited for its cluster marker signatures. Dataset selection and methodological decisions are documented in [`Docs/METHODOLOGY_DECISION_LOG.md`](Docs/METHODOLOGY_DECISION_LOG.md).
