#!/usr/bin/env python3
"""Run sparse cell QC and author-signature T-cell annotation on GSE205393.

This stage processes only the approved human bone-marrow MM and healthy
donors. GEO distributes one combined Seurat RDS. Its raw counts are a sparse
compressed-column matrix; library cells are evaluated from its column indices
without allocating a per-library expression-matrix copy. Per-cell metrics and
labels are released from working memory after each library. No pseudobulk
matrix is created here.

QC gates: raw RNA UMI counts >= 200 and < 2,500, then mitochondrial counts
< 10% of total counts. Detected genes are calculated and reported, not used as
an additional filter. A QC-passing cell is a T-lineage candidate when at least
two of TRAC, CD3D, CD3E, and CD247 are detected. Author T-cell states are scored
by the fraction of each state's significant positive markers detected in the
cell. A unique highest score is assigned; zero-score or tied cells remain
unassigned. Scores label cells only; raw counts remain untouched for later
aggregation.

The author Supplementary Data 1 workbook is a marker/signature source, not a
barcode-to-label map. Its checksum is verified before use. Stable Ensembl IDs
are mapped from submitted gene symbols using org.Hs.eg.db; the mapping and
annotation package version are saved for review. Unmapped/ambiguous symbols
remain explicitly marked.

Run from the project root: python -S scripts/2_qc_pseudobulk.py
Outputs are written under Results/Tables. Donor-level count aggregation,
differential expression, and figure generation are separate downstream stages
orchestrated by run_pipeline.sh.
"""

from __future__ import annotations

import argparse
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time

PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_INPUT = PROJECT_ROOT / "Data" / "raw" / "GSE205393_sc_BM_T_humans.RDS.gz"
DEFAULT_SIGNATURES = PROJECT_ROOT / "Data" / "raw" / "41467_2023_41562_MOESM5_ESM.xlsx"
DEFAULT_OUTPUT = PROJECT_ROOT / "Results" / "Tables"
SIGNATURE_SHA256 = "8b5ed5da6c2f05b88925d29af8cd19cafd15ac0f55126bad3567aaa7e34e3b80"
# Enforce the explicitly approved 6 GB (decimal) retry ceiling. PSS apportions
# shared pages across the Python driver and R child; raw R RSS is also bounded.
MAX_MEMORY_BYTES = 6_000_000_000
POLL_SECONDS = 0.001

R_EXTRACT_FEATURES = r'''
args <- commandArgs(trailingOnly = TRUE)
input_path <- args[[1]]
feature_path <- args[[2]]
obj <- readRDS(gzfile(input_path, open = "rb"))
if (!inherits(obj, "Seurat") || !"RNA" %in% names(obj@assays)) stop("Expected a Seurat object with an RNA assay")
rna <- obj[["RNA"]]
if (!"counts" %in% SeuratObject::Layers(rna)) stop("No raw RNA counts layer")
features <- rownames(SeuratObject::LayerData(rna, layer = "counts"))
if (is.null(features) || anyDuplicated(features)) stop("Feature symbols are missing or duplicated")
writeLines(features, feature_path, useBytes = TRUE)
cat("FEATURES_EXTRACTED\t", length(features), "\n", sep = "")
rm(obj, rna)
invisible(gc())
'''

R_MAP_FEATURES = r'''
args <- commandArgs(trailingOnly = TRUE)
feature_path <- args[[1]]
map_path <- args[[2]]
features <- readLines(feature_path, warn = FALSE, encoding = "UTF-8")
symbol_map <- AnnotationDbi::mapIds(
  org.Hs.eg.db::org.Hs.eg.db, keys = features, keytype = "SYMBOL",
  column = "ENSEMBL", multiVals = "list"
)
#Keep only unambiguous symbol to Ensembl matching 
mapped_lists <- lapply(symbol_map, function(x) unique(as.character(x[!is.na(x) & nzchar(x)])))
ensembl <- vapply(mapped_lists, function(x) if (length(x) == 1L) x[[1]] else NA_character_, character(1))
map_status <- vapply(mapped_lists, function(x) {
  if (length(x) == 0L) "unmapped" else if (length(x) > 1L) "ambiguous_symbol_to_multiple_ensembl" else "unique"
}, character(1))
duplicate_id <- !is.na(ensembl) & (duplicated(ensembl) | duplicated(ensembl, fromLast = TRUE))
map_status[duplicate_id] <- "duplicate_ensembl_across_features"
ensembl[duplicate_id] <- NA_character_
annotation_version <- as.character(utils::packageVersion("org.Hs.eg.db"))
feature_map <- data.frame(
  feature_symbol = features, ensembl_gene_id = ensembl, mapping_status = map_status,
  annotation_package = "org.Hs.eg.db", annotation_package_version = annotation_version,
  stringsAsFactors = FALSE
)
utils::write.table(feature_map, map_path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
cat("FEATURES_MAPPED\t", nrow(feature_map), "\t", annotation_version, "\n", sep = "")
'''

R_QC = r'''
args <- commandArgs(trailingOnly = TRUE)
input_path <- args[[1]]
signature_path <- args[[2]]
output_dir <- args[[3]]
feature_map_path <- args[[4]]
required_packages <- c("SeuratObject", "Matrix", "readxl")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop(paste("Required R packages missing:", paste(missing_packages, collapse = ", ")))
suppressPackageStartupMessages(library(SeuratObject))
suppressPackageStartupMessages(library(Matrix))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(gzfile(input_path, open = "rb"))
if (!inherits(obj, "Seurat")) stop("Input did not deserialize as a Seurat object")
if (!"RNA" %in% names(obj@assays)) stop("The object has no RNA assay")
object_class <- paste(class(obj), collapse = ",")
md <- obj[[]]
if (!all(c("orig.ident", "origin") %in% names(md))) stop("Required sample metadata are absent")

# Validate the raw count layer and its feature-by-barcode orientation.
rna <- obj[["RNA"]]
layers <- SeuratObject::Layers(rna)
if (!"counts" %in% layers) stop(paste("No raw RNA counts layer; layers are", paste(layers, collapse = ",")))
counts_all <- SeuratObject::LayerData(rna, layer = "counts")
if (!inherits(counts_all, "sparseMatrix")) stop("Raw RNA counts are not sparse; refusing a potentially large dense workflow")
if (nrow(counts_all) != nrow(rna) || ncol(counts_all) != nrow(md)) stop("Counts orientation does not match features x metadata cells")
if (!identical(colnames(counts_all), rownames(md))) stop("Count-layer barcodes are not identical and ordered like metadata row names")
if (!inherits(counts_all, "dgCMatrix")) stop(paste("Expected a compressed sparse column count matrix; found", paste(class(counts_all), collapse = ",")))
feature_symbols <- rownames(counts_all)
if (is.null(feature_symbols) || anyDuplicated(feature_symbols)) stop("Feature symbols are missing or duplicated")
# Release non-count Seurat assays/layers/reductions before scanning the stored
# values, which keeps the integrity check away from an object-sized RAM peak.
rm(rna, obj)
invisible(gc())
# Validate in bounded chunks: whole-layer round/abs expressions would allocate
# several temporary vectors proportional to all stored counts.
stored_values <- counts_all@x
chunk_size <- 1000000L
if (length(stored_values)) for (first in seq.int(1L, length(stored_values), by = chunk_size)) {
  last <- min(length(stored_values), first + chunk_size - 1L)
  values <- stored_values[first:last]
  invalid <- !is.finite(values) | values < 0
  if (!any(invalid)) invalid <- abs(values - round(values)) > 1e-8
  if (any(invalid)) stop("Raw count layer contains non-finite, negative, or non-integer values")
}
rm(stored_values, values, invalid)
#Identify mitochondrial genes for QC using the MT prefix 
mito_rows <- grepl("^MT-", feature_symbols)
if (!any(mito_rows)) stop("No mitochondrial genes matching ^MT- were found in feature names")
mito_lookup <- mito_rows

feature_map <- utils::read.delim(feature_map_path, check.names = FALSE, stringsAsFactors = FALSE)
if (!identical(feature_map$feature_symbol, feature_symbols)) stop("Stable-ID mapping feature order differs from the count layer")
utils::write.table(feature_map, file.path(output_dir, "feature_id_map.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE, na = "NA")

# Select the approved comparison only. Object-level A/B partitions collapse to
# one biological donor for later aggregation but are QC-processed separately.
library_id <- as.character(md$orig.ident)
donor_id <- sub("^(T[0-9]+)[AB]$", "\\1", library_id)
condition_raw <- as.character(md$origin)
target <- (condition_raw == "MM" & grepl("^T[0-9]+$", donor_id)) |
          (condition_raw == "HD" & donor_id %in% c("HD2", "HD3", "HD4"))
if (!any(target)) stop("No approved MM or healthy donor cells were identified")
expected_condition <- c(stats::setNames(rep("MM", 9), c("T2","T4","T5","T7","T8","T9","T10","T11","T12")),
                        stats::setNames(rep("HD", 3), c("HD2","HD3","HD4")))
observed_pairs <- unique(data.frame(donor_id = donor_id[target], condition = condition_raw[target], stringsAsFactors = FALSE))
if (any(!observed_pairs$donor_id %in% names(expected_condition))) stop("Unexpected donor identity in selected MM/HD cells")
if (any(expected_condition[observed_pairs$donor_id] != observed_pairs$condition)) stop("Donor-condition labels disagree with approved GEO crosswalk")
if (length(unique(observed_pairs$donor_id[observed_pairs$condition == "MM"])) != 9L ||
    length(unique(observed_pairs$donor_id[observed_pairs$condition == "HD"])) != 3L) {
  stop("Selected donor inventory is not the approved 9 MM versus 3 healthy")
}
libraries <- sort(unique(library_id[target]))

# Author Supplementary Data 1: significant up-regulated signature markers
# (author avg_log2FC > 0 and adjusted p-value < 0.05), matched by gene symbol.
sig <- as.data.frame(readxl::read_excel(signature_path, sheet = 1))
needed_sig <- c("avg_log2FC", "p_val_adj", "cluster", "gene")
if (!all(needed_sig %in% names(sig))) stop("Author signature workbook columns do not match audited format")
sig <- sig[is.finite(sig$avg_log2FC) & sig$avg_log2FC > 0 &
           is.finite(sig$p_val_adj) & sig$p_val_adj < 0.05 & !is.na(sig$cluster) & !is.na(sig$gene), , drop = FALSE]
sig$cluster <- as.character(sig$cluster)
sig$gene <- as.character(sig$gene)
state_names <- sort(unique(sig$cluster))
signature_genes <- lapply(state_names, function(state) unique(sig$gene[sig$cluster == state]))
names(signature_genes) <- state_names
signature_rows <- lapply(signature_genes, function(g) match(g, feature_symbols, nomatch = 0L))
signature_rows <- lapply(signature_rows, function(i) unique(i[i > 0L]))
if (any(lengths(signature_rows) == 0L)) stop(paste("Author signature(s) have no feature matches:",
  paste(names(signature_rows)[lengths(signature_rows) == 0L], collapse = ",")))
#Record how many published signature markers match the dataset 
signature_coverage <- data.frame(
  author_state = state_names,
  significant_positive_marker_symbols = lengths(signature_genes),
  exact_feature_symbol_matches = lengths(signature_rows),
  fraction_matched = lengths(signature_rows) / lengths(signature_genes),
  stringsAsFactors = FALSE
)
utils::write.table(signature_coverage, file.path(output_dir, "author_signature_gene_coverage.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
#Define the markers used for the respective T lineage sets 
t_markers <- c("TRAC", "CD3D", "CD3E", "CD247")
t_marker_rows <- match(t_markers, feature_symbols, nomatch = 0L)
if (any(t_marker_rows == 0L)) stop(paste("T-lineage gate markers missing:", paste(t_markers[t_marker_rows == 0L], collapse = ",")))

cell_tables <- vector("list", length(libraries))
library_rows <- vector("list", length(libraries))
for (i in seq_along(libraries)) {
  lib <- libraries[[i]]
  cell_names <- rownames(md)[target & library_id == lib]
  cells <- match(cell_names, colnames(counts_all))
  if (anyNA(cells)) stop(paste("Metadata/count barcode mismatch for library", lib))
  # Read CSC column slots directly so no per-library copy of the large sparse
  # matrix is materialized. Cells are still handled library by library.
  total_umi <- numeric(length(cells))
  detected_genes <- integer(length(cells))
  mito_umi <- numeric(length(cells))
  marker_n <- integer(length(cells))
  state <- rep("not_scored_QC_fail", length(cells))
  top_score <- second_score <- score_margin <- rep(NA_real_, length(cells))
  count_pass <- mito_pass <- qc_pass <- logical(length(cells))
  t_candidate <- rep(NA, length(cells))
  col_ptr <- counts_all@p
  row_index <- counts_all@i
  count_value <- counts_all@x
  for (k in seq_along(cells)) {
    col <- cells[[k]]
    first <- col_ptr[[col]] + 1L
    last <- col_ptr[[col + 1L]]
    if (first <= last) {
      rows <- row_index[first:last] + 1L
      values <- count_value[first:last]
      positive <- values > 0
      positive_rows <- rows[positive]
      total_umi[[k]] <- sum(values)
      detected_genes[[k]] <- sum(positive)
      mito_umi[[k]] <- sum(values[positive & mito_lookup[rows]])
    } else {
      positive_rows <- integer()
    }
    #Apply mitochondrial and RNA count QC thresholds 
    pct_mito_k <- if (total_umi[[k]] > 0) 100 * mito_umi[[k]] / total_umi[[k]] else NA_real_
    count_pass[[k]] <- total_umi[[k]] >= 200 & total_umi[[k]] < 2500
    mito_pass[[k]] <- pct_mito_k < 10
    qc_pass[[k]] <- count_pass[[k]] & mito_pass[[k]]
    if (qc_pass[[k]]) {
      marker_n[[k]] <- sum(t_marker_rows %in% positive_rows)
      t_candidate[[k]] <- marker_n[[k]] >= 2L
      if (t_candidate[[k]]) {
        score <- vapply(signature_rows, function(markers) sum(markers %in% positive_rows) / length(markers), numeric(1)) #score each state by fraction of markers detected
        best <- max(score)
        best_indices <- which(abs(score - best) < 1e-12)
        ordered_scores <- sort(score, decreasing = TRUE)
        second <- if (length(ordered_scores) > 1L) ordered_scores[[2L]] else 0
        if (best <= 0) { #leave cells unassigned when scores are 0 or tied 
          state[[k]] <- "no_signature_detected"
        } else if (length(best_indices) > 1L) {
          state[[k]] <- "ambiguous_tied_top_score"
        } else {
          state[[k]] <- state_names[[best_indices[[1L]]]]
        }
        top_score[[k]] <- best
        second_score[[k]] <- second
        score_margin[[k]] <- best - second
      } else {
        state[[k]] <- "not_T_lineage_gate"
      }
    }
  }
  pct_mito <- ifelse(total_umi > 0, 100 * mito_umi / total_umi, NA_real_)

  base <- data.frame(
    cell_barcode = cell_names, library_id = lib,
    donor_id = donor_id[match(cell_names, rownames(md))],
    condition = condition_raw[match(cell_names, rownames(md))],
    total_RNA_UMI = total_umi, detected_genes = detected_genes,
    mitochondrial_UMI = mito_umi, percent_mitochondrial = pct_mito,
    count_filter_pass = count_pass,
    mitochondrial_filter_pass_after_count = count_pass & mito_pass,
    qc_pass = qc_pass, t_lineage_marker_count = ifelse(qc_pass, marker_n, NA_integer_),
    t_lineage_candidate = t_candidate, author_state = state,
    top_signature_score = top_score, second_signature_score = second_score,
    signature_score_margin = score_margin, stringsAsFactors = FALSE
  )

  library_rows[[i]] <- data.frame(
    library_id = lib, donor_id = unique(base$donor_id), condition = unique(base$condition),
    n_cells_before_filtering = nrow(base),
    n_after_RNA_count_filter = sum(base$count_filter_pass),
    n_after_mito_filter = sum(base$mitochondrial_filter_pass_after_count),
    n_QC_retained = sum(base$qc_pass),
    n_T_lineage_candidates = sum(base$t_lineage_candidate %in% TRUE),
    n_author_state_assigned = sum(base$author_state %in% state_names),
    n_author_state_unassigned = sum(base$author_state %in% c("no_signature_detected", "ambiguous_tied_top_score")),
    median_total_RNA_UMI = stats::median(total_umi), median_detected_genes = stats::median(detected_genes),
    median_percent_mitochondrial = stats::median(pct_mito, na.rm = TRUE), stringsAsFactors = FALSE
  )
  cell_tables[[i]] <- base
  # Drop per-library metrics before processing the next library. The source
  # sparse matrix remains unchanged; no normalized counts are produced.
  rm(base, total_umi, detected_genes, mito_umi, pct_mito, count_pass, mito_pass, qc_pass,
     marker_n, state, top_score, second_score, score_margin, t_candidate)
  invisible(gc())
  cat("LIBRARY_DONE\t", lib, "\t", length(cell_names), "\t", library_rows[[i]]$n_QC_retained,
      "\t", library_rows[[i]]$n_T_lineage_candidates, "\n", sep = "")
  flush(stdout())
}

cell_qc <- do.call(rbind, cell_tables)
by_library <- do.call(rbind, library_rows)
by_library <- by_library[order(by_library$condition, by_library$donor_id, by_library$library_id), ]
donor_rows <- lapply(split(by_library, by_library$donor_id), function(d) data.frame(
  donor_id = d$donor_id[[1]], condition = d$condition[[1]], n_libraries = nrow(d),
  n_cells_before_filtering = sum(d$n_cells_before_filtering),
  n_after_RNA_count_filter = sum(d$n_after_RNA_count_filter),
  n_after_mito_filter = sum(d$n_after_mito_filter), n_QC_retained = sum(d$n_QC_retained),
  n_T_lineage_candidates = sum(d$n_T_lineage_candidates),
  n_author_state_assigned = sum(d$n_author_state_assigned),
  n_author_state_unassigned = sum(d$n_author_state_unassigned),
  meets_minimum_100_T_cells = sum(d$n_T_lineage_candidates) >= 100L,
  stringsAsFactors = FALSE
))
by_donor <- do.call(rbind, donor_rows)
by_donor <- by_donor[order(by_donor$condition, by_donor$donor_id), ]
t_cells <- cell_qc[cell_qc$qc_pass & cell_qc$t_lineage_candidate %in% TRUE, , drop = FALSE]
if (nrow(t_cells)) {
  state_counts <- as.data.frame(table(t_cells$donor_id, t_cells$condition, t_cells$author_state), stringsAsFactors = FALSE)
  names(state_counts) <- c("donor_id", "condition", "author_state", "n_cells")
  state_counts <- state_counts[state_counts$n_cells > 0, , drop = FALSE]
} else {
  state_counts <- data.frame(donor_id=character(), condition=character(), author_state=character(), n_cells=integer())
}
#save cell level annotations and summary tables for downstream analysis 
utils::write.table(cell_qc, file.path(output_dir, "cell_qc_annotation.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
utils::write.table(by_library, file.path(output_dir, "cell_qc_summary_by_library.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
utils::write.table(by_donor, file.path(output_dir, "cell_qc_summary_by_donor.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
utils::write.table(state_counts, file.path(output_dir, "cell_state_counts_by_donor.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
utils::write.table(signature_coverage, file.path(output_dir, "author_signature_gene_coverage.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

status <- c(
  "status=QC_AND_AUTHOR_SIGNATURE_ANNOTATION_STAGE_COMPLETE",
  paste0("object_class=", object_class),
  paste0("assay=RNA;available_layers=", paste(layers, collapse = ","), ";selected_layer=counts"),
  paste0("count_matrix_dimensions_features_by_barcodes=", nrow(counts_all), "x", ncol(counts_all)),
  paste0("count_matrix_class=", paste(class(counts_all), collapse = ",")),
  paste0("raw_count_values=nonnegative_integer_validated;features=", length(feature_symbols), ";barcodes=", ncol(counts_all)),
  paste0("mitochondrial_features_matching_^MT-=", sum(mito_rows)),
  paste0("stable_id_source=", unique(feature_map$annotation_package), " ", unique(feature_map$annotation_package_version)),
  paste0("stable_id_unique_mappings=", sum(feature_map$mapping_status == "unique")),
  paste0("stable_id_unmapped_or_ambiguous=", sum(feature_map$mapping_status != "unique")),
  paste0("author_signature_states=", length(state_names)),
  paste0("T_lineage_gate=at_least_2_detected_markers_of_", paste(t_markers, collapse = ",")),
  "QC_thresholds=total_RNA_UMI>=200_and_<2500;percent_mitochondrial<10;detected_genes_reported_not_filtered",
  paste0("target_donors_MM=", sum(by_donor$condition == "MM"), ";healthy=", sum(by_donor$condition == "HD")),
  paste0("donors_meeting_100_T_cell_minimum_MM=", sum(by_donor$condition == "MM" & by_donor$meets_minimum_100_T_cells),
         ";healthy=", sum(by_donor$condition == "HD" & by_donor$meets_minimum_100_T_cells)),
  paste0("QC_retained_cells=", sum(by_donor$n_QC_retained)),
  paste0("QC_retained_T_lineage_candidates=", sum(by_donor$n_T_lineage_candidates)),
  "pseudobulk_aggregation_performed_in_this_stage=NO",
  "differential_expression_performed_in_this_stage=NO"
)
writeLines(status, file.path(output_dir, "qc_annotation_status.txt"))
cat("STATUS\t", status[[1]], "\n", sep = "")
cat("LIBRARY_SUMMARY\n")
utils::write.table(by_library, stdout(), sep = "\t", quote = FALSE, row.names = FALSE)
cat("DONOR_SUMMARY\n")
utils::write.table(by_donor, stdout(), sep = "\t", quote = FALSE, row.names = FALSE)

# The loop has discarded each library slice; release the combined source object
# once the QC/annotation tables have been written.
rm(cell_qc, by_library, by_donor, state_counts, t_cells, counts_all, md)
invisible(gc())
'''

#hash file into system to avoid memory overload 
def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()

#Monitor appropriate memory usage 
def rss_bytes(pid: int) -> int | None:
    """Return Linux RSS for pid, or None after process exit."""
    try:
        status = Path(f"/proc/{pid}/status").read_text(encoding="ascii")
    except FileNotFoundError:
        return None
    match = re.search(r"^VmRSS:\s+(\d+)\s+kB$", status, re.MULTILINE)
    return int(match.group(1)) * 1024 if match else 0


def pss_bytes(pid: int) -> int | None:
    """Return proportional set size for pid, falling back to RSS."""
    try:
        status = Path(f"/proc/{pid}/smaps_rollup").read_text(encoding="ascii")
    except FileNotFoundError:
        return None
    match = re.search(r"^Pss:\s+(\d+)\s+kB$", status, re.MULTILINE)
    return int(match.group(1)) * 1024 if match else rss_bytes(pid)


def pipeline_pss_bytes(child_pid: int) -> int:
    """Sum proportional memory for this Python driver and its Rscript child."""
    return (pss_bytes(os.getpid()) or 0) + (pss_bytes(child_pid) or 0)

#Use R helper script for downstream analysis 
def run_r(code: str, script_args: list[str], rscript: str, timeout: int, label: str) -> tuple[str, str, float, float]:
    """Run one R stage while enforcing the memory ceiling."""
    with tempfile.TemporaryDirectory(prefix="gse205393_r_stage_") as temp_dir:
        r_file = Path(temp_dir) / f"{label}.R"
        r_file.write_text(code, encoding="utf-8")
        process = subprocess.Popen(
            [rscript, "--vanilla", "--default-packages=NULL", str(r_file), *script_args],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
        )
        peak_pss = 0
        peak_r_rss = 0
        start = time.monotonic()
        while process.poll() is None:
            current_pss = pipeline_pss_bytes(process.pid)
            current_r_rss = rss_bytes(process.pid) or 0
            peak_pss = max(peak_pss, current_pss)
            peak_r_rss = max(peak_r_rss, current_r_rss)
            if peak_pss >= MAX_MEMORY_BYTES or peak_r_rss >= MAX_MEMORY_BYTES:
                process.kill()
                stdout, stderr = process.communicate()
                raise RuntimeError(f"QC pipeline reached the 6,000,000,000-byte memory stop limit during R {label}; process-tree PSS peak={peak_pss / 1e9:.3f} GB, raw R RSS={peak_r_rss / 1e9:.3f} GB\n{stdout}\n{stderr}")
            if time.monotonic() - start > timeout:
                process.kill()
                stdout, stderr = process.communicate()
                raise TimeoutError(f"R {label} stage exceeded {timeout} seconds\n{stdout}\n{stderr}")
            time.sleep(POLL_SECONDS)
        stdout, stderr = process.communicate()
        if process.returncode != 0:
            raise RuntimeError(f"R {label} stage failed (exit {process.returncode})\n{stdout}\n{stderr}")
        return stdout, stderr, peak_pss / 1024**3, peak_r_rss / 1024**3

#Allow commands from the commandline to be used for downstrema analysis 
def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--signatures", type=Path, default=DEFAULT_SIGNATURES)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--rscript", default=shutil.which("Rscript") or "Rscript")
    parser.add_argument("--timeout", type=int, default=3600)
    args = parser.parse_args()
    input_path, signature_path, output_dir = args.input.resolve(), args.signatures.resolve(), args.output_dir.resolve()
    if not input_path.is_file():
        parser.error(f"processed Seurat object not found: {input_path}") #print error message if unable to locate Seurat object 
    if not signature_path.is_file():
        parser.error(f"author marker/signature workbook not found: {signature_path}") #print error message if unable to locate annotation signatures 
    if shutil.which(args.rscript) is None and not Path(args.rscript).is_file():
        parser.error(f"Rscript executable not found: {args.rscript}")
    signature_hash = sha256(signature_path)
    if signature_hash != SIGNATURE_SHA256:
        parser.error(f"author signature checksum mismatch: expected {SIGNATURE_SHA256}, observed {signature_hash}")

    output_dir.mkdir(parents=True, exist_ok=True)
    output_names = [
        "cell_qc_annotation.tsv", "cell_qc_summary_by_library.tsv", "cell_qc_summary_by_donor.tsv",
        "cell_state_counts_by_donor.tsv", "author_signature_gene_coverage.tsv", "feature_id_map.tsv",
        "qc_annotation_status.txt",
    ] #create specific files for supplementary tables and respective data 
    with tempfile.TemporaryDirectory(prefix=".qc_annotation_stage_", dir=output_dir) as staged:
        staged_dir = Path(staged)
        feature_path = staged_dir / "feature_symbols.txt"
        feature_map_path = staged_dir / "feature_id_map.tsv"
        extraction_out, extraction_err, extraction_pss_peak, extraction_rss_peak = run_r(
            R_EXTRACT_FEATURES, [str(input_path), str(feature_path)], args.rscript, args.timeout, "feature-extraction"
        )
        if not feature_path.is_file():
            raise RuntimeError(f"Feature extraction did not produce {feature_path}\n{extraction_out}\n{extraction_err}")
        mapping_out, mapping_err, mapping_pss_peak, mapping_rss_peak = run_r(
            R_MAP_FEATURES, [str(feature_path), str(feature_map_path)], args.rscript, args.timeout, "stable-id-mapping"
        ) #error handling suggesting feature extraction did not produce expected output values 
        if not feature_map_path.is_file():
            raise RuntimeError(f"Stable-ID mapping did not produce {feature_map_path}\n{mapping_out}\n{mapping_err}")
        stdout, stderr, qc_pss_peak, qc_rss_peak = run_r(
            R_QC, [str(input_path), str(signature_path), str(staged_dir), str(feature_map_path)],
            args.rscript, args.timeout, "qc-annotation"
        ) #error mapping suggesting ID handling did not produce necessary metrics for analysis purposes 
        peak_pss_gib = max(extraction_pss_peak, mapping_pss_peak, qc_pss_peak)
        peak_r_rss_gib = max(extraction_rss_peak, mapping_rss_peak, qc_rss_peak)
        for name in output_names:
            if not (staged_dir / name).is_file():
                raise RuntimeError(f"R stage did not produce expected output: {name}")
        status_path = staged_dir / "qc_annotation_status.txt"
        with status_path.open("a", encoding="utf-8") as handle: #memory metrics outputted 
            handle.write(f"peak_pipeline_process_tree_PSS_GiB={peak_pss_gib:.3f}\n")
            handle.write(f"peak_R_process_RSS_GiB={peak_r_rss_gib:.3f}\n")
            handle.write(f"author_signature_sha256={signature_hash}\n")
        for name in output_names:
            os.replace(staged_dir / name, output_dir / name)

    print(stdout, end="")
    if stderr.strip():
        print("R messages:", stderr.strip(), file=sys.stderr)
    print(f"PEAK_PIPELINE_PSS_GIB\t{peak_pss_gib:.3f}")
    print(f"PEAK_R_RSS_GIB\t{peak_r_rss_gib:.3f}")
    print(f"FEATURE_EXTRACTION\t{extraction_out.strip()}")
    print(f"STABLE_ID_MAPPING\t{mapping_out.strip()}")
    for message in (extraction_err, mapping_err):
        if message.strip():
            print("R messages:", message.strip(), file=sys.stderr)
    for name in output_names:
        print(f"OUTPUT\t{output_dir / name}")
    print("QC and author-signature annotation complete. No pseudobulk or DE was performed.") #message suggesting all steps up to pseudobulk so all QC and marker extraction processes ran successfully 
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
