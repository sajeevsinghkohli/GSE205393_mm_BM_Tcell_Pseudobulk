#!/usr/bin/env Rscript
# Aggregate approved, QC-passing T-lineage cells into donor-level raw counts.
# The source is one combined sparse Seurat object. Counts are read from its
# RNA counts layer, one donor at a time; no normalized assay is used.

#Load packages for Seurat object access and sparse matrix operations
suppressPackageStartupMessages({
  library(SeuratObject)
  library(Matrix)
})
#Parse command line arguments for specifying input and output
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) {
  stop("Usage: 3_pseudobulk_aggregate.R <rds.gz> <cell_manifest.tsv> <feature_map.tsv> <counts.tsv> <audit.tsv>")
}
rds_path <- args[[1L]]
manifest_path <- args[[2L]]
feature_map_path <- args[[3L]]
counts_path <- args[[4L]]
audit_path <- args[[5L]]
#Load selected cell manifest and previously specified gene mappping
manifest <- read.delim(manifest_path, check.names = FALSE, stringsAsFactors = FALSE)
feature_map <- read.delim(feature_map_path, check.names = FALSE, stringsAsFactors = FALSE)
required_manifest <- c("cell_barcode", "library_id", "donor_id", "condition")
required_map <- c("feature_symbol", "ensembl_gene_id", "mapping_status")
if (!all(required_manifest %in% names(manifest))) stop("Selected-cell manifest lacks required columns") #confirm input tables contain required metadata
if (!all(required_map %in% names(feature_map))) stop("Feature map lacks required columns")
if (anyDuplicated(manifest$cell_barcode)) stop("Selected cell barcodes are duplicated")
if (anyDuplicated(feature_map$feature_symbol)) stop("Feature symbols in the mapping table are duplicated")
feature_map <- feature_map[feature_map$mapping_status == "unique" & !is.na(feature_map$ensembl_gene_id), , drop = FALSE] #Retain genes with unambiguous mapping
if (anyDuplicated(feature_map$ensembl_gene_id)) stop("Selected stable gene IDs are duplicated")

message("Reading processed Seurat object; this step uses the original sparse raw counts.") #Deserialize original Seurat object
rds_connection <- gzfile(rds_path, open = "rb")
obj <- readRDS(rds_connection)
close(rds_connection)
if (!inherits(obj, "Seurat")) stop("Input RDS is not a Seurat object")
md <- obj[[]] #retrieve original metadata and verify identifiers 
if (!all(c("orig.ident", "origin") %in% names(md))) stop("Seurat metadata lacks donor/library fields")
rna <- obj[["RNA"]] #extract raw RNA counts 
if (!"counts" %in% SeuratObject::Layers(rna)) stop("RNA counts layer is absent")
counts <- SeuratObject::LayerData(rna, layer = "counts")
if (!inherits(counts, "dgCMatrix")) stop("Expected sparse dgCMatrix RNA counts")
source_map <- read.delim(feature_map_path, check.names = FALSE, stringsAsFactors = FALSE) #verify gene identities match original feature map 
if (nrow(counts) != nrow(source_map) || !identical(rownames(counts), source_map$feature_symbol)) {
  stop("Count feature names/order do not match feature_id_map.tsv")
}
if (!identical(colnames(counts), rownames(md))) stop("Count barcodes do not align with Seurat metadata")

donor_from_library <- sub("^(T[0-9]+)[AB]$", "\\1", as.character(md$orig.ident)) #collapse library partitions into individual donors 
expected_from_source <- as.character(md$origin)
manifest_index <- match(manifest$cell_barcode, colnames(counts)) #match selected cells to source matrix and validate metadata 
if (anyNA(manifest_index)) stop("Some approved annotated barcodes are absent from the count matrix")
if (any(donor_from_library[manifest_index] != manifest$donor_id)) stop("Cell donor IDs disagree with source library metadata")
if (any(expected_from_source[manifest_index] != manifest$condition)) stop("Cell conditions disagree with source metadata")

source_rows <- match(feature_map$feature_symbol, rownames(counts)) #construct lookup between source matrix rows and retained Ensembl genes
if (anyNA(source_rows)) stop("A uniquely mapped feature is absent from the raw count matrix")
row_to_gene <- rep(NA_integer_, nrow(counts))
row_to_gene[source_rows] <- seq_along(source_rows)
gene_ids <- feature_map$ensembl_gene_id
donors <- sort(unique(manifest$donor_id)) #confirm cohort of approved nine MM and three healthy donors
if (length(donors) != 12L) stop("Expected 12 distinct biological donors")
conditions <- setNames(vapply(donors, function(d) unique(manifest$condition[manifest$donor_id == d]), character(1)), donors)
if (sum(conditions == "MM") != 9L || sum(conditions == "HD") != 3L) stop("Expected 9 MM and 3 HD donors")

pb <- matrix(0, nrow = length(donors), ncol = length(gene_ids), #initialize donor by gene pseudobulk matrix and aggregation audit 
             dimnames = list(donors, gene_ids))
audit <- vector("list", length(donors))
names(audit) <- donors
col_ptr <- counts@p #access sparse column slots to avoid dense matrix copies 
row_index <- counts@i + 1L
count_value <- counts@x

for (donor in donors) { #process biological donors independently 
  cell_barcodes <- manifest$cell_barcode[manifest$donor_id == donor]
  cell_indices <- match(cell_barcodes, colnames(counts))
  donor_counts <- numeric(length(gene_ids))
  mapped_total_from_cells <- 0
  for (cell in cell_indices) { #iterate through retained cells using sparse matrix column indices 
    first <- col_ptr[[cell]] + 1L
    last <- col_ptr[[cell + 1L]]
    if (first <= last) {
      positions <- seq.int(first, last)
      genes <- row_to_gene[row_index[positions]]
      keep <- !is.na(genes) #exclude genes without unique Ensembl mappings 
      if (any(keep)) {
        values <- count_value[positions[keep]]
        mapped_genes <- genes[keep]
        donor_counts[mapped_genes] <- donor_counts[mapped_genes] + values #sum raw UMI counts across all cells from the donor  
        mapped_total_from_cells <- mapped_total_from_cells + sum(values)
      }
    }
  }
  if (any(!is.finite(donor_counts)) || any(donor_counts < 0) || any(abs(donor_counts - round(donor_counts)) > 1e-8)) { #confirm expression consists of integers 
    stop(paste("Invalid aggregated raw counts for donor", donor))
  }
  if (sum(donor_counts) != mapped_total_from_cells) stop(paste("Pseudobulk and retained-cell totals disagree for", donor))
  pb[donor, ] <- donor_counts
  audit[[donor]] <- data.frame( #record donor level cell numbers for reproducibility 
    sample_id = donor,
    donor_id = donor,
    condition = conditions[[donor]],
    n_retained_T_cells = length(cell_indices),
    mapped_raw_count_total = mapped_total_from_cells,
    pseudobulk_raw_count_total = sum(donor_counts),
    stringsAsFactors = FALSE
  )
  rm(donor_counts) #release donor level counts before processing the next 
  invisible(gc())
  message("Aggregated donor ", donor, " (", length(cell_indices), " retained cells)")
}

if (anyDuplicated(rownames(pb)) || anyDuplicated(colnames(pb))) stop("Pseudobulk identifiers are not unique") #final integrity checks 
if (any(pb < 0) || any(abs(pb - round(pb)) > 1e-8)) stop("Pseudobulk contains invalid raw counts")
metadata <- data.frame( #sample level metadata for differential expression model 
  sample_id = donors,
  donor_id = donors,
  condition = unname(conditions[donors]),
  source_condition = unname(conditions[donors]),
  n_retained_T_cells = vapply(donors, function(d) sum(manifest$donor_id == d), integer(1)),
  stringsAsFactors = FALSE
)
metadata$condition[metadata$condition == "HD"] <- "Healthy" #standardize healthy condition label 
metadata$source_condition[metadata$source_condition == "Healthy"] <- "HD"

write.table(data.frame(sample_id = rownames(pb), pb, check.names = FALSE), counts_path, #export donor by gene raw count matrix 
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
write.table(metadata, sub("\\.tsv$", "_metadata.tsv", counts_path), sep = "\t", #save aggregation audit and gene annotation provenance 
            quote = FALSE, row.names = FALSE, col.names = TRUE)
write.table(do.call(rbind, audit), audit_path, sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = TRUE)
write.table(feature_map[, c("ensembl_gene_id", "feature_symbol", "annotation_package", "annotation_package_version")],
            sub("\\.tsv$", "_gene_annotation.tsv", counts_path), sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = TRUE, na = "NA")
message("Wrote ", nrow(pb), " donor profiles by ", ncol(pb), " uniquely mapped Ensembl genes")
rm(obj, md, rna, counts, source_map, row_to_gene, pb, manifest, feature_map) #release source expression object 
invisible(gc())
