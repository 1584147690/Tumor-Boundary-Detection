#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Matrix)
  library(rhdf5)
  library(SummarizedExperiment)
  library(SpatialExperiment)
  library(spacexr)
  library(data.table)
  library(R.utils)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6L) {
  stop("Usage: run_rctd.R SAMPLE ROOT FILTERED_MATRIX_H5 REFERENCE_H5 REFERENCE_ANNOTATIONS CORES")
}
sample_id <- args[[1L]]
root <- args[[2L]]
spatial_h5 <- args[[3L]]
reference_h5 <- args[[4L]]
reference_annotations <- args[[5L]]
cores <- suppressWarnings(as.integer(args[[6L]]))
stopifnot(!is.na(cores), cores > 0L, packageVersion("spacexr") == "1.2.0")
result_dir <- file.path(root, "results")
dir.create(result_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(20261207L)

read_10x_h5_dgc <- function(path) {
  message("Direct sparse HDF5 read: ", path)
  dims <- as.integer(h5read(path, "matrix/shape"))
  p <- as.integer(h5read(path, "matrix/indptr"))
  i <- as.integer(h5read(path, "matrix/indices"))
  x <- as.numeric(h5read(path, "matrix/data"))
  barcodes <- as.character(h5read(path, "matrix/barcodes"))
  genes <- make.unique(as.character(h5read(path, "matrix/features/name")))
  out <- new("dgCMatrix", Dim = dims, p = p, i = i, x = x,
             Dimnames = list(genes, barcodes))
  validObject(out)
  out
}

ref_counts <- read_10x_h5_dgc(reference_h5)
ref_ann <- fread(reference_annotations, colClasses = c(barcode = "character", cell_type = "character"))
required_types <- c("malignant_hepatocyte", "nonmalignant_hepatocyte")
stopifnot(all(c("barcode", "cell_type", "nUMI") %in% names(ref_ann)),
          !anyNA(ref_ann$barcode), !anyDuplicated(ref_ann$barcode),
          !anyDuplicated(colnames(ref_counts)),
          setequal(colnames(ref_counts), ref_ann$barcode))
ref_ann <- ref_ann[match(colnames(ref_counts), barcode)]
ref_umi <- as.numeric(ref_ann$nUMI)
stopifnot(!anyNA(ref_ann$cell_type), all(nzchar(ref_ann$cell_type)),
          all(required_types %in% ref_ann$cell_type), all(is.finite(ref_umi)), all(ref_umi > 0))
reference_se <- SummarizedExperiment(
  assays = list(counts = ref_counts),
  colData = DataFrame(
    cell_type = factor(ref_ann$cell_type),
    nUMI = ref_umi,
    row.names = ref_ann$barcode
  )
)
message("Reference: ", nrow(reference_se), " genes x ", ncol(reference_se), " cells")
print(table(colData(reference_se)$cell_type))

sp_counts <- read_10x_h5_dgc(spatial_h5)
pos <- fread(file.path(root, "inputs", paste0(sample_id, "_tissue_positions.csv.gz")))
idx <- match(colnames(sp_counts), pos$barcode)
stopifnot(!anyNA(idx), !anyDuplicated(idx), nrow(pos) == ncol(sp_counts))
pos <- pos[idx]
stopifnot(identical(colnames(sp_counts), pos$barcode), all(pos$in_tissue == 1))
n_umi <- Matrix::colSums(sp_counts)
coords <- cbind(x = pos$pxl_col_in_fullres, y = pos$pxl_row_in_fullres)
rownames(coords) <- pos$barcode
spatial_spe <- SpatialExperiment(
  assays = list(counts = sp_counts),
  colData = DataFrame(
    nUMI = as.numeric(n_umi), array_row = pos$array_row, array_col = pos$array_col,
    pxl_row_in_fullres = pos$pxl_row_in_fullres, pxl_col_in_fullres = pos$pxl_col_in_fullres,
    row.names = pos$barcode
  ),
  spatialCoords = coords
)
input_bins <- ncol(spatial_spe)
message("Spatial: ", nrow(spatial_spe), " genes x ", input_bins, " tissue bins; overlap ",
        length(intersect(rownames(reference_se), rownames(spatial_spe))), " genes")
message("nUMI quantiles: ", paste(round(quantile(n_umi, c(0, .01, .05, .5, .95, .99, 1))), collapse = ", "))
rm(ref_counts, sp_counts)
invisible(gc())

message("[", Sys.time(), "] createRctd with Bioconductor defaults")
rctd_data <- createRctd(spatial_spe, reference_se)
rm(spatial_spe, reference_se)
invisible(gc())
message("[", Sys.time(), "] runRctd doublet, cores=", cores)
results_spe <- runRctd(rctd_data, rctd_mode = "doublet", max_cores = cores)
rm(rctd_data)
invisible(gc())
stopifnot("weights_full" %in% assayNames(results_spe))
weights <- assay(results_spe, "weights_full")
stopifnot(all(required_types %in% rownames(weights)), ncol(weights) > 0L,
          identical(colnames(weights), colnames(results_spe)))
weights_dt <- data.table(barcode = colnames(results_spe))
for (cell_type in rownames(weights)) weights_dt[[cell_type]] <- as.numeric(weights[cell_type, ])
coords_dt <- data.table(
  barcode = colnames(results_spe),
  x = spatialCoords(results_spe)[, "x"],
  y = spatialCoords(results_spe)[, "y"]
)
stopifnot(!anyDuplicated(weights_dt$barcode), all(weights_dt$barcode %in% pos$barcode))
fwrite(weights_dt, file.path(result_dir, paste0(sample_id, "_RCTD_weights_full.csv.gz")))
fwrite(coords_dt, file.path(result_dir, paste0(sample_id, "_RCTD_result_coordinates.csv.gz")))
fwrite(as.data.table(as.data.frame(colData(results_spe)), keep.rownames = "barcode"),
       file.path(result_dir, paste0(sample_id, "_RCTD_classifications.csv.gz")))
writeLines(capture.output(sessionInfo()), file.path(result_dir, "sessionInfo.txt"))
jsonlite::write_json(
  list(
    sample = sample_id, reference_matrix = reference_h5, reference_annotations = reference_annotations,
    spatial_matrix = spatial_h5,
    selection_rule = "Entire 8 um in-tissue region per sample",
    createRctd = "Bioconductor defaults", runRctd_mode = "doublet", max_cores = cores,
    random_seed = 20261207L, result_assay_exported = "weights_full", n_input_tissue_bins = input_bins,
    n_result_bins = ncol(results_spe), spacexr_version = as.character(packageVersion("spacexr"))
  ),
  file.path(result_dir, "rctd_parameters.json"), auto_unbox = TRUE, pretty = TRUE
)
message("[", Sys.time(), "] RCTD weights and coordinates exported for ", ncol(results_spe), " bins")
