#!/usr/bin/env Rscript
# Run with Rscript test_stellate_workflow.R. All inputs are synthetic.
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- dirname(normalizePath(script_path, mustWork = TRUE))
source(file.path(root, "stellate_workflow.R"))

run_tests <- function() {
  tmp <- tempfile("stellate-test-")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  grid <- expand.grid(array_row = 0:20, array_col = 0:23)
  fixed <- with(grid, array_row %in% 7:8 & array_col %in% 8:9)
  samples <- c("synthetic-full", "synthetic-no-activation")

  create_input <- function(sample, genes) {
    barcodes <- paste0("bin-", seq_len(nrow(grid)))
    counts <- matrix(1L, nrow = length(genes), ncol = length(barcodes),
                     dimnames = list(genes, barcodes))
    counts[intersect(c("RBP1", "RELN", "LOX", "CCL2"), genes), fixed] <- 20L
    cd <- S4Vectors::DataFrame(grid, row.names = barcodes)
    cd$sample_id <- sample
    cd$nearest_tumor_focus <- "T1"
    cd$signed_tumor_distance_um <- -12
    cd$progenitor_hotspot_id <- ifelse(fixed, "H1", NA_character_)
    cd$progenitor_hotspot_tumor_focus <- ifelse(fixed, "T1", NA_character_)
    cd$is_progenitor_hotspot <- fixed
    xy <- 8 * as.matrix(grid[, c("array_col", "array_row")])
    colnames(xy) <- c("x", "y")
    path <- file.path(tmp, paste0(sample, ".rds"))
    saveRDS(SpatialExperiment(assays = list(counts = counts), colData = cd, spatialCoords = xy), path)
    path
  }

  controls <- paste0("control-", 1:20)
  inputs <- c(create_input(samples[1], c("RBP1", "RELN", "LOX", "CCL2", controls)),
              create_input(samples[2], c("RELN", controls)))
  execute <- function(name, output) {
    status <- system2(file.path(R.home("bin"), "Rscript"),
                      shQuote(c(file.path(root, name), file.path(tmp, output), inputs)))
    stopifnot(status == 0L)
    file.path(tmp, output)
  }

  stopifnot(upper_tail_p(2, c(0, 1, 2, NA)) == 0.5, is.na(upper_tail_p(NA, 0)))
  bg1 <- execute("run_stellate_pseudohotspots.R", "bg1")
  r1 <- fread(file.path(bg1, "hotspot_mixed_niche_results_v2.csv"))
  qc <- fread(file.path(bg1, "strict_distance_matching_qc_v2.csv"))
  stopifnot(nrow(r1) == 2L, all(qc$strict_match_pass), all(qc$n_unique_pseudo_hotspots_used > 1),
            all(qc$exact_area_preserved), all(qc$observed_max_quantile_rmse_um == 0))
  complete <- r1[startsWith(Hotspot_full_name, "synthetic-full/")]
  missing <- r1[startsWith(Hotspot_full_name, "synthetic-no-activation/")]
  stopifnot(complete$Identity_delta > 0, complete$Activation_delta > 0, complete$Positive_rawP,
            is.na(missing$Activation_P), !missing$Positive_rawP)

  bg2 <- execute("run_stellate_periphery.R", "bg2")
  r2 <- fread(file.path(bg2, "hotspot_self_periphery_wide_results.csv"))
  long <- fread(file.path(bg2, "pairwise_results_long.csv"))
  coverage <- fread(file.path(bg2, "signature_gene_coverage.csv"))
  zones <- fread(cmd = paste("gzip -dc", shQuote(file.path(bg2, "zone_bin_membership_with_scores.csv.gz"))))
  complete <- r2[sample_id == samples[1]]
  missing <- r2[sample_id == samples[2]]
  stopifnot(nrow(r2) == 2L, nrow(long) == 12L, all(r2$Hotspot_n_bins == 4L),
            all(r2$Near_n_bins > 0L), all(r2$Far_n_bins > 0L),
            complete$Positive_Hotspot_vs_Near_rawP, complete$Positive_Hotspot_vs_Far_rawP,
            !complete$Positive_Near_vs_Far_rawP, is.na(missing$Activation_Hotspot_vs_Far_P),
            coverage[sample_id == samples[2] & signature == "Activation", n_used] == 0L,
            all(zones[region == "Near", distance_from_hotspot_boundary_um] < 50),
            all(zones[region == "Far", distance_from_hotspot_boundary_um] >= 50),
            all(zones[region == "Far", distance_from_hotspot_boundary_um] <= 100),
            !any(zones[region != "Hotspot", original_index] %in% which(fixed)))
  message("Synthetic stellate pseudohotspot and periphery checks passed")
}

run_tests()
