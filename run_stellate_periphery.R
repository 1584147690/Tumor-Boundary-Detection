#!/usr/bin/env Rscript
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
script_dir <- dirname(normalizePath(script_path, mustWork = TRUE))
source(file.path(script_dir, "stellate_workflow.R"))
signatures <- read_panel(script_dir)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("Usage: Rscript run_stellate_periphery.R output_dir slice.rds [slice2.rds ...]")
outdir <- normalizePath(args[[1]], mustWork = FALSE)
inputs <- args[-1]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

BIN_UM <- 8
NEAR_MAX_UM <- as.numeric(Sys.getenv("NEAR_MAX_UM", unset = "50"))
FAR_MAX_UM <- as.numeric(Sys.getenv("FAR_MAX_UM", unset = "100"))
BOUNDARY_CENTER_OFFSET_UM <- 8
if (!is.finite(NEAR_MAX_UM) || !is.finite(FAR_MAX_UM) ||
    NEAR_MAX_UM <= 0 || FAR_MAX_UM <= NEAR_MAX_UM) {
  stop("Require finite 0 < NEAR_MAX_UM < FAR_MAX_UM")
}

safe_wilcox <- function(x, y) {
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  if (!length(x) || !length(y) || length(unique(c(x, y))) == 1L) return(NA_real_)
  tryCatch(wilcox.test(x, y, alternative = "two.sided", exact = FALSE)$p.value,
           error = function(e) NA_real_)
}

# Minimum center-to-center distance in grid units, evaluated in chunks to limit memory.
min_grid_distance <- function(cand_rows, cand_cols, hot_rows, hot_cols, chunk_size = 4000L) {
  ans <- numeric(length(cand_rows))
  if (!length(cand_rows)) return(ans)
  starts <- seq.int(1L, length(cand_rows), by = chunk_size)
  for (st in starts) {
    en <- min(length(cand_rows), st + chunk_size - 1L)
    rr <- outer(cand_rows[st:en], hot_rows, "-")
    cc <- outer(cand_cols[st:en], hot_cols, "-")
    ans[st:en] <- sqrt(apply(rr * rr + cc * cc, 1L, min))
  }
  ans
}

membership_rows <- list()
coverage_rows <- list()
run_rows <- list()
seen <- character()

for (input_i in seq_along(inputs)) {
  message("Reading sample and defining rings: ", inputs[[input_i]])
  obj <- read_stellate_input(inputs[[input_i]], seen, need_distance = FALSE)
  spe <- obj$spe; cd <- obj$cd; sid <- obj$sid; patient <- obj$patient
  rm(obj)
  seen <- c(seen, sid)
  present <- lapply(signatures, function(g) intersect(g, rownames(spe)))
  coverage_rows[[input_i]] <- gene_coverage(signatures, present, sid, patient)
  if (!any(cd$fixed_hotspot)) {
    message("No fixed hotspots in ", sid)
    next
  }

  hotspot_foci <- unique(na.omit(cd[fixed_hotspot == TRUE, hotspot_focus]))
  n_hotspots <- 0L
  membership_sample <- list()
  expansion_bins <- ceiling((FAR_MAX_UM + BOUNDARY_CENTER_OFFSET_UM) / BIN_UM)
  for (fc in hotspot_foci) {
    hs_ids <- unique(na.omit(cd[fixed_hotspot == TRUE & hotspot_focus == fc, hotspot_id]))
    hs_ids <- hs_ids[order(as.integer(sub("^[Hh]", "", hs_ids)))]
    for (hid in hs_ids) {
      n_hotspots <- n_hotspots + 1L
      label <- paste(sid, fc, hid, sep = "/")
      message("Spatial layers: ", label)
      hot_idx <- which(cd$fixed_hotspot & cd$hotspot_focus == fc & cd$hotspot_id == hid)
      hr <- cd$array_row[hot_idx]; hc <- cd$array_col[hot_idx]
      cand_idx <- which(
        cd$nearest_focus %in% fc & !cd$fixed_hotspot &
          cd$array_row >= min(hr) - expansion_bins & cd$array_row <= max(hr) + expansion_bins &
          cd$array_col >= min(hc) - expansion_bins & cd$array_col <= max(hc) + expansion_bins
      )
      grid_dist <- min_grid_distance(cd$array_row[cand_idx], cd$array_col[cand_idx], hr, hc)
      boundary_dist <- pmax(0, grid_dist * BIN_UM - BOUNDARY_CENTER_OFFSET_UM)
      near_idx <- cand_idx[boundary_dist < NEAR_MAX_UM]
      near_dist <- boundary_dist[boundary_dist < NEAR_MAX_UM]
      far_keep <- boundary_dist >= NEAR_MAX_UM & boundary_dist <= FAR_MAX_UM
      far_idx <- cand_idx[far_keep]
      far_dist <- boundary_dist[far_keep]

      for (region in c("Hotspot", "Near", "Far")) {
        idx <- switch(region, Hotspot = hot_idx, Near = near_idx, Far = far_idx)
        dist <- switch(region, Hotspot = rep(0, length(hot_idx)), Near = near_dist, Far = far_dist)
        if (!length(idx)) next
        membership_sample[[length(membership_sample) + 1L]] <- data.table(
          sample_id = sid, patient_id = patient, tumor_focus = fc, hotspot_id = hid,
          Hotspot_full_name = label, region = region, original_index = idx,
          barcode = colnames(spe)[idx], distance_from_hotspot_boundary_um = dist
        )
      }
    }
  }

  membership_sample <- rbindlist(membership_sample, fill = TRUE)
  score_idx <- sort(unique(membership_sample$original_index))
  message("UCell scoring ", sid, ": ", length(score_idx), " unique layer bins")
  scored <- score_stellate(spe, score_idx, present)
  pos <- integer(nrow(cd)); pos[score_idx] <- seq_along(score_idx)
  membership_sample[, score_pos := pos[original_index]]
  membership_sample[, Identity_UCell := scored[score_pos, "Identity"]]
  membership_sample[, Activation_UCell := scored[score_pos, "Activation"]]
  membership_rows[[length(membership_rows) + 1L]] <- membership_sample

  run_rows[[length(run_rows) + 1L]] <- data.table(
    sample_id = sid, patient_id = patient, input = inputs[[input_i]], status = "completed",
    n_hotspots = n_hotspots, n_unique_bins_scored = length(score_idx),
    n_genes_ranked = nrow(spe), maxRank = min(1500L, nrow(spe)),
    UCell_version = as.character(packageVersion("UCell"))
  )
  rm(spe, cd, scored, pos, membership_sample); gc()
}

if (!length(membership_rows)) stop("No fixed hotspots in the supplied inputs")
membership <- rbindlist(membership_rows, fill = TRUE)
region_levels <- c("Hotspot", "Near", "Far")
membership[, region := factor(region, levels = region_levels)]

region_summary <- rbindlist(lapply(names(signatures), function(sig) {
  score_col <- paste0(sig, "_UCell")
  membership[, .(
    n_bins = .N,
    mean_UCell = safe_mean(get(score_col)),
    median_UCell = safe_median(get(score_col))
  ), by = .(sample_id, patient_id, tumor_focus, hotspot_id, Hotspot_full_name, region)][
    , signature := sig]
}))
setcolorder(region_summary, c("sample_id", "patient_id", "tumor_focus", "hotspot_id",
                              "Hotspot_full_name", "signature", "region", "n_bins",
                              "mean_UCell", "median_UCell"))

contrasts <- list(
  Hotspot_vs_Near = c("Hotspot", "Near"),
  Hotspot_vs_Far = c("Hotspot", "Far"),
  Near_vs_Far = c("Near", "Far")
)
pairwise_rows <- list()
hotspot_meta <- unique(membership[, .(sample_id, patient_id, tumor_focus, hotspot_id, Hotspot_full_name)])
for (hi in seq_len(nrow(hotspot_meta))) {
  hm <- hotspot_meta[hi]
  dat <- membership[Hotspot_full_name == hm$Hotspot_full_name]
  for (sig in names(signatures)) {
    score_col <- paste0(sig, "_UCell")
    for (cn in names(contrasts)) {
      g1 <- contrasts[[cn]][1]; g2 <- contrasts[[cn]][2]
      x <- dat[region == g1, get(score_col)]
      y <- dat[region == g2, get(score_col)]
      pairwise_rows[[length(pairwise_rows) + 1L]] <- data.table(
        sample_id = hm$sample_id, patient_id = hm$patient_id,
        tumor_focus = hm$tumor_focus, hotspot_id = hm$hotspot_id,
        Hotspot_full_name = hm$Hotspot_full_name,
        signature = sig, comparison = cn, group1 = g1, group2 = g2,
        n_group1 = sum(is.finite(x)), n_group2 = sum(is.finite(y)),
        mean_group1 = safe_mean(x), mean_group2 = safe_mean(y),
        delta_mean = safe_mean(x) - safe_mean(y),
        median_group1 = safe_median(x), median_group2 = safe_median(y),
        delta_median = safe_median(x) - safe_median(y),
        P = safe_wilcox(x, y)
      )
    }
  }
}
pairwise <- rbindlist(pairwise_rows, fill = TRUE)
pairwise[, FDR := p.adjust(P, method = "BH"), by = .(signature, comparison)]

# Construct one wide row per hotspot with every requested statistic.
wide <- copy(hotspot_meta)
count_table <- unique(region_summary[, .(Hotspot_full_name, region, n_bins)])
for (rg in region_levels) {
  tmp <- count_table[region == rg, .(Hotspot_full_name, value = n_bins)]
  setnames(tmp, "value", paste0(rg, "_n_bins"))
  wide <- merge(wide, tmp, by = "Hotspot_full_name", all.x = TRUE, sort = FALSE)
  count_col <- paste0(rg, "_n_bins")
  set(wide, which(is.na(wide[[count_col]])), count_col, 0L)
}
for (sig in names(signatures)) for (rg in region_levels) {
  tmp <- region_summary[signature == sig & region == rg,
                        .(Hotspot_full_name, mean_UCell, median_UCell)]
  setnames(tmp, c("mean_UCell", "median_UCell"),
           c(paste0(sig, "_", rg, "_mean"), paste0(sig, "_", rg, "_median")))
  wide <- merge(wide, tmp, by = "Hotspot_full_name", all.x = TRUE, sort = FALSE)
}
for (sig in names(signatures)) for (cn in names(contrasts)) {
  tmp <- pairwise[signature == sig & comparison == cn,
                  .(Hotspot_full_name, delta_mean, P, FDR)]
  setnames(tmp, c("delta_mean", "P", "FDR"),
           c(paste0(sig, "_", cn, "_delta"),
             paste0(sig, "_", cn, "_P"),
             paste0(sig, "_", cn, "_FDR")))
  wide <- merge(wide, tmp, by = "Hotspot_full_name", all.x = TRUE, sort = FALSE)
}
for (cn in names(contrasts)) {
  id_delta <- paste0("Identity_", cn, "_delta")
  id_p <- paste0("Identity_", cn, "_P")
  id_fdr <- paste0("Identity_", cn, "_FDR")
  act_delta <- paste0("Activation_", cn, "_delta")
  act_p <- paste0("Activation_", cn, "_P")
  act_fdr <- paste0("Activation_", cn, "_FDR")
  wide[, paste0("Positive_", cn, "_rawP") :=
         is.finite(get(id_p)) & is.finite(get(act_p)) &
         get(id_delta) > 0 & get(act_delta) > 0 &
         get(id_p) < 0.05 & get(act_p) < 0.05]
  wide[, paste0("Positive_", cn, "_FDR") :=
         is.finite(get(id_fdr)) & is.finite(get(act_fdr)) &
         get(id_delta) > 0 & get(act_delta) > 0 &
         get(id_fdr) < 0.05 & get(act_fdr) < 0.05]
}
wide[, hotspot_n_sort := as.integer(sub(".*[/]H", "", Hotspot_full_name))]
setorder(wide, sample_id, tumor_focus, hotspot_n_sort)
wide[, hotspot_n_sort := NULL]
base_cols <- c("Hotspot_full_name", "sample_id", "patient_id", "tumor_focus", "hotspot_id",
               "Hotspot_n_bins", "Near_n_bins", "Far_n_bins")
setcolorder(wide, c(base_cols, setdiff(names(wide), base_cols)))

parameters <- data.table(
  parameter = c(
    "analysis_unit", "hotspot_definition", "bin_size_um", "identity_signature",
    "activation_signature", "gene_policy", "score_method", "score_assay", "UCell_maxRank",
    "Hotspot_region", "Near_region", "Far_region", "periphery_focus_rule",
    "other_hotspot_exclusion", "tissue_bin_rule", "boundary_distance_definition",
    "boundary_center_offset_um", "comparison_test", "alternative", "delta_definition",
    "multiple_testing", "spatial_autocorrelation_caveat"
  ),
  value = c(
    "Each pre-defined progenitor hotspot", "Fixed existing masks; no redefinition or boundary adjustment",
    as.character(BIN_UM), paste(signatures$Identity, collapse = ", "),
    paste(signatures$Activation, collapse = ", "),
    "Each sample uses its own available signature genes; missing genes skipped and recorded",
    "UCell on each unique 8-um bin used by any layer", "raw counts", "min(1500, number of genes)",
    "Bins in the fixed real hotspot mask",
    paste0("Outside bins with boundary distance >=0 and <", NEAR_MAX_UM, " um"),
    paste0("Outside bins with boundary distance >=", NEAR_MAX_UM, " and <=", FAR_MAX_UM, " um"),
    "nearest_tumor_focus must equal the hotspot focus",
    "All fixed progenitor hotspot bins are excluded from Near and Far",
    "Only bins actually present in the SpatialExperiment object are retained",
    "Approximate distance between 8-um bin footprints: nearest center-to-center grid distance times 8 um minus 8 um, floored at zero",
    as.character(BOUNDARY_CENTER_OFFSET_UM), "Wilcoxon rank-sum test", "two-sided",
    "Mean UCell of the first named region minus mean UCell of the second named region",
    "BH-FDR separately within each signature x comparison family across supplied hotspots",
    "Bin-level Wilcoxon P values do not explicitly model residual spatial autocorrelation; interpret together with delta and region sizes"
  )
)

fwrite(wide, file.path(outdir, "hotspot_self_periphery_wide_results.csv"))
fwrite(region_summary, file.path(outdir, "region_summary_long.csv"))
fwrite(pairwise, file.path(outdir, "pairwise_results_long.csv"))
fwrite(rbindlist(coverage_rows, fill = TRUE), file.path(outdir, "signature_gene_coverage.csv"))
fwrite(rbindlist(run_rows, fill = TRUE), file.path(outdir, "run_audit.csv"))
fwrite(parameters, file.path(outdir, "analysis_parameters.csv"))
fwrite(membership, file.path(outdir, "zone_bin_membership_with_scores.csv.gz"))
message("Completed self-periphery analysis: ", nrow(wide), " hotspots; ", nrow(pairwise), " pairwise tests")
