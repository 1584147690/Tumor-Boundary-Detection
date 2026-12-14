#!/usr/bin/env Rscript
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
script_dir <- dirname(normalizePath(script_path, mustWork = TRUE))
source(file.path(script_dir, "stellate_workflow.R"))
signatures <- read_panel(script_dir)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("Usage: Rscript run_stellate_pseudohotspots.R output_dir slice.rds [slice2.rds ...]")
outdir <- normalizePath(args[[1]], mustWork = FALSE)
inputs <- args[-1]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

N_NULL_MAX <- 5000L
MAX_SEEDS <- 10000L
MEDIAN_CALIPER_UM <- 8
QUANTILE_RMSE_MAX_UM <- 8
QUANTILE_MAX_DEVIATION_UM <- 16
SEED_PROPOSAL_CALIPER_UM <- 32
SEED <- 20260828L

safe_quantile <- function(x, p) {
  x <- x[is.finite(x)]; if (length(x)) unname(quantile(x, p, names = FALSE)) else NA_real_
}

result_rows <- list(); qc_rows <- list(); coverage_rows <- list(); run_rows <- list(); null_rows <- list()

seen <- character()
for (input_i in seq_along(inputs)) {
  message("Reading sample: ", inputs[[input_i]])
  obj <- read_stellate_input(inputs[[input_i]], seen, need_distance = TRUE)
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
  score_scope <- (cd$nearest_focus %in% hotspot_foci & is.finite(cd$signed_tumor_distance_um) &
                  cd$signed_tumor_distance_um < 50) | cd$fixed_hotspot
  score_idx <- which(score_scope)
  message("Scoring ", sid, ": ", length(score_idx), " bins")
  scored <- score_stellate(spe, score_idx, present)
  score_pos <- integer(nrow(cd)); score_pos[score_idx] <- seq_along(score_idx)

  row_min <- min(cd$array_row); row_max <- max(cd$array_row)
  col_min <- min(cd$array_col); col_max <- max(cd$array_col)
  grid_nc <- col_max - col_min + 1
  grid_size <- (row_max - row_min + 1) * grid_nc
  if (grid_size > .Machine$integer.max) stop("Grid is too large for the neighbor lookup")
  key_fun <- function(r, c) as.integer((r - row_min) * grid_nc + (c - col_min) + 1)
  lookup <- integer(grid_size)
  lookup[key_fun(cd$array_row, cd$array_col)] <- seq_len(nrow(cd))
  offsets <- data.table(dr = c(-1,-1,-1,0,0,1,1,1), dc = c(-1,0,1,-1,1,-1,0,1))
  nbr <- matrix(0L, nrow(cd), 8L)
  for (oi in seq_len(nrow(offsets))) {
    rr <- cd$array_row + offsets$dr[oi]; cc <- cd$array_col + offsets$dc[oi]
    ok <- rr >= row_min & rr <= row_max & cc >= col_min & cc <= col_max
    nbr[ok, oi] <- lookup[key_fun(rr[ok], cc[ok])]
  }
  stamps <- integer(nrow(cd)); stamp_id <- 0L

  run_rows[[length(run_rows) + 1L]] <- data.table(
    sample_id = sid, patient_id = patient, input = inputs[[input_i]], status = "scored",
    n_hotspots = uniqueN(cd[fixed_hotspot == TRUE, paste(hotspot_focus, hotspot_id)]),
    n_bins_scored = length(score_idx), n_genes_ranked = nrow(spe),
    maxRank = min(1500L, nrow(spe)), UCell_version = as.character(packageVersion("UCell"))
  )

  for (fc in hotspot_foci) {
    hs_ids <- unique(na.omit(cd[fixed_hotspot == TRUE & hotspot_focus == fc, hotspot_id]))
    hs_ids <- hs_ids[order(as.integer(sub("^[Hh]", "", hs_ids)))]
    eligible <- score_scope & cd$nearest_focus %in% fc & !cd$fixed_hotspot
    for (hid in hs_ids) {
      hotspot_full_name <- paste(sid, fc, hid, sep = "/")
      message("Strict connected pseudo-hotspots: ", hotspot_full_name)
      true_idx <- which(cd$fixed_hotspot & cd$hotspot_focus == fc & cd$hotspot_id == hid)
      true_pos <- score_pos[true_idx]
      n_need <- length(true_idx)
      true_dist <- cd$signed_tumor_distance_um[true_idx]
      true_med <- safe_median(true_dist)
      true_q <- as.numeric(quantile(true_dist, seq(0, 1, 0.1), names = FALSE))
      obs_identity <- safe_mean(scored[true_pos, "Identity"])
      obs_activation <- safe_mean(scored[true_pos, "Activation"])

      seed_pool_all <- which(
        eligible & ((cd$signed_tumor_distance_um < 0) == (true_med < 0)) &
          abs(cd$signed_tumor_distance_um - true_med) <= SEED_PROPOSAL_CALIPER_UM
      )
      set.seed(SEED + input_i * 100000L + as.integer(sub("^[Hh]", "", hid)) * 100L + match(fc, hotspot_foci))
      # sample.int avoids sample(x) interpreting a single numeric seed index as 1:x.
      seed_pool <- seed_pool_all[sample.int(length(seed_pool_all), min(length(seed_pool_all), MAX_SEEDS))]

      accepted_meta <- vector("list", min(N_NULL_MAX, length(seed_pool)))
      accepted_identity <- numeric(min(N_NULL_MAX, length(seed_pool)))
      accepted_activation <- numeric(min(N_NULL_MAX, length(seed_pool)))
      hashes <- new.env(hash = TRUE, parent = emptyenv())
      n_acc <- 0L; inspected <- 0L

      for (seed_idx in seed_pool) {
        if (n_acc >= N_NULL_MAX) break
        inspected <- inspected + 1L
        stamp_id <- stamp_id + 1L
        queue <- integer(max(64L, n_need * 12L)); head <- 1L; tail <- 1L
        queue[1] <- seed_idx; stamps[seed_idx] <- stamp_id
        selected <- integer(n_need); ns <- 0L
        while (head <= tail && ns < n_need) {
          cur <- queue[head]; head <- head + 1L
          if (!eligible[cur]) next
          ns <- ns + 1L; selected[ns] <- cur
          nn <- nbr[cur, ]; nn <- nn[nn > 0L]
          if (length(nn)) nn <- nn[eligible[nn] & stamps[nn] != stamp_id]
          if (length(nn)) {
            stamps[nn] <- stamp_id
            new_tail <- tail + length(nn)
            if (new_tail > length(queue)) length(queue) <- max(new_tail, length(queue) * 2L)
            queue[(tail + 1L):new_tail] <- nn; tail <- new_tail
          }
        }
        if (ns < n_need) next
        pseudo_dist <- cd$signed_tumor_distance_um[selected]
        pseudo_med <- safe_median(pseudo_dist)
        median_diff <- abs(pseudo_med - true_med)
        if (((pseudo_med < 0) != (true_med < 0)) || median_diff > MEDIAN_CALIPER_UM) next
        pseudo_q <- as.numeric(quantile(pseudo_dist, seq(0, 1, 0.1), names = FALSE))
        qdiff <- abs(pseudo_q - true_q)
        qrmse <- sqrt(mean(qdiff^2)); qmax <- max(qdiff)
        if (qrmse > QUANTILE_RMSE_MAX_UM || qmax > QUANTILE_MAX_DEVIATION_UM) next
        hash <- paste(sort(selected), collapse = ":")
        if (exists(hash, hashes, inherits = FALSE)) next
        hashes[[hash]] <- TRUE
        n_acc <- n_acc + 1L
        accepted_meta[[n_acc]] <- data.table(
          seed_row = cd$array_row[seed_idx], seed_col = cd$array_col[seed_idx],
          pseudo_median_tumor_distance_um = pseudo_med,
          median_abs_difference_um = median_diff,
          distance_quantile_rmse_um = qrmse,
          distance_quantile_max_abs_difference_um = qmax
        )
        pos <- score_pos[selected]
        accepted_identity[n_acc] <- safe_mean(scored[pos, "Identity"])
        accepted_activation[n_acc] <- safe_mean(scored[pos, "Activation"])
      }

      if (n_acc) {
        accepted_meta <- rbindlist(accepted_meta[seq_len(n_acc)])
        null_identity <- accepted_identity[seq_len(n_acc)]
        null_activation <- accepted_activation[seq_len(n_acc)]
        id_null_median <- safe_median(null_identity)
        act_null_median <- safe_median(null_activation)
        p_identity <- upper_tail_p(obs_identity, null_identity)
        p_activation <- upper_tail_p(obs_activation, null_activation)
      } else {
        accepted_meta <- data.table()
        null_identity <- numeric(); null_activation <- numeric()
        id_null_median <- NA_real_; act_null_median <- NA_real_
        p_identity <- NA_real_; p_activation <- NA_real_
      }

      result_rows[[length(result_rows) + 1L]] <- data.table(
        Hotspot_full_name = hotspot_full_name, Median_tumor_distance_um = true_med,
        Identity_obs = obs_identity, Identity_null_median = id_null_median,
        Identity_null_q025 = safe_quantile(null_identity, 0.025),
        Identity_null_q975 = safe_quantile(null_identity, 0.975),
        Identity_delta = obs_identity - id_null_median, Identity_P = p_identity,
        Activation_obs = obs_activation, Activation_null_median = act_null_median,
        Activation_null_q025 = safe_quantile(null_activation, 0.025),
        Activation_null_q975 = safe_quantile(null_activation, 0.975),
        Activation_delta = obs_activation - act_null_median, Activation_P = p_activation
      )

      qc_rows[[length(qc_rows) + 1L]] <- data.table(
        Hotspot_full_name = hotspot_full_name, sample_id = sid, patient_id = patient,
        tumor_focus = fc, hotspot_id = hid, n_hotspot_bins = n_need,
        real_median_tumor_distance_um = true_med,
        real_distance_q00_um = true_q[1], real_distance_q10_um = true_q[2],
        real_distance_q25_um = as.numeric(quantile(true_dist, 0.25)),
        real_distance_q50_um = true_med,
        real_distance_q75_um = as.numeric(quantile(true_dist, 0.75)),
        real_distance_q90_um = true_q[10], real_distance_q100_um = true_q[11],
        n_seed_pool_total = length(seed_pool_all), n_seeds_sampled = length(seed_pool),
        n_seeds_inspected = inspected, n_unique_pseudo_hotspots_used = n_acc,
        same_focus_required = TRUE, all_bins_non_hotspot = TRUE,
        exact_area_preserved = TRUE, eight_neighbor_connected = TRUE,
        median_sign_consistent = if (n_acc) all((accepted_meta$pseudo_median_tumor_distance_um < 0) == (true_med < 0)) else NA,
        median_caliper_um = MEDIAN_CALIPER_UM,
        observed_max_median_difference_um = if (n_acc) max(accepted_meta$median_abs_difference_um) else NA_real_,
        quantile_rmse_limit_um = QUANTILE_RMSE_MAX_UM,
        observed_max_quantile_rmse_um = if (n_acc) max(accepted_meta$distance_quantile_rmse_um) else NA_real_,
        quantile_max_deviation_limit_um = QUANTILE_MAX_DEVIATION_UM,
        observed_max_quantile_deviation_um = if (n_acc) max(accepted_meta$distance_quantile_max_abs_difference_um) else NA_real_,
        strict_match_pass = n_acc > 0L &&
          max(accepted_meta$median_abs_difference_um) <= MEDIAN_CALIPER_UM &&
          max(accepted_meta$distance_quantile_rmse_um) <= QUANTILE_RMSE_MAX_UM &&
          max(accepted_meta$distance_quantile_max_abs_difference_um) <= QUANTILE_MAX_DEVIATION_UM,
        status = ifelse(n_acc == 0L, "not evaluable: no strict matched region",
                        ifelse(n_acc < 100L, "strict match; very coarse empirical P (<100)",
                               ifelse(n_acc < 1000L, "strict match; coarse empirical P (<1000)",
                                      "strict match; >=1000 unique pseudo-hotspots")))
      )

      if (n_acc) null_rows[[length(null_rows) + 1L]] <- cbind(
        data.table(Hotspot_full_name = hotspot_full_name, pseudo_hotspot = seq_len(n_acc)),
        accepted_meta,
        data.table(Identity_mean_UCell = null_identity, Activation_mean_UCell = null_activation)
      )
    }
  }
  rm(spe, cd, scored, lookup, nbr, stamps); gc()
}

if (!length(result_rows)) stop("No fixed hotspots in the supplied inputs")
results <- rbindlist(result_rows, fill = TRUE)
if (nrow(results)) {
  results[, Identity_FDR := p.adjust(Identity_P, method = "BH")]
  results[, Activation_FDR := p.adjust(Activation_P, method = "BH")]
  results[, Positive_rawP :=
            is.finite(Identity_P) & is.finite(Activation_P) &
            Identity_delta > 0 & Activation_delta > 0 &
            Identity_P < 0.05 & Activation_P < 0.05]
  results[, Positive_FDR :=
            is.finite(Identity_FDR) & is.finite(Activation_FDR) &
            Identity_delta > 0 & Activation_delta > 0 &
            Identity_FDR < 0.05 & Activation_FDR < 0.05]
  order_cols <- c("Hotspot_full_name", "Median_tumor_distance_um",
                  "Identity_obs", "Identity_null_median", "Identity_null_q025", "Identity_null_q975",
                  "Identity_delta", "Identity_P", "Identity_FDR",
                  "Activation_obs", "Activation_null_median", "Activation_null_q025", "Activation_null_q975",
                  "Activation_delta", "Activation_P", "Activation_FDR",
                  "Positive_rawP", "Positive_FDR")
  setcolorder(results, order_cols)
  results[, hotspot_n_sort := as.integer(sub(".*[/]H", "", Hotspot_full_name))]
  results[, sample_sort := sub("/.*", "", Hotspot_full_name)]
  results[, focus_sort := sub("^[^/]*/([^/]*)/.*$", "\\1", Hotspot_full_name)]
  setorder(results, sample_sort, focus_sort, hotspot_n_sort)
  results[, c("hotspot_n_sort", "sample_sort", "focus_sort") := NULL]
}

parameters <- data.table(
  parameter = c(
    "version", "analysis_unit", "hotspot_definition", "identity_signature", "activation_signature",
    "gene_policy", "score_method", "score_assay", "UCell_maxRank", "hotspot_summary",
    "pseudo_hotspot_method", "same_patient_and_focus", "non_hotspot_constraint",
    "area_rule", "connectivity_rule", "shape_rule", "median_direction_rule",
    "median_distance_caliper_um", "distance_quantiles", "distance_quantile_RMSE_max_um",
    "distance_quantile_max_abs_deviation_um", "distance_relaxation", "seed_proposal_caliper_um",
    "max_seed_regions_examined", "max_unique_pseudo_hotspots", "enrichment_difference",
    "empirical_test", "multiple_testing", "random_seed"
  ),
  value = c(
    "latest optimized marker panel; strict boundary-distance matched", "Each pre-defined progenitor hotspot",
    "Fixed masks from input objects; no hotspot redefinition",
    paste(signatures$Identity, collapse = ", "), paste(signatures$Activation, collapse = ", "),
    "Each sample uses its own available signature genes; missing genes skipped and recorded",
    "UCell on every eligible 8-um bin", "raw counts", "min(1500, number of genes)",
    "Arithmetic mean of bin-level UCell scores",
    "Randomized seed plus deterministic 8-neighbor growth to an equal-area connected non-hotspot region",
    "Required", "Every pseudo-hotspot bin must be outside all fixed progenitor hotspots",
    "Exact same number of 8-um bins as the real hotspot", "8-neighbor connected",
    "Exact real footprint shape is not required in v2; strict boundary-distance matching has priority",
    "Real and pseudo median signed distances must both be negative or both be nonnegative", as.character(MEDIAN_CALIPER_UM),
    "0%,10%,...,100% signed tumor-boundary distance quantiles", as.character(QUANTILE_RMSE_MAX_UM),
    as.character(QUANTILE_MAX_DEVIATION_UM), "None; strict thresholds are never relaxed",
    as.character(SEED_PROPOSAL_CALIPER_UM), as.character(MAX_SEEDS), as.character(N_NULL_MAX),
    "Observed hotspot mean minus pseudo-hotspot null median",
    "One-sided upper-tail empirical P = (1 + count(null >= observed)) / (B + 1)",
    "BH-FDR separately across all evaluable hotspots for Identity and Activation", as.character(SEED)
  )
)

fwrite(results, file.path(outdir, "hotspot_mixed_niche_results_v2.csv"))
fwrite(rbindlist(qc_rows, fill = TRUE), file.path(outdir, "strict_distance_matching_qc_v2.csv"))
fwrite(rbindlist(coverage_rows, fill = TRUE), file.path(outdir, "signature_gene_coverage_v2.csv"))
fwrite(rbindlist(run_rows, fill = TRUE), file.path(outdir, "run_audit_v2.csv"))
fwrite(parameters, file.path(outdir, "analysis_parameters_v2.csv"))
fwrite(rbindlist(null_rows, fill = TRUE), file.path(outdir, "strict_pseudo_hotspot_null_distributions_v2.csv.gz"))
message("Completed v2: ", nrow(results), " hotspots; ", sum(rbindlist(qc_rows)$n_unique_pseudo_hotspots_used), " strict pseudo-hotspots")
