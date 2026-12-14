# Shared input validation and scoring for the fixed-hotspot stellate workflows.
suppressPackageStartupMessages({
  library(SpatialExperiment)
  library(SummarizedExperiment)
  library(data.table)
  library(UCell)
})

read_panel <- function(script_dir) {
  panel <- fread(file.path(script_dir, "stellate_marker_panel.csv"))
  groups <- c("Identity", "Activation")
  if (!identical(names(panel), c("signature", "gene")) ||
      !setequal(panel$signature, groups) || anyNA(panel$gene) ||
      any(!nzchar(panel$gene)) || anyDuplicated(panel)) {
    stop("Invalid stellate_marker_panel.csv")
  }
  setNames(lapply(groups, function(group) panel[signature == group, gene]), groups)
}

read_stellate_input <- function(input, seen, need_distance = FALSE) {
  spe <- readRDS(input)
  if (!inherits(spe, "SpatialExperiment") || !"counts" %in% assayNames(spe)) {
    stop("Input must be a SpatialExperiment RDS with a raw counts assay")
  }
  cd <- as.data.table(as.data.frame(colData(spe)))
  required <- c("sample_id", "array_row", "array_col", "nearest_tumor_focus",
                "progenitor_hotspot_id", "progenitor_hotspot_tumor_focus", "is_progenitor_hotspot")
  if (need_distance) required <- c(required, "signed_tumor_distance_um")
  missing <- setdiff(required, names(cd))
  if (length(missing)) stop("Missing colData fields: ", paste(missing, collapse = ", "))
  sid <- unique(as.character(cd$sample_id))
  if (length(sid) != 1L || is.na(sid) || !nzchar(sid) || grepl("/", sid)) {
    stop("Expected one nonempty sample_id without slashes per object")
  }
  if (sid %in% seen) stop("Each input must have a different sample_id: ", sid)
  patient <- if ("patient_id" %in% names(cd)) unique(as.character(cd$patient_id)) else sid
  if (length(patient) != 1L || is.na(patient) || !nzchar(patient)) {
    stop("Expected one nonempty patient_id per object, if supplied")
  }
  for (nm in c("array_row", "array_col")) {
    x <- cd[[nm]]
    if (!is.numeric(x) || any(!is.finite(x)) || any(x < 0 | x > .Machine$integer.max) ||
        any(x != floor(x))) stop("Expected nonnegative integer coordinates in ", nm)
  }
  if (anyDuplicated(cd[, .(array_row, array_col)])) stop("Duplicate grid position in ", sid)
  if (is.null(rownames(spe)) || anyNA(rownames(spe)) || anyDuplicated(rownames(spe)) ||
      is.null(colnames(spe)) || anyNA(colnames(spe)) || anyDuplicated(colnames(spe))) {
    stop("Expected unique nonmissing gene symbols and bin barcodes as counts dimnames")
  }
  cd[, nearest_focus := as.character(nearest_tumor_focus)]
  cd[, hotspot_focus := as.character(progenitor_hotspot_tumor_focus)]
  cd[, hotspot_id := as.character(progenitor_hotspot_id)]
  cd[, fixed_hotspot := as.logical(is_progenitor_hotspot)]
  if (anyNA(cd$fixed_hotspot)) stop("Missing or invalid hotspot membership flag")
  id_present <- !is.na(cd$hotspot_id) & nzchar(cd$hotspot_id)
  if (any(cd$fixed_hotspot != id_present) ||
      any(!grepl("^H[1-9][0-9]*$", cd$hotspot_id[cd$fixed_hotspot]))) {
    stop("Use H1, H2, ... for fixed hotspot bins and an empty/NA ID for other bins")
  }
  if (any(cd$fixed_hotspot & (is.na(cd$hotspot_focus) | !nzchar(cd$hotspot_focus) |
                             grepl("/", cd$hotspot_focus)))) {
    stop("Each fixed hotspot requires a valid focus ID")
  }
  if (need_distance && (!is.numeric(cd$signed_tumor_distance_um) ||
      any(!is.finite(cd$signed_tumor_distance_um[cd$fixed_hotspot])))) {
    stop("Signed tumor distance must be numeric and finite for the fixed hotspot bins")
  }
  list(spe = spe, cd = cd, sid = sid, patient = patient)
}

gene_coverage <- function(signatures, present, sid, patient) {
  rbindlist(lapply(names(signatures), function(nm) {
    data.table(sample_id = sid, patient_id = patient, signature = nm,
      expected_genes = paste(signatures[[nm]], collapse = ";"), n_expected = length(signatures[[nm]]),
      genes_used = paste(present[[nm]], collapse = ";"), n_used = length(present[[nm]]),
      missing_genes = paste(setdiff(signatures[[nm]], present[[nm]]), collapse = ";"),
      coverage_fraction = length(present[[nm]]) / length(signatures[[nm]]))
  }))
}

score_stellate <- function(spe, score_idx, present) {
  counts <- assay(spe, "counts")[, score_idx, drop = FALSE]
  scored <- matrix(NA_real_, nrow = length(score_idx), ncol = length(present),
                   dimnames = list(colnames(counts), names(present)))
  usable <- present[lengths(present) > 0L]
  if (length(score_idx) && length(usable)) {
    raw_ncores <- Sys.getenv("STELLATE_NCORES", "1")
    ncores <- suppressWarnings(as.integer(raw_ncores))
    if (!grepl("^[1-9][0-9]*$", raw_ncores) || is.na(ncores)) {
      stop("STELLATE_NCORES must be a positive integer")
    }
    scores <- UCell::ScoreSignatures_UCell(
      matrix = counts, features = usable, maxRank = min(1500L, nrow(counts)),
      chunk.size = 1000L, missing_genes = "skip", ncores = ncores, force.gc = TRUE
    )
    if (!identical(rownames(scores), colnames(counts))) stop("UCell changed the bin order")
    for (nm in names(usable)) scored[, nm] <- scores[, paste0(nm, "_UCell")]
  }
  scored
}

safe_mean <- function(x) { x <- x[is.finite(x)]; if (length(x)) mean(x) else NA_real_ }
safe_median <- function(x) { x <- x[is.finite(x)]; if (length(x)) median(x) else NA_real_ }

upper_tail_p <- function(obs, null) {
  null <- null[is.finite(null)]
  if (!is.finite(obs) || !length(null)) return(NA_real_)
  (1 + sum(null >= obs)) / (length(null) + 1)
}
