BLOCKS <- list(vegetation_landscape = c("shdi", "ndvi_p50", "ndvi_sd"), water_inundation = c("ndwi_p50",
  "ndwi_sd", "mndwi_p50", "mndwi_sd", "water_prop_mndwi"), moisture_stress = c("ndmi_p50", "ndmi_sd"),
  physicochemical = c("temperature_c", "salinity_ups", "ph", "redox_shallow_mv"), nutrients_redox = c("n_no2_umol_l",
    "n_no3_umol_l", "n_nh4plus_umol_l", "p_po4_3_umol_l", "s_2_umol"))
ANCHORS <- list(vegetation_landscape = c("shdi", 1), water_inundation = c("water_prop_mndwi", -1), moisture_stress = c("ndmi_p50",
  1), physicochemical = c("salinity_ups", 1), nutrients_redox = c("s_2_umol", 1))
VARIABLES <- unlist(BLOCKS, use.names = FALSE)
calculate_pca <- function(frame, columns, anchor = NULL) {
  x <- as.matrix(frame[, columns, drop = FALSE])
  storage.mode(x) <- "double"
  keep <- colMeans(is.na(x)) <= 0.2 & colSums(!is.na(x)) >= 5 & apply(x, 2, sd, na.rm = TRUE) > 0
  x <- x[, keep, drop = FALSE]
  for (j in seq_len(ncol(x))) x[is.na(x[, j]), j] <- median(x[, j], na.rm = TRUE)
  x <- col_standardize(x)
  s <- svd(x)
  sg <- apply(s$v, 2, function(v) sign(v[which.max(abs(v))]))
  sg[sg == 0] <- 1
  if (!is.null(anchor))
    sg[1] <- as.numeric(anchor[2]) * sign(s$v[match(anchor[1], colnames(x)), 1])
  list(scores = sweep(s$u, 2, s$d * sg, "*"), rotation = sweep(s$v, 2, sg, "*"), fraction = s$d^2/sum(s$d^2),
    variables = colnames(x))
}
environmental_mhi <- function(calibration) {
  result <- parameters <- list()
  for (loc in sort(unique(calibration$locality))) {
    g <- calibration[calibration$locality == loc, ]
    x <- as.matrix(g[, VARIABLES])
    assert(all(is.finite(x)), "Nonfinite MHI calibration")
    med <- apply(x, 2, median)
    mad <- apply(sweep(x, 2, med, "-"), 2, function(z) median(abs(z)))
    assert(all(mad > 0), "Zero MHI MAD")
    z <- sweep(sweep(x, 2, med, "-"), 2, mad, "/")
    ref <- g$restoration4 == "Conserved"
    assert(any(ref), "Missing MHI reference")
    centroid <- colMeans(z[ref, , drop = FALSE])
    distance <- sqrt(rowSums(sweep(z, 2, centroid, "-")^2))
    assert(diff(range(distance)) > 0)
    result[[loc]] <- data.frame(sample_id = g$sample_id, MHI_local_raw = -distance, MHI_local = 1 -
      2 * (distance - min(distance))/diff(range(distance)))
    parameters[[loc]] <- data.frame(locality = loc, variable = VARIABLES, median = med, MAD = mad,
      conserved_centroid = centroid, distance_min = min(distance), distance_max = max(distance))
  }
  list(scores = bind_rows(result), parameters = bind_rows(parameters))
}
taxonomic_hi <- function(clr, metadata) {
  x <- t(clr[, metadata$sample_id, drop = FALSE])
  assert(all(is.finite(x)))
  design <- cbind(1, one_hot(metadata$locality, TRUE), one_hot(metadata$depth_cm, TRUE))
  q <- qr.Q(qr(design))
  res <- x - q %*% crossprod(q, x)
  s <- svd(sweep(res, 2, colMeans(res), "-"))
  score <- s$u[, 1] * s$d[1]
  rotation <- s$v[, 1]
  if (median(score[metadata$collapsed_stage == "Preserved"]) < median(score[metadata$collapsed_stage ==
    "Degraded"])) {
    score <- -score
    rotation <- -rotation
  }
  list(scores = data.frame(sample_id = metadata$sample_id, HI = score), loadings = data.frame(feature = rownames(clr),
    loading = rotation), fraction = s$d[1]^2/sum(s$d^2))
}
build_indices <- function(paths, out) {
  m <- read_tab(paths$metadata)
  assert(!anyDuplicated(m$sample_id))
  salinity <- field_salinity_means(paths$field)
  m <- match_field_salinity(m, salinity)
  write_tab(salinity, file.path(out, "field_salinity_plot_horizon.tsv"))
  derived <- grepl("^(ECI_|env_global_|MHI|RBMA)|^HI$|^(vegetation_landscape|water_inundation|moisture_stress|physicochemical|nutrients_redox)_[Pp][Cc]",
    names(m))
  m <- m[, !derived, drop = FALSE]
  loads <- list()
  for (block in names(BLOCKS)) {
    p <- calculate_pca(m, BLOCKS[[block]], ANCHORS[[block]])
    for (i in seq_len(min(2, ncol(p$scores)))) m[[paste0(block, "_PC", i)]] <- p$scores[, i]
    loads[[block]] <- data.frame(axis = paste0(block, "_PC1"), variable = p$variables, loading = p$rotation[,
      1], fraction_PC1 = p$fraction[1])
  }
  p <- calculate_pca(m, setdiff(VARIABLES, "shdi"))
  for (i in 1:3) m[[paste0("ECI_PC", i)]] <- p$scores[, i]
  rotation <- p$rotation
  rownames(rotation) <- p$variables
  colnames(rotation) <- paste0("PC", seq_len(ncol(rotation)))
  write_tab(as.data.frame(rotation), file.path(out, "ECI_loadings.tsv"), "variable")
  cal <- read_tab(file.path(paths$indices, "MHI_calibration.csv"))
  cal <- match_field_salinity(cal, salinity)
  write_tab(cal[, c("sample_id", "locality", "restoration4", "depth_cm", "lat_block")], file.path(out,
    "MHI_calibration_design.tsv"))
  h <- environmental_mhi(cal)
  m$MHI_local <- h$scores$MHI_local[match(m$sample_id, h$scores$sample_id)]
  write_tab(h$scores, file.path(out, "MHI_calibration_scores.tsv"))
  write_tab(h$parameters, file.path(out, "MHI_calibration_parameters.tsv"))
  hi_meta <- read_tab(file.path(paths$indices, "HI_design.csv"))
  hi_tab <- read_tab(file.path(paths$indices, "HI_CLR.csv"))
  hi_clr <- as.matrix(hi_tab[-1])
  rownames(hi_clr) <- hi_tab[[1]]
  hi <- taxonomic_hi(hi_clr, hi_meta)
  m$HI <- hi$scores$HI[match(m$sample_id, hi$scores$sample_id)]
  m$RBMA1 <- m$HI
  write_tab(hi$scores, file.path(out, "HI_scores.tsv"))
  write_tab(hi$loadings, file.path(out, "HI_loadings.tsv"))
  write_json(list(HI_PC1_variance_fraction = hi$fraction, MHI_calibration_n = nrow(cal), analysis_n = nrow(m)),
    file.path(out, "index_definition.json"))
  write_tab(bind_rows(loads), file.path(out, "environment_axes_definition.tsv"))
  data.table::fwrite(m, file.path(out, "metadata.csv"))
  file.path(out, "metadata.csv")
}
