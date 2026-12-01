# Sensitivity checks preserve whole profiles and do not alter the primary cohort.
calculate_preprocessing_sensitivity <- function(paths, metadata, out) {
  m <- metadata[order(metadata$locality, metadata$lat_block, metadata$depth_cm), ]
  a <- read_matrix(paths$taxonomy, m$sample_id)
  variants <- list(primary = list(a = a, m = m),
    equal_sample_totals = list(a = sweep(a, 2, colSums(a), "/") * 1e6, m = m),
    omit_TX5_profile = list(a = a[, m$profile_id != "TX5", drop = FALSE],
      m = m[m$profile_id != "TX5", ]))
  rows <- list()
  for (v in names(variants)) {
    z <- variants[[v]]
    co <- composition_coordinates(z$a)
    for (factor in c("locality", "restoration4", "depth_cm")) {
      r <- compare_community(co$scores, z$m, factor)
      rows[[length(rows) + 1L]] <- data.frame(variant = v, factor = factor,
        n_profiles = length(unique(z$m$profile_id)), partial_R2 = r[1], nominal_P = r[2])
    }
  }
  write_tab(bind_rows(rows), file.path(out, "taxonomic_preprocessing_sensitivity.tsv"))
  dominant <- apply(a, 2, which.max)
  write_tab(data.frame(sample_id = colnames(a), total_taxonomic_counts = colSums(a),
    dominant_taxon = rownames(a)[dominant],
    dominant_percent = 100 * a[cbind(dominant, seq_len(ncol(a)))] / colSums(a)),
    file.path(out, "taxonomic_sample_QC.tsv"))
  rows <- list()
  for (layer in c("KO", "PFAM")) {
    a <- read_matrix(file.path(paths$functional, "matrices", paste0(layer, "_complete_RPK.tsv")), m$sample_id)
    proportions <- sweep(a, 2, colSums(a), "/")
    for (threshold in c(0, 1e-5, 5e-5, 1e-4, 2e-4, 5e-4)) {
      present <- if (threshold == 0) a > 0 else proportions >= threshold
      core <- rowSums(!present[, m$restoration4 == "Conserved", drop = FALSE]) == 0
      assert(any(core), "Reference core is empty at a sensitivity threshold")
      coverage <- 100 * colMeans(present[core, , drop = FALSE])
      degraded <- coverage[m$restoration4 == "Degraded"]
      rows[[length(rows) + 1L]] <- data.frame(layer = layer, threshold = threshold,
        core_size = sum(core), degraded_median = median(degraded),
        degraded_min = min(degraded), degraded_max = max(degraded))
    }
  }
  write_tab(bind_rows(rows), file.path(out, "reference_core_threshold_sensitivity.tsv"))
}
