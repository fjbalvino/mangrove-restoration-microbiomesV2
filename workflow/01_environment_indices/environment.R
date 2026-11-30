FIELD_VARIABLES <- c("temperature", "salinity", "pH", "redox", "nitrite_N", "nitrate_N", "ammoniacal_N",
  "phosphate", "sulfide")
calculate_environment <- function(field, meta, out) {
  book <- file.path(field, "datos/Bacterias_Fisicos_y_nutrientes.xlsx")
  p <- as.data.frame(readxl::read_excel(book, sheet = "Fisicoquimicos"))
  n <- as.data.frame(readxl::read_excel(book, sheet = "Nutrientes"))
  assert(identical(dim(p), c(228L, 17L)) && identical(dim(n), c(171L, 40L)), "Unexpected field workbook dimensions")
  checks <- list(p[[16]] - p[[15]] - 235, n[[15]] - n[[12]] * n[[14]] * 3.2857, n[[25]] - n[[22]] *
    24/n[[23]], n[[26]] - n[[25]] * 1.2143, n[[27]] - n[[26]] * 0.944, n[[33]] - n[[30]] * n[[32]],
    n[[39]] - n[[36]] * n[[38]])
  assert(all(vapply(checks, function(v) max(abs(v), na.rm = TRUE) <= 1e-08, TRUE)), "Workbook conversion formulas differ")
  keys <- c("locality", "local_site", "profile", "depth_label")
  ids <- function(d) {
    a <- as.data.frame(lapply(d[c(1, 9, 10, 11)], function(x) trimws(as.character(x))))
    names(a) <- keys
    a
  }
  physical <- cbind(ids(p), temperature = p[[12]], salinity = p[[13]], pH = p[[14]], redox = p[[16]])
  nutrient <- cbind(ids(n), nitrite_N = n[[12]] * n[[14]], nitrate_N = n[[18]], ammoniacal_N = n[[25]],
    phosphate = n[[33]], sulfide = n[[39]])
  physical <- physical[physical$depth_label != "Sup", ]
  assert(!anyDuplicated(physical[keys]) && !anyDuplicated(nutrient[keys]))
  d <- merge(physical, nutrient, by = keys, sort = FALSE)
  mapping <- read_tab(file.path(field, "config/sitios_estadios.csv"))
  assert(!anyDuplicated(mapping[c("locality", "local_site")]))
  d <- merge(d, mapping, by = c("locality", "local_site"), sort = FALSE)
  d$depth_cm <- as.integer(d$depth_label)
  assert(nrow(d) == 171 && !anyNA(d[FIELD_VARIABLES]) && all(table(interaction(d$site_id, d$depth_cm,
    drop = TRUE)) == 3), "Expected 19 plots x 3 cores x 3 depths")
  write_tab(d, file.path(out, "field_observations_171.tsv"))
  groups <- c("site_id", "locality", "stage", "depth_cm", "matched_51")
  means <- aggregate(d[FIELD_VARIABLES], d[groups], mean)
  means <- means[do.call(order, means[groups]), ]
  sm <- meta[, c("sample_id", "profile_id", "depth_cm")]
  names(sm)[2] <- "site_id"
  means <- merge(means, sm, by = c("site_id", "depth_cm"), all.x = TRUE, sort = FALSE)
  means <- means[do.call(order, means[groups]), ]
  write_tab(means, file.path(out, "environment_57_plot_depth_means.tsv"))
  matched <- means[match(meta$sample_id, means$sample_id), ]
  assert(identical(matched$locality, meta$locality) && identical(as.integer(matched$depth_cm), as.integer(meta$depth_cm)))
  write_tab(matched, file.path(out, "environment_51_plot_depth_means.tsv"))
  rows <- lapply(FIELD_VARIABLES, function(v) {
    wide <- matrix(matched[[v]][order(matched$site_id, matched$depth_cm)], ncol = 3, byrow = TRUE)
    scale <- if (v %in% FIELD_VARIABLES[5:9])
      median(matched[[v]]) else 1
    delta <- wide[, 3] - wide[, 1]
    data.frame(variable = v, scale = scale, median_5 = median(wide[, 1])/scale, median_20 = median(wide[,
      2])/scale, median_40 = median(wide[, 3])/scale, increase = sum(delta > 0), decrease = sum(delta <
      0), ties = sum(delta == 0))
  })
  write_tab(bind_rows(rows), file.path(out, "environment_medians_and_directions.tsv"))
  x <- means[FIELD_VARIABLES]
  for (v in FIELD_VARIABLES[5:9]) x[[v]] <- asinh(x[[v]]/median(d[[v]][d[[v]] > 0]))
  pca <- calculate_pca(x, FIELD_VARIABLES)
  rownames(pca$scores) <- paste(means$site_id, means$depth_cm, sep = "_")
  rownames(pca$rotation) <- FIELD_VARIABLES
  colnames(pca$scores) <- colnames(pca$rotation) <- paste0("PC", seq_len(ncol(pca$scores)))
  write_tab(as.data.frame(pca$scores), file.path(out, "environment_pca_scores.tsv"), "sample")
  write_tab(as.data.frame(pca$rotation), file.path(out, "environment_pca_loadings.tsv"), "variable")
  invisible(matched)
}
