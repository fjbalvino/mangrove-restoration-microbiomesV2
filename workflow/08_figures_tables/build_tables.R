# Table 1 and every supplementary subtable are derived from calculated outputs.
build_tables <- function(run, complete = FALSE) {
  d <- file.path(run, "source_data")
  dest <- file.path(run, "tables")
  dir.create(dest, showWarnings = FALSE)
  read <- function(n) read_tab(file.path(d, n))
  registry <- list()
  missing <- character()
  emit <- function(name, title, frame, sources) {
    path <- file.path(dest, paste0(name, ".tsv"))
    write_tab(frame, path)
    registry[[length(registry) + 1]] <<- list(id = name, title = title, rows = nrow(frame), columns = names(frame),
      sources = sources, file = basename(path), sha256 = digest::digest(file = path, algo = "sha256"))
  }
  m <- read("sample_design.tsv")
  plots <- m[!duplicated(m$profile_id), ]
  design <- as.data.frame.matrix(table(factor(plots$locality, levels = SITES), factor(plots$restoration4,
    levels = STAGES)))
  design$Plots <- rowSums(design)
  design$Samples <- as.integer(table(factor(m$locality, levels = SITES)))
  design <- rbind(design, Total = colSums(design))
  design <- data.frame(locality = rownames(design), design, check.names = FALSE)
  emit("Table_1", "Plot and sample allocation", design, "sample_design.tsv")
  samples <- reshape(m[, c("locality", "profile_id", "restoration4", "year_res", "depth_cm", "sample_id")],
    idvar = c("locality", "profile_id", "restoration4", "year_res"), timevar = "depth_cm", direction = "wide")
  names(samples) <- sub("^sample_id\\.", "", names(samples))
  emit("Table_S1", "Canonical sample identities", samples, "sample_design.tsv")
  med <- read("environment_medians_and_directions.tsv")
  emit("Table_S2A", "Environmental medians and paired directions", med[med$variable %in% c("salinity",
    "pH", "redox", "ammoniacal_N", "phosphate", "sulfide"), ], "field workbook")
  raw <- read("field_observations_171.tsv")
  refs <- raw[raw$stage == "Conserved" & raw$depth_cm == 40, ]
  refs <- aggregate(cbind(salinity, redox) ~ locality + site_id + matched_51, refs, median)
  emit("Table_S2C", "Conserved-reference field medians at 40 cm", refs, "field workbook")
  for (z in list(c("A", "beta_panorama.tsv", "Global community tests"), c("B", "beta_profundidad.tsv",
    "Within-locality depth composition"), c("C", "hill_depth_tests.tsv", "Hill q1 depth tests"))) emit(paste0("Table_S3",
    z[1]), z[3], read(z[2]), z[2])
  emit("Table_S4", "Conserved-reference core coverage", read("functional_core_plot_mean_summary.tsv"),
    "complete KO/PFAM RPK matrices")
  emit("Table_S5A", "Five-cycle catalogue coverage", read("cobertura_ciclos.tsv"), c("scope.tsv", "eligibility.tsv"))
  z <- read("procesos_y_quimica_pruebas.tsv")
  emit("Table_S5B", "Paired process summaries", z[z$unidad == "log2_genetico", ], "five normalized KO matrices")
  z <- read("procesos_elegibilidad.tsv")
  emit("Table_S5C", "Process definitions and eligibility", z[z$tipo == "genetico", ], c("scope.tsv",
    "eligibility.tsv", "fixed process definitions in code"))
  markers <- read("profundidad_437_sensibilidades.tsv")
  selected <- markers[markers$variant == "primary", ]
  selected <- selected[match(c("K00284", "K15864", "K11180", "K00937", "K01601"), selected$KO), ]
  selected$interval_ratio_lower <- 2^selected$IC_mediana_log2_inferior
  selected$interval_ratio_upper <- 2^selected$IC_mediana_log2_superior
  support <- tapply(markers$p_Holm_437 < 0.05, markers$KO, sum)
  selected$supported_variants <- unname(support[selected$KO])
  selected$variants_evaluated <- length(unique(markers$variant))
  emit("Table_S5D", "Selected marker effects and sensitivities", selected, "five normalized KO matrices")
  emit("Table_S6", "Partial chemical covariation", read("chemical_covariation_summary.tsv"), c("taxonomic and KO/PFAM matrices",
    "field workbook"))
  views <- read("valores_parcela_profundidad.tsv")
  proxy <- aggregate(distancia_conservado ~ profile_id + depth_cm, views, mean)
  proxy <- merge(proxy, m[, c("profile_id", "depth_cm", "sample_id", "locality")], by = c("profile_id",
    "depth_cm"))
  names(proxy)[match(c("sample_id", "depth_cm", "distancia_conservado"), names(proxy))] <- c("muestra",
    "cm", "distancia")
  proxy$matriz <- "Panel437"
  meta <- m[order(m$locality, m$profile_id, m$depth_cm), ]
  tests <- community_reference(proxy, meta)
  alltests <- read("global_reference_contrasts.tsv")
  alltests <- rbind(alltests[alltests$layer == "KO", ], tests)
  emit("Table_S7A", "Equal-locality reference contrasts", alltests, c("beta_distancias.tsv", "valores_parcela_profundidad.tsv"))
  dist <- read("beta_distancias.tsv")
  dist <- dist[dist$matriz == "KO" & dist$cm == 40 & dist$estadio != "Conserved", ]
  cv <- read("convergencia_437_sensibilidades.tsv")
  cv <- cv[cv$variant == "primary", ]
  local <- lapply(SITES, function(site) {
    g <- dist[dist$sitio == site, ]
    means <- tapply(g$distancia, g$estadio, mean)
    effect <- (means[STAGES[3]] + means[STAGES[4]] - means[STAGES[1]] - means[STAGES[2]])/2
    data.frame(locality = site, KO_distance_contrast = effect, markers_closer = sum(cv[[site]] <
      -1e-12), markers = nrow(cv))
  })
  emit("Table_S7B", "Local descriptive proximity", bind_rows(local), c("beta_distancias.tsv", "convergencia_437_sensibilidades.tsv"))
  for (z in list(c("A", "environment_axes_definition.tsv", "PCA axis loadings"), c("B", "environment_gene_discoveries.tsv",
    "Gene discoveries"), c("D", "environment_gene_test_families.tsv", "Complete multiplicity families"),
    c("E", "environment_selected_function_enrichment.tsv", "Persistent nutrient-sulfide annotation enrichments"),
    c("F", "environment_candidate_modules.tsv", "Module enrichments and sensitivity"))) emit(paste0("Table_S8",
    z[1]), z[3], read(z[2]), z[2])
  z <- read("environment_gene_sensitivity_counts.tsv")
  sensitivity <- aggregate(cbind(n_q010, n_q005) ~ family, z[z$axis != "MHI_local", ], sum)
  unique_genes <- read_json(file.path(d, "environment_distinct_genes.json"))
  sensitivity <- rbind(sensitivity, data.frame(family = "distinct_genes_across_families", n_q010 = unique_genes[["0.1"]],
    n_q005 = unique_genes[["0.05"]]))
  emit("Table_S8C", "Threshold sensitivity", sensitivity, "complete gene model tables")
  rules <- read_json(file.path(d, "deep_reference_rules.json"))
  r <- data.frame(quantity = c("Rules evaluated", "Conserved plots at 40 cm", "Rules met in all conserved plots",
    "Degraded plots at 40 cm", "Shared with all degraded plots"), n = c(rules$total_rules, sum(plots$restoration4 ==
    "Conserved"), rules$conserved_met, sum(plots$restoration4 == "Degraded"), rules$shared_with_degraded))
  emit("Table_S9", "Deep component-presence overlap", r, c("operational_rules.tsv", "KO counts and annotation patterns"))
  envfiles <- list.files(file.path(run, "environment620/results"), pattern = "^14_pruebas_KR_FDR18.csv$",
    recursive = TRUE, full.names = TRUE)
  tab <- file.path(run, "functional_reference/602_composition_reference/tables")
  if (length(envfiles) == 1 && dir.exists(tab)) {
    emit("Table_S2B", "Stage and depth interaction: Kenward–Roger/BH", read_tab(envfiles), c("171 field measurements",
      "620 mixed models"))
    emit("Table_S3D", "Functional preprocessing sensitivities", read_tab(file.path(tab, "602_PERMANOVA_results.tsv")),
      "KO/PFAM RPK and fragment matrices")
    emit("Table_S3D_dispersion", "Functional stage dispersion", read_tab(file.path(tab, "602_BETADISPER_results.tsv")),
      "KO/PFAM RPK and fragment matrices")
  } else missing <- c(missing, "Execute environmental models and functional sensitivities")
  if (file.exists(file.path(d, "stage_tests_5_variants.tsv"))) {
    stage <- read("stage_tests_5_variants.tsv")
    emit("Table_S7_stage_tests", "Full stage/bootstrap families", stage, c("five normalized matrices",
      "99,999 Rademacher draws"))
    summary <- bind_rows(lapply(unique(stage$variant), function(v) {
      z <- stage[stage$variant == v, ]
      data.frame(variant = v, tests = nrow(z), supported = sum(z$p_holm < 0.05), minimum_Holm_P = min(z$p_holm))
    }))
    emit("Table_S7C", "Stage-test sensitivity across quantifications", summary, "stage_tests_5_variants.tsv")
  } else missing <- c(missing, "Execute cycle stage models")
  cal <- read("MHI_calibration_design.tsv")
  cons <- cal[cal$restoration4 == "Conserved", ]
  axes <- read("environment_axes_definition.tsv")
  defs <- data.frame(measure = c("Environmental PC1 axes", "Mangrove Health Index (MHI)", "Microbial reference proximity"),
    calibration = c(sprintf("%s blocks; %s variables; %s horizons in %s plots", length(unique(axes$axis)),
      length(unique(axes$variable)), nrow(m), nrow(plots)), sprintf("%s horizons in %s plots; %s conserved plots",
      nrow(cal), length(unique(cal$lat_block)), length(unique(cons$lat_block))), sprintf("%s metagenomic plots; %s conserved plots; %s paired depths",
      nrow(plots), sum(plots$restoration4 == "Conserved"), length(unique(m$depth_cm)))), construction = c("Median imputation, mean/SD scaling and separate PCA for each block; signs anchored to named environmental loadings.",
      "Within-locality median/MAD scaling; Euclidean distance d to the conserved centroid; MHI = 1 - 2(d - d_min)/(d_max - d_min). Calibration retained when selecting the metagenomic cohort.",
      "Aitchison distance to the conserved sample of the same locality and depth. Figure 5 subtracts the local degraded-to-conserved distance."),
    interpretation = c("Higher scores follow the loadings in Table S8A; they are not a universal restoration or health gradient.",
      "+1 is the closest observed calibration distance and -1 the farthest within that locality. Zero is the midpoint of the distance range, not a biological threshold. Depths are pooled.",
      "Lower distance means greater compositional resemblance. A negative Figure 5 contrast means closer than the degraded baseline, not equivalence or complete recovery."))
  emit("Table_S10", "Index definitions, calibration and ecological interpretation", defs, c("environment_axes_definition.tsv",
    "MHI_calibration_design.tsv", "sample_design.tsv"))
  status <- if (length(missing))
    "INCOMPLETE" else "PASS"
  write_json(list(status = status, tables = registry, uncomputed = missing), file.path(dest, "table_manifest.json"))
  if (complete && length(missing))
    stop(paste(missing, collapse = "; "))
  cat(length(registry), "numerical table sections; status=", status, "\n")
  invisible(registry)
}
if (sys.nframe() == 0L) {
  entry <- sub("^--file=", "", commandArgs(FALSE)[grepl("^--file=", commandArgs(FALSE))])
  root <- normalizePath(file.path(dirname(entry), "../.."))
  source(file.path(root, "workflow/lib/study_io.R"))
  source(file.path(root, "workflow/lib/stats_cns.R"))
  source(file.path(root, "workflow/03_taxonomic_structure/community.R"))
  a <- cli_args()
  build_tables(require_arg(a, "run"), isTRUE(a$require_complete))
}
