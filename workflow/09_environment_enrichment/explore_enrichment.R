# Overrepresentation among usable gene associations; complete BH families.
ENV_AXES <- c("vegetation_landscape_PC1", "water_inundation_PC1", "moisture_stress_PC1", "physicochemical_PC1",
  "nutrients_redox_PC1")
ANNOTATION_VARIABLES <- c("shdi", "ndvi_p50", "ndvi_sd", "ndwi_p50", "ndwi_sd", "mndwi_p50", "mndwi_sd",
  "water_prop_mndwi", "ndmi_p50", "ndmi_sd", "temperature_c", "salinity_ups", "ph", "redox_shallow_mv",
  "n_no2_umol_l", "n_no3_umol_l", "n_nh3_mg_l_campo", "n_nh4plus_umol_l", "p_po4_3_umol_l", "s_2_umol")
explode_annotation <- function(genes, ontology, single = FALSE) {
  x <- as.character(genes[[paste0(ontology, "_set")]])
  keep <- !is.na(x)
  if (single && ontology == "KO")
    keep <- keep & !grepl(",", x, fixed = TRUE)
  parts <- strsplit(x[keep], ",", fixed = TRUE)
  a <- data.frame(gene_numeric_id = rep(genes$gene_numeric_id[keep], lengths(parts)), term = trimws(unlist(parts,
    use.names = FALSE)))
  unique(a[!a$term %in% c("", "-", "NA"), ])
}
common_gene_results <- function(source, axis) {
  a <- read_tab(file.path(source, "models", paste0(axis, "_all_results.tsv.gz")))
  a <- a[a$family == "common", ]
  assert(nrow(a) == 1e+05 && !anyDuplicated(a$gene_numeric_id))
  assert(!any(a$usable & a$singular))
  a
}
ora_table <- function(ann, usable, axis, ontology, cut, direction, terms = NULL, minimum = 10L) {
  ann <- unique(ann[, c("gene_numeric_id", "term")])
  background <- unique(ann$gene_numeric_id)
  N <- length(background)
  K <- table(ann$term)
  K <- K[K >= minimum]
  if (!is.null(terms))
    K <- K[names(K) %in% terms]
  sign <- if (direction == "negative")
    -1 else 1
  hit <- usable$gene_numeric_id[!is.na(usable$q) & usable$q <= cut & usable$estimate_sd * sign > 0]
  n <- sum(hit %in% background)
  a <- table(factor(ann$term[ann$gene_numeric_id %in% hit], levels = names(K)))
  b <- n - a
  cc <- K - a
  dd <- N - K - n + a
  assert(all(c(a, b, cc, dd) >= 0))
  p <- if (n)
    phyper(as.numeric(a) - 1, as.numeric(K), N - as.numeric(K), n, lower.tail = FALSE) else rep(1, length(K))
  list(table = data.frame(gene_q_cutoff = cut, axis = axis, ontology = ontology, direction = direction,
    term = names(K), background_genes = N, selected_genes = n, background_term_genes = as.numeric(K),
    selected_term_genes = as.numeric(a), expected_term_genes = n * as.numeric(K)/N, fold_enrichment = if (n) (as.numeric(a)/n)/(as.numeric(K)/N) else NA_real_,
    odds_ratio_haldane = as.numeric((a + 0.5) * (dd + 0.5)/((b + 0.5) * (cc + 0.5))), p_fisher_greater = p),
    universe = data.frame(axis = axis, ontology = ontology, direction = direction, gene_q_cutoff = cut,
      tested_genes = 1e+05, usable_genes = nrow(usable), ontology_annotated_usable_genes = N, selected_all_genes = length(hit),
      selected_annotated_genes = n, tested_terms = length(K)), hit = hit)
}
explore_enrichment <- function(source, out, single_ko = FALSE) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  genes <- read_tab(file.path(source, "prepared/selected_genes.tsv"), na.strings = NULL)
  assert(nrow(genes) == 1e+05 && !anyDuplicated(genes$gene_numeric_id))
  annotations <- setNames(lapply(c("KO", "PFAM"), function(ont) explode_annotation(genes, ont, single_ko)),
    c("KO", "PFAM"))
  records <- universes <- discoveries <- list()
  for (axis in ENV_AXES) {
    common <- common_gene_results(source, axis)
    assert(setequal(common$gene_numeric_id, genes$gene_numeric_id))
    usable <- common[common$usable & !common$singular, ]
    selected <- usable[!is.na(usable$q) & usable$q <= 0.1, ]
    selected$direction <- ifelse(selected$estimate_sd > 0, "positive", "negative")
    selected$also_gene_q005 <- selected$q <= 0.05
    selected <- merge(selected, genes, by = "gene_numeric_id", sort = FALSE)
    assert(all(selected$feature_id == selected$historical_cluster_id))
    discoveries[[axis]] <- selected
    for (ont in names(annotations)) {
      ann <- annotations[[ont]]
      ann <- ann[ann$gene_numeric_id %in% usable$gene_numeric_id, ]
      for (cut in c(0.1, 0.05)) for (direction in c("negative", "positive")) {
        z <- ora_table(ann, usable, axis, ont, cut, direction)
        records[[length(records) + 1]] <- z$table
        universes[[length(universes) + 1]] <- z$universe
      }
    }
  }
  r <- bind_rows(records)
  r$q_ora_global <- ave(r$p_fisher_greater, r$gene_q_cutoff, FUN = function(z) p.adjust(z, "BH"))
  r$q_ora_within_ontology <- ave(r$p_fisher_greater, interaction(r$gene_q_cutoff, r$ontology), FUN = function(z) p.adjust(z,
    "BH"))
  r$enriched_exploratory <- r$q_ora_global <= 0.1 & r$selected_term_genes >= 5
  set.seed(4701)
  for (i in sample.int(nrow(r), min(120, nrow(r)))) {
    z <- r[i, ]
    a <- z$selected_term_genes
    b <- z$selected_genes - a
    cc <- z$background_term_genes - a
    dd <- z$background_genes - z$background_term_genes - b
    expected <- fisher.test(matrix(c(a, cc, b, dd), 2), alternative = "greater")$p.value
    assert(abs(expected - z$p_fisher_greater) <= 1e-14 + 1e-09 * abs(expected), "Hypergeometric/Fisher discrepancy")
  }
  sig <- r[r$enriched_exploratory, ]
  sig <- sig[order(sig$gene_q_cutoff, sig$axis, sig$ontology, sig$q_ora_global), ]
  primary <- sig[sig$gene_q_cutoff == 0.1, ]
  key <- function(d) do.call(paste, c(d[, c("axis", "ontology", "direction", "term")], sep = ":"))
  primary$retained_gene_q005 <- key(primary) %in% key(sig[sig$gene_q_cutoff == 0.05, ])
  counts <- aggregate(cbind(enriched_terms = rep(1L, nrow(primary)), retained_gene_q005 = as.integer(primary$retained_gene_q005)) ~
    axis + ontology + direction, primary, sum)
  write_tab(r, file.path(out, "all_ORA_tests.tsv.gz"))
  write_tab(sig, file.path(out, "enriched_terms.tsv"))
  write_tab(primary, file.path(out, "primary_enriched_terms.tsv"))
  write_tab(bind_rows(universes), file.path(out, "tested_universes.tsv"))
  write_tab(bind_rows(discoveries), file.path(out, "associated_genes_Figure4A.tsv.gz"))
  write_tab(counts, file.path(out, "enrichment_counts.tsv"))
  meta <- read_tab(file.path(source, "prepared/metadata.csv"))
  corr <- list()
  for (axis in ENV_AXES) {
    frame <- if (axis %in% ENV_AXES[1:3])
      aggregate(meta[, c(ANNOTATION_VARIABLES, ENV_AXES)], list(profile_id = meta$profile_id),
        mean, na.rm = TRUE) else meta
    for (v in ANNOTATION_VARIABLES) {
      z <- frame[complete.cases(frame[, c(v, axis)]), c(v, axis)]
      corr[[length(corr) + 1]] <- data.frame(axis = axis, variable = v, pearson_r = cor(z[[v]],
        z[[axis]]), observations = nrow(z), unit = if (axis %in% ENV_AXES[1:3])
        "profile_mean" else "sample", interpretation = "descriptive correlation, not original PCA loading")
    }
  }
  write_tab(bind_rows(corr), file.path(out, "axis_orientation_descriptive.tsv"))
  write_tab(as.data.frame(cor(meta[, ENV_AXES])), file.path(out, "between_axis_correlations.tsv"),
    "axis")
  write_json(list(analysis = "Common-slope KO/PFAM overrepresentation", single_KO_only_for_KO_tests = single_ko,
    axes = ENV_AXES, gene_q_primary = 0.1, gene_q_sensitivity = 0.05, minimum_background_term_genes = 10,
    minimum_selected_term_genes_after_BH = 5, ora_q = 0.1, multiplicity_primary = "BH across KO and PFAM, five axes and two signs, separately for each gene-q cutoff",
    tests_per_cutoff = as.list(table(r$gene_q_cutoff)), duplicate_rule = "One distinct gene-cluster ID per term; multiannotated genes may belong to multiple terms",
    validation = "120 Fisher exact tests checked against the hypergeometric distribution", software = list(R = as.character(getRversion()))),
    file.path(out, "parameters.json"))
  invisible(primary)
}
