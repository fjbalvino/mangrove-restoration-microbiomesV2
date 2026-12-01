calculate_enrichment <- function(paths, run, out) {
  source <- file.path(run, "gene_models")
  ora <- file.path(run, "enrichment")
  single <- file.path(run, "enrichment_single_KO")
  for (single_ko in c(FALSE, TRUE)) {
    dest <- if (single_ko)
      single else ora
    explore_enrichment(source, dest, single_ko)
    explore_modules(source, file.path(paths$enrichment, "reference"), dest, single_ko)
  }
  add_sensitivity <- function(primary, all, keys, pcol) {
    all <- all[all$gene_q_cutoff == 0.1, c(keys, pcol, "enriched_exploratory")]
    names(all)[names(all) == pcol] <- "q_ora_single_KO"
    names(all)[names(all) == "enriched_exploratory"] <- "retained_single_KO"
    assert(!anyDuplicated(all[keys]))
    merge(primary, all, by = keys, all.x = TRUE, sort = FALSE)
  }
  terms <- add_sensitivity(read_tab(file.path(ora, "primary_enriched_terms.tsv")), read_tab(file.path(single,
    "all_ORA_tests.tsv.gz")), c("axis", "ontology", "direction", "term"), "q_ora_global")
  nm <- read_tab(file.path(paths$enrichment, "reference/kegg_ko_names.tsv"), header = FALSE, sep = "\t",
    quote = "")
  nm[[1]] <- sub("^ko:", "", nm[[1]])
  terms$name <- nm[[2]][match(terms$term, nm[[1]])]
  write_tab(terms, file.path(out, "environment_primary_enriched_terms.tsv"))
  pf <- read_tab(file.path(paths$enrichment, "reference/Pfam-A.clans.tsv.gz"),
    header = FALSE, sep = "\t", quote = "")
  pf_rows <- terms$ontology == "PFAM"
  terms$name[pf_rows] <- pf[[5]][match(terms$term[pf_rows], pf[[4]])]
  write_tab(terms, file.path(out, "environment_primary_enriched_terms.tsv"))
  # Display the three strongest negative nutrient-sulfide enrichments that
  # persist when the associated-gene threshold is tightened to q <= 0.05.
  # Selection is descriptive and uses the full corrected enrichment family.
  selected <- terms[terms$axis == "nutrients_redox_PC1" &
    terms$direction == "negative" & terms$retained_gene_q005, ]
  selected <- selected[order(selected$q_ora_global, selected$term), ]
  assert(nrow(selected) >= 3L, "Fewer than three persistent nutrient-sulfide enrichments")
  selected <- head(selected, 3L)
  selected[["function"]] <- selected$name
  selected$display_selection <- "Three lowest primary enrichment q values among negative nutrient-sulfide contrasts retained at gene q <= 0.05"
  write_tab(selected, file.path(out, "environment_selected_function_enrichment.tsv"))
  counts <- aggregate(cbind(enriched_terms = rep(1L, nrow(terms)), retained_gene_q005 = as.integer(terms$retained_gene_q005),
    retained_single_KO = as.integer(terms$retained_single_KO)) ~ axis + ontology + direction, terms,
    sum, na.rm = TRUE)
  write_tab(counts, file.path(out, "environment_enrichment_counts.tsv"))
  modules <- add_sensitivity(read_tab(file.path(ora, "primary_enriched_modules.tsv")), read_tab(file.path(single,
    "all_module_ORA_tests.tsv.gz")), c("axis", "direction", "module"), "q_ora_modules")
  write_tab(modules, file.path(out, "environment_candidate_modules.tsv"))
  print(counts)
  invisible(terms)
}
