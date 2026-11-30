# Secondary KEGG-module overrepresentation, corrected in a separate family.
explore_modules <- function(source, reference, out, single_ko = FALSE) {
  genes <- read_tab(file.path(source, "prepared/selected_genes.tsv"), na.strings = NULL)
  gk <- explode_annotation(genes, "KO", single_ko)
  names(gk)[2] <- "KO"
  links <- read_tab(file.path(reference, "kegg_ko_module_links.tsv"), header = FALSE)
  names(links) <- c("KO", "module")
  links$KO <- sub("^ko:", "", links$KO)
  links$module <- sub("^md:", "", links$module)
  gm <- unique(merge(gk, links, by = "KO"))
  names0 <- read_tab(file.path(reference, "kegg_module_names.tsv"), header = FALSE)
  names(names0) <- c("module", "name")
  records <- list()
  for (axis in ENV_AXES) {
    common <- common_gene_results(source, axis)
    common <- common[common$usable & !common$singular, ]
    b <- gm[gm$gene_numeric_id %in% common$gene_numeric_id, ]
    ann <- unique(b[, c("gene_numeric_id", "module")])
    names(ann)[2] <- "term"
    kb <- table(unique(b[, c("module", "KO")])$module)
    for (cut in c(0.1, 0.05)) for (direction in c("negative", "positive")) {
      z <- ora_table(ann, common, axis, "module", cut, direction, terms = names(kb)[kb >= 2])
      r <- z$table
      names(r)[names(r) == "term"] <- "module"
      selected <- b[b$gene_numeric_id %in% z$hit, ]
      ka <- table(unique(selected[, c("module", "KO")])$module)
      kolist <- tapply(selected$KO, selected$module, function(k) paste(sort(unique(k)), collapse = ","))
      r$background_distinct_KO <- as.integer(kb[r$module])
      r$selected_distinct_KO <- as.integer(ka[r$module])
      r$selected_distinct_KO[is.na(r$selected_distinct_KO)] <- 0L
      r$selected_KO_list <- as.character(kolist[r$module])
      r$selected_KO_list[is.na(r$selected_KO_list)] <- ""
      r <- r[, setdiff(names(r), c("ontology", "expected_term_genes", "odds_ratio_haldane"))]
      records[[length(records) + 1]] <- r
    }
  }
  r <- bind_rows(records)
  r$name <- names0$name[match(r$module, names0$module)]
  r$q_ora_modules <- ave(r$p_fisher_greater, r$gene_q_cutoff, FUN = function(z) p.adjust(z, "BH"))
  r$enriched_exploratory <- r$q_ora_modules <= 0.1 & r$selected_term_genes >= 5 & r$selected_distinct_KO >=
    2
  s <- r[r$enriched_exploratory, ]
  s <- s[order(s$gene_q_cutoff, s$axis, s$q_ora_modules), ]
  primary <- s[s$gene_q_cutoff == 0.1, ]
  key <- function(d) do.call(paste, c(d[, c("axis", "direction", "module")], sep = ":"))
  primary$retained_gene_q005 <- key(primary) %in% key(s[s$gene_q_cutoff == 0.05, ])
  write_tab(r, file.path(out, "all_module_ORA_tests.tsv.gz"))
  write_tab(s, file.path(out, "enriched_modules.tsv"))
  write_tab(primary, file.path(out, "primary_enriched_modules.tsv"))
  write_json(list(single_KO_only = single_ko, tests_per_cutoff = as.list(table(r$gene_q_cutoff)), background_min_genes = 10,
    background_min_KO = 2, selected_min_genes = 5, selected_min_KO = 2, ORA_BH_q = 0.1, gene_selection_q = c(0.1,
      0.05), multiplicity = "Five axes and both signs, separately for each gene-q cutoff"), file.path(out,
    "module_parameters.json"))
  invisible(primary)
}
