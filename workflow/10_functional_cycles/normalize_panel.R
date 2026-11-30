VARIANTS <- c("primary", "fractional", "reference56", "both_mates", "supported_fractional")
CYCLES <- c("C", "N", "S", "P", "CH4_C1")
annotation_bounds <- function(fractional, full, keys, patterns, statuses) {
  sizes <- setNames(vector("list", length(keys)), keys)
  for (p in patterns) {
    labels <- unlist(p$labels, use.names = FALSE)
    if (p$status %in% statuses && length(labels) > 1L)
      for (k in intersect(labels, keys)) sizes[[k]] <- unique(c(sizes[[k]], length(labels)))
  }
  a <- fractional[keys, , drop = FALSE]
  b <- full[keys, , drop = FALSE]
  assert(all(b >= a - 1e-06), "Full-term quantities below fractional")
  diff <- pmax(b - a, 0)
  lo <- hi <- a
  for (i in seq_along(keys)) {
    s <- sizes[[keys[i]]]
    if (length(s)) {
      lo[i, ] <- pmax(0, b[i, ] - diff[i, ]/(1 - 1/min(s)))
      hi[i, ] <- pmax(0, b[i, ] - diff[i, ]/(1 - 1/max(s)))
    }
  }
  list(lo = lo, hi = hi)
}
normalize_panel <- function(paths, meta, out) {
  panel <- file.path(paths$panel, "reproducibilidad/panel")
  links <- read_tab(file.path(panel, "kegg_KO_pathway_links.tsv"), header = FALSE)
  names(links) <- c("KO", "map")
  links$KO <- sub("^ko:", "", links$KO)
  links$map <- sub("^path:", "", links$map)
  maps <- c(map01200 = "C", map00710 = "C", map00720 = "C", map00680 = "CH4_C1", map00910 = "N", map00920 = "S",
    map00440 = "P")
  z <- links[links$map %in% names(maps), ]
  scope <- data.frame(KO = z$KO, cycle = unname(maps[z$map]), source = z$map)
  rules <- read_tab(file.path(panel, "operational_rules.tsv"))
  processes <- read_tab(file.path(panel, "curated_processes.tsv"))
  rules <- rules[processes$cycle[match(rules$process_id, processes$id)] %in% CYCLES, ]
  for (i in seq_len(nrow(rules))) {
    k <- extract_kos(rules$expression[i])
    scope <- rbind(scope, data.frame(KO = k, cycle = processes$cycle[match(rules$process_id[i], processes$id)],
      source = rules$rule_id[i]))
  }
  scope <- unique(scope)
  keys <- sort(unique(scope$KO))
  ref <- scan(file.path(paths$panel, "reproducibilidad/expanded_analysis/uscg_76_kegg_min_2313.lst"),
    what = "", quiet = TRUE)
  assert(length(ref) == 76 && !anyDuplicated(ref))
  patterns <- jsonlite::read_json(file.path(paths$functional, "03_unit_annotations/annotation_patterns.json"),
    simplifyVector = FALSE)$KO
  getmat <- function(name) read_matrix(file.path(paths$functional, "matrices", name), meta$sample_id)
  r <- getmat("KO_complete_RPK.tsv")
  f <- getmat("KO_complete_full_terms_RPK.tsv")
  available <- intersect(keys, rownames(r))
  b <- annotation_bounds(r, f, sort(unique(c(available, ref))), patterns, "complete_consensus")
  exact <- available[vapply(available, function(k) all(abs(b$lo[k, ] - b$hi[k, ]) <= 1e-07 + 1e-08 *
    abs(b$hi[k, ])), TRUE)]
  num <- r[available, , drop = FALSE]
  num[exact, ] <- b$lo[exact, , drop = FALSE]
  eligible <- available[rowSums(num > 1e-07) == ncol(num)]
  reg <- data.frame(KO = keys, available = keys %in% available, quantification = ifelse(keys %in% exact,
    "single_KO", "fractional_provisional"), eligible = keys %in% eligible, positive_samples = 0L)
  reg$positive_samples[match(available, keys)] <- rowSums(num > 1e-07)
  strict <- ref[vapply(ref, function(k) all(abs(b$lo[k, ] - b$hi[k, ]) <= 1e-07 + 1e-08 * abs(b$hi[k,
    ])) && all(b$lo[k, ] > 0), TRUE)]
  denom <- apply(r[ref, , drop = FALSE], 2, median)
  variants <- list(primary = sweep(num, 2, denom, "/"), fractional = sweep(r[available, , drop = FALSE],
    2, denom, "/"), reference56 = sweep(num, 2, apply(b$lo[strict, , drop = FALSE], 2, median), "/"))
  rb <- getmat("KO_complete_both_RPK.tsv")
  fb <- getmat("KO_complete_full_terms_both_RPK.tsv")
  bb <- annotation_bounds(rb, fb, available, patterns, "complete_consensus")
  nb <- rb[available, , drop = FALSE]
  nb[exact, ] <- bb$lo[exact, , drop = FALSE]
  variants$both_mates <- sweep(nb, 2, apply(rb[ref, , drop = FALSE], 2, median), "/")
  rs <- getmat("KO_supported_RPK.tsv")
  variants$supported_fractional <- sweep(rs[available, , drop = FALSE], 2, apply(rs[ref, , drop = FALSE],
    2, median), "/")
  for (v in names(variants)) write_tab(as.data.frame(variants[[v]], check.names = FALSE), file.path(out,
    paste0(v, "_normalized.tsv")), "KO")
  write_tab(reg, file.path(out, "eligibility.tsv"))
  write_tab(scope, file.path(out, "scope.tsv"))
  write_tab(rules, file.path(out, "operational_rules.tsv"))
  write_tab(processes, file.path(out, "curated_processes.tsv"))
  cr <- getmat("KO_complete_counts.tsv")
  cf <- getmat("KO_complete_full_terms_counts.tsv")
  present <- intersect(extract_kos(rules$expression), rownames(cr))
  cb <- annotation_bounds(cr, cf, present, patterns, "complete_consensus")
  states <- setNames(lapply(present, function(k) {
    tol <- 1e-06 + 1e-09 * pmax(cr[k, ], cf[k, ])
    ifelse(cb$lo[k, ] > tol, 1L, ifelse(cb$hi[k, ] <= tol, 0L, 2L))
  }), present)
  rows <- lapply(seq_len(nrow(rules)), function(i) {
    v <- evaluate_rule(parse_rule(rules$expression[i]), states, nrow(meta))
    data.frame(rule_id = rules$rule_id[i], process_id = rules$process_id[i], sample_id = meta$sample_id,
      state = c("not_met", "met", "unknown")[v + 1L])
  })
  evidence <- merge(bind_rows(rows), meta[, c("sample_id", "restoration4", "depth_cm", "locality")],
    by = "sample_id", sort = FALSE)
  write_tab(evidence, file.path(out, "rule_sample_evidence_recomputed.tsv"))
  deep <- evidence[evidence$depth_cm == 40, ]
  retained <- lapply(c("Degraded", "Conserved"), function(stage) {
    g <- split(deep[deep$restoration4 == stage, ], deep$rule_id[deep$restoration4 == stage])
    sort(names(g)[vapply(g, function(x) nrow(x) == 3 && all(x$state == "met"), TRUE)])
  })
  names(retained) <- c("Degraded", "Conserved")
  write_json(list(total_rules = nrow(rules), conserved_met = length(retained$Conserved), shared_with_degraded = length(intersect(retained$Conserved,
    retained$Degraded)), conserved_rule_ids = retained$Conserved, shared_rule_ids = sort(intersect(retained$Conserved,
    retained$Degraded))), file.path(out, "deep_reference_rules.json"))
  invisible(variants)
}
