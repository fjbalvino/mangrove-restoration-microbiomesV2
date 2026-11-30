# Sparse per-sample inputs are scanned without constructing the complete dense catalogue.
sample_genes <- function(root, sid, columns) {
  a <- read_tab(file.path(root, "samples", sid, "counts.tsv.gz"), select = columns)
  assert(!anyDuplicated(a$gene_numeric_id), paste("Duplicate gene IDs:", sid))
  assert(all(is.finite(as.matrix(a))) && all(as.matrix(a) >= 0), paste("Invalid gene values:", sid))
  for (c in intersect(c("gene_numeric_id", "unique_total"), names(a))) assert(all(a[[c]] == floor(a[[c]])),
    paste("Noninteger", c, sid))
  a
}
prepare_genes <- function(root, metadata, destination, top = 100000L) {
  assert(!dir.exists(destination), "Gene preparation directory already exists")
  dir.create(destination, recursive = TRUE)
  m <- read_tab(metadata)
  m$profile_id <- sub("_[^_]+$", "", m$sample_id)
  assert(nrow(m) == 51 && !anyDuplicated(m$sample_id))
  data.table::fwrite(m, file.path(destination, "metadata.csv"))
  prev <- integer(1)
  total <- numeric(1)
  for (j in seq_len(nrow(m))) {
    sid <- m$sample_id[j]
    a <- sample_genes(root, sid, c("gene_numeric_id", "unique_total"))
    id <- as.integer(a$gene_numeric_id) + 1L
    assert(all(a$unique_total > 0), "Zero sparse count")
    need <- max(id)
    if (need > length(prev)) {
      old <- length(prev)
      length(prev) <- length(total) <- need
      prev[(old + 1L):need] <- 0L
      total[(old + 1L):need] <- 0
    }
    prev[id] <- prev[id] + 1L
    total[id] <- total[id] + a$unique_total
    cat("Occurrence", j, nrow(m), sid, "\n")
  }
  detected <- sum(prev > 0)
  keep_ids <- which(prev >= 5L & total >= 10)
  nkeep <- length(keep_ids)
  assert(nkeep >= top)
  keep_prev <- prev[keep_ids]
  keep_total <- total[keep_ids]
  lookup <- integer(length(prev))
  lookup[keep_ids] <- seq_len(nkeep)
  rm(prev, total, a)
  gc(FALSE)
  sumlog <- sumlog2 <- cross <- numeric(nkeep)
  centres <- numeric(nrow(m))
  qc <- list()
  for (j in seq_len(nrow(m))) {
    sid <- m$sample_id[j]
    a <- sample_genes(root, sid, c("gene_numeric_id", "RPK"))
    pos <- lookup[as.integer(a$gene_numeric_id) + 1L]
    ok <- pos > 0L
    pos <- pos[ok]
    v <- log1p(a$RPK[ok])
    centre <- sum(v)/nkeep
    centres[j] <- centre
    sumlog[pos] <- sumlog[pos] + v
    sumlog2[pos] <- sumlog2[pos] + v * v
    cross[pos] <- cross[pos] + v * centre
    qc[[j]] <- data.frame(sample_id = sid, detected_eligible_genes = length(pos), CLR_center = centre,
      eligible_catalogue_size = nkeep)
    cat("CLR centre", j, nrow(m), sid, "\n")
  }
  n <- nrow(m)
  avg <- (sumlog - sum(centres))/n
  variance <- (sumlog2 - 2 * cross + sum(centres^2) - n * avg^2)/(n - 1)
  assert(all(is.finite(variance)) && min(variance) > -1e-12, "Invalid CLR variance")
  rm(sumlog, sumlog2, cross, avg, a)
  gc(FALSE)
  chosen <- order(-variance, keep_ids, method = "radix")[seq_len(top)]
  selected <- keep_ids[chosen] - 1L
  lookup[] <- 0L
  lookup[selected + 1L] <- seq_len(top)
  raw <- both <- matrix(0, top, n)
  counts <- matrix(0L, top, n)
  for (j in seq_len(n)) {
    sid <- m$sample_id[j]
    a <- sample_genes(root, sid, c("gene_numeric_id", "unique_total", "RPK", "both_RPK"))
    pos <- lookup[as.integer(a$gene_numeric_id) + 1L]
    ok <- pos > 0
    raw[pos[ok], j] <- a$RPK[ok]
    counts[pos[ok], j] <- a$unique_total[ok]
    both[pos[ok], j] <- a$both_RPK[ok]
    cat("Selected matrix", j, n, sid, "\n")
  }
  clr <- sweep(log1p(raw), 2, centres, "-")
  assert(max(abs(row_var(clr) - variance[chosen])) < 1e-10, "CLR variance mismatch")
  for (name in c("raw", "both", "counts", "clr")) {
    value <- get(name)
    dimnames(value) <- list(as.character(selected), m$sample_id)
    saveRDS(value, file.path(destination, paste0(switch(name, raw = "selected_RPK", both = "selected_both_RPK",
      counts = "selected_unique_counts", clr = "selected_CLR"), ".rds")), compress = FALSE)
  }
  saveRDS(selected, file.path(destination, "selected_gene_numeric_ids.rds"))
  selection <- data.frame(rank = seq_len(top), gene_numeric_id = selected, variance_clr = variance[chosen],
    sd_clr = sqrt(variance[chosen]), prevalence = keep_prev[chosen], total_fragments = keep_total[chosen])
  rm(lookup, keep_ids, keep_prev, keep_total, variance, raw, both, counts, clr, a)
  gc(FALSE)
  con <- gzfile(file.path(root, "annotations.tsv.gz"), "rt")
  on.exit(close(con), add = TRUE)
  header <- readLines(con, n = 1)
  annotations <- list()
  k <- 0L
  repeat {
    lines <- readLines(con, n = 100000L)
    if (!length(lines))
      break
    a <- data.table::fread(text = paste(c(header, lines), collapse = "\n"), data.table = FALSE, na.strings = NULL)
    a <- a[a$gene_numeric_id %in% selected, , drop = FALSE]
    if (nrow(a)) {
      k <- k + 1L
      annotations[[k]] <- a
    }
  }
  annotation <- bind_rows(annotations)
  assert(nrow(annotation) == top && !anyDuplicated(annotation$gene_numeric_id), "Annotations do not uniquely cover selected genes")
  annotation <- annotation[match(selection$gene_numeric_id, annotation$gene_numeric_id), ]
  selection <- cbind(selection, annotation[, setdiff(names(annotation), "gene_numeric_id"), drop = FALSE])
  write_tab(selection, file.path(destination, "selected_genes.tsv"))
  write_tab(bind_rows(qc), file.path(destination, "sample_centres.tsv"))
  write_json(list(samples = n, detected_gene_union = detected, filtered_genes = nkeep, selected_genes = top,
    occurrence_min = 5, total_fragments_min = 10, pseudocount = 1, centre = "full_filtered_catalogue"),
    file.path(destination, "preparation.json"))
  cat("Prepared", nkeep, "eligible genes;", top, "selected\n")
}
