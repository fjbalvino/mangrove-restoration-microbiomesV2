prepare_functional <- function(paths, metadata, out) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  for (layer in c("KO", "PFAM")) {
    rpk <- read_matrix(file.path(paths$functional, "matrices", paste0(layer, "_complete_RPK.tsv")),
      metadata$sample_id)
    counts <- read_matrix(file.path(paths$functional, "matrices", paste0(layer, "_complete_counts.tsv")),
      metadata$sample_id)
    keep <- composition_mask(rpk, counts)
    selected <- rpk[keep, , drop = FALSE]
    clr <- log1p(t(selected))
    clr <- clr - rowMeans(clr)
    for (entry in list(list("complete_RPK", rpk), list("complete_counts", counts), list("composition_RPK",
      selected), list("composition_CLR", clr))) write_tab(as.data.frame(entry[[2]], check.names = FALSE),
      file.path(out, paste0(layer, "_", entry[[1]], ".tsv")), if (entry[[1]] == "composition_CLR")
        "sample_id" else "feature")
    write_tab(data.frame(feature = rownames(rpk), occurrence = rowSums(rpk > 0), total_fragments = rowSums(counts),
      retained = keep), file.path(out, paste0(layer, "_feature_filter.tsv")))
  }
}
