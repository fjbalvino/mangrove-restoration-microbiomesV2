preflight <- function(paths, out) {
  m <- cohort(paths$metadata)
  tax <- read_matrix(paths$taxonomy, m$sample_id)
  assert(all(colSums(tax) > 0), "Empty taxonomic sample")
  for (layer in c("KO", "PFAM")) {
    r <- read_matrix(file.path(paths$functional, "matrices", paste0(layer, "_complete_RPK.tsv")),
      m$sample_id)
    c <- read_matrix(file.path(paths$functional, "matrices", paste0(layer, "_complete_counts.tsv")),
      m$sample_id)
    assert(identical(rownames(r), rownames(c)), "Different RPK/count features")
  }
  required <- c(file.path(paths$indices, c("HI_CLR.csv", "HI_design.csv", "MHI_calibration.csv")),
    file.path(paths$genes, "samples", m$sample_id, "counts.tsv.gz"), file.path(paths$genes, "annotations.tsv.gz"))
  assert(all(file.exists(required)) && all(file.info(required)$size > 0), "Missing study input files")
  m$plot <- m$profile_id
  write_tab(m, file.path(out, "sample_design.tsv"))
  invisible(m)
}
