# Shared input validation and explicit study definitions.
options(stringsAsFactors = FALSE, scipen = 999)
STAGES <- c("Degraded", "Early restoration", "Intermediate restoration", "Advanced restoration", "Conserved")
SITES <- c("Carmen", "Cozumel", "Tuxpan")
DEPTHS <- c(5L, 20L, 40L)
read_tab <- function(path, sep = "auto", ...) {
  if (grepl("\\.gz$", path))
    data.table::fread(cmd = paste("gzip -dc", shQuote(path)), sep = sep, data.table = FALSE, check.names = FALSE,
      ...) else data.table::fread(path, sep = sep, data.table = FALSE, check.names = FALSE, ...)
}
write_tab <- function(x, path, row_id = NULL) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (!is.null(row_id)) {
    x <- data.frame(setNames(list(rownames(x)), row_id), x, check.names = FALSE)
    rownames(x) <- NULL
  }
  data.table::fwrite(x, path, sep = "\t", na = "", quote = "auto", logical01 = FALSE)
}
write_json <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  jsonlite::write_json(x, path, auto_unbox = TRUE, pretty = TRUE, na = "null", null = "null", digits = NA)
}
read_json <- function(path) jsonlite::read_json(path, simplifyVector = TRUE)
assert <- function(ok, message = "Input or numerical check failed") if (!isTRUE(ok)) stop(message, call. = FALSE)
cohort <- function(path) {
  m <- read_tab(path)
  assert(nrow(m) == 51 && !anyDuplicated(m$sample_id), "Expected 51 distinct samples")
  m$profile_id <- sub("_[^_]+$", "", m$sample_id)
  m <- m[order(m$locality, m$profile_id, m$depth_cm), ]
  rownames(m) <- m$sample_id
  g <- split(m, m$profile_id)
  assert(length(g) == 17 && all(vapply(g, function(z) identical(as.integer(z$depth_cm), DEPTHS), TRUE)),
    "Expected 17 complete 5/20/40 cm profiles")
  assert(all(vapply(g, function(z) length(unique(z$locality)) == 1 && length(unique(z$restoration4)) ==
    1 && length(unique(z$lat_block)) == 1, TRUE)) && length(unique(m$lat_block)) == 17, "Inconsistent plot metadata")
  m
}
read_matrix <- function(path, samples = NULL) {
  d <- read_tab(path)
  id <- as.character(d[[1]])
  assert(!anyDuplicated(id) && !anyDuplicated(names(d)[-1]), paste("Duplicate matrix IDs:", path))
  a <- as.matrix(d[-1])
  storage.mode(a) <- "double"
  rownames(a) <- id
  if (!is.null(samples)) {
    assert(setequal(colnames(a), samples), paste("Incompatible samples:", path))
    a <- a[, samples, drop = FALSE]
  }
  assert(all(is.finite(a)) && all(a >= 0), paste("Invalid abundances:", path))
  a
}
composition_mask <- function(rpk, counts, minimum_occurrence = 26) {
  assert(identical(dimnames(rpk), dimnames(counts)), "Different RPK/count identities")
  rowSums(rpk > 0) >= minimum_occurrence & rowSums(counts) >= 10 & apply(log1p(rpk), 1, function(x) diff(range(x))) >
    0
}
load_inputs <- function(path) {
  path <- normalizePath(path, mustWork = TRUE)
  j <- read_json(path)
  assert(j$schema == "study-data-v1", "Expected study-data-v1 input configuration")
  p <- lapply(j$paths, function(s) normalizePath(file.path(dirname(path), s), mustWork = TRUE))
  p
}
bind_rows <- function(x) as.data.frame(data.table::rbindlist(x, fill = TRUE, use.names = TRUE), check.names = FALSE)
row_var <- function(x) {
  n <- ncol(x)
  s <- rowSums(x)
  pmax(0, (rowSums(x * x) - s * s/n)/(n - 1))
}
col_standardize <- function(x, ddof = 1) {
  x <- sweep(x, 2, colMeans(x), "-")
  sweep(x, 2, sqrt(colSums(x * x)/(nrow(x) - ddof)), "/")
}
one_hot <- function(x, drop = FALSE, levels = sort(unique(x))) {
  a <- outer(as.character(x), as.character(levels), "==") * 1
  colnames(a) <- levels
  if (drop)
    a <- a[, -1, drop = FALSE]
  a
}
least_squares <- function(x, y) {
  s <- svd(x)
  ok <- s$d > max(s$d) * max(dim(x)) * .Machine$double.eps
  s$v[, ok, drop = FALSE] %*% sweep(crossprod(s$u[, ok, drop = FALSE], y), 1, s$d[ok], "/")
}
rss <- function(x, y) sum((y - x %*% least_squares(x, y))^2)
cli_args <- function(args = commandArgs(TRUE)) {
  out <- list()
  i <- 1L
  while (i <= length(args)) {
    a <- sub("^--", "", args[i])
    if (i == length(args) || startsWith(args[i + 1], "--")) {
      out[[gsub("-", "_", a)]] <- TRUE
      i <- i + 1L
    } else {
      out[[gsub("-", "_", a)]] <- args[i + 1]
      i <- i + 2L
    }
  }
  out
}
require_arg <- function(a, key) {
  if (is.null(a[[key]]))
    stop("Missing --", gsub("_", "-", key))
  a[[key]]
}
