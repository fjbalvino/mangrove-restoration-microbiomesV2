#!/usr/bin/env Rscript
# Run after 41_figures.R. Rscript 41_check_supplement.R DATA FIGURE_OUTPUT NEW_DIR [ZIP_DIR]
# DATA contains partition_tests.csv. FIGURE_OUTPUT contains Figure_4A_source.csv.
# Optional ZIP_DIR holds the three private archives. Compute the manifest locally without publishing archive metadata.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 3:4, !file.exists(args[3]))
sites <- c("Carmen", "Cozumel", "Tuxpan")
measures <- c("Salinity", "Chemistry", "Kaiju", "MAGs", "KO", "Pfam")
x <- read.csv(file.path(args[2], "Figure_4A_source.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(x) == 54, all(is.finite(x$pct)),
          all(x$site %in% sites), all(x$depth %in% c(5,20,40)),
          all(x$measure %in% measures), !anyDuplicated(x[c("site","depth","measure")]))
grid <- data.frame(Site = rep(sites, each = 3), cm = rep(c(5,20,40), 3))
take <- function(m, field) {
  z <- x[x$measure == m, ]
  z[[field]][match(paste(grid$Site, grid$cm), paste(z$site, z$depth))]
}
v <- sapply(measures, take, field = "pct")
stable <- sapply(measures[3:6], take, field = "stable")
agree <- rowSums(v[,3:6] > 0) == 4
stopifnot(!anyNA(stable))
message("Microbial agreement: ", sum(agree), " of ", nrow(grid),
        ". Stable across quantifications: ", sum(agree & rowSums(stable) == 4))
colnames(v)[4] <- "MAG"
s6 <- cbind(grid, as.data.frame(apply(v, 2, function(z) sprintf("%.2f", z))))
# Species and KO analyses form the primary family. Pfam is supplementary.
p <- read.csv(file.path(args[1], "partition_tests.csv"))
p <- subset(p, layer %in% c("Taxonomy","KO"))
stopifnot(nrow(p) == 18, !anyDuplicated(p[c("layer","depth_cm","component")]),
          all(abs(p.adjust(p$p_value, "BH") - p$q_BH_primary) < 1e-8))
hits <- subset(p, q_BH_primary < 0.05)
message("BH-supported conditional fractions: ", nrow(hits))
# The archive list and checksums remain local to the person running the audit.
if (length(args) == 4) {
  if (!requireNamespace("digest", quietly = TRUE)) stop("Install digest for the optional archive manifest")
  paths <- list.files(args[4], pattern = "[.]zip$", full.names = TRUE, ignore.case = TRUE)
  if (!length(paths)) stop("No ZIP archives found")
  manifest <- data.frame(archive = basename(paths), bytes = file.size(paths),
    sha256 = unname(vapply(paths, function(f)
      digest::digest(file = f, algo = "sha256"), character(1))))
}
stopifnot(dir.create(args[3], recursive = TRUE))
write.csv(s6, file.path(args[3], "Table_S6.csv"), row.names = FALSE, quote = FALSE)
write.csv(hits, file.path(args[3], "Figure_2C_supported.csv"), row.names = FALSE)
if (length(args) == 4) write.csv(manifest, file.path(args[3], "supplement_manifest.csv"), row.names = FALSE)
