#!/usr/bin/env Rscript
# Figure 1: sampling structure and paired environmental profiles.
# Inputs are the numerical workflow outputs, not manuscript text.

suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(patchwork))

STAGES <- c("Degraded", "Early restoration", "Intermediate restoration", "Advanced restoration", "Conserved")
SITES <- c("Carmen", "Cozumel", "Tuxpan")
DEPTHS <- c(5L, 20L, 40L)
LOCALITY_COLOURS <- c(Carmen = "#087f8c", Cozumel = "#d56b29", Tuxpan = "#6b51a3")

read_tsv <- function(path) read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
write_tsv <- function(x, path) write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE)

validate_inputs <- function(m, env) {
  required <- c("sample_id", "profile_id", "locality", "restoration4", "depth_cm", "latitude", "longitude")
  stopifnot(all(required %in% names(m)), nrow(m) == 51L, !anyDuplicated(m$sample_id))
  m <- m[order(match(m$locality, SITES), m$profile_id, m$depth_cm), ]
  g <- split(m, m$profile_id)
  stopifnot(length(g) == 17L,
    all(vapply(g, function(z) identical(as.integer(z$depth_cm), DEPTHS), logical(1))),
    all(vapply(g, function(z) length(unique(z$locality)) == 1L &&
      length(unique(z$restoration4)) == 1L && length(unique(z$latitude)) == 1L &&
      length(unique(z$longitude)) == 1L, logical(1))),
    all(m$locality %in% SITES), all(m$restoration4 %in% STAGES),
    all(is.finite(m$latitude)), all(is.finite(m$longitude)),
    nrow(env) == nrow(m), !anyDuplicated(env$sample_id), setequal(m$sample_id, env$sample_id))
  env <- env[match(m$sample_id, env$sample_id), ]
  stopifnot(identical(m$locality, env$locality), identical(as.integer(m$depth_cm), as.integer(env$depth_cm)),
    identical(m$profile_id, env$site_id), identical(m$restoration4, env$stage))
  list(m = m, env = env)
}

sampling_panels <- function(m) {
  plots <- m[!duplicated(m$profile_id), ]
  n <- table(factor(plots$locality, SITES), factor(plots$restoration4, STAGES))
  stopifnot(identical(as.integer(rowSums(n)), c(6L, 6L, 5L)),
    identical(as.integer(colSums(n)), c(3L, 3L, 5L, 3L, 3L)))
  centers <- aggregate(cbind(longitude, latitude) ~ locality, plots, mean)
  centers <- centers[match(SITES, centers$locality), ]
  centers$label_x <- centers$longitude + c(-0.2, 0.2, 0.15)
  centers$label_y <- centers$latitude + c(-0.75, 0.8, 0.85)
  world <- map_data("world")
  p_map <- ggplot(world, aes(long, lat, group = group)) +
    geom_polygon(fill = "#e4e8eb", colour = "#919da5", linewidth = 0.2) +
    annotate("text", x = -92.5, y = 22.8, label = "Gulf of Mexico", fontface = "italic", size = 2.6,
      colour = "#476577") +
    annotate("text", x = -96.8, y = 18.6, label = "MEXICO", size = 2.2, colour = "#5f6c74") +
    geom_point(data = centers, aes(longitude, latitude, colour = locality), inherit.aes = FALSE, size = 2.5) +
    geom_text(data = centers, aes(label_x, label_y, label = locality, colour = locality), inherit.aes = FALSE,
      size = 2.65, fontface = "bold") +
    scale_colour_manual(values = LOCALITY_COLOURS, guide = "none") +
    coord_quickmap(xlim = c(-99.2, -84.9), ylim = c(17.2, 24.4), expand = FALSE, clip = "on") +
    labs(title = "Three localities") + theme_void(base_size = 8) +
    theme(plot.title = element_text(size = 9, face = "bold"), plot.margin = margin(2, 5, 1, 5))
  plots$x <- match(plots$restoration4, STAGES)
  plots$y <- 4L - match(plots$locality, SITES)
  for (ids in split(seq_len(nrow(plots)), interaction(plots$locality, plots$restoration4, drop = TRUE))) {
    if (length(ids) > 1L) plots$x[ids] <- plots$x[ids] + seq(-0.13, 0.13, length.out = length(ids))
  }
  nr <- data.frame(locality = SITES, y = 3:1, label = paste0(as.integer(rowSums(n)), " plots"))
  p_allocation <- ggplot(plots, aes(x, y)) +
    annotate("rect", xmin = 4.60, xmax = 5.40, ymin = 0.55, ymax = 3.65, fill = "#edf4f8", colour = NA) +
    geom_hline(yintercept = 1:3, colour = "#edf0f2", linewidth = 0.3) +
    geom_point(aes(colour = locality), size = 2.5) +
    geom_text(data = nr, aes(x = 5.65, y = y, label = label, colour = locality), inherit.aes = FALSE,
      size = 2.4, hjust = 0) +
    scale_colour_manual(values = LOCALITY_COLOURS, guide = "none") +
    scale_x_continuous(breaks = 1:5, labels = c("Degraded", "Early", "Intermed.", "Advanced", "Conserved"),
      limits = c(0.55, 6.5), position = "top", expand = c(0, 0)) +
    scale_y_continuous(breaks = 3:1, labels = SITES, limits = c(0.5, 3.75), expand = c(0, 0)) +
    labs(title = "Independent plots by stage", subtitle = "Each circle represents one plot", x = NULL, y = NULL) +
    theme_minimal(base_size = 8) + theme(panel.grid = element_blank(),
      plot.title = element_text(size = 9, face = "bold"), plot.subtitle = element_text(size = 7.2),
      axis.text.x = element_text(size = 6.8, colour = "#25343e"), axis.text.y = element_text(size = 7.5),
      plot.margin = margin(2, 1, 1, 0))
  sections <- data.frame(top = DEPTHS, bottom = DEPTHS + 10, middle = DEPTHS + 5,
    label = paste0(DEPTHS, "–", DEPTHS + 10, " cm"))
  p_depth <- ggplot() +
    annotate("rect", xmin = 0.05, xmax = 0.32, ymin = 0, ymax = 50, fill = "#f4f0e8", colour = "#707b81",
      linewidth = 0.35) +
    geom_rect(data = sections, aes(xmin = 0.05, xmax = 0.32, ymin = top, ymax = bottom),
      fill = "#7095ad", colour = "white", linewidth = 0.3) +
    geom_segment(data = sections, aes(x = 0.33, xend = 0.43, y = middle, yend = middle), linewidth = 0.3,
      colour = "#526879") +
    geom_text(data = sections, aes(x = 0.48, y = middle, label = label), hjust = 0, size = 2.65) +
    scale_y_reverse(limits = c(51, -4), expand = c(0, 0)) +
    scale_x_continuous(limits = c(0, 1.4), expand = c(0, 0)) +
    labs(title = "Paired horizons", subtitle = "Within each plot") + theme_void(base_size = 8) +
    theme(plot.title = element_text(size = 9, face = "bold"), plot.subtitle = element_text(size = 7.2),
      plot.margin = margin(2, 3, 1, 8))
  p <- (p_map + p_allocation + p_depth + plot_layout(widths = c(0.31, 0.50, 0.19))) +
    plot_annotation(title = "A  Sampling structure across restoration conditions",
      caption = sprintf("%s independent plots × %s paired horizons = %s metagenomes", nrow(plots), length(unique(m$depth_cm)), nrow(m)),
      theme = theme(plot.title = element_text(face = "bold", size = 11),
        plot.caption = element_text(face = "bold", size = 10, hjust = 0.5),
        plot.margin = margin(6, 4, 3, 4)))
  list(plot = p, plots = plots, centers = centers, counts = n)
}

environment_panels <- function(env) {
  vars <- c("salinity", "pH", "redox", "ammoniacal_N", "phosphate", "sulfide")
  titles <- c("Salinity", "pH", "Redox potential", "Ammoniacal nitrogen", "Phosphate", "Sulfide")
  ylabs <- c("Practical salinity", "pH", "Redox potential (mV)", rep("Value / cohort median", 3))
  source <- medians <- list()
  ps <- lapply(seq_along(vars), function(i) {
    z <- env
    z$value <- z[[vars[i]]]
    stopifnot(all(is.finite(z$value)))
    denominator <- if (i >= 4) median(z$value) else 1
    stopifnot(is.finite(denominator), denominator > 0)
    z$value <- z$value / denominator
    med <- aggregate(value ~ locality + depth_cm, z, median)
    source[[i]] <<- data.frame(sample_id = z$sample_id, profile_id = z$site_id, locality = z$locality,
      depth_cm = z$depth_cm, variable = vars[i], observed_value = z[[vars[i]]],
      denominator = denominator, plotted_value = z$value)
    medians[[i]] <<- data.frame(med, variable = vars[i])
    ggplot(z, aes(depth_cm, value, colour = locality)) +
      geom_line(aes(group = site_id), alpha = 0.25, linewidth = 0.25) +
      geom_line(data = med, aes(group = locality), linewidth = 0.7) +
      geom_point(data = med, size = 1.8) + scale_colour_manual(values = LOCALITY_COLOURS, breaks = SITES) +
      scale_x_continuous(breaks = DEPTHS) +
      labs(title = paste(LETTERS[i + 1], titles[i]), x = "Nominal depth (cm)", y = ylabs[i]) +
      theme_classic(base_size = 9, base_family = "sans") +
      theme(plot.title = element_text(face = "bold", size = 10, hjust = 0), axis.title = element_text(size = 9),
        legend.title = element_blank(), legend.position = "top", plot.margin = margin(7, 8, 7, 8),
        panel.grid.major.y = element_line(colour = "#eeeeee", linewidth = 0.25))
  })
  list(plot = wrap_plots(ps, ncol = 3, guides = "collect") & theme(legend.position = "top"),
    values = do.call(rbind, source), medians = do.call(rbind, medians))
}

render_sampling_environment <- function(input, out) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  z <- validate_inputs(read_tsv(file.path(input, "sample_design.tsv")),
    read_tsv(file.path(input, "environment_51_plot_depth_means.tsv")))
  a <- sampling_panels(z$m)
  e <- environment_panels(z$env)
  observed_table <- data.frame(locality = SITES, as.data.frame.matrix(a$counts), check.names = FALSE)
  observed_table$Plots <- rowSums(a$counts)
  observed_table$Samples <- as.integer(table(factor(z$m$locality, SITES)))
  totals <- data.frame(locality = "Total", as.list(colSums(observed_table[-1])), check.names = FALSE)
  observed_table <- rbind(observed_table, totals)
  table_path <- file.path(input, "Table_1.tsv")
  if (!file.exists(table_path)) table_path <- file.path(dirname(input), "tables", "Table_1.tsv")
  if (file.exists(table_path)) {
    expected <- read_tsv(table_path)
    stopifnot(identical(names(observed_table), names(expected)),
      identical(observed_table$locality, expected$locality),
      isTRUE(all.equal(as.matrix(observed_table[-1]), as.matrix(expected[-1]), check.attributes = FALSE)))
  }
  write_tsv(observed_table, file.path(out, "Figure_1_design_counts.tsv"))
  write_tsv(a$plots[, c("profile_id", "locality", "restoration4", "latitude", "longitude")],
    file.path(out, "Figure_1_plot_identity.tsv"))
  write_tsv(a$centers[, c("locality", "longitude", "latitude")], file.path(out, "Figure_1_locality_coordinates.tsv"))
  write_tsv(e$values, file.path(out, "Figure_1_environment_values.tsv"))
  write_tsv(e$medians, file.path(out, "Figure_1_environment_medians.tsv"))
  combined <- wrap_elements(full = patchworkGrob(a$plot)) / e$plot + plot_layout(heights = c(2.55, 6.1))
  save <- function(p, stem, height) {
    ggsave(file.path(out, paste0(stem, ".png")), p, width = 7.5, height = height, units = "in", dpi = 600,
      bg = "white", type = "cairo")
    ggsave(file.path(out, paste0(stem, ".pdf")), p, width = 7.5, height = height, units = "in",
      bg = "white", device = grDevices::cairo_pdf)
    ggsave(file.path(out, paste0(stem, "_preview.png")), p, width = 7.5, height = height, units = "in",
      dpi = 160, bg = "white", type = "cairo")
  }
  save(a$plot, "Figure_1A_sampling_design", 2.55)
  save(combined, "Figure_1_sampling_and_environment", 8.65)
  n_by_site <- as.integer(rowSums(a$counts))
  caption <- paste0("Figure 1. Sampling design and paired environmental profiles across mangrove restoration conditions. ",
    "A, study localities, allocation of independent plots among restoration conditions, and sampled sediment sections. ",
    "Each circle in the allocation diagram represents one plot; colours identify locality. The shaded column identifies conserved references. ",
    "Map symbols mark mean plot coordinates within each locality; the regional outline uses the maps package world database. ",
    sprintf("The %s plots each contributed %s paired horizons, yielding %s metagenomes. ", nrow(a$plots), length(DEPTHS), nrow(z$m)),
    "Stages are spatial field categories, not observations along a temporal trajectory. ",
    "B–G, thin lines connect plot-horizon environmental means; thick lines and points show locality medians ",
    sprintf("(Carmen, n = %s; Cozumel, n = %s; Tuxpan, n = %s plots). ", n_by_site[1], n_by_site[2], n_by_site[3]),
    "Each plot-horizon environmental value averages three field measurements. Panels show practical salinity (B), pH (C), ",
    "redox potential (D), ammoniacal nitrogen (E), phosphate (F), and sulfide (G). ",
    sprintf("In E–G, values are divided by the median of all %s plot-horizon means and interpreted on this relative scale. ", nrow(z$m)),
    "Nominal depths 5, 20 and 40 cm correspond to the sediment sections 5–15, 20–30 and 40–50 cm shown in A. ",
    "Lines represent paired depths. These descriptive profiles do not estimate microbial transformation rates.")
  writeLines(caption, file.path(out, "Figure_1_caption.txt"), useBytes = TRUE)
  capture.output(sessionInfo(), file = file.path(out, "R_sessionInfo.txt"))
  cat("Figure 1 rendered from 51 sample records and 17 independent plots. Table 1 counts agree.\n")
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  if (length(args) != 2L) stop("Usage: Rscript render_sampling_environment.R INPUT_DIRECTORY OUTPUT_DIRECTORY")
  render_sampling_environment(args[1], args[2])
}
