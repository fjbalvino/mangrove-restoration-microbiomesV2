# Publication graphics calculated from the numerical R workflow outputs.
render_figures <- function(run, figures = "all") {
  suppressPackageStartupMessages(library(ggplot2))
  suppressPackageStartupMessages(library(patchwork))
  d <- file.path(run, "source_data")
  out <- file.path(run, "figures")
  dir.create(out, showWarnings = FALSE)
  read <- function(n) read_tab(file.path(d, n))
  m <- read("sample_design.tsv")
  COL <- c(Carmen = "#087f8c", Cozumel = "#d56b29", Tuxpan = "#6b51a3")
  CY <- c("C", "N", "S", "P", "CH4_C1")
  CL <- c("Carbon", "Nitrogen", "Sulfur", "Phosphorus", "Methane / C1")
  lower <- "#007F5F"
  higher <- "#D18122"
  theme_set(theme_classic(base_size = 9, base_family = "sans") + theme(plot.title = element_text(face = "bold",
    size = 10, hjust = 0), axis.title = element_text(size = 9), legend.title = element_blank(), legend.position = "top",
    plot.margin = margin(7, 8, 7, 8), panel.grid.major.y = element_line(colour = "#eeeeee", linewidth = 0.25)))
  valid <- c("Figure_1_environment", "Figure_2_structure_and_core", "Figure_3_environmental_functions",
    "Figure_4_vertical_reorganization", "Figure_5_reference_proximity", "Figure_S6_diversity_and_depth",
    "Figure_S7_quantification_sensitivity", "Figure_S8_process_details")
  if (identical(figures, "all"))
    figures <- valid
  assert(all(figures %in% valid), "Unknown figure name")
  save <- function(p, name, w, h) {
    ggsave(file.path(out, paste0(name, ".png")), p, width = w, height = h, units = "in", dpi = 600,
      bg = "white", type = "cairo")
    ggsave(file.path(out, paste0(name, ".pdf")), p, width = w, height = h, units = "in", device = grDevices::cairo_pdf,
      bg = "white")
    invisible()
  }
  paired_plot <- function(data, var, title, ylab, scaled = FALSE) {
    z <- data
    z$value <- z[[var]]
    if (scaled)
      z$value <- z$value/median(z$value)
    med <- aggregate(value ~ locality + depth_cm, z, median)
    ggplot(z, aes(depth_cm, value, colour = locality)) + geom_line(aes(group = site_id), alpha = 0.25,
      linewidth = 0.25) + geom_line(data = med, aes(group = locality), linewidth = 0.7) + geom_point(data = med,
      size = 1.8) + scale_colour_manual(values = COL) + scale_x_continuous(breaks = DEPTHS) + labs(title = title,
      x = "Nominal depth (cm)", y = ylab)
  }
  if ("Figure_1_environment" %in% figures) {
    sampling <- new.env(parent = environment())
    sys.source(file.path(ROOT, "workflow/08_figures_tables/render_sampling_environment.R"), envir = sampling)
    sampling$render_sampling_environment(d, out, stem = "Figure_1_environment")
  }
  if ("Figure_2_structure_and_core" %in% figures) {
    coords <- merge(read("ordination_coordinates.tsv"), m, by = "sample_id", sort = FALSE)
    co <- lapply(c("Taxonomy", "KO"), function(layer) {
      z <- coords[coords$layer == layer, ]
      z <- z[order(z$profile_id, z$depth_cm), ]
      ggplot(z, aes(PCo1, PCo2, colour = locality)) + geom_hline(yintercept = 0, colour = "#dddddd",
        linewidth = 0.25) + geom_vline(xintercept = 0, colour = "#dddddd", linewidth = 0.25) +
        geom_path(aes(group = profile_id), alpha = 0.3, linewidth = 0.25) + geom_point(aes(shape = factor(depth_cm)),
        size = 2) + scale_shape_manual(values = c(16, 15, 17), labels = paste(DEPTHS, "cm")) +
        scale_colour_manual(values = COL) + labs(title = if (layer == "Taxonomy")
        "A  Taxonomic composition" else "B  Functional composition (KO)", x = sprintf("PCo1 (%.1f%%)", 100 * z$fraction_PCo1[1]),
        y = sprintf("PCo2 (%.1f%%)", 100 * z$fraction_PCo2[1]))
    })
    b <- read("beta_panorama.tsv")
    b$x <- factor(b$factor, levels = c("Sitio", "Condición", "Profundidad"), labels = c("Locality",
      "Stage", "Depth"))
    b$y <- factor(b$matriz, levels = c("PFAM", "KO", "Taxonomía"), labels = c("PFAM", "KO", "Taxonomy"))
    b$label <- sprintf("%.3f\nP=%s", b$R2_parcial, ifelse(b$p_Holm < 0.01, sprintf("%.4f", b$p_Holm),
      sprintf("%.3f", b$p_Holm)))
    b$text <- ifelse(b$R2_parcial > 0.22, "white", "#222222")
    heat <- ggplot(b, aes(x, y, fill = R2_parcial)) + geom_tile() + geom_text(aes(label = label,
      colour = I(text)), size = 2.6) + scale_fill_gradient(low = "#f0f7fc", high = "#0b457d", limits = c(0,
      0.32), guide = "none") + labs(title = "C  Conditional variation and adjusted tests", x = NULL,
      y = NULL) + theme(axis.line = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank())
    core <- read("functional_core_plot_mean_summary.tsv")
    core$x <- factor(core$restoration4, levels = STAGES, labels = c("D", "E", "I", "A", "C"))
    core$y <- factor(core$locality, levels = rev(SITES))
    core$text <- ifelse(core$KO > 98.8, "white", "#222222")
    hh <- ggplot(core, aes(x, y, fill = KO)) + geom_tile() + geom_text(aes(label = sprintf("%.1f",
      KO), colour = I(text)), size = 2.6) + scale_fill_gradient(low = "#eff5ca", high = "#104e8b",
      limits = c(95, 100), guide = "none") + labs(title = "D  Reference KO repertoire retained (%)",
      x = "Stage; conserved = 100% by definition", y = NULL) + theme(axis.line = element_blank(),
      axis.ticks = element_blank(), panel.grid = element_blank(), axis.title.x = element_text(margin = margin(t = 7)))
    save(wrap_plots(c(co, list(heat, hh)), ncol = 2, guides = "collect") & theme(legend.position = "top"),
      "Figure_2_structure_and_core", 7.5, 6.4)
  }
  if ("Figure_3_environmental_functions" %in% figures) {
    z <- read("environment_gene_discoveries.tsv")
    z <- z[z$predictor != "MHI", ]
    z$lab <- factor(seq_len(nrow(z)), levels = 5:1, labels = rev(c("Vegetation\nlandscape", "Surface-water\nsignal",
      "Vegetation\nmoisture (NDMI)", "Physicochemistry", "Nutrients\nand sulfide")))
    f <- read("environment_gene_test_families.tsv")
    n <- f$tests[f$group == "environment" & f$family == "common"]
    a <- ggplot(z, aes(common_q10, lab)) + geom_col(fill = "#0072b2", width = 0.65) + geom_text(aes(label = format(common_q10,
      big.mark = ",", trim = TRUE)), hjust = -0.12, size = 2.8) + scale_x_continuous(limits = c(0,
      25100), breaks = c(0, 10000, 20000), labels = c("0", "10,000", "20,000")) + labs(title = "A  Habitat gradients",
      x = "Common-slope associations", y = NULL, caption = sprintf("Five axes: one %s-test BH family\nCandidate threshold q ≤ 0.10",
        format(n, big.mark = ",", trim = TRUE))) + theme(plot.caption = element_text(hjust = 0,
      size = 8), panel.grid = element_blank())
    z <- read("environment_selected_function_enrichment.tsv")
    display_names <- c(GerE = "LuxR-type DNA-binding\ndomain",
      HATPase_c = "ATPase domain\n(HATPase_c)",
      Response_reg = "Response-regulator\nreceiver domain",
      HisKA_3 = "Histidine-kinase\nsignalling domain")
    labels <- vapply(seq_len(nrow(z)), function(i) {
      if (z$term[i] %in% names(display_names)) display_names[[z$term[i]]]
      else paste(strwrap(z$name[i], width = 24), collapse = "\n")
    }, "")
    z$lab <- factor(seq_len(nrow(z)), levels = rev(seq_len(nrow(z))), labels = rev(labels))
    xmax <- max(z$fold_enrichment) * 1.25
    b <- ggplot(z, aes(fold_enrichment, lab)) + geom_vline(xintercept = 1, linetype = 2, colour = "#777777",
      linewidth = 0.35) + geom_segment(aes(x = 1, xend = fold_enrichment, yend = lab), colour = "#0072b2",
      linewidth = 0.8) + geom_point(colour = "#0072b2", size = 2.8) + geom_text(aes(label = sprintf("%.2f",
      fold_enrichment)), hjust = -0.6, size = 2.9) + scale_x_continuous(limits = c(0.75, xmax)) +
      labs(title = "B  Regulation-related domains", x = "Fold enrichment", y = NULL,
      caption = "Negative nutrient–sulfide associations\nRetained with gene q ≤ 0.05") +
      theme(plot.caption = element_text(hjust = 0, size = 8), panel.grid = element_blank())
    save(a + b + plot_layout(widths = c(1.3, 1)), "Figure_3_environmental_functions", 7.5, 3.8)
  }
  if ("Figure_4_vertical_reorganization" %in% figures) {
    env <- read("environment_51_plot_depth_means.tsv")
    dep <- read("depth_by_cycle.tsv")
    dep <- dep[dep$variant == "primary", ]
    set.seed(28)
    dep$yy <- match(dep$cycle, CY) + runif(nrow(dep), -0.23, 0.23)
    dep$supported <- dep$p_Holm_437 < 0.05
    dep$direction <- ifelse(dep$mediana_log2 < 0, "Lower at 40 cm", "Higher at 40 cm")
    med <- aggregate(mediana_log2 ~ cycle, dep, median)
    med$yy <- match(med$cycle, CY)
    labs <- paste0(CL, " (", as.integer(table(factor(dep$cycle, levels = CY))), " KOs)")
    a <- ggplot(dep, aes(mediana_log2, yy, colour = direction)) + geom_vline(xintercept = 0, linetype = 2,
      colour = "#666666", linewidth = 0.3) + geom_point(data = dep[!dep$supported, ], shape = 1,
      alpha = 0.38, size = 1.6, stroke = 0.3) + geom_point(data = dep[dep$supported, ], size = 1.9) +
      geom_segment(data = med, aes(x = mediana_log2, xend = mediana_log2, y = yy - 0.3, yend = yy +
        0.3), inherit.aes = FALSE, colour = "#222222", linewidth = 0.7) + scale_colour_manual(values = c(`Lower at 40 cm` = lower,
      `Higher at 40 cm` = higher), breaks = c("Lower at 40 cm", "Higher at 40 cm")) + scale_y_reverse(breaks = 1:5,
      labels = labs, limits = c(5.55, 0.45)) + scale_x_continuous(limits = c(-3.3, 2.15), breaks = -3:2,
      labels = c("0.125", "0.25", "0.5", "1", "2", "4")) + labs(title = "A  Depth contrasts in gene representation",
      subtitle = "Each point = one KO; median across 17 paired plots", x = "Median 40 / 5 cm ratio (logarithmic scale)\n0.5 = half as much; 1 = equal; 2 = twice as much",
      y = NULL, caption = "Filled: Holm P < 0.05; open: Holm P ≥ 0.05; black ticks: cycle medians") +
      theme(plot.caption = element_text(hjust = 0, size = 8), panel.grid = element_blank())
    raw <- read_matrix(file.path(d, "primary_normalized.tsv"), m$sample_id)
    pairs <- list(c("K00284", "N assimilation marker", "ammoniacal_N", "Ammoniacal N concentration"),
      c("K11180", "S transformation marker", "sulfide", "Sulfide concentration"), c("K00937", "P storage marker",
        "phosphate", "Phosphate concentration"))
    rows <- records <- list()
    ix5 <- which(m$depth_cm == 5)
    ix40 <- match(m$profile_id[ix5], m$profile_id[m$depth_cm == 40])
    ix40 <- which(m$depth_cm == 40)[ix40]
    for (item in pairs) for (kind in 1:2) {
      source <- item[if (kind == 1)
        1 else 3]
      value <- if (kind == 1)
        raw[source, m$sample_id] else env[[source]][match(m$sample_id, env$sample_id)]
      delta <- if (kind == 1)
        log2(value[ix40]/value[ix5]) else value[ix40] - value[ix5]
      tol <- if (kind == 1)
        1e-12 else 0
      label <- item[if (kind == 1)
        2 else 4]
      rows[[length(rows) + 1]] <- data.frame(label = label, kind = if (kind == 1)
        "Genetic marker" else "Measured concentration", lower = sum(delta < -tol), higher = sum(delta > tol), ties = sum(abs(delta) <=
        tol), n_plots = length(ix5), source = source)
      records[[length(records) + 1]] <- data.frame(source = source, kind = rows[[length(rows)]]$kind,
        plot = m$profile_id[ix5], value_5 = value[ix5], value_40 = value[ix40], direction = ifelse(delta <
          -tol, "lower", ifelse(delta > tol, "higher", "equal")))
    }
    rr <- bind_rows(rows)
    rr$y <- c(0, 1, 2.45, 3.45, 4.9, 5.9)
    long <- rbind(data.frame(rr, x = -rr$lower, direction = "Lower at 40 cm"), data.frame(rr, x = rr$higher,
      direction = "Higher at 40 cm"))
    long$label_x <- long$x + ifelse(long$direction == "Lower at 40 cm", -0.65, 0.65)
    long$align <- ifelse(long$direction == "Lower at 40 cm", 1, 0)
    b <- ggplot(long, aes(x, y, fill = direction)) + geom_col(orientation = "y", width = 0.64) +
      geom_text(aes(x = label_x, label = abs(x), hjust = align), size = 2.9) + geom_vline(xintercept = 0,
      colour = "#666666", linewidth = 0.3) + scale_fill_manual(values = c(`Lower at 40 cm` = lower,
      `Higher at 40 cm` = higher), breaks = c("Lower at 40 cm", "Higher at 40 cm")) + scale_y_reverse(breaks = rr$y,
      labels = rr$label, limits = c(6.55, -0.65)) + scale_x_continuous(limits = c(-20, 20), breaks = c(-17,
      -10, 0, 10, 17), labels = c("17", "10", "0", "10", "17")) + labs(title = "B  Plots with lower or higher values at 40 cm",
      subtitle = "Each row compares the same 17 plots at 40 and 5 cm", x = "Number of plots (out of 17)",
      y = NULL) + theme(panel.grid = element_blank(), legend.position = "none")
    save(a/b + plot_layout(heights = c(1.2, 1)), "Figure_4_vertical_reorganization", 7.7, 7.1)
    write_tab(rr[, setdiff(names(rr), "y")], file.path(out, "vertical_direction_examples.tsv"))
    write_tab(bind_rows(records), file.path(out, "Figure_4_plot_directions.tsv"))
    writeLines("Figure 4. Vertical gene representation and dissolved nutrient pools. A, each point is a KO median 40/5 cm ratio across 17 paired plots. Filled points have Holm P < 0.05 across 437 unique KOs; open points have Holm P ≥ 0.05. Black ticks show cycle medians. B, bars count plots with lower (left, green) or higher (right, orange) values at 40 cm. Row labels distinguish genetic markers from measured concentrations. Marker definitions and sensitivities are in Supplementary Table S5 and Figure S7; cycle coverage is in Figure S8. These are paired depth contrasts, not temporal changes, fluxes or evidence of causal gene–solute relationships.",
      file.path(out, "Figure_4_caption.txt"))
  }
  if ("Figure_5_reference_proximity" %in% figures) {
    z <- read("beta_distancias.tsv")
    z <- z[z$matriz == "KO" & z$estadio != "Conserved", ]
    base <- z[z$estadio == "Degraded", c("sitio", "cm", "distancia")]
    names(base)[3] <- "degraded_to_conserved_distance"
    z <- merge(z, base, by = c("sitio", "cm"), sort = FALSE)
    z$delta <- z$distancia - z$degraded_to_conserved_distance
    write_tab(z, file.path(out, "Figure_5_plot_contrasts.tsv"))
    ps <- list()
    for (i in 1:3) for (j in 1:3) {
      g <- z[z$cm == DEPTHS[i] & z$sitio == SITES[j], ]
      g$x <- match(g$estadio, STAGES)
      g$xx <- g$x
      for (k in unique(g$x)) {
        ii <- which(g$x == k)
        if (length(ii) > 1)
          g$xx[ii] <- k + seq(-0.07, 0.07, length.out = length(ii))
      }
      sm <- aggregate(delta ~ x, g, mean)
      p1 <- ggplot(g, aes(xx, delta)) + annotate("rect", xmin = -Inf, xmax = Inf, ymin = -48, ymax = 0,
        fill = "#eaf2f1") + geom_hline(yintercept = 0, linetype = 2, colour = "#666666", linewidth = 0.3) +
        geom_point(colour = COL[[SITES[j]]], size = 2) + geom_segment(data = sm, aes(x = x -
        0.14, xend = x + 0.14, y = delta, yend = delta), inherit.aes = FALSE, linewidth = 0.5) +
        scale_x_continuous(breaks = 1:4, labels = c("D", "E", "I", "A")) + scale_y_continuous(limits = c(-48,
        38), breaks = c(-40, -20, 0, 20)) + labs(title = sprintf("%s  %s · %s cm", LETTERS[(i -
        1) * 3 + j], SITES[j], DEPTHS[i]), x = NULL, y = if (j == 1)
        "Difference from\ndegraded baseline" else NULL) + theme(panel.grid = element_blank(), plot.title = element_text(size = 9), axis.title.y = element_text(size = 8))
      if (j > 1)
        p1 <- p1 + theme(axis.text.y = element_blank())
      ps[[length(ps) + 1]] <- p1
    }
    guide <- ggplot() + annotate("segment", x = 0.1, xend = 0.9, y = 0.8, yend = 0.8, linetype = 2,
      colour = "#777777") + annotate("path", x = c(0.12, 0.37, 0.62, 0.87), y = c(0.8, 0.6, 0.37,
      0.16), linetype = 2, colour = "#244b70", linewidth = 0.7) + annotate("text", x = c(0.12,
      0.37, 0.62, 0.87), y = 0.02, label = c("D", "E", "I", "A"), size = 3) + annotate("text",
      x = 0.04, y = 0.8, label = "0", size = 3) + coord_cartesian(xlim = c(0, 1), ylim = c(0, 1),
      clip = "off") + labs(title = "Expected profile", subtitle = "Progressive convergence (conceptual)",
      caption = "Direction only; no predicted magnitudes") + theme_void(base_size = 9) + theme(plot.title = element_text(face = "bold",
      size = 10), plot.caption = element_text(hjust = 0, size = 8), plot.margin = margin(5, 8,
      5, 8))
    key <- ggplot() + annotate("text", x = 0, y = c(0.9, 0.65, 0.4, 0.1), label = c("Above 0: farther from conserved",
      "0: same distance as degraded", "Below 0: closer to conserved", "Below 0 does not mean full recovery."),
      hjust = 0, size = c(3, 3, 3, 2.7)) + xlim(0, 1) + ylim(0, 1) + labs(title = "Meaning of the observed contrasts") +
      theme_void() + theme(plot.title = element_text(face = "bold", size = 10), plot.margin = margin(5,
      8, 5, 8))
    p1 <- ((guide | key)/wrap_plots(ps, ncol = 3)) + plot_layout(heights = c(1, 3.3)) + plot_annotation(caption = "Y axis: Aitchison distance units. Points: individual plots; black ticks: stage means.\nDashed line: degraded baseline. D = Degraded; E = Early; I = Intermediate; A = Advanced.")
    save(p1, "Figure_5_reference_proximity", 7.7, 8)
  }
  if ("Figure_S6_diversity_and_depth" %in% figures) {
    h <- read("hill_sample_values.tsv")
    h$site_id <- h$lat_block
    b <- read("beta_profundidad.tsv")
    ps <- lapply(1:3, function(j) paired_plot(h, c("Taxonomía", "KO", "PFAM")[j], paste(LETTERS[j],
      c("Taxonomy", "KO", "PFAM")[j]), "Hill diversity (q = 1)"))
    for (j in 1:3) {
      z <- b[b$matriz == c("Taxonomía", "KO", "PFAM")[j], ]
      z$site <- factor(z$sitio, levels = rev(SITES))
      ps[[3 + j]] <- ggplot(z, aes(R2_parcial, site, fill = sitio)) + geom_col(width = 0.55) +
        geom_text(aes(x = 0.01, label = sprintf("P = %.4f", p_Holm)), hjust = 0, colour = "white",
          size = 2.5) + scale_fill_manual(values = COL, guide = "none") + xlim(0, 0.55) + labs(title = paste(LETTERS[3 +
        j], "Composition by depth"), x = "Within-plot depth R²", y = NULL)
    }
    save(wrap_plots(ps, ncol = 3, guides = "collect") & theme(legend.position = "top"), "Figure_S6_diversity_and_depth",
      7.5, 5.6)
  }
  if ("Figure_S7_quantification_sensitivity" %in% figures) {
    z <- read("profundidad_437_sensibilidades.tsv")
    selected <- c("K01601", "K00284", "K15864", "K11180", "K00937", "K08093", "K08094")
    z <- z[z$KO %in% selected, ]
    z$gene <- factor(z$KO, levels = rev(selected), labels = rev(paste0(c("rbcL", "gltS", "nirS-like",
      "dsrA", "ppk1", "hps", "phi"), " (", selected, ")")))
    z$variant <- factor(z$variant, levels = c("primary", "fractional", "reference56", "both_mates",
      "supported_fractional"), labels = c("Primary", "Fractional", "56 references", "Both mates",
      "Broader consensus"))
    z$label <- paste0(sprintf("%.2f", z$razon_mediana), ifelse(z$p_Holm_437 < 0.05, "*", ""))
    z$text <- ifelse(abs(log2(z$razon_mediana)) > 1.3, "white", "#222222")
    p1 <- ggplot(z, aes(variant, gene, fill = log2(razon_mediana))) + geom_tile() + geom_text(aes(label = label,
      colour = I(text)), size = 3) + scale_fill_gradient2(low = "#8c510a", mid = "#f5f5f5", high = "#01665e",
      limits = c(-2, 2), guide = "none") + labs(title = "Paired 40/5 cm ratios across quantification alternatives",
      x = NULL, y = NULL) + theme(axis.text.x = element_text(angle = 15, hjust = 1), axis.line = element_blank(),
      axis.ticks = element_blank(), panel.grid = element_blank())
    save(p1, "Figure_S7_quantification_sensitivity", 7.5, 3.8)
  }
  if ("Figure_S8_process_details" %in% figures) {
    cov <- read("cobertura_ciclos.tsv")
    cov$ciclo <- factor(cov$ciclo, levels = rev(CY), labels = rev(CL))
    fields <- c("evaluados", "no_elegibles_con_fila", "sin_fila")
    long <- bind_rows(lapply(fields, function(f) data.frame(cycle = cov$ciclo, n = cov[[f]], kind = f)))
    long$kind <- factor(long$kind, levels = fields, labels = c("Positive in all 51", "Available; not eligible",
      "No matrix row"))
    a <- ggplot(long, aes(n, cycle, fill = kind)) + geom_col(width = 0.65) + geom_text(aes(label = ifelse(n >=
      26, n, "")), position = position_stack(vjust = 0.5), size = 2.5) + scale_fill_manual(values = c("#087f8c",
      "#d6a74a", "#dadada")) + labs(title = "A  Panel coverage", x = "Catalogued orthologues",
      y = NULL) + theme(legend.position = "bottom", legend.text = element_text(size = 7)) + guides(fill = guide_legend(ncol = 1))
    z <- read("depth_by_cycle.tsv")
    z <- z[z$variant == "primary", ]
    set.seed(28)
    z$y <- match(z$cycle, CY) + runif(nrow(z), -0.24, 0.24)
    z$sig <- z$p_Holm_437 < 0.05
    med <- aggregate(mediana_log2 ~ cycle, z, median)
    med$y <- match(med$cycle, CY)
    b <- ggplot(z, aes(mediana_log2, y)) + geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3) +
      geom_point(aes(colour = sig), size = 1.2, alpha = 0.8) + geom_segment(data = med, aes(x = mediana_log2,
      xend = mediana_log2, y = y - 0.29, yend = y + 0.29), inherit.aes = FALSE, linewidth = 0.6) +
      scale_colour_manual(values = c(`FALSE` = "#c6c6c6", `TRUE` = "#166e72"), guide = "none") +
      scale_y_reverse(breaks = 1:5, labels = CL) + labs(title = "B  All eligible markers", x = "Median log₂(40 / 5 cm)",
      y = NULL, caption = "Teal: Holm P < 0.05 across 437 KOs\nGrey: other estimates; black: cycle median") +
      theme(plot.caption = element_text(hjust = 0, size = 7))
    pr <- read("procesos_y_quimica_pruebas.tsv")
    pr <- pr[pr$unidad == "log2_genetico", ]
    labels <- c(rbcL = "rbcL · carbon fixation", aclAB = "AclAB · citrate cleavage", Pta_AckA = "Pta–AckA · acetyl-CoA / acetate",
      CoxLMS = "CoxLMS · carbon monoxide oxidation", nrfA = "nrfA · nitrite reduction to ammonium",
      nirBD = "NirBD · nitrite reduction", ureABC = "UreABC · urea hydrolysis", cynS = "cynS · cyanate conversion",
      AprAB = "AprAB · APS transformations", DsrAB = "DsrAB · sulfite transformations", Sqr = "Sqr · sulfide oxidation",
      SoxAXBYZ = "SoxAXBYZ · sulfur oxidation", PstSCAB = "PstSCAB · phosphate uptake", PhoA = "PhoA · phosphomonoester hydrolysis",
      PhoD = "PhoD · organic phosphorus hydrolysis", PPX = "PPX · polyphosphate hydrolysis",
      Hps_Phi = "Hps–Phi · formaldehyde assimilation")
    pr <- pr[order(match(pr$cycle, CY)), ]
    assert(nrow(pr) == 17 && all(pr$proceso %in% names(labels)))
    pr$label <- factor(pr$proceso, levels = rev(pr$proceso), labels = unname(labels[rev(pr$proceso)]))
    cc <- ggplot(pr, aes(mediana_log2, label)) + geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3) +
      geom_segment(aes(x = IC_mediana_log2_inferior, xend = IC_mediana_log2_superior, yend = label),
        colour = COL[[1]], linewidth = 0.45) + geom_point(colour = COL[[1]], size = 2) + geom_text(aes(x = 1.2,
      label = sprintf("%.2f    %s/17", razon_mediana, disminuyen)), hjust = 0, size = 2.6) + scale_x_continuous(limits = c(-4.4,
      2.4), breaks = -4:1) + labs(title = "C  Process summaries across all five panels", subtitle = "Right columns: median ratio and plots lower at 40 cm",
      x = "Median log₂(40 / 5 cm), with pointwise 95.1% interval", y = NULL) + theme(panel.grid = element_blank())
    save((a | b)/cc + plot_layout(heights = c(1, 1.8)), "Figure_S8_process_details", 7.8, 8.5)
  }
  cat("Figures written:", paste(figures, collapse = ", "), "\n")
  invisible(out)
}
if (sys.nframe() == 0L) {
  entry <- sub("^--file=", "", commandArgs(FALSE)[grepl("^--file=", commandArgs(FALSE))])
  ROOT <- normalizePath(file.path(dirname(entry), "../.."))
  source(file.path(ROOT, "workflow/lib/study_io.R"))
  a <- cli_args()
  render_figures(require_arg(a, "run"), if (is.null(a$figures))
    "all" else strsplit(a$figures, ",", fixed = TRUE)[[1]])
}

