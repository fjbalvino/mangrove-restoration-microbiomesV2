# Original field photographs and sampling map; rectangular crops only.
render_field_context <- function(input, out) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  read_image <- function(p) if (grepl("\\.png$", p))
    png::readPNG(p) else jpeg::readJPEG(p)
  draw_image <- function(a, label = NULL) {
    grid::grid.newpage()
    grid::pushViewport(grid::viewport())
    grid::grid.raster(a, width = grid::unit(1, "npc"), height = grid::unit(1, "npc"), interpolate = TRUE)
    grid::popViewport()
  }
  save <- function(name, w, h, draw) {
    grDevices::png(file.path(out, paste0(name, ".png")), width = w, height = h, units = "in", res = 600,
      type = "cairo", bg = "white")
    draw()
    grDevices::dev.off()
    grDevices::cairo_pdf(file.path(out, paste0(name, ".pdf")), width = w, height = h)
    draw()
    grDevices::dev.off()
  }
  a <- read_image(file.path(input, "sampling_map.png"))
  save("Figure_S1_sampling_map", 7.1, 7.1 * dim(a)[1]/dim(a)[2], function() {
    draw_image(a)
    # Replace only the clipped inset heading; map features and symbols stay intact.
    grid::grid.rect(x = 0.850, y = 0.966, width = 0.289, height = 0.052,
      gp = grid::gpar(fill = "white", col = NA))
    grid::grid.text("Carmen, Campeche", x = 0.850, y = 0.966,
      gp = grid::gpar(fontsize = 10.5, fontface = "bold"))
  })
  panel <- function(images, labels, nrow, ncol) {
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(nrow, ncol)))
    for (i in seq_along(images)) {
      grid::pushViewport(grid::viewport(layout.pos.row = (i - 1)%/%ncol + 1, layout.pos.col = (i -
        1)%%ncol + 1))
      a <- images[[i]]
      aspect <- dim(a)[2]/dim(a)[1]
      cellw <- grid::convertWidth(grid::unit(1, "npc"), "in", valueOnly = TRUE) * 0.96
      cellh <- grid::convertHeight(grid::unit(1, "npc"), "in", valueOnly = TRUE) * 0.88
      w <- min(cellw, cellh * aspect)
      h <- w/aspect
      # Embed at the 600-dpi publication size instead of full camera resolution.
      nr <- min(dim(a)[1], ceiling(h * 600))
      nc <- min(dim(a)[2], ceiling(w * 600))
      a <- a[round(seq(1, dim(a)[1], length.out = nr)),
        round(seq(1, dim(a)[2], length.out = nc)), , drop = FALSE]
      grid::grid.raster(a, x = 0.5, y = 0.46, width = grid::unit(w, "in"), height = grid::unit(h,
        "in"), interpolate = TRUE)
      grid::grid.text(labels[i], x = 0.02, y = 0.97, just = c("left", "top"), gp = grid::gpar(fontsize = 9,
        fontface = "bold"))
      grid::popViewport()
    }
    grid::popViewport()
  }
  images <- lapply(LETTERS[1:3], function(letter) {
    a <- read_image(file.path(input, paste0("sampling_", letter, ".jpg")))
    a[(round(0.18 * dim(a)[1]) + 1):round(0.91 * dim(a)[1]), , , drop = FALSE]
  })
  save("Figure_S2_field_sampling", 7.1, 4.8, function() panel(images, LETTERS[1:3], 1, 3))
  for (i in 1:3) {
    site <- SITES[i]
    images <- lapply(LETTERS[1:6], function(letter) read_image(file.path(input, paste0(site, "_",
      letter, ".jpg"))))
    labels <- paste(LETTERS[1:6], rep(c("Degraded", "Under restoration", "Conserved"), each = 2))
    save(paste0("Figure_S", i + 2, "_", site, "_field_settings"), 7.1, 8.3, function() panel(images,
      labels, 3, 2))
  }
  invisible(out)
}
if (sys.nframe() == 0L) {
  entry <- sub("^--file=", "", commandArgs(FALSE)[grepl("^--file=", commandArgs(FALSE))])
  root <- normalizePath(file.path(dirname(entry), "../.."))
  source(file.path(root, "workflow/lib/study_io.R"))
  a <- cli_args()
  render_field_context(require_arg(a, "input"), require_arg(a, "out"))
}
