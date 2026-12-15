#!/usr/bin/env Rscript
# Historical R analyses and unchanged supplementary sections.
# For the integrated article see docs/MANUSCRIPT_WORKFLOW.md and run_integrated.py.
args0 <- commandArgs(FALSE)
entry <- sub("^--file=", "", args0[grepl("^--file=", args0)])
ROOT <- dirname(normalizePath(entry, mustWork = TRUE))
W <- file.path(ROOT, "workflow")
source(file.path(W, "lib/study_io.R"))
source(file.path(W, "lib/stats_cns.R"))
ORDER <- c("00", "01", "02", "03", "05", "06", "09", "10", "08")
NAMES <- c(`00` = "preflight", `01` = "environment_indices", `02` = "metagenomics", `03` = "taxonomic_structure",
  `04` = "taxonomic_change_points", `05` = "functional_reference", `06` = "gene_associations", `08` = "figures_tables",
  `09` = "environment_enrichment", `10` = "functional_cycles")
source_module <- function(p) source(file.path(W, p), local = .GlobalEnv)
rscript <- function(script, args, log) {
  status <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(script), shQuote(as.character(args))),
    stdout = log, stderr = log)
  assert(status == 0, paste("R script failed; inspect", log))
}
copy_tree <- function(from, to) {
  dir.create(to, recursive = TRUE, showWarnings = FALSE)
  files <- list.files(from, all.files = TRUE, no.. = TRUE, full.names = TRUE)
  assert(all(file.copy(files, to, recursive = TRUE, overwrite = TRUE)), paste("Cannot copy", from))
}
section <- function(number, paths, run, workers, field_context = NULL) {
  d <- file.path(run, "source_data")
  if (number == "00") {
    source_module("00_preflight/preflight.R")
    preflight(paths, d)
  }
  if (number == "01") {
    source_module("01_environment_indices/field_salinity.R")
    source_module("01_environment_indices/build_indices.R")
    source_module("01_environment_indices/environment.R")
    mf <- build_indices(paths, d)
    m <- cohort(mf)
    m$plot <- m$profile_id
    write_tab(m, file.path(d, "sample_design.tsv"))
    calculate_environment(paths$field, m, d)
    work <- file.path(run, "environment620")
    copy_tree(file.path(W, "01_environment_indices/field_models"), file.path(work, "scripts_finales"))
    copy_tree(file.path(paths$field, "config"), file.path(work, "config"))
    rscript(file.path(work, "scripts_finales/620_fisicoquimica_jerarquica.R"), c("--input", file.path(paths$field,
      "datos/Bacterias_Fisicos_y_nutrientes.xlsx"), "--out-root", file.path(work, "results")),
      file.path(run, "logs/environment_models.log"))
  }
  if (number == "02") {
    source_module("02_metagenomics/prepare_functional.R")
    source_module("02_metagenomics/prepare_genes.R")
    prepare_functional(paths, cohort(file.path(d, "metadata.csv")), file.path(run, "functional_matrices"))
    prepare_genes(paths$genes, file.path(d, "metadata.csv"), file.path(run, "gene_models/prepared"))
  }
  if (number == "03") {
    source_module("03_taxonomic_structure/community.R")
    calculate_community(paths, cohort(file.path(d, "metadata.csv")), read_tab(file.path(d, "environment_51_plot_depth_means.tsv")),
      d)
    source_module("03_taxonomic_structure/preprocessing_sensitivity.R")
    calculate_preprocessing_sensitivity(paths, cohort(file.path(d, "metadata.csv")), d)
  }
  if (number == "04") {
    rscript(file.path(W, "03_taxonomic_structure/screen_taxa.R"), c("--counts", paths$taxonomy, "--metadata",
      file.path(d, "metadata.csv"), "--out", file.path(run, "taxonomic_screen")), file.path(run,
      "logs/taxonomic_screen.log"))
    rscript(file.path(W, "04_taxonomic_change_points/fit_titan.R"), c("--counts", paths$taxonomy,
      "--metadata", file.path(d, "metadata.csv"), "--candidates", file.path(run, "taxonomic_screen/candidate_taxa.tsv"),
      "--out", file.path(run, "titan")), file.path(run, "logs/titan.log"))
  }
  if (number == "05")
    rscript(file.path(W, "05_functional_reference/05_01_composition_reference.R"), c("--matrix_dir",
      file.path(paths$functional, "matrices"), "--meta", file.path(d, "metadata.csv"), "--out_root",
      file.path(run, "functional_reference")), file.path(run, "logs/composition_models.log"))
  if (number == "06") {
    source_module("06_gene_associations/read_based/fit_random_intercept.R")
    source_module("06_gene_associations/read_based/summarize_models.R")
    fit_gene_models(file.path(run, "gene_models"))
    summarize_gene_models(file.path(run, "gene_models"), d)
  }
  if (number == "09") {
    for (f in c("explore_enrichment.R", "explore_modules.R", "enrichment.R")) source_module(file.path("09_environment_enrichment",
      f))
    calculate_enrichment(paths, run, d)
  }
  if (number == "10") {
    source_module("03_taxonomic_structure/community.R")
    source_module("09_environment_enrichment/rule_logic.R")
    for (f in c("normalize_panel.R", "paired_cycles.R", "stage_models.R")) source_module(file.path("10_functional_cycles",
      f))
    normalize_panel(paths, cohort(file.path(d, "metadata.csv")), d)
    calculate_paired_cycles(paths, run)
    calculate_stage_models(run, workers)
  }
  if (number == "08") {
    source_module("03_taxonomic_structure/community.R")
    source_module("08_figures_tables/render_figures.R")
    source_module("08_figures_tables/build_tables.R")
    render_figures(run)
    build_tables(run, complete = TRUE)
    if (!is.null(field_context)) {
      source_module("08_figures_tables/render_field_context.R")
      render_field_context(field_context, file.path(run, "figures"))
    }
  }
}
main <- function() {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  a <- cli_args()
  if (isTRUE(a$help)) {
    cat("Rscript run_analysis.R --inputs data/inputs.json [--out PATH] [--sections 00,01,... | all] [--workers 2] [--resume] [--field-context PATH]\n")
    return(invisible())
  }
  config <- normalizePath(require_arg(a, "inputs"), mustWork = TRUE)
  paths <- load_inputs(config)
  workers <- as.integer(if (is.null(a$workers)) 2L else a$workers)
  assert(is.finite(workers) && workers >= 1, "workers must be positive")
  selected <- if (is.null(a$sections) || a$sections == "all")
    ORDER else strsplit(a$sections, ",", fixed = TRUE)[[1]]
  assert(all(selected %in% names(NAMES)), "Unknown workflow section")
  run <- if (is.null(a$out))
    file.path(ROOT, "local_runs", paste0("00_manuscript_", format(Sys.time(), "%Y%m%d_%H%M%S"))) else a$out
  assert(!dir.exists(run) || isTRUE(a$resume), "Output exists; use a new directory or --resume")
  dir.create(file.path(run, "source_data"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(run, "logs"), showWarnings = FALSE)
  run <- normalizePath(run)
  state_file <- file.path(run, "run_summary.json")
  hash <- digest::digest(file = config, algo = "sha256")
  state <- if (file.exists(state_file))
    read_json(state_file) else list(input_config_sha256 = hash, completed_sections = character(), section_names = as.list(NAMES))
  assert(identical(hash, state$input_config_sha256), "Input configuration changed; start a new run")
  context <- a$field_context
  if (is.null(context) && "field_context" %in% names(paths))
    context <- paths$field_context
  for (number in selected) {
    if (number %in% state$completed_sections)
      next
    cat(number, NAMES[[number]], "\n")
    flush.console()
    section(number, paths, run, workers, context)
    state$completed_sections <- c(state$completed_sections, number)
    state$software <- list(R = as.character(getRversion()), RNG = RNGkind())
    write_json(state, state_file)
  }
  writeLines(capture.output(sessionInfo()), file.path(run, "sessionInfo.txt"))
  cat("Results:", run, "\n")
}
if (sys.nframe() == 0L) main()
