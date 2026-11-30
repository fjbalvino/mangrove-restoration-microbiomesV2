# Five quantification variants; identical 99,999-draw profile bootstrap.
calculate_stage_models <- function(run, workers = 2L) {
  d <- file.path(run, "source_data")
  m <- read_tab(file.path(d, "sample_design.tsv"))
  m <- m[order(m$profile_id, m$depth_cm), ]
  p <- m[seq(1, nrow(m), by = 3), ]
  assert(nrow(p) == 17 && identical(as.integer(m$depth_cm), rep(DEPTHS, 17)))
  x <- cbind(1, one_hot(p$locality, drop = TRUE, levels = SITES), one_hot(p$restoration4, levels = STAGES)[,
    1:4])
  design <- make_design(x)
  set.seed(2026111701L)
  signs <- matrix(sample(c(-1, 1), 99999L * 17L, replace = TRUE), 99999L, 17L)
  # Wald statistics are unchanged when every sign is reversed. Collapse equal sign patterns,
  # keeping their actual multiplicities in this Monte Carlo draw.
  signs <- signs * signs[, 1]
  codes <- drop(((signs[, 2:17] + 1)/2) %*% 2^(0:15))
  counts <- tabulate(as.integer(codes) + 1L, nbins = 65536L)
  keep <- which(counts > 0)
  signs <- cbind(1, sapply(0:15, function(j) ifelse(bitwAnd(keep - 1L, bitwShiftL(1L, j)) > 0, 1, -1)))
  weights <- counts[keep]
  e <- read_tab(file.path(d, "eligibility.tsv"))
  eligible <- e$KO[e$eligible]
  tasks <- list()
  for (variant in c("primary", "fractional", "reference56", "both_mates", "supported_fractional")) {
    a <- read_matrix(file.path(d, paste0(variant, "_normalized.tsv")), m$sample_id)[eligible, , drop = FALSE]
    for (i in seq_along(eligible)) tasks[[length(tasks) + 1]] <- list(variant = variant, ko = eligible[i],
      arr = if (all(a[i, ] > 1e-07)) matrix(log2(a[i, ]), 17, 3, byrow = TRUE) else NULL)
  }
  worker <- function(task) {
    tests <- effects <- list()
    targets <- c("restoration", "depth20_by_stage", "depth40_by_stage")
    for (k in 1:3) {
      if (is.null(task$arr)) {
        tests[[k]] <- data.frame(variant = task$variant, KO = task$ko, target = targets[k], p = 1,
          status = "not_estimable_zero")
        next
      }
      y <- switch(k, rowMeans(task$arr), task$arr[, 2] - task$arr[, 1], task$arr[, 3] - task$arr[,
        1])
      r <- wild_test(design, y, signs, weights = weights)
      tests[[k]] <- data.frame(variant = task$variant, KO = task$ko, target = targets[k], status = "estimated",
        r)
      beta <- design_fit(design, y)$beta[1, 4:7]
      effects[[k]] <- data.frame(variant = task$variant, KO = task$ko, target = targets[k], stage = STAGES[1:4],
        log2_ratio = beta, ratio = 2^beta)
    }
    list(tests = bind_rows(tests), effects = bind_rows(effects))
  }
  results <- vector("list", length(tasks))
  for (start in seq.int(1, length(tasks), by = 50L)) {
    ii <- start:min(length(tasks), start + 49L)
    results[ii] <- if (workers > 1 && .Platform$OS.type != "windows")
      parallel::mclapply(tasks[ii], worker, mc.cores = workers, mc.set.seed = FALSE) else lapply(tasks[ii], worker)
    cat("Stage features", max(ii), "/", length(tasks), "\n")
    flush.console()
  }
  tests <- bind_rows(lapply(results, `[[`, "tests"))
  tests$p_holm <- ave(tests$p, tests$variant, FUN = function(z) p.adjust(z, "holm"))
  write_tab(tests, file.path(d, "stage_tests_5_variants.tsv"))
  write_tab(bind_rows(lapply(results, `[[`, "effects")), file.path(d, "stage_effects_5_variants.tsv"))
  write_json(list(status = "PASS", features = length(eligible), tests = nrow(tests), draws = 99999,
    seed = 2026111701, RNG = RNGkind(), workers = workers), file.path(run, "stage_models_summary.json"))
}
