#!/usr/bin/env Rscript
# Numerical checks use independent estimators or explicitly known small data.
entry <- sub("^--file=", "", commandArgs(FALSE)[grepl("^--file=", commandArgs(FALSE))])
ROOT <- normalizePath(file.path(dirname(entry), ".."))
source(file.path(ROOT, "workflow/lib/study_io.R"))
source(file.path(ROOT, "workflow/lib/stats_cns.R"))
for (f in c("01_environment_indices/build_indices.R", "01_environment_indices/field_salinity.R", "02_metagenomics/prepare_genes.R", "03_taxonomic_structure/community.R",
  "06_gene_associations/read_based/fit_random_intercept.R", "09_environment_enrichment/rule_logic.R")) source(file.path(ROOT,
  "workflow", f))
check <- function(name, expr) {
  force(expr)
  cat("PASS:", name, "\n")
}
near <- function(a, b, tol = 1e-08) stopifnot(isTRUE(all.equal(unname(a), unname(b), tolerance = tol,
  check.attributes = FALSE)))
check("Ordination preserves CLR distances", {
  a <- rbind(c(0, 3, 5, 7), c(2, 9, 1, 4), c(11, 0, 2, 1))
  r <- composition_coordinates(a)
  z <- t(log1p(a))
  z <- z - rowMeans(z)
  near(as.numeric(dist(r$scores)), as.numeric(dist(z)), 1e-12)
  near(sum(r$fractions), 1)
})
check("Holm correction and binomial sign test", {
  near(adjust_p(c(0.001, 0.01, 0.03, 0.9)), c(0.004, 0.03, 0.06, 0.9))
  near(sign_stats(matrix(c(rep(-1, 15), 1, 1), ncol = 1))$p, binom.test(2, 17)$p.value)
})
check("The 26-sample composition filter is distinct from the reference core", {
  a <- matrix(0, 4, 51)
  a[1, 1:25] <- 1
  a[2, 1:26] <- 1
  a[3, 1:26] <- 2
  a[4, ] <- 3
  b <- a
  b[2, 1:26] <- 9/26
  stopifnot(identical(composition_mask(a, b), c(FALSE, FALSE, TRUE, FALSE)))
})
check("Salinity is matched by plot-depth and transcription errors fail", {
  m <- data.frame(sample_id = c("TX4_3", "TX4_1"), depth_cm = c(5, 40),
    salinity_ups = c(43.27, 48.5))
  field <- data.frame(site_id = c("TX4", "TX4"), depth_cm = c(40, 5),
    salinity_ups = c(48.5, 43.27))
  near(match_field_salinity(m, field)$salinity_ups, c(43.27, 48.5))
  m$salinity_ups[1] <- 0.7755744793
  stopifnot(inherits(try(match_field_salinity(m, field), silent = TRUE), "try-error"))
  stopifnot(inherits(try(match_field_salinity(m, field[1, ]), silent = TRUE), "try-error"))
})
check("The raw and volume-corrected nitrogen assay are not double-counted", {
  stopifnot(length(VARIABLES) == 19L,
    "n_nh4plus_umol_l" %in% VARIABLES,
    !"n_nh3_mg_l_campo" %in% VARIABLES)
})
check("Median/MAD MHI is invariant to positive changes of units", {
  a <- as.data.frame(setNames(lapply(seq_along(VARIABLES), function(j) (1:4) * j), VARIABLES))
  a$locality <- "Carmen"
  a$restoration4 <- STAGES[c(1, 2, 4, 5)]
  a$sample_id <- letters[1:4]
  v <- environmental_mhi(a)
  b <- a
  b[, VARIABLES] <- b[, VARIABLES] * 1000 + 7
  w <- environmental_mhi(b)
  near(v$scores$MHI_local, c(-1, -1/3, 1/3, 1))
  near(v$scores$MHI_local, w$scores$MHI_local)
})
check("Three-state component rules retain missing-data uncertainty", {
  v <- list(K00001 = c(1L, 0L, 2L), K00002 = c(0L, 1L, 1L))
  near(evaluate_rule(parse_rule("K00001,K00002"), v, 3), c(1, 1, 1))
  near(evaluate_rule(parse_rule("K00001+K00002"), v, 3), c(0, 0, 2))
  near(evaluate_rule(parse_rule("K00001-K00002"), v, 3), c(1, 0, 2))
  stopifnot(inherits(try(parse_rule("(K00001"), silent = TRUE), "try-error"))
})
check("HC3 Wald statistic agrees with direct matrix algebra", {
  set.seed(7001)
  x <- cbind(1, matrix(rnorm(17 * 6), 17, 6))
  y <- rnorm(17)
  d <- make_design(x)
  f <- lm.fit(x, y)
  A <- solve(crossprod(x), t(x))
  H <- x %*% A
  V <- A %*% diag((f$residuals/(1 - diag(H)))^2) %*% t(A)
  b <- f$coefficients[4:7]
  stat <- drop(t(b) %*% solve(V[4:7, 4:7], b))/4
  near(design_fit(d, y)$stat, stat, 1e-10)
  signs <- rbind(rep(1, 17), rep(-1, 17), c(1, rep(-1, 16)))
  a <- wild_test(d, y, signs)
  b <- wild_test(d, y, signs[c(1, 3), , drop = FALSE], weights = c(2, 1))
  near(a$p, b$p)
})
check("Batched REML and Satterthwaite tests agree with lmerTest", {
  set.seed(712)
  m <- data.frame(profile_id = rep(sprintf("P%02d", 1:17), each = 3), depth_cm = rep(DEPTHS, 17), locality = rep(c(rep("Carmen",
    6), rep("Cozumel", 6), rep("Tuxpan", 5)), each = 3), axis = rnorm(51))
  z <- one_hot(m$profile_id)
  responses <- sapply(1:4, function(i) drop(z %*% rnorm(17, sd = c(0.3, 0.7, 1, 2)[i])) + 0.4 * m$axis +
    rnorm(51))
  Y <- t(scale(responses))
  for (inter in c(FALSE, TRUE)) {
    d <- gene_design(m, "axis", inter)
    X <- d$X
    L <- matrix(0, if (inter)
      3 else 1, ncol(X))
    L[, 2] <- 1
    if (inter) {
      L[2, 7] <- 1
      L[3, 8] <- 1
    }
    r <- fit_random_intercept(Y, X, d$B, L)
    for (i in 1:4) {
      dat <- data.frame(y = Y[i, ], X, profile = factor(m$profile_id))
      names(dat)[2:(ncol(X) + 1)] <- paste0("x", seq_len(ncol(X)))
      form <- as.formula(paste("y ~ 0 +", paste(paste0("x", seq_len(ncol(X))), collapse = " + "),
        "+ (1 | profile)"))
      fit <- suppressWarnings(lmerTest::lmer(form, dat, REML = TRUE, control = lme4::lmerControl(optimizer = "bobyqa",
        optCtrl = list(maxfun = 1e+05))))
      near(r$beta[i, ], lme4::fixef(fit), 1e-05)
      for (j in seq_len(nrow(L))) {
        ref <- lmerTest::contest1D(fit, L[j, ], confint = TRUE)
        near(r$estimate[i, j], ref$Estimate, 1e-05)
        near(r$se[i, j], ref[["Std. Error"]], 1e-05)
        near(r$df[i, j], ref$df, 2e-04)
        near(r$p[i, j], ref[["Pr(>|t|)"]], 2e-04)
      }
      if (inter) {
        D <- rbind(L[2, ] - L[1, ], L[3, ] - L[1, ])
        ref <- lmerTest::contestMD(fit, D)
        near(r$interaction_F[i], ref[["F value"]], 1e-05)
        near(r$interaction_df[i], ref$DenDF, 2e-04)
        near(r$interaction_p[i], ref[["Pr(>F)"]], 2e-04)
      }
    }
  }
})
check("Gene CLR centres the full eligible catalogue, including zero entries", {
  td <- tempfile()
  dir.create(td)
  inp <- file.path(td, "genes")
  dir.create(inp)
  samples <- sprintf("P%02d_%s", rep(0:16, each = 3), rep(1:3, 17))
  data.table::fwrite(data.frame(sample_id = samples), file.path(td, "meta.csv"))
  dense <- counts <- matrix(0, 4, 51)
  for (j in 1:51) {
    k <- j - 1
    counts[, j] <- c(10 + k%%5, 1 + k, if (k%%3 == 0) 0 else 3, if (k < 2) 2 else 0)
    dense[, j] <- counts[, j]/c(2, 3, 4, 5)
    folder <- file.path(inp, "samples", samples[j])
    dir.create(folder, recursive = TRUE)
    take <- counts[, j] > 0
    write_tab(data.frame(gene_numeric_id = (1:4)[take], unique_total = counts[take, j], RPK = dense[take,
      j], both_RPK = dense[take, j]/2), file.path(folder, "counts.tsv.gz"))
  }
  write_tab(data.frame(gene_numeric_id = 1:4, historical_cluster_id = paste0("gene", 1:4)), file.path(inp,
    "annotations.tsv.gz"))
  invisible(capture.output(prepare_genes(inp, file.path(td, "meta.csv"), file.path(td, "out"), top = 2)))
  full <- log1p(dense[1:3, ])
  full <- sweep(full, 2, colMeans(full), "-")
  ord <- order(-apply(full, 1, var), 1:3)[1:2]
  near(readRDS(file.path(td, "out/selected_gene_numeric_ids.rds")), ord)
  near(readRDS(file.path(td, "out/selected_CLR.rds")), full[ord, ], 1e-13)
  stopifnot(read_json(file.path(td, "out/preparation.json"))$filtered_genes == 3)
  unlink(td, recursive = TRUE)
})
cat("All numerical workflow tests passed.\n")
