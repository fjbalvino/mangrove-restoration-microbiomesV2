# Fixed multiplicity families include unusable fits as p=1 before BH.
summarize_gene_models <- function(root, out) {
  O <- file.path(root, "models")
  sel <- read_tab(file.path(root, "prepared/selected_genes.tsv"), na.strings = NULL)
  n <- nrow(sel)
  res <- list()
  getkey <- function(a, m) paste(a, m, sep = ":")
  for (axis in AXES) for (model in c("common", "interaction")) res[[getkey(axis, model)]] <- readRDS(file.path(O,
    paste0(axis, "_", model, ".rds")))
  fams <- list(common = c("p", "common"), interaction = c("interaction_p", "interaction"), slopes = c("p",
    "interaction"))
  families <- list()
  for (group in list(AXES[1], AXES[-1])) for (family in names(fams)) {
    key <- fams[[family]][1]
    model <- fams[[family]][2]
    pp <- ppd <- list()
    sizes <- integer()
    for (axis in group) {
      a <- res[[getkey(axis, model)]]
      p <- a[[key]]
      if (is.null(dim(p))) {
        pp[[axis]] <- ifelse(a$usable, p, 1)
        ppd[[axis]] <- ifelse(a$hessian_ok, p, 1)
      } else {
        p0 <- p
        p0[!a$usable, ] <- 1
        pp[[axis]] <- as.vector(t(p0))
        p0 <- p
        p0[!a$hessian_ok, ] <- 1
        ppd[[axis]] <- as.vector(t(p0))
      }
      sizes <- c(sizes, length(p))
    }
    q <- p.adjust(unlist(pp, use.names = FALSE), "BH")
    qd <- p.adjust(unlist(ppd, use.names = FALSE), "BH")
    off <- 0L
    us <- logical()
    for (i in seq_along(group)) {
      axis <- group[i]
      k <- getkey(axis, model)
      a <- res[[k]]
      p <- a[[key]]
      ii <- off + seq_len(sizes[i])
      off <- off + sizes[i]
      qq <- q[ii]
      qqd <- qd[ii]
      u <- if (is.null(dim(p)))
        a$usable else rep(a$usable, each = ncol(p))
      us <- c(us, u)
      qq[!u] <- NA_real_
      if (!is.null(dim(p))) {
        qq <- matrix(qq, nrow = nrow(p), byrow = TRUE)
        qqd <- matrix(qqd, nrow = nrow(p), byrow = TRUE)
      }
      a[[paste0(family, "_q")]] <- qq
      a[[paste0(family, "_diagnostic_q")]] <- qqd
      res[[k]] <- a
    }
    families[[length(families) + 1]] <- data.frame(group = if (length(group) == 1)
      "MHI" else "environment", family = family, tests = length(q), usable = sum(us), minimum_q = if (any(us))
      min(q[us]) else NA_real_)
  }
  hits <- summ <- sensitivity <- counts <- list()
  distinct <- list(`0.1` = integer(), `0.05` = integer())
  labels <- c("MHI", "Vegetation–landscape", "Surface-water signal", "NDMI", "Physicochemistry",
    "Nutrients–sulfide")
  for (ai in seq_along(AXES)) {
    axis <- AXES[ai]
    rows <- list()
    count <- list(predictor = labels[ai])
    for (family in names(fams)) {
      model <- fams[[family]][2]
      a <- res[[getkey(axis, model)]]
      q <- a[[paste0(family, "_q")]]
      qd <- a[[paste0(family, "_diagnostic_q")]]
      deps <- if (family == "slopes")
        DEPTHS else 0L
      for (j in seq_along(deps)) {
        dep <- deps[j]
        joint <- family == "interaction"
        qq <- if (is.null(dim(q)))
          q else q[, j]
        qqd <- if (is.null(dim(qd)))
          qd else qd[, j]
        pp <- if (joint)
          a$interaction_p else a$p[, j]
        estimate <- if (joint)
          rep(NA_real_, n) else a$estimate[, j]
        tab <- data.frame(gene_numeric_id = sel$gene_numeric_id, feature_id = sel$historical_cluster_id,
          axis = axis, family = family, depth_cm = dep, estimate_sd = estimate, se_sd = if (joint)
          NA_real_ else a$se[, j], df_den = if (joint)
          a$interaction_df else a$df[, j], statistic = if (joint)
          a$interaction_F else estimate/a$se[, j], ci_low_sd = if (joint)
          NA_real_ else a$ci_low[, j], ci_high_sd = if (joint)
          NA_real_ else a$ci_high[, j], p = pp, q = qq, q_including_singular_diagnostic = qqd, usable = a$usable,
          singular = a$singular, icc = a$icc)
        rows[[length(rows) + 1]] <- tab
        hits[[length(hits) + 1]] <- tab[!is.na(qq) & qq <= 0.1, ]
        n10 <- sum(qq <= 0.1, na.rm = TRUE)
        n05 <- sum(qq <= 0.05, na.rm = TRUE)
        summ[[length(summ) + 1]] <- data.frame(axis = axis, family = family, depth_cm = dep,
          n_tests = n, n_usable = sum(a$usable), n_singular = sum(a$singular), n_q_0_10 = n10,
          n_q_0_05 = n05, negative_q_0_10 = sum(qq <= 0.1 & estimate < 0, na.rm = TRUE), positive_q_0_10 = sum(qq <=
          0.1 & estimate > 0, na.rm = TRUE), min_q = min(qq, na.rm = TRUE), n_diagnostic_q_0_10 = sum(qqd <=
          0.1, na.rm = TRUE))
        sensitivity[[length(sensitivity) + 1]] <- data.frame(axis = axis, family = family, depth_cm = dep,
          n_q010 = n10, n_q005 = n05)
        col <- if (family == "slopes")
          paste0("depth", dep, "_q10") else paste0(family, "_q10")
        count[[col]] <- n10
        if (axis != "MHI_local")
          for (cut in c(0.1, 0.05)) {
          k <- as.character(cut)
          distinct[[k]] <- union(distinct[[k]], sel$gene_numeric_id[!is.na(qq) & qq <= cut])
          }
      }
    }
    write_tab(bind_rows(rows), file.path(O, paste0(axis, "_all_results.tsv.gz")))
    counts[[ai]] <- as.data.frame(count)
  }
  allhits <- bind_rows(hits)
  ann <- sel[match(allhits$gene_numeric_id, sel$gene_numeric_id), c("KO_set", "PFAM_set")]
  allhits <- cbind(allhits, ann)
  write_tab(allhits, file.path(O, "discoveries_q010.tsv.gz"))
  write_tab(bind_rows(summ), file.path(O, "discovery_counts.tsv"))
  write_json(list(status = "FITTED", total_discoveries_q010 = nrow(allhits), distinct_genes_q010 = length(unique(allhits$feature_id)),
    environment_distinct_genes_q010 = length(unique(allhits$feature_id[allhits$axis != "MHI_local"])),
    MHI_distinct_genes_q010 = length(unique(allhits$feature_id[allhits$axis == "MHI_local"]))), file.path(O,
    "summary.json"))
  counts <- bind_rows(counts)
  write_tab(counts[, c("predictor", "common_q10", "depth5_q10", "depth20_q10", "depth40_q10", "interaction_q10")],
    file.path(out, "environment_gene_discoveries.tsv"))
  write_tab(bind_rows(sensitivity), file.path(out, "environment_gene_sensitivity_counts.tsv"))
  write_tab(bind_rows(families), file.path(out, "environment_gene_test_families.tsv"))
  write_json(lapply(distinct, length), file.path(out, "environment_distinct_genes.json"))
  print(counts)
  invisible(root)
}
