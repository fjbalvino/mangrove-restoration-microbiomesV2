# Paired depth contrasts and exact locality-restricted reference comparisons.
calculate_paired_cycles <- function(paths, run) {
  out <- file.path(run, "source_data")
  save <- function(d, n) write_tab(d, file.path(out, paste0(n, ".tsv")))
  m <- cohort(file.path(out, "metadata.csv"))
  p <- m[seq(1, 51, by = 3), ]
  e <- read_tab(file.path(out, "eligibility.tsv"))
  ids <- e$KO[e$eligible]
  assert(length(ids) == 437)
  scope <- unique(read_tab(file.path(out, "scope.tsv"))[, c("KO", "cycle")])
  cat0 <- read_tab(paths$ko_dictionary, header = FALSE)
  catalog <- setNames(cat0[[2]], cat0[[1]])
  coverage <- lapply(CYCLES, function(cy) {
    keys <- unique(scope$KO[scope$cycle == cy])
    z <- e[match(keys, e$KO), ]
    data.frame(ciclo = cy, catalogo = length(keys), disponibles = sum(z$available), evaluados = sum(z$eligible),
      sin_fila = sum(!z$available), no_elegibles_con_fila = sum(z$available & !z$eligible))
  })
  save(bind_rows(coverage), "cobertura_ciclos")
  save(m, "muestras")
  save(p, "parcelas")
  ref <- reference_weights(p)
  ix5 <- seq(1, 51, by = 3)
  ix20 <- ix5 + 1L
  ix40 <- ix5 + 2L
  convergence <- function(y) {
    if (is.null(dim(y)))
      y <- matrix(y, ncol = 1)
    gap <- y
    for (loc in SITES) {
      take <- which(m$locality == loc)
      ri <- which(m$locality == loc & m$restoration4 == "Conserved")
      gap[take, ] <- y[take, , drop = FALSE] - y[ri[match(m$depth_cm[take], m$depth_cm[ri])], ,
        drop = FALSE]
    }
    dist <- abs(gap[ix40[p$restoration4 != "Conserved"], , drop = FALSE])
    obs <- drop(ref$observed %*% dist)
    hits <- numeric(ncol(y))
    for (start in seq.int(1, nrow(ref$W), by = 1024)) {
      ii <- start:min(nrow(ref$W), start + 1023L)
      sim <- ref$W[ii, , drop = FALSE] %*% dist
      hits <- hits + colSums(sweep(abs(sim), 2, abs(obs) - 1e-12, ">="))
    }
    effects <- lapply(ref$local, function(z) drop(3 * ref$observed[z$ix] %*% dist[z$ix, , drop = FALSE]))
    list(gap = gap, test = data.frame(effects, media = obs, p = hits/nrow(ref$W), asignaciones = nrow(ref$W),
      check.names = FALSE))
  }
  all_depth <- all_conv <- list()
  variants_data <- list()
  primary <- NULL
  for (vn in VARIANTS) {
    raw <- t(read_matrix(file.path(out, paste0(vn, "_normalized.tsv")), m$sample_id)[ids, , drop = FALSE])
    valid <- colSums(raw <= 1e-07) == 0
    ok <- ids[valid]
    arr <- log2(raw[, valid, drop = FALSE])
    variants_data[[vn]] <- raw
    if (vn == "primary") {
      primary <- arr
      assert(identical(ok, ids))
    }
    dep <- cbind(KO = ok, sign_stats(arr[ix40, , drop = FALSE] - arr[ix5, , drop = FALSE]))
    cv <- cbind(KO = ok, convergence(arr)$test)
    expand <- function(z) {
      z <- z[match(ids, z$KO), , drop = FALSE]
      z$KO <- ids
      z$estimable <- !is.na(z$p)
      z$p[!z$estimable] <- 1
      z$variant <- vn
      z$p_Holm_437 <- p.adjust(z$p, "holm")
      z
    }
    all_depth[[vn]] <- expand(dep)
    all_conv[[vn]] <- expand(cv)
    cat("Paired variant", vn, "estimable", length(ok), "\n")
  }
  depth <- bind_rows(all_depth)
  conv <- bind_rows(all_conv)
  expand_cycle <- function(df) {
    rows <- list()
    for (cy in CYCLES) for (vn in VARIANTS) {
      g <- df[df$KO %in% scope$KO[scope$cycle == cy] & df$variant == vn, ]
      g$cycle <- cy
      g$p_Holm_ciclo <- p.adjust(g$p, "holm")
      g$descripcion <- unname(catalog[g$KO])
      rows[[length(rows) + 1]] <- g
    }
    bind_rows(rows)
  }
  dc <- expand_cycle(depth)
  cc <- expand_cycle(conv)
  save(depth, "profundidad_437_sensibilidades")
  save(conv, "convergencia_437_sensibilidades")
  save(dc, "profundidad_por_ciclo")
  save(cc, "convergencia_por_ciclo")
  save(dc, "depth_by_cycle")
  save(e, "catalogue_eligibility")
  local <- bind_rows(lapply(c(SITES, "Conjunto"), function(loc) {
    take <- if (loc == "Conjunto")
      rep(TRUE, 17) else p$locality == loc
    z <- sign_stats((primary[ix40, , drop = FALSE] - primary[ix5, , drop = FALSE])[take, , drop = FALSE])
    z$KO <- ids
    z$localidad <- loc
    z
  }))
  local$q_BH <- NA_real_
  for (take in list(local$localidad == "Conjunto", local$localidad != "Conjunto")) local$q_BH[take] <- p.adjust(local$p[take],
    "BH")
  save(local, "profundidad_BH_panel")
  # Advanced + conserved versus degraded + early; 6^3 whole-profile assignments.
  stage4 <- STAGES[c(1, 2, 4, 5)]
  pairs <- t(combn(4, 2))
  perms <- effects <- list()
  for (loc in SITES) {
    idx <- vapply(stage4, function(st) {
      i <- which(p$locality == loc & p$restoration4 == st)
      assert(length(i) == 1)
      i
    }, 1L)
    v <- lapply(1:4, function(k) if (k <= 3)
      primary[ix5[idx] + k - 1, , drop = FALSE] else primary[ix40[idx], , drop = FALSE] - primary[ix5[idx], , drop = FALSE])
    sims <- lapply(seq_len(nrow(pairs)), function(j) do.call(rbind, lapply(v, function(a) colMeans(a[pairs[j,
      ], , drop = FALSE]) - colMeans(a[setdiff(1:4, pairs[j, ]), , drop = FALSE]))))
    perms[[loc]] <- sims
    effects[[loc]] <- sims[[6]]
  }
  obs <- Reduce(`+`, effects)/3
  hits <- matrix(0, 4, length(ids))
  grid <- permutation_grid(6, 3)
  for (j in seq_len(nrow(grid))) {
    sim <- Reduce(`+`, lapply(1:3, function(k) perms[[k]][[grid[j, k]]]))/3
    hits <- hits + (abs(sim) >= abs(obs) - 1e-11)
  }
  pv <- hits/216
  qs <- rbind(matrix(p.adjust(as.vector(t(pv[1:3, , drop = FALSE])), "BH"), 3, byrow = TRUE), p.adjust(pv[4,
    ], "BH"))
  groups <- lapply(1:4, function(j) {
    z <- data.frame(KO = ids, contraste = c("5", "20", "40", "40_menos_5")[j], media = obs[j, ],
      p = pv[j, ], q_BH = qs[j, ])
    for (loc in SITES) z[[loc]] <- effects[[loc]][j, ]
    z
  })
  save(bind_rows(groups), "grupos_216")
  gap <- convergence(primary)$gap
  views <- bind_rows(lapply(seq_len(51), function(i) data.frame(KO = ids, profile_id = m$profile_id[i],
    locality = m$locality[i], stage = m$restoration4[i], depth_cm = m$depth_cm[i], log2 = primary[i,
      ], log2_relativo_5 = primary[i, ] - primary[ix5[(i - 1)%/%3 + 1], ], diferencia_conservado = gap[i,
      ], distancia_conservado = abs(gap[i, ]))))
  save(views, "valores_parcela_profundidad")
  save(aggregate(cbind(log2, diferencia_conservado, distancia_conservado) ~ locality + stage + depth_cm +
    KO, views, mean), "medias_estadio_profundidad")
  sets <- list(N = list(nrfA = "K03385", nirBD = c("K00362", "K00363"), ureABC = c("K01428", "K01429",
    "K01430"), cynS = "K01725"), C = list(rbcL = "K01601", aclAB = c("K15230", "K15231"), Pta_AckA = c("K00625",
    "K00925"), CoxLMS = c("K03520", "K03519", "K03518")), S = list(AprAB = c("K00394", "K00395"),
    DsrAB = c("K11180", "K11181"), Sqr = "K17218", SoxAXBYZ = c("K17222", "K17223", "K17224", "K17226",
      "K17227")), P = list(PstSCAB = c("K02040", "K02037", "K02038", "K02036"), PhoA = "K01077",
    PhoD = "K01113", PPX = "K01524"), CH4_C1 = list(McrABG = c("K00399", "K00401", "K00402"), Amo_Pmo_historico = c("K10944",
    "K10945", "K10946"), MxaFI = c("K14028", "K14029"), Hps_Phi = c("K08093", "K08094")))
  chem <- c(N = "n_nh4plus_umol_l", S = "s_2_umol", P = "p_po4_3_umol_l")
  pt <- vals <- status <- list()
  for (cy in names(sets)) {
    arrays <- list()
    raw <- variants_data$primary
    for (name in names(sets[[cy]])) {
      ks <- sets[[cy]][[name]]
      missing <- setdiff(ks, colnames(raw))
      estimable <- !length(missing)
      status[[length(status) + 1]] <- data.frame(cycle = cy, proceso = name, KO = paste(ks, collapse = ";"),
        estimable = estimable, no_elegibles = paste(missing, collapse = ";"), tipo = "genetico")
      if (estimable)
        arrays[[name]] <- list(v = rowMeans(log2(raw[, ks, drop = FALSE])), unit = "log2_genetico")
    }
    if (cy %in% names(chem))
      arrays[[chem[[cy]]]] <- list(v = m[[chem[[cy]]]], unit = "quimica_original") else status[[length(status) + 1]] <- data.frame(cycle = cy, proceso = "quimica_carbono_o_metano",
      estimable = FALSE, no_elegibles = "analito_no_medido", tipo = "quimica")
    for (name in names(arrays)) {
      v <- arrays[[name]]$v
      unit <- arrays[[name]]$unit
      delta <- v[ix40] - v[ix5]
      test <- sign_stats(matrix(delta, ncol = 1), genetic = unit == "log2_genetico")
      if (unit == "quimica_original")
        test[, c("razon_mediana", "IC_mediana_log2_inferior", "IC_mediana_log2_superior", "mediana_log2")] <- NA_real_
      test$mediana_cambio <- median(delta)
      co <- convergence(v)
      for (k in c(SITES, "media", "p")) test[[paste0("convergencia_", k)]] <- co$test[[k]]
      test$cycle <- cy
      test$proceso <- name
      test$unidad <- unit
      pt[[length(pt) + 1]] <- test
      vals[[length(vals) + 1]] <- data.frame(cycle = cy, proceso = name, unidad = unit, profile_id = m$profile_id,
        locality = m$locality, stage = m$restoration4, depth_cm = m$depth_cm, valor = v, cambio_5 = v -
          rep(v[ix5], each = 3), diferencia_conservado = co$gap[, 1], distancia_conservado = abs(co$gap[,
          1]))
    }
  }
  pt <- bind_rows(pt)
  pt$p_Holm_procesos <- ave(pt$p, pt$cycle, FUN = function(z) p.adjust(z, "holm"))
  pt$p_Holm_convergencia_procesos <- ave(pt$convergencia_p, pt$cycle, FUN = function(z) p.adjust(z,
    "holm"))
  save(pt, "procesos_y_quimica_pruebas")
  save(bind_rows(vals), "procesos_y_quimica_valores")
  save(bind_rows(status), "procesos_elegibilidad")
  summary <- lapply(CYCLES, function(cy) {
    a <- dc[dc$variant == "primary" & dc$cycle == cy, ]
    b <- cc[cc$variant == "primary" & cc$cycle == cy, ]
    bh <- local[local$localidad == "Conjunto" & local$KO %in% a$KO, ]
    z <- data.frame(cycle = cy, n = nrow(a), Holm_ciclo_up = sum(a$p_Holm_ciclo < 0.05 & a$mediana_log2 >
      0), Holm_ciclo_down = sum(a$p_Holm_ciclo < 0.05 & a$mediana_log2 < 0), Holm_437_up = sum(a$p_Holm_437 <
      0.05 & a$mediana_log2 > 0), Holm_437_down = sum(a$p_Holm_437 < 0.05 & a$mediana_log2 < 0),
      BH_up = sum(bh$q_BH <= 0.05 & bh$mediana_log2 > 0), BH_down = sum(bh$q_BH <= 0.05 & bh$mediana_log2 <
        0), convergencia_Holm_ciclo = sum(b$p_Holm_ciclo < 0.05), convergencia_Holm_437 = sum(b$p_Holm_437 <
        0.05), min_p_convergencia = min(b$p))
    for (loc in SITES) z[[paste0(loc, "_acercan")]] <- sum(b[[loc]] < -1e-12)
    z$acercan_tres <- sum(rowSums(b[, SITES] < -1e-12) == 3)
    z
  })
  save(bind_rows(summary), "resumen_ciclos")
  print(bind_rows(summary))
  invisible(out)
}
