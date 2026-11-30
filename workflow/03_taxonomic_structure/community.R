# Community composition, conserved-reference cores and paired-horizon tests.
composition_coordinates <- function(a) {
  clr <- t(log1p(a))
  clr <- clr - rowMeans(clr)
  centered <- sweep(clr, 2, colMeans(clr), "-")
  e <- eigen(tcrossprod(centered), symmetric = TRUE)
  keep <- e$values > max(e$values) * 1e-12
  s <- sweep(e$vectors[, keep, drop = FALSE], 2, sqrt(e$values[keep]), "*")
  assert(max(abs(as.numeric(dist(s)) - as.numeric(dist(clr)))) < 1e-08)
  sg <- vapply(seq_len(ncol(s)), function(j) sign(s[which.max(abs(s[, j])), j]), 1)
  s <- sweep(s, 2, sg, "*")
  list(scores = s, fractions = e$values[keep]/sum(e$values[keep]))
}
profile_center <- function(x) {
  x - as.matrix(rowsum(x, rep(seq_len(nrow(x)/3), each = 3), reorder = FALSE))[rep(seq_len(nrow(x)/3),
    each = 3), , drop = FALSE]/3
}
depth_center <- function(x) {
  x - as.matrix(rowsum(x, rep(1:3, nrow(x)/3), reorder = FALSE))[rep(1:3, nrow(x)/3), , drop = FALSE]/(nrow(x)/3)
}
depth_ss <- function(x) sum(rowsum(x, rep(1:3, nrow(x)/3), reorder = FALSE)^2)/(nrow(x)/3)
permutation_grid <- function(k, n) as.matrix(do.call(expand.grid, c(rep(list(seq_len(k)), n), KEEP.OUT.ATTRS = FALSE)))
depth_permutation_ss <- function(z, orders) {
  n <- nrow(z)/3
  pp <- unique_permutations(1:3)
  s <- numeric(nrow(orders))
  for (dep in 1:3) {
    means <- matrix(0, nrow(orders), ncol(z))
    for (i in seq_len(n)) means <- means + z[(i - 1) * 3 + pp[orders[, i], dep], , drop = FALSE]
    s <- s + rowSums(means^2)/n
  }
  s
}
exact_depth <- function(points) {
  n <- nrow(points)/3
  z <- profile_center(points)
  total <- sum(z * z)
  obs <- depth_ss(z)
  assert(total > 0 && abs(total - obs) > 1e-10)
  orders <- permutation_grid(6, n)
  extreme <- 0
  for (start in seq.int(1, nrow(orders), by = 512)) {
    ix <- start:min(nrow(orders), start + 511L)
    sim <- depth_permutation_ss(z, orders[ix, , drop = FALSE])
    extreme <- extreme + sum(sim >= obs - 1e-10 * total)
  }
  parcel <- one_hot(rep(seq_len(n), each = 3))
  dep <- one_hot(rep(1:3, n))
  assert(abs(obs/total - (1 - rss(cbind(parcel, dep), points)/rss(parcel, points))) < 1e-10)
  spread <- vapply(1:3, function(k) {
    a <- points[seq(k, nrow(points), by = 3), , drop = FALSE]
    mean(sqrt(rowSums(sweep(a, 2, colMeans(a), "-")^2)))
  }, 1)
  c(n, nrow(orders), (obs/2)/((total - obs)/(2 * (n - 1))), obs/total, extreme/nrow(orders), spread)
}
compare_community <- function(scores, m, factor, repeats = 9999L, seed = 20261118L) {
  set.seed(seed)
  p <- m[!duplicated(m$lat_block), ]
  ids <- match(m$lat_block, p$lat_block)
  assert(identical(ids, rep(seq_len(nrow(p)), each = 3)))
  depth <- one_hot(m$depth_cm)
  extreme <- 0
  if (factor == "depth_cm") {
    sites <- one_hot(ids)
    red <- rss(sites, scores)
    full <- rss(cbind(sites, depth), scores)
    ss <- red - full
    z <- profile_center(scores)
    assert(abs(ss - depth_ss(z)) < 1e-08)
    pp <- unique_permutations(1:3)
    # Uniform draws from the six within-profile permutations.
    orders <- matrix(sample.int(6, repeats * nrow(p), replace = TRUE), repeats, nrow(p))
    for (start in seq.int(1, repeats, by = 512)) {
      ii <- start:min(repeats, start + 511L)
      extreme <- extreme + sum(depth_permutation_ss(z, orders[ii, , drop = FALSE]) >= ss - 1e-10 *
        red)
    }
  } else {
    block <- if (factor == "locality")
      "restoration4" else "locality"
    strata <- split(seq_len(nrow(p)), p[[block]])
    base <- cbind(one_hot(m[[block]]), depth)
    labels <- one_hot(p[[factor]])
    red <- rss(base, scores)
    full <- rss(cbind(base, labels[ids, , drop = FALSE]), scores)
    ss <- red - full
    for (i in seq_len(repeats)) {
      ord <- seq_len(nrow(p))
      for (ix in strata) ord[ix] <- ix[sample.int(length(ix))]
      perm <- rss(cbind(base, labels[ord[ids], , drop = FALSE]), scores)
      extreme <- extreme + as.integer(perm <= full + 1e-10 * red)
    }
  }
  c(R2_parcial = ss/red, p = (extreme + 1)/(repeats + 1))
}
community_reference <- function(distances, m) {
  p <- m[seq(1, nrow(m), by = 3), ]
  ref <- reference_weights(p)
  rows <- list()
  for (layer in unique(distances$matriz)) {
    g <- distances[distances$matriz == layer, ]
    wide <- matrix(NA_real_, nrow(ref$nr), 3)
    for (j in 1:3) {
      ids <- m$sample_id[match(paste(ref$nr$profile_id, DEPTHS[j]), paste(m$profile_id, m$depth_cm))]
      wide[, j] <- g$distancia[match(ids, g$muestra)]
    }
    obs <- drop(ref$observed %*% wide)
    sim <- ref$W %*% wide
    for (k in 1:2) {
      effect <- if (k == 1)
        obs[3] else obs[3] - mean(obs[1:2])
      s <- if (k == 1)
        sim[, 3] else sim[, 3] - rowMeans(sim[, 1:2, drop = FALSE])
      rows[[length(rows) + 1]] <- data.frame(layer = layer, contrast = c("depth40", "depth40_minus_shallow")[k],
        effect = effect, p = mean(abs(s) >= abs(effect) - 1e-10), assignments = nrow(ref$W))
    }
  }
  bind_rows(rows)
}
calculate_community <- function(paths, m, env, out) {
  m <- m[order(m$locality, m$lat_block, m$depth_cm), ]
  matrices <- list(Taxonomía = read_matrix(paths$taxonomy, m$sample_id))
  complete <- list()
  for (layer in c("KO", "PFAM")) {
    a <- read_matrix(file.path(paths$functional, "matrices", paste0(layer, "_complete_RPK.tsv")),
      m$sample_id)
    b <- read_matrix(file.path(paths$functional, "matrices", paste0(layer, "_complete_counts.tsv")),
      m$sample_id)
    b <- b[rownames(a), , drop = FALSE]
    mask <- composition_mask(a, b)
    complete[[layer]] <- a
    matrices[[layer]] <- a[mask, , drop = FALSE]
    write_tab(data.frame(feature = rownames(a), retained = mask, prevalence = rowSums(a > 0), total_fragments = rowSums(b)),
      file.path(out, paste0("composition_filter_", layer, ".tsv")))
  }
  beta <- depth <- distances <- coords <- list()
  for (layer in names(matrices)) {
    cat("Community", layer, "\n")
    a <- matrices[[layer]]
    co <- composition_coordinates(a)
    scores <- co$scores
    coords[[layer]] <- data.frame(layer = if (layer == "Taxonomía")
      "Taxonomy" else layer, sample_id = m$sample_id, PCo1 = scores[, 1], PCo2 = scores[, 2], fraction_PCo1 = co$fractions[1],
      fraction_PCo2 = co$fractions[2])
    for (factor in c("locality", "restoration4", "depth_cm")) {
      r <- compare_community(scores, m, factor)
      beta[[length(beta) + 1]] <- data.frame(matriz = layer, factor = c(locality = "Sitio", restoration4 = "Condición",
        depth_cm = "Profundidad")[[factor]], R2_parcial = r[1], p = r[2])
    }
    dm <- as.matrix(dist(scores))
    for (site in SITES) {
      ii <- which(m$locality == site)
      z <- m[ii, ]
      r <- exact_depth(scores[ii, , drop = FALSE])
      depth[[length(depth) + 1]] <- data.frame(matriz = layer, sitio = site, as.list(setNames(r,
        c("parcelas", "permutaciones", "pseudo_F", "R2_parcial", "p", "disp_5", "disp_20", "disp_40"))))
      refs <- z[z$restoration4 == "Conserved", ]
      assert(nrow(refs) == 3 && !anyDuplicated(refs$depth_cm))
      ri <- refs$sample_id[match(z$depth_cm, refs$depth_cm)]
      distances[[length(distances) + 1]] <- data.frame(matriz = layer, sitio = site, parcela = z$lat_block,
        estadio = z$restoration4, cm = z$depth_cm, muestra = z$sample_id, conservado = ri, distancia = dm[cbind(ii,
          match(ri, m$sample_id))])
    }
  }
  b <- bind_rows(beta)
  b$p_Holm <- p.adjust(b$p, "holm")
  write_tab(b, file.path(out, "beta_panorama.tsv"))
  d <- bind_rows(depth)
  d$p_Holm <- p.adjust(d$p, "holm")
  write_tab(d, file.path(out, "beta_profundidad.tsv"))
  dd <- bind_rows(distances)
  write_tab(dd, file.path(out, "beta_distancias.tsv"))
  write_tab(bind_rows(coords), file.path(out, "ordination_coordinates.tsv"))
  write_tab(community_reference(dd, m), file.path(out, "global_reference_contrasts.tsv"))
  coverage <- list()
  summary <- NULL
  for (layer in names(complete)) {
    a <- complete[[layer]]
    pos <- sweep(a, 2, colSums(a), "/") >= 1e-04
    core <- rowSums(!pos[, m$restoration4 == "Conserved", drop = FALSE]) == 0
    z <- m[, c("sample_id", "locality", "restoration4", "profile_id", "depth_cm")]
    z$coverage <- 100 * colMeans(pos[core, , drop = FALSE])
    z$layer <- layer
    z$core_size <- sum(core)
    coverage[[layer]] <- z
    write_tab(data.frame(feature = rownames(a), reference_core = core, all_sample_core = rowSums(!pos) ==
      0), file.path(out, paste0("core_membership_", layer, ".tsv")))
    sm <- aggregate(coverage ~ locality + restoration4 + profile_id, z, mean)
    sm <- aggregate(coverage ~ locality + restoration4, sm, mean)
    names(sm)[3] <- layer
    summary <- if (is.null(summary))
      sm else merge(summary, sm, by = c("locality", "restoration4"))
  }
  write_tab(bind_rows(coverage), file.path(out, "functional_core_coverage.tsv"))
  write_tab(summary, file.path(out, "functional_core_plot_mean_summary.tsv"))
  h <- m[, c("sample_id", "locality", "lat_block", "restoration4", "depth_cm")]
  tests <- list()
  for (layer in c("Taxonomía", "KO", "PFAM")) {
    a <- if (layer == "Taxonomía")
      matrices[[layer]] else complete[[layer]]
    pr <- sweep(a, 2, colSums(a), "/")
    term <- pr * log(pr)
    term[pr == 0] <- 0
    h[[layer]] <- exp(-colSums(term))
    for (site in SITES) {
      ii <- which(m$locality == site)
      arr <- matrix(h[[layer]][ii], ncol = 3, byrow = TRUE)
      z <- arr - rowMeans(arr)
      obs <- nrow(z) * sum(colMeans(z)^2)
      orders <- permutation_grid(6, nrow(z))
      sim <- depth_permutation_ss(matrix(as.vector(t(z)), ncol = 1), orders)
      tests[[length(tests) + 1]] <- data.frame(Sitio = site, Matriz = layer, as.list(setNames(apply(arr,
        2, median), c("5", "20", "40"))), R2 = obs/sum(z * z), p = mean(sim >= obs - max(1e-10,
        obs * 1e-12)), check.names = FALSE)
    }
  }
  ht <- bind_rows(tests)
  ht$Holm <- p.adjust(ht$p, "holm")
  write_tab(h, file.path(out, "hill_sample_values.tsv"))
  write_tab(ht, file.path(out, "hill_depth_tests.tsv"))
  chemistry <- list()
  norm <- function(x) sum(x * x)
  fit <- function(x, y) x %*% least_squares(x, y)
  for (layer in names(matrices)) {
    clr <- t(log1p(matrices[[layer]]))
    clr <- clr - rowMeans(clr)
    for (site in SITES) {
      ii <- which(m$locality == site)
      g <- env[match(m$sample_id[ii], env$sample_id), ]
      x <- as.matrix(g[, c("salinity", "redox", "phosphate")])
      x[, 3] <- asinh(x[, 3]/0.51)
      x <- col_standardize(profile_center(x), ddof = 0)
      y <- profile_center(clr[ii, , drop = FALSE])
      sv <- svd(y, nu = nrow(y), nv = 0)
      y <- sweep(sv$u, 2, sv$d, "*")
      total <- norm(y)
      r2 <- norm(fit(x, y))/total
      gain <- r2 - norm(fit(x[, 1:2], y))/total
      xx <- depth_center(x)
      yy <- depth_center(y)
      obs <- norm(fit(xx, yy))
      proj <- qr.Q(qr(xx))
      n <- nrow(x)/3
      perms <- unique_permutations(seq_len(n))
      sim <- apply(perms, 1, function(ord) {
        idx <- as.vector(t(outer((ord - 1) * 3, 1:3, "+")))
        norm(crossprod(proj, yy[idx, , drop = FALSE]))
      })
      chemistry[[length(chemistry) + 1]] <- data.frame(matriz = layer, localidad = site, r2 = r2,
        aporte_P = gain, r2_sin_profundidad = obs/norm(yy), p = mean(sim >= obs - 1e-09 * total))
    }
  }
  ch <- bind_rows(chemistry)
  ch$pHolm <- p.adjust(ch$p, "holm")
  write_tab(ch, file.path(out, "chemical_covariation_summary.tsv"))
  invisible(matrices)
}
