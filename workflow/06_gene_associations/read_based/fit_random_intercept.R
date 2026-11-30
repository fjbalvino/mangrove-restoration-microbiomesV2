# Gaussian random-intercept REML for balanced three-horizon profiles.  The likelihood and
# observed-Hessian Satterthwaite calculations are batched across genes; no external language or
# model output is required.
AXES <- c("MHI_local", "vegetation_landscape_PC1", "water_inundation_PC1", "moisture_stress_PC1", "physicochemical_PC1",
  "nutrients_redox_PC1")
gene_design <- function(m, axis, interaction = FALSE) {
  x <- as.numeric(scale(m[[axis]]))
  d20 <- as.numeric(m$depth_cm == 20)
  d40 <- as.numeric(m$depth_cm == 40)
  X <- cbind(1, x, d20, d40, as.numeric(m$locality == "Cozumel"), as.numeric(m$locality == "Tuxpan"))
  if (interaction)
    X <- cbind(X, x * d20, x * d40)
  assert(qr(X)$rank == ncol(X))
  z <- one_hot(m$profile_id)
  assert(all(colSums(z) == 3))
  list(X = X, B = tcrossprod(z)/3)
}
fit_random_intercept <- function(Y, X, B, L) {
  n <- nrow(X)
  p <- ncol(X)
  df <- n - p
  f <- nrow(Y)
  q <- nrow(L)
  K <- qr.Q(qr(X), complete = TRUE)[, (p + 1L):n, drop = FALSE]
  ee <- eigen(crossprod(K, 3 * B %*% K), symmetric = TRUE)
  ev <- rev(ee$values)
  E <- ee$vectors[, ncol(ee$vectors):1, drop = FALSE]
  ev[abs(ev) < 1e-10] <- 0
  ev[abs(ev - 3) < 1e-10] <- 3
  wh <- cumsum(c(TRUE, diff(ev) > 1e-09))
  vals <- ev[!duplicated(wh)]
  mult <- tabulate(wh)
  U <- Y %*% (K %*% E)
  ss <- vapply(seq_along(vals), function(j) rowSums(U[, wh == j, drop = FALSE]^2), numeric(f))
  if (is.null(dim(ss)))
    ss <- matrix(ss, nrow = f)
  objective <- function(s) {
    den <- 1 + outer(expm1(s)/3, vals)
    Q <- rowSums(ss/den)
    drop(log(den) %*% mult) + df * log(Q/df)
  }
  grid <- seq(0, 18, length.out = 121)
  fv <- vapply(grid, function(s) objective(rep(s, f)), numeric(f))
  ix <- max.col(-fv, ties.method = "first")
  assert(!any(ix == length(grid)), "Variance ratio upper bound; expand explicitly")
  low <- grid[pmax(ix - 1L, 1L)]
  high <- grid[pmin(ix + 1L, length(grid))]
  phi <- (sqrt(5) - 1)/2
  for (k in seq_len(65)) {
    cc <- high - phi * (high - low)
    dd <- low + phi * (high - low)
    left <- objective(cc) < objective(dd)
    high <- ifelse(left, dd, high)
    low <- ifelse(left, low, cc)
  }
  s <- (low + high)/2
  boundary <- objective(rep(0, f)) <= objective(s) + 1e-11
  s[boundary] <- 0
  t <- expm1(s)/3
  for (k in seq_len(5)) {
    den <- 1 + outer(t, vals)
    Q <- rowSums(ss/den)
    u <- drop((ss/den^2) %*% vals)
    v2 <- drop((ss/den^3) %*% vals^2)
    score <- drop((1/den) %*% (mult * vals)) - df * u/Q
    curv <- -drop((1/den^2) %*% (mult * vals^2)) + df * (2 * v2/Q - (u/Q)^2)
    step <- ifelse(curv > 0, score/curv, 0)
    t <- ifelse(boundary, 0, pmax(0, t - step))
  }
  theta <- sqrt(t)
  s <- log1p(3 * t)
  den <- 1 + outer(t, vals)
  Q <- rowSums(ss/den)
  sigma2 <- Q/df
  sigma <- sqrt(sigma2)
  q1 <- -drop((ss/den^2) %*% vals)
  q2 <- drop((ss/den^3) %*% (2 * vals^2))
  ld2 <- -drop((1/den^2) %*% (mult * vals^2))
  h00 <- ld2 + q2/sigma2
  h01 <- -2 * q1/sigma^3
  h11 <- 4 * df/sigma2
  det <- h00 * h11 - h01^2
  emin <- (h00 + h11 - sqrt((h00 - h11)^2 + 4 * h01^2))/2
  ok <- emin > 1e-08
  a00 <- 2 * h11/det
  a01 <- -2 * h01/det
  a11 <- 2 * h00/det
  if (any(!ok))
    for (i in which(!ok)) {
      e <- eigen(matrix(c(h00[i], h01[i], h01[i], h11[i]), 2), symmetric = TRUE)
      a <- 2 * e$vectors %*% diag(ifelse(e$values > 1e-08, 1/pmax(e$values, 1e-300), 0), 2) %*%
        t(e$vectors)
      a00[i] <- a[1, 1]
      a01[i] <- a[1, 2]
      a11[i] <- a[2, 2]
    }
  singular <- theta < 1e-04
  a00[singular] <- a01[singular] <- 0
  a11[singular] <- sigma2[singular]/(2 * df)
  ok[singular] <- TRUE
  invl <- solve(t(chol(crossprod(X))))
  rr <- eigen(invl %*% crossprod(X, B %*% X) %*% t(invl), symmetric = TRUE)
  r <- rr$values
  r[abs(r) < 1e-10] <- 0
  r[abs(r - 1) < 1e-10] <- 1
  S <- t(invl) %*% rr$vectors
  T <- X %*% S
  alpha <- 3 * t/(1 + 3 * t)
  idg <- 1/(1 - outer(alpha, r))
  score <- (Y %*% T - alpha * (Y %*% (B %*% T))) * idg
  beta <- score %*% t(S)
  W <- L %*% S
  estimate <- beta %*% t(L)
  cov <- J0 <- J1 <- array(0, c(f, q, q))
  dt <- 3/(1 + 3 * t)^2
  for (i in seq_len(q)) for (j in seq_len(q)) {
    base <- drop(idg %*% (W[i, ] * W[j, ]))
    cov[, i, j] <- sigma2 * base
    J0[, i, j] <- sigma2 * dt * drop(idg^2 %*% (r * W[i, ] * W[j, ]))
    J1[, i, j] <- 2 * sigma * base
  }
  vv <- g0 <- g1 <- matrix(0, f, q)
  for (i in seq_len(q)) {
    vv[, i] <- cov[, i, i]
    g0[, i] <- J0[, i, i]
    g1[, i] <- J1[, i, i]
  }
  varv <- a00 * g0^2 + 2 * a01 * g0 * g1 + a11 * g1^2
  nu <- 2 * vv^2/varv
  se <- sqrt(vv)
  tt <- estimate/se
  pv <- 2 * pt(-abs(tt), df = nu)
  crit <- qt(0.975, df = nu)
  usable <- !singular & ok & rowSums(!is.finite(nu) | nu <= 0) == 0
  ret <- list(estimate = estimate, se = se, df = nu, p = pv, ci_low = estimate - crit * se, ci_high = estimate +
    crit * se, theta = theta, sigma = sigma, icc = t/(1 + t), singular = singular, hessian_ok = ok,
    usable = usable, beta = beta, restricted_deviance = objective(s))
  if (q == 3) {
    project <- function(a) list(a = a[, 2, 2] + a[, 1, 1] - 2 * a[, 1, 2], b = a[, 2, 3] - a[, 1,
      3] - a[, 1, 2] + a[, 1, 1], d = a[, 3, 3] + a[, 1, 1] - 2 * a[, 1, 3])
    C <- project(cov)
    rad <- sqrt((C$a - C$d)^2 + 4 * C$b^2)
    e1 <- (C$a + C$d + rad)/2
    e2 <- (C$a + C$d - rad)/2
    ang <- atan2(2 * C$b, C$a - C$d)/2
    cs <- cos(ang)
    sn <- sin(ang)
    project_eigen <- function(j) {
      z <- project(j)
      cbind(cs^2 * z$a + 2 * cs * sn * z$b + sn^2 * z$d, sn^2 * z$a - 2 * cs * sn * z$b + cs^2 *
        z$d)
    }
    eg0 <- project_eigen(J0)
    eg1 <- project_eigen(J1)
    eval <- cbind(e1, e2)
    nnu <- 2 * eval^2/(a00 * eg0^2 + 2 * a01 * eg0 * eg1 + a11 * eg1^2)
    b1 <- estimate[, 2] - estimate[, 1]
    b2 <- estimate[, 3] - estimate[, 1]
    F <- ((cs * b1 + sn * b2)^2/e1 + (-sn * b1 + cs * b2)^2/e2)/2
    EE <- rowSums(nnu/(nnu - 2))
    ddf <- ifelse(rowSums(nnu <= 2) > 0, 2, ifelse(abs(nnu[, 1] - nnu[, 2]) < 1e-08, rowMeans(nnu),
      2 * EE/(EE - 2)))
    ret$interaction_F <- F
    ret$interaction_df <- ddf
    ret$interaction_p <- pf(F, 2, ddf, lower.tail = FALSE)
  }
  ret
}
fit_gene_models <- function(root) {
  out <- file.path(root, "models")
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  assert(!length(list.files(out, pattern = "_common\\.rds$|_interaction\\.rds$")), "Model files exist; use a fresh output directory")
  m <- read_tab(file.path(root, "prepared/metadata.csv"))
  raw <- readRDS(file.path(root, "prepared/selected_CLR.rds"))
  sd <- sqrt(row_var(raw))
  Y <- (raw - rowMeans(raw))/sd
  saveRDS(sd, file.path(out, "response_sd.rds"))
  for (axis in AXES) for (kind in c("common", "interaction")) {
    start <- proc.time()[3]
    d <- gene_design(m, axis, kind == "interaction")
    L <- matrix(0, if (kind == "common")
      1 else 3, ncol(d$X))
    L[, 2] <- 1
    if (kind == "interaction") {
      L[2, 7] <- 1
      L[3, 8] <- 1
    }
    pieces <- list()
    for (begin in seq.int(1, nrow(Y), by = 10000L)) pieces[[length(pieces) + 1]] <- fit_random_intercept(Y[begin:min(nrow(Y),
      begin + 9999L), , drop = FALSE], d$X, d$B, L)
    ans <- setNames(lapply(names(pieces[[1]]), function(k) {
      a <- lapply(pieces, `[[`, k)
      if (is.null(dim(a[[1]])))
        unlist(a, use.names = FALSE) else do.call(rbind, a)
    }), names(pieces[[1]]))
    saveRDS(ans, file.path(out, paste0(axis, "_", kind, ".rds")), compress = TRUE)
    cat(axis, kind, "seconds", round(proc.time()[3] - start, 1), "usable", sum(ans$usable), "singular",
      sum(ans$singular), "\n")
    flush.console()
  }
  writeLines("FITTED", file.path(out, "STATUS.txt"))
  invisible(out)
}
