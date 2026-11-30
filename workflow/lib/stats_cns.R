# Inference preserves plots, paired horizons and declared correction families.
adjust_p <- function(p, method = "holm") p.adjust(p, method = if (toupper(method) == "BH") "BH" else method)
make_design <- function(x, nuisance = 3L) {
  n <- nrow(x)
  p <- ncol(x)
  assert(qr(x)$rank == p && n > p && p > nuisance)
  a <- solve(crossprod(x), t(x))
  h <- x %*% a
  x0 <- x[, seq_len(nuisance), drop = FALSE]
  h0 <- x0 %*% solve(crossprod(x0), t(x0))
  assert(max(diag(h)) < 1 && max(diag(h0)) < 1)
  list(X = x, n = n, p = p, df = n - p, q = p - nuisance, nuisance = nuisance, A = a, H = h, R = diag(n) -
    h, h = diag(h), H0 = h0, R0 = diag(n) - h0, h0 = diag(h0), C = a[(nuisance + 1L):p, , drop = FALSE])
}
# Batched Cholesky avoids one interpreter-level solve per bootstrap draw.
wald_rows <- function(b, cov, q) {
  n <- nrow(b)
  L <- vector("list", q * q)
  ix <- function(i, j) (i - 1L) * q + j
  tol <- 1e-15
  for (i in seq_len(q)) for (j in seq_len(i)) {
    v <- cov[[ix(i, j)]]
    if (j > 1)
      for (k in seq_len(j - 1)) v <- v - L[[ix(i, k)]] * L[[ix(j, k)]]
    L[[ix(i, j)]] <- if (i == j)
      sqrt(pmax(v, tol)) else v/L[[ix(j, j)]]
  }
  z <- matrix(0, n, q)
  for (i in seq_len(q)) {
    v <- b[, i]
    if (i > 1)
      for (k in seq_len(i - 1)) v <- v - L[[ix(i, k)]] * z[, k]
    z[, i] <- v/L[[ix(i, i)]]
  }
  rowSums(z * z)/q
}
design_fit <- function(d, y) {
  if (is.null(dim(y)))
    y <- matrix(y, nrow = 1)
  beta <- y %*% t(d$A)
  res <- y %*% d$R
  u2 <- sweep(res, 2, 1 - d$h, "/")^2
  cov <- vector("list", d$q * d$q)
  for (i in seq_len(d$q)) for (j in seq_len(i)) {
    v <- drop(u2 %*% (d$C[i, ] * d$C[j, ]))
    cov[[(i - 1) * d$q + j]] <- v
    cov[[(j - 1) * d$q + i]] <- v
  }
  b <- beta[, (d$nuisance + 1):d$p, drop = FALSE]
  list(beta = beta, res = res, cov = cov, stat = pmax(0, wald_rows(b, cov, d$q)))
}
wild_test <- function(d, y, signs, batch = 4096L, weights = NULL) {
  obs <- design_fit(d, y)$stat[1]
  residual <- drop(y %*% d$R0)/sqrt(1 - d$h0)
  if (is.null(weights))
    weights <- rep(1, nrow(signs))
  exceed <- 0
  for (start in seq.int(1, nrow(signs), by = batch)) {
    ii <- start:min(nrow(signs), start + batch - 1L)
    yy <- sweep(signs[ii, , drop = FALSE], 2, residual, "*")
    stat <- design_fit(d, yy)$stat
    exceed <- exceed + sum(weights[ii][stat >= obs - 1e-12])
  }
  list(statistic = obs, p = (exceed + 1)/(sum(weights) + 1), exceedances = exceed, bootstrap_draws = sum(weights),
    n_profiles = d$n, residual_df = d$df)
}
sign_stats <- function(delta, genetic = TRUE) {
  if (is.null(dim(delta)))
    delta <- matrix(delta, ncol = 1)
  up <- colSums(delta > 1e-12)
  down <- colSums(delta < -1e-12)
  n <- up + down
  nn <- nrow(delta)
  ps <- ifelse(n > 0, pmin(1, 2 * pbinom(pmin(up, down), n, 0.5)), 1)
  ks <- seq_len(nn%/%2)
  k <- if (any(2 * pbinom(ks - 1, nn, 0.5) <= 0.05))
    max(ks[2 * pbinom(ks - 1, nn, 0.5) <= 0.05]) else 0L
  ordered <- apply(delta, 2, sort)
  if (is.null(dim(ordered)))
    ordered <- matrix(ordered, ncol = 1)
  data.frame(aumentan = up, disminuyen = down, empates = nn - n, n_parcelas = nn, mediana_log2 = apply(delta,
    2, median), razon_mediana = if (genetic)
    apply(2^delta, 2, median) else NA_real_, IC_mediana_log2_inferior = if (k)
    ordered[k, ] else -Inf, IC_mediana_log2_superior = if (k)
    ordered[nn - k + 1, ] else Inf, cobertura_IC = if (k)
    1 - 2 * pbinom(k - 1, nn, 0.5) else 1, p = ps)
}
unique_permutations <- function(x) {
  if (length(x) == 1)
    return(matrix(x, nrow = 1))
  do.call(rbind, lapply(sort(unique(x)), function(v) cbind(v, unique_permutations(x[-match(v, x)]))))
}
reference_weights <- function(profiles) {
  nr <- profiles[profiles$restoration4 != "Conserved", ]
  local <- list()
  obs <- numeric(nrow(nr))
  weight <- function(x) ifelse(x %in% c(3, 4), 0.5, -0.5)/vapply(x, function(k) sum(x == k), 1L)
  for (loc in SITES) {
    ix <- which(nr$locality == loc)
    labels <- match(nr$restoration4[ix], STAGES)
    pp <- unique_permutations(labels)
    a <- t(apply(pp, 1, weight))
    local[[loc]] <- list(ix = ix, a = a)
    obs[ix] <- weight(labels)/3
  }
  grid <- do.call(expand.grid, c(lapply(rev(local), function(z) seq_len(nrow(z$a))), KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE))
  grid <- grid[, ncol(grid):1, drop = FALSE]
  w <- matrix(0, nrow(grid), nrow(nr))
  for (i in seq_along(local)) w[, local[[i]]$ix] <- local[[i]]$a[grid[[i]], , drop = FALSE]/3
  assert(nrow(w) == 86400 && max(abs(rowSums(w))) < 1e-12)
  list(W = w, observed = obs, local = local, nr = nr)
}
