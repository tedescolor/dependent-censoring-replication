# Stratified version of the estimator in acg.R (source acg.R first).
# Model, given a stratum X = x: the excluded covariate Z shifts censoring within the stratum,
# the margins of T and C are specific to the stratum and the generator is common to all strata:
#   lambda_1(t | z, x) = a_x(t) exp{psi(G(t-, z, x))}.
# The partial likelihood is the sum of the stratum partial likelihoods, with one Breslow
# estimator per stratum. With one stratum the fit equals acg_fit.

# list of risk-set tables, one per stratum (cells are the values of Z within the stratum)
acgs_prep <- function(x, cause, cell, stratum, tau) {
  stratum <- as.factor(stratum)
  ps <- lapply(levels(stratum), function(s) { i <- stratum == s
    acg_prep(x[i], cause[i], as.integer(as.factor(cell[i])), tau) })
  names(ps) <- levels(stratum); ps
}

# knots: quantiles of G(t-) at the event times, pooled over the strata
acgs_knots <- function(ps, J, u_lo = NULL) {
  u <- unlist(lapply(ps, function(p) pmax(p$Gm, 1e-8)[p$R > 0]))
  w <- unlist(lapply(ps, function(p) p$d[p$R > 0]))
  if (is.null(u_lo)) u_lo <- max(min(u), 0.01)
  if (J == 2) return(c(log(u_lo), 0))
  q <- stats::quantile(rep(u, w), seq(0, 1, length.out = J), names = FALSE)
  q[1] <- u_lo; q[J] <- 1
  q <- sort(pmax(q, u_lo)); q <- q[c(TRUE, diff(q) > 1e-6)]; q[length(q)] <- 1   # the top knot is always u = 1
  log(q)
}

acgs_fit1 <- function(ps, lam, kn, b0 = NULL, maxit = 100, smax = Inf) {
  J <- length(kn); h <- diff(kn)
  S <- lapply(ps, function(p) list(p = p, ne = nrow(p$d), K = p$K, dtot = rowSums(p$d),
                                   X = acg_hat(log(pmin(pmax(p$Gm, exp(kn[1])), 1)), kn)))
  D <- matrix(0, max(J - 2, 0), J)
  for (j in seq_len(J - 2)) {
    D[j, j + 0:2] <- c(1 / h[j], -1 / h[j] - 1 / h[j + 1], 1 / h[j + 1]) / sqrt((h[j] + h[j + 1]) / 2)
  }
  Pen <- lam * crossprod(D)
  nll0 <- function(b) sum(sapply(S, function(s) { eta <- matrix(s$X %*% b, s$ne, s$K)
    -sum(s$p$d * eta) + sum(s$dtot * log(rowSums(s$p$R * exp(eta)))) }))
  nll <- function(b) nll0(b) + 0.5 * drop(t(b) %*% Pen %*% b)
  gh <- function(b) {
    g <- drop(Pen %*% b); H0 <- matrix(0, J, J)
    for (s in S) {
      eta <- matrix(s$X %*% b, s$ne, s$K); w <- s$p$R * exp(eta); pi <- w / rowSums(w)
      g <- g - colSums(c(s$p$d - s$dtot * pi) * s$X)
      xb <- matrix(0, s$ne, J); for (j in seq_len(J)) xb[, j] <- rowSums(matrix(s$X[, j], s$ne, s$K) * pi)
      H0 <- H0 + crossprod(s$X * sqrt(c(s$dtot * pi))) - crossprod(xb * sqrt(s$dtot))
    }
    list(g = g, H0 = H0, H = H0 + Pen)
  }
  C <- cbind(c(1, rep(0, J - 1)), t(diff(diag(J)))); c0 <- c(0, -h)
  if (is.finite(smax)) { C <- cbind(C, -t(diff(diag(J)))); c0 <- c(c0, -smax * h) }
  b <- if (is.null(b0)) rep(0, J) else b0; f <- nll(b); conv <- FALSE; it <- 0
  for (it in seq_len(maxit)) {
    o <- gh(b)
    Hm <- o$H + (1e-6 * mean(diag(o$H0)) + 1e-10) * diag(J)
    sc <- sqrt(diag(Hm))
    dd <- tryCatch(quadprog::solve.QP(Hm / (sc %o% sc), -o$g / sc, C / sc,
                                      c0 - drop(t(C) %*% b), meq = 1)$solution / sc,
                   error = function(e) NULL)
    if (is.null(dd)) break
    st <- 1
    repeat { bn <- b + st * dd; fn <- nll(bn)
      if (is.finite(fn) && fn <= f + 1e-12 * abs(f)) break
      st <- st / 2; if (st < 1e-8) break }
    if (st < 1e-8) { conv <- TRUE; break }
    conv <- (f - fn) < 1e-9 * (abs(f) + 1); b <- bn; f <- fn
    if (conv) break
  }
  o <- gh(b); fr <- 2:J
  edf <- tryCatch(sum(diag(solve(o$H[fr, fr, drop = FALSE] + 1e-8 * mean(diag(o$H0)) * diag(J - 1),
                                 o$H0[fr, fr, drop = FALSE]))), error = function(e) NA_real_)
  A <- lapply(S, function(s) { eta <- matrix(s$X %*% b, s$ne, s$K)
    cumsum(s$dtot / rowSums(s$p$R * exp(eta))) })            # Breslow, by stratum
  list(beta = b, kn = kn, lam = lam, loglik = -nll0(b), edf = edf, conv = conv, iter = it, A = A)
}

#' Stratified fit with a common generator. `ps` is the output of acgs_prep.
#' Returns the common link and, with eval_times, a matrix S_T (times x strata).
acgs_fit <- function(ps, lambda = 0, J = NULL, Jgrid = 2:6, grid = 10^(4:-2), eval_times = NULL, u_lo = NULL, smax = Inf,
                     crit = "hq", select = FALSE) {
  if (is.null(J)) {                                       # average over the number of knots, no penalty (as in acg_fit)
    kns <- unique(lapply(Jgrid, function(j) acgs_knots(ps, j, u_lo)))
    fits <- lapply(kns, function(k) acgs_fit1(ps, 0, k, smax = smax))
    a <- .acg_average(fits, sum(sapply(ps, function(p) sum(p$d))), crit, select); kn <- a$kn
    f <- acgs_fit1(ps, 0, kn, b0 = a$beta, maxit = 0, smax = smax)
    f$conv <- all(sapply(fits, `[[`, "conv")); f$J <- a$J; f$w_clayton <- a$w_clayton
  } else {
  kn <- acgs_knots(ps, J, u_lo)
  if (is.null(lambda)) {
    fits <- vector("list", length(grid)); b0 <- NULL
    for (i in seq_along(grid)) { fits[[i]] <- acgs_fit1(ps, grid[i], kn, b0, smax = smax); b0 <- fits[[i]]$beta }
    aic <- sapply(fits, function(f) -2 * f$loglik + 2 * f$edf)
    f <- fits[[which.min(aic)]]
  } else f <- acgs_fit1(ps, lambda, kn, smax = smax)
  f$J <- length(kn); f$w_clayton <- as.numeric(length(kn) == 2)
  }
  f$loglik_indep <- -sum(sapply(ps, function(p) sum(rowSums(p$d) * log(rowSums(p$R)))))
  f$et <- lapply(ps, `[[`, "et"); f$tau <- ps[[1]]$tau; f$u_lo <- exp(kn[1])
  f$n <- sapply(ps, `[[`, "n"); f$strata <- names(ps)
  if (!is.null(eval_times)) f$S_T <- acgs_surv(f, eval_times)
  f
}

acgs_clayton <- function(ps, eval_times = NULL, u_lo = NULL) {
  f <- acgs_fit(ps, lambda = 0, J = 2, eval_times = eval_times, u_lo = u_lo)
  f$theta <- (f$beta[2] - f$beta[1]) / diff(f$kn)
  f
}

# latent survival of T by stratum: matrix times x strata
acgs_surv <- function(fit, times) {
  out <- sapply(seq_along(fit$A), function(s) {
    v <- acg_phi_inv(fit, c(0, fit$A[[s]])[findInterval(times, fit$et[[s]]) + 1])
    v[times > fit$tau] <- NA_real_; v })
  out <- matrix(out, length(times)); colnames(out) <- fit$strata; out
}
