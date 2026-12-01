# Estimation of an Archimedean generator and of the latent survival function under
# dependent censoring with one excluded covariate.
#
# Data: x = observed time, cause in {0,1,2} (0 = independent/administrative
# censoring, 1 = event of interest T, 2 = dependent censoring / competing event C),
# cell = value of the excluded covariate coded 1..K (see acg_cells).
#
# Model: with G(t|z) the survival function of min(T, C) given Z = z, the
# cause-specific hazard of the event is
#     lambda_1(t | z) = a(t) * exp{ psi(G(t- | z)) },   psi(u) = -log{u q(u)},
# where q = -phi' and a = d/dt phi(S_T(t)). This is a Cox model with the
# time-dependent covariate G(t- | z) and an unknown link psi. Independent
# censoring is psi constant; the Clayton copula is psi(u) = theta * log(u).
# psi is piecewise linear in s = log(u); q nonincreasing is d psi / d s >= -1.
# Estimation: partial likelihood with G replaced by the product-limit estimator in
# each cell, under the shape constraint; no penalty. The link is fitted with
# J = 2, ..., 6 knots (J = 2 is the Clayton fit) and the fitted links are averaged
# with weights proportional to exp(-HQ_J / 2), HQ_J = -2 loglik + 2 log log(n_1) (J - 1),
# n_1 the number of events of interest (Hannan-Quinn criterion).
# a is estimated by the Breslow estimator and S_T(t) = phi^{-1}(A(t)).
# (A roughness penalty on second differences in s is still available through the
# argument `lambda`, for comparison; the default is lambda = 0.)

# ---- cells ------------------------------------------------------------------

# Categorical covariate: one cell per level. Continuous covariate: L quantile bins.
acg_bins <- function(n) round(1.5 * n^(1 / 5))      # default number of bins

acg_cells <- function(z, L = NULL) {
  if (is.null(L)) return(as.integer(as.factor(z)))
  br <- unique(stats::quantile(z, seq(0, 1, length.out = L + 1)))
  as.integer(cut(z, br, include.lowest = TRUE))
}

# ---- risk-set table ---------------------------------------------------------

# For every distinct event time t <= tau: number of events d, number at risk R and
# product-limit survival G(t-) of min(T, C), by cell.
acg_prep <- function(x, cause, cell, tau) {
  K <- max(cell)
  et <- sort(unique(x[cause == 1 & x <= tau])); ne <- length(et)
  if (ne < 2) stop("fewer than two event times before tau")
  d <- R <- Gm <- matrix(0, ne, K)
  for (k in seq_len(K)) {
    i <- which(cell == k); if (!length(i)) { Gm[, k] <- 1; next }
    o <- i[order(x[i])]; xk <- x[o]; ck <- cause[o]; nk <- length(xk)
    ut <- unique(xk); pos <- match(ut, xk)                 # first index of each time
    nr <- nk - pos + 1                                     # at risk at ut
    nev <- as.vector(rowsum(as.numeric(ck > 0), match(xk, ut), reorder = FALSE))
    Gk <- cumprod(1 - nev / nr)
    Gm[, k] <- c(1, Gk)[findInterval(et, ut, left.open = TRUE) + 1]
    R[, k] <- nk - findInterval(et, xk, left.open = TRUE)
    d[, k] <- tabulate(match(xk[ck == 1 & xk <= tau], et), ne)
  }
  list(et = et, d = d, R = R, Gm = Gm, K = K, n = length(x), tau = tau)
}

# hat-function basis in s with constant extrapolation outside the knots
acg_hat <- function(s, kn) {
  J <- length(kn); s <- pmin(pmax(s, kn[1]), kn[J])
  i <- pmin(findInterval(s, kn, rightmost.closed = TRUE), J - 1)
  w <- (s - kn[i]) / (kn[i + 1] - kn[i])
  out <- matrix(0, length(s), J)
  out[cbind(seq_along(s), i)] <- 1 - w; out[cbind(seq_along(s), i + 1)] <- w
  out
}

# u_lo: lower end of the knots; default is the smallest G(t-) at risk, not below 0.01. Below u_lo the
# link is constant, so a fixed u_lo must lie below the range of G if the link is to be free there.
acg_knots <- function(p, J, u_lo = NULL) {
  use <- p$R > 0; u <- pmax(p$Gm, 1e-8)
  if (is.null(u_lo)) u_lo <- max(min(u[use]), 0.01)
  if (J == 2) return(c(log(u_lo), 0))
  q <- stats::quantile(rep(u[use], p$d[use]), seq(0, 1, length.out = J), names = FALSE)
  q[1] <- u_lo; q[J] <- 1
  q <- sort(pmax(q, u_lo)); q <- q[c(TRUE, diff(q) > 1e-6)]; q[length(q)] <- 1   # the top knot is always u = 1   # ties in the quantiles drop knots
  log(q)
}

# ---- penalised partial likelihood for a given smoothing parameter ------------

acg_fit1 <- function(p, lam, kn, b0 = NULL, maxit = 100, smax = Inf) {
  J <- length(kn); h <- diff(kn); ne <- nrow(p$d); K <- p$K
  u <- pmin(pmax(p$Gm, exp(kn[1])), 1)
  X <- acg_hat(log(u), kn); dtot <- rowSums(p$d)
  D <- matrix(0, max(J - 2, 0), J)                       # second divided differences
  for (j in seq_len(J - 2)) {
    D[j, j + 0:2] <- c(1 / h[j], -1 / h[j] - 1 / h[j + 1], 1 / h[j + 1]) / sqrt((h[j] + h[j + 1]) / 2)
  }
  Pen <- lam * crossprod(D)
  nll0 <- function(b) { eta <- matrix(X %*% b, ne, K)
    -sum(p$d * eta) + sum(dtot * log(rowSums(p$R * exp(eta)))) }
  nll <- function(b) nll0(b) + 0.5 * drop(t(b) %*% Pen %*% b)
  gh <- function(b) {
    eta <- matrix(X %*% b, ne, K); w <- p$R * exp(eta); pi <- w / rowSums(w)
    g <- -colSums(c(p$d - dtot * pi) * X) + drop(Pen %*% b)
    xb <- matrix(0, ne, J); for (j in seq_len(J)) xb[, j] <- rowSums(matrix(X[, j], ne, K) * pi)
    H0 <- crossprod(X * sqrt(c(dtot * pi))) - crossprod(xb * sqrt(dtot))
    list(g = g, H0 = H0, H = H0 + Pen)
  }
  # constraints: b_1 = 0 (scale of the generator), slopes in s >= -1 and, if smax is finite, <= smax
  C <- cbind(c(1, rep(0, J - 1)), t(diff(diag(J)))); c0 <- c(0, -h)
  if (is.finite(smax)) { C <- cbind(C, -t(diff(diag(J)))); c0 <- c(c0, -smax * h) }
  b <- if (is.null(b0)) rep(0, J) else b0; f <- nll(b); conv <- FALSE; it <- 0   # maxit = 0: evaluate at b0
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
    if (st < 1e-8) { conv <- TRUE; break }               # no further decrease: numerical optimum
    conv <- (f - fn) < 1e-9 * (abs(f) + 1); b <- bn; f <- fn
    if (conv) break
  }
  o <- gh(b); fr <- 2:J
  edf <- tryCatch(sum(diag(solve(o$H[fr, fr, drop = FALSE] + 1e-8 * mean(diag(o$H0)) * diag(J - 1),
                                 o$H0[fr, fr, drop = FALSE]))), error = function(e) NA_real_)
  eta <- matrix(X %*% b, ne, K)
  list(beta = b, kn = kn, lam = lam, loglik = -nll0(b), edf = edf, conv = conv, iter = it,
       A = cumsum(dtot / rowSums(p$R * exp(eta))))        # Breslow
}

# ---- average over the number of knots ----------------------------------------

# fits: list of fits with different knots (same lower end). Weights w_J proportional to exp(-IC_J / 2) with
# IC_J = -2 loglik + c (J - 1), c = 2 log log(n_1) (Hannan-Quinn), 2 (AIC) or log(n_1) (BIC). The average of the fitted
# links is piecewise linear on the union of the knots and satisfies the shape constraint, because each link does.
.acg_average <- function(fits, nev, crit = "hq", select = FALSE) {
  cn <- switch(crit, hq = 2 * log(log(max(nev, 3))), aic = 2, bic = log(nev), stop("unknown criterion"))
  Js <- sapply(fits, function(f) length(f$kn))
  ic <- sapply(fits, function(f) -2 * f$loglik) + cn * (Js - 1)
  w <- exp(-(ic - min(ic)) / 2); w <- w / sum(w)
  if (select) { w[] <- 0; w[which.min(ic)] <- 1 }
  kn <- sort(unique(unlist(lapply(fits[w > 0], `[[`, "kn")))); kn <- kn[c(TRUE, diff(kn) > 1e-9)]
  beta <- drop(sapply(fits, function(f) drop(acg_hat(kn, f$kn) %*% f$beta)) %*% w)
  list(kn = kn, beta = beta - beta[1], w = w, ic = ic, J = sum(w * Js), w_clayton = sum(w[Js == 2]))
}

# ---- the estimator ----------------------------------------------------------

#' @param cell   integer cell labels (acg_cells)
#' @param lambda roughness penalty (default 0: none); NULL = chosen by AIC over `grid`, for a given J
#' @param J      number of knots (quantiles of G(t-) at the event times); NULL = the links fitted with the numbers
#'               of knots in `Jgrid` are averaged (see .acg_average). J = 2 is the Clayton link.
#' @param Jgrid  candidate numbers of knots when J is NULL
#' @param crit   criterion for the weights: "hq" (Hannan-Quinn, default), "aic" or "bic"
#' @param select TRUE = take the single J with the smallest criterion instead of averaging
#' @param u_lo   fixed lower end of the knots (default: data-dependent, see acg_knots)
#' @param kn     knots in log u, fixed in advance (overrides J and u_lo)
#' @param smax   upper bound on the slopes of psi in log u (default: none). With a finite smax and knots `kn` fixed in
#'               advance on [log g_*, 0] whose largest gap tends to zero, this is the estimator of the consistency theorem.
acg_fit <- function(x = NULL, cause = NULL, cell = NULL, tau = NULL, lambda = 0, J = NULL, Jgrid = 2:6,
                    grid = 10^(4:-2), eval_times = NULL, p = NULL, u_lo = NULL, smax = Inf, kn = NULL,
                    crit = "hq", select = FALSE) {
  if (is.null(p)) p <- acg_prep(x, cause, cell, tau)
  tau <- p$tau
  if (is.null(kn) && is.null(J)) {                        # average over the number of knots, no penalty
    kns <- unique(lapply(Jgrid, function(j) acg_knots(p, j, u_lo)))      # ties in the quantiles can merge knots
    fits <- lapply(kns, function(k) acg_fit1(p, 0, k, smax = smax))
    a <- .acg_average(fits, sum(p$d), crit, select); kn <- a$kn
    f <- acg_fit1(p, 0, kn, b0 = a$beta, maxit = 0, smax = smax)         # log-likelihood and Breslow estimator at the average
    f$conv <- all(sapply(fits, `[[`, "conv")); f$J <- a$J; f$w_clayton <- a$w_clayton
    f$ic_path <- data.frame(J = sapply(kns, length), ic = a$ic, weight = a$w)
  } else {
  if (is.null(kn)) kn <- acg_knots(p, J, u_lo)
  if (is.null(lambda)) {
    fits <- vector("list", length(grid)); b0 <- NULL      # from heavy to light smoothing
    for (i in seq_along(grid)) { fits[[i]] <- acg_fit1(p, grid[i], kn, b0, smax = smax); b0 <- fits[[i]]$beta }
    aic <- sapply(fits, function(f) -2 * f$loglik + 2 * f$edf)
    f <- fits[[which.min(aic)]]; f$aic_path <- data.frame(lambda = grid, aic = aic,
      edf = sapply(fits, `[[`, "edf"))
  } else f <- acg_fit1(p, lambda, kn, smax = smax)
  f$J <- length(kn); f$w_clayton <- as.numeric(length(kn) == 2)
  }
  ne <- nrow(p$d); dtot <- rowSums(p$d)
  f$loglik_indep <- -sum(dtot * log(rowSums(p$R)))
  f$et <- p$et; f$tau <- tau; f$u_lo <- exp(kn[1]); f$n <- p$n; f$nev <- sum(dtot); f$K <- p$K
  class(f) <- "acg"
  if (!is.null(eval_times)) f$S_T <- acg_surv(f, eval_times)
  f
}

# Clayton fit by partial likelihood: psi(u) = theta * log(u), theta >= -1
acg_clayton <- function(x = NULL, cause = NULL, cell = NULL, tau = NULL, eval_times = NULL, p = NULL, u_lo = NULL) {
  f <- acg_fit(x, cause, cell, tau, lambda = 0, J = 2, eval_times = eval_times, p = p, u_lo = u_lo)
  f$theta <- (f$beta[2] - f$beta[1]) / diff(f$kn)
  f
}

acg_psi <- function(fit, u) drop(acg_hat(log(pmin(pmax(u, 1e-12), 1)), fit$kn) %*% fit$beta)
acg_r   <- function(fit, u) exp(-acg_psi(fit, u))            # r(u) = u q(u)
acg_q   <- function(fit, u) acg_r(fit, u) / u

.acg_sgrid <- function(fit) c(seq(log(1e-8), fit$kn[1], length.out = 500),
                              seq(fit$kn[1], 0, length.out = 4000)[-1])

# phi(u) = int_u^1 q = int_{log u}^0 exp{-psi(e^s)} ds
acg_phi <- function(fit, u) {
  sg <- .acg_sgrid(fit); e <- exp(-drop(acg_hat(sg, fit$kn) %*% fit$beta))
  cum <- rev(cumsum(rev(c((e[-1] + e[-length(e)]) / 2 * diff(sg), 0))))
  stats::approx(sg, cum, xout = log(pmax(u, 1e-8)), rule = 2)$y
}

acg_phi_inv <- function(fit, a) {
  ug <- exp(.acg_sgrid(fit)); pg <- acg_phi(fit, ug); o <- order(pg)
  stats::approx(pg[o], ug[o], xout = a, rule = 2, ties = "ordered")$y
}

# latent survival function of the event time at times <= tau
acg_surv <- function(fit, times) {
  out <- acg_phi_inv(fit, c(0, fit$A)[findInterval(times, fit$et) + 1])
  out[times > fit$tau] <- NA_real_
  out
}

# ---- benchmarks -------------------------------------------------------------

gen_family <- function(family, theta = NULL) {
  switch(family,
    indep   = list(phi = function(u) -log(u), inv = function(a) exp(-a),
                   q = function(u) 1 / u),
    clayton = list(phi = function(u) (u^(-theta) - 1) / theta,
                   inv = function(a) (1 + theta * a)^(-1 / theta),
                   q = function(u) u^(-theta - 1)),
    frank   = list(phi = function(u) -log(expm1(-theta * u) / expm1(-theta)),
                   inv = function(a) -log1p(exp(-a) * expm1(-theta)) / theta,
                   q = function(u) theta / expm1(theta * u)),
    gumbel  = list(phi = function(u) (-log(u))^theta,
                   inv = function(a) exp(-a^(1 / theta)),
                   q = function(u) theta * (-log(u))^(theta - 1) / u),
    joe     = list(phi = function(u) -log1p(-(1 - u)^theta),
                   inv = function(a) 1 - (-expm1(-a))^(1 / theta),
                   q = function(u) theta * (1 - u)^(theta - 1) / (1 - (1 - u)^theta)),
    stop("unknown family"))
}

# known generator: Breslow-type estimator with the true link
acg_known <- function(x = NULL, cause = NULL, cell = NULL, tau = NULL, family, theta = NULL, times, p = NULL) {
  if (is.null(p)) p <- acg_prep(x, cause, cell, tau)
  g <- gen_family(family, theta); u <- pmin(pmax(p$Gm, 1e-8), 1)
  r <- pmax(u * g$q(u), 1e-8)
  A <- cumsum(rowSums(p$d) / rowSums(p$R / r))
  g$inv(c(0, A)[findInterval(times, p$et) + 1])
}

# Kaplan-Meier for cause 1 treating everything else as independent censoring
km_naive <- function(x, cause, times) {
  sf <- survival::survfit(survival::Surv(x, cause == 1) ~ 1)
  stats::stepfun(sf$time, c(1, sf$surv))(times)             # times in any order
}

# test of "independent censoring and exclusion": cause-1 hazard free of the cell
acg_logrank <- function(x, cause, cell) {
  sd <- survival::survdiff(survival::Surv(x, cause == 1) ~ cell)
  stats::pchisq(sd$chisq, length(sd$n) - 1, lower.tail = FALSE)
}

# ---- bootstrap --------------------------------------------------------------

# Nonparametric bootstrap (the weights over the number of knots and, for a continuous
# covariate, the bins are computed again in every resample). Percentile intervals
# for S_T(times) and for the link psi(u) - psi(u_ref).
acg_boot <- function(x, cause, z, tau, times, B = 500, level = 0.95, L = NULL,
                     ugrid = NULL, lambda = 0, J = NULL, clayton = FALSE) {
  n <- length(x)
  est <- function(i) {
    cl <- acg_cells(z[i], L)
    if (clayton) acg_clayton(x[i], cause[i], cl, tau, eval_times = times)
    else acg_fit(x[i], cause[i], cl, tau, lambda = lambda, J = J, eval_times = times)
  }
  fit <- est(seq_len(n))
  if (is.null(ugrid)) ugrid <- seq(fit$u_lo, 1, length.out = 50)
  psi0 <- function(f) acg_psi(f, ugrid) - acg_psi(f, 1)
  k <- length(times); bs <- matrix(NA_real_, k + length(ugrid) + 1, B)
  for (b in seq_len(B)) {
    f <- tryCatch(est(sample.int(n, n, replace = TRUE)), error = function(e) NULL)
    if (!is.null(f)) bs[, b] <- c(f$S_T, psi0(f), if (clayton) f$theta else f$J)
  }
  a <- (1 - level) / 2
  qs <- apply(bs, 1, stats::quantile, probs = c(a, 1 - a), na.rm = TRUE)
  ip <- k + seq_along(ugrid)
  list(fit = fit, times = times, S_T = fit$S_T, S_lo = qs[1, 1:k], S_hi = qs[2, 1:k],
       S_se = apply(bs[1:k, , drop = FALSE], 1, stats::sd, na.rm = TRUE),
       ugrid = ugrid, psi = psi0(fit), psi_lo = qs[1, ip], psi_hi = qs[2, ip],
       extra = bs[nrow(bs), ], boot = bs)
}
