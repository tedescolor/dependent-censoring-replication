# Data-generating processes for the Monte Carlo study.

kendall_to_theta <- function(family, tau) {
  switch(family,
    indep = NA, clayton = 2 * tau / (1 - tau), gumbel = 1 / (1 - tau),
    frank = {
      debye1 <- function(th) stats::integrate(function(x) x / expm1(x), 0, th)$value / th
      stats::uniroot(function(th) 1 - 4 / th * (1 - debye1(th)) - tau,
                     if (tau > 0) c(1e-4, 100) else c(-100, -1e-4))$root
    })
}

# n draws (U, V) from a bivariate Archimedean copula
r_archimedean <- function(n, family, theta = NULL) {
  if (family == "indep") return(cbind(stats::runif(n), stats::runif(n)))
  if (family == "clayton") {                       # gamma frailty
    w <- stats::rgamma(n, shape = 1 / theta)
    e <- matrix(stats::rexp(2 * n), n)
    return((1 + e / w)^(-1 / theta))
  }
  if (family == "gumbel") {                        # positive stable frailty
    a <- 1 / theta
    th <- stats::runif(n, 0, pi); ww <- stats::rexp(n)
    s <- sin(a * th) / sin(th)^(1 / a) * (sin((1 - a) * th) / ww)^((1 - a) / a)
    e <- matrix(stats::rexp(2 * n), n)
    return(exp(-(e / s)^a))
  }
  if (family == "frank") {                         # conditional inversion
    u <- stats::runif(n); p <- stats::runif(n)
    v <- -log1p(p * expm1(-theta) / (exp(-theta * u) * (1 - p) + p)) / theta
    return(cbind(u, v))
  }
  stop("unknown family")
}

# Weibull margins: S_T(t) = exp(-t^k), S_C(t|z) = exp(-rate(z) t^k);
# administrative censoring D ~ U(0, dmax), independent of everything.
# design: "binary" / "binary_weak" (z in {0,1}), "four" (z in 1..4), "cont" (z ~ U(0,1)).
sim_data <- function(n, family, ktau = 0.5, design = "binary", k = 1.5, dmax = 3) {
  theta <- if (family == "indep") NULL else kendall_to_theta(family, ktau)
  z <- switch(design,
    binary = , binary_weak = stats::rbinom(n, 1, 0.5),
    four   = sample(1:4, n, replace = TRUE),
    cont   = stats::runif(n))
  rate <- switch(design,
    binary = c(0.4, 2.0)[z + 1],
    binary_weak = c(0.7, 1.4)[z + 1],
    four   = c(0.3, 0.7, 1.4, 2.8)[z],
    cont   = 0.3 * exp(log(10) * z))
  uv <- r_archimedean(n, family, theta)
  tt <- (-log(uv[, 1]))^(1 / k)
  cc <- (-log(uv[, 2]) / rate)^(1 / k)
  d <- stats::runif(n, 0, dmax)
  x <- pmin(tt, cc, d)
  cause <- ifelse(tt <= pmin(cc, d), 1L, ifelse(cc <= d, 2L, 0L))
  list(x = x, cause = cause, z = z, theta = theta, family = family,
       S_T = function(t) exp(-t^k))
}

# ---- robustness designs -------------------------------------------------------

# Sibuya(alpha) frailty: P(W > k) = Gamma(k + 1 - alpha) / {Gamma(k + 1) Gamma(1 - alpha)}
r_sibuya <- function(n, alpha) {
  v <- stats::runif(n)
  lS <- function(k) lgamma(k + 1 - alpha) - lgamma(k + 1) - lgamma(1 - alpha)
  k <- pmax(1, ceiling(exp((log(v) + lgamma(1 - alpha)) / (-alpha))))   # tail approximation
  k <- pmin(k, 1e12)
  for (it in 1:50) {                       # exact correction: smallest k with S(k) <= v
    up <- k < 1e12 & lS(k) > log(v); k[up] <- k[up] + 1
    dn <- k > 1 & lS(k - 1) <= log(v); k[dn] <- k[dn] - 1
    if (!any(up | dn)) break
  }
  k
}

kendall_to_theta2 <- function(family, tau) {
  switch(family,
    joe = stats::uniroot(function(th) {                 # tau = 1 + 4 int_0^1 phi/phi'
      f <- function(u) -log1p(-(1 - u)^th) * (1 - (1 - u)^th) / (th * (1 - u)^(th - 1))
      1 - 4 * stats::integrate(f, 0, 1)$value - tau }, c(1.0001, 30))$root,
    gauss = sin(pi * tau / 2),
    kendall_to_theta(family, tau))
}

r_copula2 <- function(n, family, theta) {
  if (family == "joe") {
    w <- r_sibuya(n, 1 / theta); e <- matrix(stats::rexp(2 * n), n)
    return(1 - (-expm1(-e / w))^(1 / theta))
  }
  if (family == "gauss") {
    z1 <- stats::rnorm(n); z2 <- theta * z1 + sqrt(1 - theta^2) * stats::rnorm(n)
    return(cbind(stats::pnorm(z1), stats::pnorm(z2)))
  }
  r_archimedean(n, family, theta)
}

# Robustness designs (four groups or binary strong):
#   margins = "weibull": as sim_data;
#             "flex": S_T is a two-component Weibull mixture (bimodal hazard) and the
#                     censoring shape varies with z (non-proportional hazards);
#             "lnorm": T is log-normal (meanlog -0.27, sdlog 0.8, so S_T(1) = 0.37) and C is
#                     log-logistic with 1.1 times the medians of the Weibull design and shape from 1 to 3
#                     across groups (non-proportional hazards);
#   viol    = "none"; "T": the hazard of T varies with z (hazard ratio 1.25 between the
#             extreme groups); "cop": Kendall's tau of the copula varies with z
#             (Clayton, from ktau - 0.1 to ktau + 0.1).
# S_T returned is the marginal survival of T (averaged over z when viol = "T").
ST_flex <- function(t) 0.6 * exp(-(t / 0.4)^2) + 0.4 * exp(-(t / 1.5)^3)
sim_data2 <- function(n, family, ktau = 0.5, design = "four", margins = "weibull",
                      viol = "none", k = 1.5, dmax = 3) {
  z <- switch(design, binary = stats::rbinom(n, 1, 0.5), four = sample(1:4, n, replace = TRUE))
  zs <- switch(design, binary = z - 0.5, four = (z - 2.5) / 3)        # in [-0.5, 0.5]
  rate <- switch(design, binary = c(0.4, 2.0)[z + 1], four = c(0.3, 0.7, 1.4, 2.8)[z])
  kc <- if (margins == "flex") 1.5 + 2 * zs else rep(k, n)             # shape 0.5 to 2.5
  if (viol == "cop") {
    th <- kendall_to_theta("clayton", ktau + 0.2 * zs)
    w <- stats::rgamma(n, shape = 1 / th); e <- matrix(stats::rexp(2 * n), n)
    uv <- (1 + e / w)^(-1 / th); theta <- NULL
  } else {
    theta <- if (family == "indep") NULL else kendall_to_theta2(family, ktau)
    uv <- if (family == "indep") cbind(stats::runif(n), stats::runif(n)) else r_copula2(n, family, theta)
  }
  hr <- if (viol == "T") exp(log(1.25) * zs) else rep(1, n)
  if (margins == "flex") {
    tg <- seq(0, 8, length.out = 20001); sg <- ST_flex(tg)
    tt <- stats::approx(rev(sg), rev(tg), xout = uv[, 1]^(1 / hr), rule = 2, ties = "ordered")$y
  } else if (margins == "lnorm") {
    uv <- pmin(pmax(uv, 1e-12), 1 - 1e-12)                         # avoid zero or infinite times
    tt <- exp(-0.27 + 0.8 * stats::qnorm(1 - uv[, 1]^(1 / hr)))
  } else tt <- (-log(uv[, 1]) / hr)^(1 / k)
  cc <- if (margins == "lnorm") 1.1 * (log(2) / rate)^(1 / k) * ((1 - uv[, 2]) / uv[, 2])^(1 / (2 + 2 * zs)) else
    (-log(uv[, 2]) / rate)^(1 / kc)
  d <- stats::runif(n, 0, dmax)
  x <- pmin(tt, cc, d)
  cause <- ifelse(tt <= pmin(cc, d), 1L, ifelse(cc <= d, 2L, 0L))
  S1 <- switch(margins, flex = ST_flex, lnorm = function(t) stats::pnorm((log(t) + 0.27) / 0.8, lower.tail = FALSE),
               function(t) exp(-t^k))
  zsv <- switch(design, binary = c(-0.5, 0.5), four = (1:4 - 2.5) / 3)
  S_T <- if (viol == "T") function(t) rowMeans(sapply(zsv, function(s) S1(t)^exp(log(1.25) * s))) else S1
  list(x = x, cause = cause, z = z, theta = theta, family = family, S_T = S_T)
}
