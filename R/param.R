# Fully parametric competitor in the spirit of Czado and Van Keilegom (2023):
# Weibull margins for T and C, the log-scale of C depending on Z through the model
# matrix Zc, and a one-parameter Archimedean copula (Clayton, Frank or Gumbel).
# The family with the largest likelihood is retained (same number of parameters,
# so this is selection by AIC). Administrative censoring is independent.

.cop_logq <- function(family, th, lu) {          # log q(u) with lu = log u, q = -phi'
  switch(family,
    clayton = -(th + 1) * lu,
    frank   = { u <- exp(lu); log(th / expm1(th * u)) },
    gumbel  = log(th) + (th - 1) * log(-lu) - lu)
}
.cop_logw <- function(family, th, lu, lv) {      # log C(u, v)
  switch(family,
    clayton = { a <- -th * lu; b <- -th * lv; m <- pmax(a, b)
                -(log(exp(a - m) + exp(b - m) - exp(-m)) + m) / th },
    frank   = { u <- exp(lu); v <- exp(lv)
                s <- -log(expm1(-th * u) / expm1(-th)) - log(expm1(-th * v) / expm1(-th))
                log(-log1p(exp(-s) * expm1(-th)) / th) },
    gumbel  = -((-lu)^th + (-lv)^th)^(1 / th))
}
.cop_theta <- function(family, a) switch(family, clayton = exp(a), gumbel = 1 + exp(a),
                                         frank = if (abs(a) < 1e-3) 1e-3 * sign(a + 1e-12) else a)

param_fit1 <- function(x, cause, Zc, family, start) {
  p <- ncol(Zc); lx <- log(x)
  nll <- function(par) {
    lT <- par[1]; kT <- exp(par[2]); kC <- exp(par[3]); lC <- drop(Zc %*% par[3 + 1:p])
    th <- .cop_theta(family, par[4 + p])
    zT <- kT * (lx - lT); zC <- kC * (lx - lC)
    lu <- -exp(zT); lv <- -exp(zC)                      # log S_T, log S_C
    if (any(lu >= 0 | lv >= 0)) return(1e100)
    lw <- .cop_logw(family, th, lu, lv)
    lfT <- log(kT) - lx + zT - exp(zT); lfC <- log(kC) - lx + zC - exp(zC)
    lqw <- .cop_logq(family, th, lw)
    ll <- ifelse(cause == 1, lfT + .cop_logq(family, th, lu) - lqw,
          ifelse(cause == 2, lfC + .cop_logq(family, th, lv) - lqw, lw))
    v <- -sum(ll)
    if (!is.finite(v) || any(lw > 0, na.rm = TRUE)) 1e100 else v
  }
  st <- c(start, switch(family, clayton = log(0.5), gumbel = log(0.5), frank = 2))
  lo <- c(-6, -3, -3, rep(-12, p), switch(family, clayton = -7, gumbel = -7, frank = -35))
  up <- c(6, 3, 3, rep(12, p), switch(family, clayton = 3.5, gumbel = 3, frank = 35))
  st <- pmin(pmax(st, lo + 1e-3), up - 1e-3)
  o <- stats::nlminb(st, nll, lower = lo, upper = up, control = list(iter.max = 500, eval.max = 1000))
  o <- list(par = o$par, value = o$objective)
  list(par = o$par, loglik = -o$value, family = family, theta = .cop_theta(family, o$par[4 + p]))
}

# Zc: model matrix for the log-scale of C (with intercept)
param_fit <- function(x, cause, Zc, times, families = c("clayton", "frank", "gumbel")) {
  fT <- survival::survreg(survival::Surv(x, cause == 1) ~ 1, dist = "weibull")
  fC <- survival::survreg(survival::Surv(x, cause == 2) ~ Zc - 1, dist = "weibull")
  start <- c(unname(coef(fT)), -log(fT$scale), -log(fC$scale), unname(coef(fC)))
  fits <- lapply(families, function(f) tryCatch(param_fit1(x, cause, Zc, f, start),
                                                error = function(e) list(loglik = -Inf)))
  best <- fits[[which.max(sapply(fits, `[[`, "loglik"))]]
  S <- exp(-(times / exp(best$par[1]))^exp(best$par[2]))
  list(S_T = S, family = best$family, theta = best$theta, loglik = best$loglik,
       logliks = sapply(fits, `[[`, "loglik"))
}

param_Z <- function(z, design) if (design == "cont") cbind(1, z) else stats::model.matrix(~ factor(z))
