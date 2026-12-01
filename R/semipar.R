# Semiparametric competitor of Deresa and Van Keilegom (2024), R package SemiPar.depCens:
# Cox model with unspecified baseline for T, Weibull model for C, and a Frank, Gumbel or
# Gaussian copula with unknown parameter. The package does not allow T without covariates,
# so the excluded covariate enters the Cox model for T as well (its coefficient should be
# near zero); the marginal survival of T is the average of S_T(t | z) over the sample.
# The copula family is chosen by the maximised pseudo-likelihood.
semipar_fit <- function(x, cause, z, design, times, cops = c("Frank", "Gumbel", "Normal")) {
  if (design == "cont") { X <- cbind(z = z); W <- cbind(1, z) }
  else { M <- stats::model.matrix(~ factor(z)); X <- M[, -1, drop = FALSE]; W <- M }
  colnames(W) <- paste0("w", seq_len(ncol(W))); colnames(X) <- paste0("x", seq_len(ncol(X)))
  rd <- data.frame(Z = x, d1 = as.numeric(cause == 1), d2 = as.numeric(cause == 2))
  fits <- lapply(cops, function(cp) tryCatch({
    f <- suppressWarnings(SemiPar.depCens::fitDepCens(rd, X, W, cop = cp, dist = "Weibull", bootstrap = FALSE))
    k <- ncol(X); l <- ncol(W); par <- f$parameterEstimates
    th <- switch(cp, Frank = copula::iTau(copula::frankCopula(), par[k + l + 2]),
                 Gumbel = copula::iTau(copula::gumbelCopula(), par[k + l + 2]), Normal = sin(pi * par[k + l + 2] / 2))
    p2 <- par; p2[k + l + 2] <- th
    lf <- SemiPar.depCens:::Longfun(rd$Z, f$observedTime, f$hazardFunction, f$cumhazardFunction)
    pl <- -SemiPar.depCens:::PseudoL(p2, rd, X, W, lf[, 1], lf[, 2], cp, "Weibull")
    Lam <- stats::stepfun(f$observedTime, c(0, f$cumhazardFunction))(times)
    eta <- drop(X %*% par[1:k])
    list(S = colMeans(exp(-outer(exp(eta), Lam))), pl = pl, tau = par[k + l + 2], cop = cp)
  }, error = function(e) list(pl = -Inf)))
  best <- fits[[which.max(sapply(fits, `[[`, "pl"))]]
  list(S_T = best$S, cop = best$cop, tau = best$tau, pls = sapply(fits, `[[`, "pl"))
}
