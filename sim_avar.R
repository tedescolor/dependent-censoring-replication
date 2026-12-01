# Monte Carlo check of the asymptotic variance of the Clayton-link estimator (finite-dimensional link,
# estimated regressor): plug-in standard errors from the influence function against the Monte Carlo
# standard deviation, and against the naive standard error from the inverse information.
# Usage: Rscript sim_avar.R [reps] [cores]
args <- commandArgs(TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 1000
cores <- if (length(args) >= 2) as.integer(args[2]) else 10
source("R/dgp.R"); source("R/acg.R")

# plug-in variance of theta-hat and of S_T-hat(times) for the Clayton link psi(u) = theta log u.
# Fixed basis b(u) = log max(u, gstar), with gstar below the smallest G_k(tau) of the designs (0.0009);
# the fit and the plug-in variances use this same basis and its derivative.
gstar <- 1e-4
acg_clayton_avar <- function(x, cause, cell, tau, times) {
  n <- length(x); p <- acg_prep(x, cause, cell, tau); f <- acg_clayton(p = p, eval_times = times, u_lo = gstar)
  th <- f$theta; et <- p$et; lG <- log(pmax(p$Gm, gstar)); lG[p$R == 0] <- 0; w <- p$R * exp(th * lG)
  dps <- th * (p$Gm > gstar)                                   # u psi'(u): theta above gstar, zero below
  S0 <- rowSums(w) / n; bb <- rowSums(w * lG) / rowSums(w); cen <- lG - bb
  Sig <- sum(p$d * cen^2) / n
  # tail sums over event times of h_k(s) = theta (b_k - bbar) dN_1k(s)
  tailH <- apply(dps * cen * p$d, 2, function(v) rev(cumsum(rev(v))))
  dA <- rowSums(p$d) / (n * S0)                                # increments of the Breslow estimator
  cumX <- apply(dps * p$d / (n * S0), 2, cumsum)                # sum_{s <= t} theta dN_1k(s) / (n S0(s))
  i <- which(cause > 0 & x <= tau); k <- cell[i]; xi <- x[i]; ne <- length(et)
  Rk <- sapply(seq_along(i), function(j) sum(cell == k[j] & x >= xi[j]))
  j1 <- findInterval(xi, et, left.open = TRUE) + 1             # first event time >= x_i
  Gam <- ifelse(j1 <= ne, tailH[cbind(pmin(j1, ne), k)], 0) / Rk
  is1 <- cause[i] == 1; m <- match(xi, et)                     # row of the event (cause 1 only)
  u <- ifelse(is1, cen[cbind(ifelse(is1, m, 1), k)], 0) + Gam  # integrand of the score
  Om <- sum(u^2) / n
  out <- list(theta = th, se = sqrt(Om / n) / Sig, se_naive = sqrt(1 / (n * Sig)), S = f$S_T)
  cfun <- function(uu) integrate(function(s) pmax(s, log(gstar)) * exp(-th * pmax(s, log(gstar))), log(uu), 0)$value
  out$se_S <- sapply(seq_along(times), function(a) { t <- times[a]; S <- f$S_T[a]
    jt <- findInterval(t, et); if (jt == 0) return(NA)
    dt <- (cfun(S) - sum((bb * dA)[seq_len(jt)])) / Sig
    cumXt <- cumX[cbind(jt, k)]; before <- ifelse(j1 > 1, cumX[cbind(pmax(j1 - 1, 1), k)], 0)
    Xi <- ifelse(xi <= t, (cumXt - before) * n / Rk, 0)
    v <- ifelse(is1 & xi <= t, 1 / S0[ifelse(is1, m, 1)], 0) + dt * u + Xi
    S * pmax(S, gstar)^th * sqrt(sum(v^2) / n) / sqrt(n) })
  out
}

one <- function(r, n, family, design, ktau, tau, times, L = NULL) {
  set.seed(71121 + r); d <- sim_data(n, family, ktau, design)
  cell <- acg_cells(d$z, L)
  a <- tryCatch(acg_clayton_avar(d$x, d$cause, cell, tau, times), error = function(e) NULL)
  if (is.null(a)) return(NULL)
  c(theta = a$theta, se = a$se, se_naive = a$se_naive, S = a$S, se_S = a$se_S)
}
tau <- 1.5; times <- c(0.5, 1)
summarise <- function(m, design, family, n, L = NA) {
  th0 <- if (family == "indep") 0 else kendall_to_theta(family, 0.5); S0 <- exp(-times^1.5)
  cov <- function(e, s, t0) mean(abs(e - t0) <= 1.96 * s, na.rm = TRUE)
  data.frame(design, family, n, bins = L, reps = nrow(m),
    quantity = c("theta", paste0("S_T(", times, ")")), truth = c(th0, S0),
    mean = c(mean(m[, "theta"]), colMeans(m[, c("S1", "S2")])),
    mc_sd = c(sd(m[, "theta"]), apply(m[, c("S1", "S2")], 2, sd)),
    mean_se = c(mean(m[, "se"]), colMeans(m[, c("se_S1", "se_S2")], na.rm = TRUE)),
    mean_se_naive = c(mean(m[, "se_naive"]), NA, NA),
    coverage = c(cov(m[, "theta"], m[, "se"], th0), cov(m[, "S1"], m[, "se_S1"], S0[1]), cov(m[, "S2"], m[, "se_S2"], S0[2])),
    coverage_naive = c(cov(m[, "theta"], m[, "se_naive"], th0), NA, NA))
}
run <- function(design, family, n, L = NULL)
  summarise(do.call(rbind, parallel::mclapply(seq_len(reps), one, n = n, family = family, design = design,
            ktau = 0.5, tau = tau, times = times, L = L, mc.cores = cores)), design, family, n, if (is.null(L)) NA else L)
which_part <- if (length(args) >= 3) args[3] else "all"
if (which_part %in% c("all", "cells")) {       # categorical covariate
  res <- list()
  for (design in c("binary", "four")) for (family in c("clayton", "indep")) for (n in c(1000, 4000))
    res[[length(res) + 1]] <- run(design, family, n)
  res <- do.call(rbind, res); write.csv(res, "results/sim_avar.csv", row.names = FALSE)
  print(res, digits = 3, row.names = FALSE)
}
if (which_part %in% c("all", "cont")) {        # continuous covariate, L bins: default, n^(1/3), n^(0.45)
  res <- list()
  for (n in c(2000, 8000)) for (L in unique(c(acg_bins(n), round(n^(1 / 3)), round(n^0.45))))
    res[[length(res) + 1]] <- run("cont", "clayton", n, L)
  res <- do.call(rbind, res); res$sqrtn_bias <- sqrt(res$n) * (res$mean - res$truth)
  write.csv(res, "results/sim_avar_cont.csv", row.names = FALSE)
  print(res[, c("n", "bins", "quantity", "truth", "mean", "sqrtn_bias", "mc_sd", "mean_se", "coverage")], digits = 3, row.names = FALSE)
}
