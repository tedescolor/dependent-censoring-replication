# Strength of the excluded covariate: how the estimator degrades as the variation of censoring vanishes.
# Binary covariate; S_T(t) = exp(-t^1.5), S_C(t|z) = exp(-rho_z t^1.5) with rho = 0.9 * (kappa^-1/2, kappa^1/2),
# so that kappa is the ratio of the censoring rates of the two groups and kappa = 5 is close to the strong binary
# design of sim_main.R, kappa = 2 to the weak one. P(Z = 1) is 0.5 (balanced) or 0.15 (the fast group is small).
# Administrative censoring U(0, 3), horizon tau = 1.
# Reported: bias and RMSE of the proposed estimator, the Clayton fit and Kaplan-Meier; fitting failures; two
# observable summaries of strength, the difference between the overall survival of the two groups at tau and the
# standard error of the Clayton parameter (R/avar.R, with the correction for the estimated regressor); and, in
# mode "boot", the coverage of percentile bootstrap intervals for the proposed estimator.
# Usage: Rscript sim_strength.R point|boot [R] [cores] [B]   (paper: point 1000; boot 500 with B = 200)
args <- commandArgs(TRUE)
mode <- if (length(args) >= 1) args[1] else "point"
R <- if (length(args) >= 2) as.integer(args[2]) else 1000
cores <- if (length(args) >= 3) as.integer(args[3]) else 10
B <- if (length(args) >= 4) as.integer(args[4]) else 200
source("R/acg.R"); source("R/dgp.R"); source("R/avar.R"); library(parallel); library(survival)
tau <- 1; tt <- c(0.25, 0.5, 0.75, 1); S0 <- exp(-tt^1.5); k <- length(tt)
scen <- expand.grid(kappa = c(1.1, 1.25, 1.5, 2, 3, 5), p1 = c(0.5, 0.15), dep = c("indep", "clayton50", "frank50"),
                    n = if (mode == "boot") 1000 else c(1000, 4000), stringsAsFactors = FALSE)
scen$family <- sub("[0-9]+$", "", scen$dep); scen$ktau <- ifelse(scen$family == "indep", 0, 0.5)
gen <- function(n, family, ktau, kappa, p1) {
  z <- rbinom(n, 1, p1); rate <- 0.9 * kappa^(z - 0.5)
  uv <- r_archimedean(n, family, if (family == "indep") NULL else kendall_to_theta(family, ktau))
  t1 <- (-log(uv[, 1]))^(1 / 1.5); cc <- (-log(uv[, 2]) / rate)^(1 / 1.5); d <- runif(n, 0, 3)
  list(x = pmin(t1, cc, d), cause = ifelse(t1 <= pmin(cc, d), 1L, ifelse(cc <= d, 2L, 0L)), z = z)
}
km <- function(x, cause) { f <- survfit(Surv(x, cause == 1) ~ 1); summary(f, times = tt, extend = TRUE)$surv }
gdiff <- function(x, cause, z) {                     # overall survival at tau, group 0 minus group 1
  g <- sapply(0:1, function(j) summary(survfit(Surv(x[z == j], cause[z == j] > 0) ~ 1), times = tau, extend = TRUE)$surv)
  g[1] - g[2]
}
one <- function(sc) {
  d <- gen(sc$n, sc$family, sc$ktau, sc$kappa, sc$p1); cell <- acg_cells(d$z)
  p <- acg_prep(d$x, d$cause, cell, tau)
  f <- acg_fit(p = p, eval_times = tt); fc <- acg_clayton(p = p, eval_times = tt)
  a <- tryCatch(acg_avar(d$x, d$cause, cell, tau, fc), error = function(e) list(se_slope = NA))
  out <- list(S = cbind(acg = f$S_T, clayton = fc$S_T, km = km(d$x, d$cause)), theta = fc$theta, se = a$se_slope[1],
              gd = gdiff(d$x, d$cause, d$z), w2 = f$w_clayton)
  if (mode == "boot") {
    bs <- matrix(NA_real_, k, B)
    for (b in seq_len(B)) { i <- sample.int(sc$n, sc$n, replace = TRUE)
      v <- tryCatch(acg_fit(d$x[i], d$cause[i], acg_cells(d$z[i]), tau, eval_times = tt)$S_T, error = function(e) NULL)
      if (!is.null(v)) bs[, b] <- v }
    q <- apply(bs, 1, quantile, c(0.025, 0.975), na.rm = TRUE)
    out$cover <- q[1, ] <= S0 & S0 <= q[2, ]; out$len <- q[2, ] - q[1, ]; out$bfail <- mean(is.na(bs[1, ]))
  }
  out
}
outfile <- sprintf("results/sim_strength_%s.csv", mode); out <- list()
for (s in seq_len(nrow(scen))) {
  t0 <- Sys.time()
  res <- mclapply(seq_len(R), function(r) { set.seed(700000 * s + r + (mode == "boot") * 5e7)
    tryCatch(one(scen[s, ]), error = function(e) NULL) }, mc.cores = cores)
  ok <- sapply(res, is.list); res <- res[ok]
  arr <- simplify2array(lapply(res, `[[`, "S")); err <- arr - S0
  th <- sapply(res, `[[`, "theta"); se <- sapply(res, `[[`, "se")
  o <- data.frame(scen[s, c("kappa", "p1", "dep", "n")], method = rep(c("acg", "clayton", "km"), each = k), t = tt,
    bias = c(apply(err, c(1, 2), mean)), rmse = c(sqrt(apply(err^2, c(1, 2), mean))),
    reps = length(res), failures = sum(!ok), gdiff = mean(sapply(res, `[[`, "gd")),
    theta_mean = mean(th), theta_sd = sd(th), theta_se_median = median(se, na.rm = TRUE), theta_se_na = mean(is.na(se)),
    J_clayton = mean(sapply(res, `[[`, "w2")), row.names = NULL)
  if (mode == "boot") {
    o$coverage <- c(rowMeans(sapply(res, `[[`, "cover")), rep(NA, 2 * k))
    o$length <- c(rowMeans(sapply(res, `[[`, "len")), rep(NA, 2 * k)); o$boot_fail <- mean(sapply(res, `[[`, "bfail"))
  }
  out[[s]] <- o
  cat(sprintf("%2d/%d kappa=%.2f p1=%.2f %-10s n=%5d  %.0fs\n", s, nrow(scen), scen$kappa[s], scen$p1[s], scen$dep[s],
              scen$n[s], as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  write.csv(do.call(rbind, out), outfile, row.names = FALSE)
}
