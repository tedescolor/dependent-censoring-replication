# Monte Carlo study: point estimation of S_T and of the generator.
# Usage: Rscript sim_main.R [R] [cores]
args <- commandArgs(TRUE)
R <- if (length(args) >= 1) as.integer(args[1]) else 1000
cores <- if (length(args) >= 2) as.integer(args[2]) else 10
source("R/acg.R"); source("R/dgp.R"); source("R/param.R"); library(parallel); library(survival)
tau <- 1; tt <- c(0.25, 0.5, 0.75, 1); u_ref <- 0.3; ug <- seq(u_ref, 1, length.out = 71)
up <- seq(0.3, 0.95, by = 0.05); u_c <- 0.6               # grid and centring point for psi
scen <- expand.grid(n = c(500, 1000, 2000, 4000),
                    design = c("binary", "binary_weak", "four", "cont"),
                    dep = c("indep", "clayton25", "clayton50", "frank50", "gumbel50", "frankm25"),
                    stringsAsFactors = FALSE)
scen$family <- sub("m?[0-9]+$", "", scen$dep)
scen$ktau <- c(indep = 0, clayton25 = 0.25, clayton50 = 0.5, frank50 = 0.5, gumbel50 = 0.5,
               frankm25 = -0.25)[scen$dep]
methods <- c("km", "known", "acg", "clayton", "param")
psi_true <- function(family, theta, u) {
  g <- gen_family(family, theta); -log(u * g$q(u)) + log(u_c * g$q(u_c))
}

one <- function(n, family, ktau, design) {
  d <- sim_data(n, family, ktau, design)
  cell <- acg_cells(d$z, if (design == "cont") acg_bins(n) else NULL)
  p <- acg_prep(d$x, d$cause, cell, tau)
  t0 <- proc.time()[["elapsed"]]; f <- acg_fit(p = p, eval_times = tt)
  t_acg <- proc.time()[["elapsed"]] - t0
  fc <- acg_clayton(p = p, eval_times = tt)
  fp <- param_fit(d$x, d$cause, param_Z(d$z, design), tt)
  S <- cbind(km = km_naive(d$x, d$cause, tt),
             known = acg_known(p = p, family = family, theta = d$theta, times = tt),
             acg = f$S_T, clayton = fc$S_T, param = fp$S_T)
  g0 <- gen_family(family, d$theta)
  phi0 <- g0$phi(ug) / g0$phi(u_ref)
  gerr <- sapply(list(f, fc), function(ff) mean(abs(acg_phi(ff, ug) / acg_phi(ff, u_ref) - phi0)))
  list(S = S, gerr = gerr, pv = acg_logrank(d$x, d$cause, cell), u_lo = f$u_lo, J = f$J, w2 = f$w_clayton,
       theta_cl = fc$theta, psi = acg_psi(f, up) - acg_psi(f, u_c),
       lr_indep = 2 * (fc$loglik - f$loglik_indep),
       p1 = mean(d$cause == 1), p0 = mean(d$cause == 0), t_acg = t_acg,
       pfam = fp$family == family)
}

S0 <- exp(-tt^1.5)
out <- psi <- vector("list", nrow(scen))
for (s in seq_len(nrow(scen))) {
  t0 <- Sys.time()
  res <- mclapply(seq_len(R), function(r) {
    set.seed(100000 * s + r)
    tryCatch(one(scen$n[s], scen$family[s], scen$ktau[s], scen$design[s]), error = function(e) NULL)
  }, mc.cores = cores)
  ok <- sapply(res, is.list)
  res <- res[ok]
  arr <- simplify2array(lapply(res, `[[`, "S")) - S0
  bias <- apply(arr, c(1, 2), mean); rmse <- sqrt(apply(arr^2, c(1, 2), mean))
  ge <- rowMeans(sapply(res, `[[`, "gerr")); Jsel <- sapply(res, `[[`, "J")
  out[[s]] <- data.frame(scen[s, ], method = rep(methods, each = length(tt)), t = tt,
    bias = c(bias), rmse = c(rmse), fail = sum(!ok),
    gen_err = rep(c(NA, NA, ge, NA), each = length(tt)),
    reject = mean(sapply(res, `[[`, "pv") < 0.05),
    reject_lr = mean(sapply(res, `[[`, "lr_indep") > qchisq(0.95, 1)),
    J_clayton = mean(sapply(res, `[[`, "w2")), J_mean = mean(Jsel),   # mean weight of the Clayton fit, mean number of knots
    theta_cl = mean(sapply(res, `[[`, "theta_cl")),
    p_event = mean(sapply(res, `[[`, "p1")), p_admin = mean(sapply(res, `[[`, "p0")),
    u_lo = mean(sapply(res, `[[`, "u_lo")), t_acg = mean(sapply(res, `[[`, "t_acg")),
    param_family_ok = mean(sapply(res, `[[`, "pfam")), row.names = NULL)
  ps <- sapply(res, `[[`, "psi")
  psi[[s]] <- data.frame(scen[s, c("n", "design", "dep")], u = up, mean = rowMeans(ps),
    q05 = apply(ps, 1, quantile, 0.05), q95 = apply(ps, 1, quantile, 0.95),
    truth = if (scen$family[s] == "indep") 0 else
      psi_true(scen$family[s], kendall_to_theta(scen$family[s], scen$ktau[s]), up), row.names = NULL)
  cat(sprintf("%3d/%d %-12s %-10s n=%5d  %.0fs\n", s, nrow(scen), scen$design[s], scen$dep[s],
              scen$n[s], as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  write.csv(do.call(rbind, out), "results/sim_main.csv", row.names = FALSE)
  write.csv(do.call(rbind, psi), "results/sim_psi.csv", row.names = FALSE)
}
writeLines(capture.output(sessionInfo()), "results/sessionInfo_sim_main.txt")
