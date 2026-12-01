# Monte Carlo study with non-Weibull margins: T log-normal, C log-logistic with a shape that
# varies across the four groups (sim_data2(margins = "lnorm")); the parametric competitor, which
# assumes Weibull margins, is misspecified. Same estimators as sim_main.R.
# Usage: Rscript sim_lnorm.R [R] [cores]
args <- commandArgs(TRUE)
R <- if (length(args) >= 1) as.integer(args[1]) else 1000
cores <- if (length(args) >= 2) as.integer(args[2]) else 10
source("R/acg.R"); source("R/dgp.R"); source("R/param.R"); library(parallel)
tau <- 1; tt <- c(0.25, 0.5, 0.75, 1)
scen <- expand.grid(n = c(500, 1000, 2000, 4000),
                    dep = c("indep", "clayton25", "clayton50", "frank50", "gumbel50", "frankm25"),
                    stringsAsFactors = FALSE)
scen$family <- sub("m?[0-9]+$", "", scen$dep)
scen$ktau <- c(indep = 0, clayton25 = 0.25, clayton50 = 0.5, frank50 = 0.5, gumbel50 = 0.5,
               frankm25 = -0.25)[scen$dep]
methods <- c("km", "known", "acg", "clayton", "param")
one <- function(sc) {
  d <- sim_data2(sc$n, sc$family, sc$ktau, "four", "lnorm")
  p <- acg_prep(d$x, d$cause, acg_cells(d$z), tau)
  f <- acg_fit(p = p, eval_times = tt)
  S <- cbind(km = km_naive(d$x, d$cause, tt),
             known = acg_known(p = p, family = sc$family, theta = d$theta, times = tt),
             acg = f$S_T, clayton = acg_clayton(p = p, eval_times = tt)$S_T,
             param = param_fit(d$x, d$cause, param_Z(d$z, "four"), tt)$S_T)
  list(S = S - d$S_T(tt), p1 = mean(d$cause == 1), p0 = mean(d$cause == 0), w2 = f$w_clayton)
}
out <- vector("list", nrow(scen))
for (s in seq_len(nrow(scen))) {
  t0 <- Sys.time()
  res <- mclapply(seq_len(R), function(r) { set.seed(500000 * s + r)
    tryCatch(one(scen[s, ]), error = function(e) NULL) }, mc.cores = cores)
  ok <- sapply(res, is.list); res <- res[ok]
  arr <- simplify2array(lapply(res, `[[`, "S"))
  out[[s]] <- data.frame(scen[s, ], design = "four", method = rep(methods, each = length(tt)), t = tt,
    bias = c(apply(arr, c(1, 2), mean)), rmse = c(sqrt(apply(arr^2, c(1, 2), mean))), fail = sum(!ok),
    p_event = mean(sapply(res, `[[`, "p1")), p_admin = mean(sapply(res, `[[`, "p0")),
    J_clayton = mean(sapply(res, `[[`, "w2")), row.names = NULL)
  cat(sprintf("%2d/%d %-10s n=%4d %.0fs\n", s, nrow(scen), scen$dep[s], scen$n[s],
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  write.csv(do.call(rbind, out), "results/sim_lnorm.csv", row.names = FALSE)
}
