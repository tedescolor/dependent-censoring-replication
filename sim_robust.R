# Monte Carlo study: robustness to misspecification and harder designs.
# Usage: Rscript sim_robust.R [R] [cores] [flexn]
# With "flexn" it runs only the flexible-margin cases with four groups at n = 1000 and 4000 (for the
# RMSE figure) and writes results/sim_robust_flexn.csv; the seeds differ from those of the main run.
args <- commandArgs(TRUE)
flexn <- length(args) >= 3 && args[3] == "flexn"

R <- if (length(args) >= 1) as.integer(args[1]) else 1000
cores <- if (length(args) >= 2) as.integer(args[2]) else 10
source("R/acg.R"); source("R/dgp.R"); source("R/param.R"); library(parallel)
tau <- 1; tt <- c(0.25, 0.5, 0.75, 1)
# case: label, copula family, Kendall's tau, margins, violation, dmax
cases <- data.frame(
  case    = c("gauss", "joe", "flex_clayton", "flex_frank", "viol_T", "viol_cop", "heavy", "heavy_frank"),
  family  = c("gauss", "joe", "clayton", "frank", "clayton", "clayton", "clayton", "frank"),
  ktau    = 0.5,
  margins = c("weibull", "weibull", "flex", "flex", "weibull", "weibull", "weibull", "weibull"),
  viol    = c("none", "none", "none", "none", "T", "cop", "none", "none"),
  dmax    = c(3, 3, 3, 3, 3, 3, 1.2, 1.2), stringsAsFactors = FALSE)
scen <- merge(expand.grid(n = c(250, 500, 2000), design = c("binary", "four"), stringsAsFactors = FALSE),
              cases, by = NULL)
scen <- scen[scen$n != 250 | scen$case %in% c("heavy", "heavy_frank"), ]
scen <- scen[order(scen$case, scen$design, scen$n), ]; rownames(scen) <- NULL
if (flexn) {
  scen <- merge(expand.grid(n = c(1000, 4000), design = "four", stringsAsFactors = FALSE),
                cases[cases$margins == "flex", ], by = NULL)
  scen <- scen[order(scen$case, scen$n), ]; rownames(scen) <- NULL
}
seed0 <- if (flexn) 400000 else 300000
outfile <- if (flexn) "results/sim_robust_flexn.csv" else "results/sim_robust.csv"
methods <- c("km", "known", "acg", "clayton", "param")
one <- function(sc) {
  d <- sim_data2(sc$n, sc$family, sc$ktau, sc$design, sc$margins, sc$viol, dmax = sc$dmax)
  p <- acg_prep(d$x, d$cause, acg_cells(d$z), tau)
  known <- if (sc$family %in% c("clayton", "frank", "joe") && sc$viol != "cop")
    acg_known(p = p, family = sc$family, theta = d$theta, times = tt) else rep(NA_real_, length(tt))
  S <- cbind(km = km_naive(d$x, d$cause, tt), known = known,
             acg = acg_fit(p = p, eval_times = tt)$S_T, clayton = acg_clayton(p = p, eval_times = tt)$S_T,
             param = param_fit(d$x, d$cause, param_Z(d$z, sc$design), tt)$S_T)
  list(S = S - d$S_T(tt), p1 = mean(d$cause == 1), p0 = mean(d$cause == 0),
       pv = acg_logrank(d$x, d$cause, acg_cells(d$z)))
}
out <- vector("list", nrow(scen))
for (s in seq_len(nrow(scen))) {
  t0 <- Sys.time()
  res <- mclapply(seq_len(R), function(r) { set.seed(seed0 * s + r)
    tryCatch(one(scen[s, ]), error = function(e) NULL) }, mc.cores = cores)
  ok <- sapply(res, is.list); res <- res[ok]
  arr <- simplify2array(lapply(res, `[[`, "S"))
  out[[s]] <- data.frame(scen[s, ], method = rep(methods, each = length(tt)), t = tt,
    bias = c(apply(arr, c(1, 2), mean)), rmse = c(sqrt(apply(arr^2, c(1, 2), mean))), fail = sum(!ok),
    p_event = mean(sapply(res, `[[`, "p1")), p_admin = mean(sapply(res, `[[`, "p0")),
    reject = mean(sapply(res, `[[`, "pv") < 0.05), row.names = NULL)
  cat(sprintf("%2d/%d %-13s %-6s n=%4d %.0fs\n", s, nrow(scen), scen$case[s], scen$design[s], scen$n[s],
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  write.csv(do.call(rbind, out), outfile, row.names = FALSE)
}
