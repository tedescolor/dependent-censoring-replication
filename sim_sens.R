# Sensitivity of the estimator to the rule for the number of knots J: average over 2..6 with Hannan-Quinn weights
# (the default), average over 2..10, selection of one J by AIC, a fixed J; and, for a continuous covariate, to the
# number of bins L. No penalty, except in the configuration PEN8.
# Usage: Rscript sim_sens.R [R] [cores]
args <- commandArgs(TRUE)
R <- if (length(args) >= 1) as.integer(args[1]) else 500
cores <- if (length(args) >= 2) as.integer(args[2]) else 10
source("R/acg.R"); source("R/dgp.R"); library(parallel)
tau <- 1; tt <- c(0.25, 0.5, 0.75, 1); S0 <- exp(-tt^1.5)
cfg <- data.frame(label = c("AVG6", "AVG10", "AIC6", "J=2", "J=3", "J=4", "J=6", "J=8", "PEN8"), J = c(NA, NA, NA, 2, 3, 4, 6, 8, 8))
# PEN8: eight knots with a roughness penalty whose smoothing parameter is chosen by AIC (not the default; for comparison)
Ls <- c(4, 8, 16)
scen <- expand.grid(n = c(500, 2000), design = c("binary", "four", "cont"),
                    dep = c("indep", "clayton50", "frank50", "gumbel50"), stringsAsFactors = FALSE)
scen$family <- sub("[0-9]+$", "", scen$dep); scen$ktau <- ifelse(scen$family == "indep", 0, 0.5)
out <- list()
for (s in seq_len(nrow(scen))) {
  cont <- scen$design[s] == "cont"
  res <- mclapply(seq_len(R), function(r) {
    set.seed(900000 * s + r)
    d <- sim_data(scen$n[s], scen$family[s], scen$ktau[s], scen$design[s])
    if (cont) return(sapply(Ls, function(L)
      acg_fit(d$x, d$cause, acg_cells(d$z, L), tau, eval_times = tt)$S_T))
    p <- acg_prep(d$x, d$cause, acg_cells(d$z), tau)
    sapply(seq_len(nrow(cfg)), function(i)
      (if (is.na(cfg$J[i])) acg_fit(p = p, Jgrid = if (cfg$label[i] == "AVG10") 2:10 else 2:6, eval_times = tt,
                                    crit = if (cfg$label[i] == "AIC6") "aic" else "hq", select = cfg$label[i] == "AIC6")
       else acg_fit(p = p, J = cfg$J[i], lambda = if (cfg$label[i] == "PEN8") NULL else 0, eval_times = tt))$S_T)
  }, mc.cores = cores)
  arr <- simplify2array(res[sapply(res, is.matrix)]) - S0
  out[[s]] <- data.frame(scen[s, c("n", "design", "dep")],
                         config = if (cont) paste0("L=", Ls) else cfg$label,
                         bias1 = apply(arr, c(1, 2), mean)[4, ],
                         rmse = sqrt(colMeans(apply(arr^2, c(1, 2), mean))), row.names = NULL)
  cat(s, "/", nrow(scen), "\n")
  write.csv(do.call(rbind, out), "results/sim_sens.csv", row.names = FALSE)
}
