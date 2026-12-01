# The estimator covered by the consistency theorem against the default one.
# Theory version: slopes of psi in log u bounded above by B, and J_n = ceiling(n^(1/5)) + 1 (5 to 7) knots equally
# spaced in log u on [log g_*, 0], fixed in advance, so that the largest gap, -log(g_*)/(J_n - 1), tends
# to zero as the sieve assumption requires; no penalty.
# Default: knots at sample quantiles with a data-dependent lower end, no upper bound on the slopes, average over
# 2..6 knots.
# Same scenarios and seeds as sim_main.R (binary and four-group designs), so the data sets are the same
# and the default fit reproduces the main table. Usage: Rscript sim_bounded.R [R] [cores]
args <- commandArgs(TRUE)
R <- if (length(args) >= 1) as.integer(args[1]) else 1000
cores <- if (length(args) >= 2) as.integer(args[2]) else 10
source("R/acg.R"); source("R/dgp.R"); library(parallel)
tau <- 1; tt <- c(0.25, 0.5, 0.75, 1)
gstar <- 0.005; B <- 10                       # g_* is below the smallest G_k(tau) of every scenario
scen <- expand.grid(n = c(500, 1000, 2000, 4000),
                    design = c("binary", "binary_weak", "four", "cont"),
                    dep = c("indep", "clayton25", "clayton50", "frank50", "gumbel50", "frankm25"),
                    stringsAsFactors = FALSE)                      # the grid of sim_main.R, for the seeds
scen$family <- sub("m?[0-9]+$", "", scen$dep)
scen$ktau <- c(indep = 0, clayton25 = 0.25, clayton50 = 0.5, frank50 = 0.5, gumbel50 = 0.5, frankm25 = -0.25)[scen$dep]
todo <- which(scen$design %in% c("binary", "four"))
one <- function(n, family, ktau, design) {
  d <- sim_data(n, family, ktau, design); p <- acg_prep(d$x, d$cause, acg_cells(d$z), tau)
  f0 <- acg_fit(p = p, eval_times = tt)
  f1 <- acg_fit(p = p, eval_times = tt, kn = seq(log(gstar), 0, length.out = ceiling(n^(1 / 5)) + 1), smax = B)
  sl <- function(f) max(diff(f$beta) / diff(f$kn))
  list(S = cbind(default = f0$S_T, theory = f1$S_T), slope = c(sl(f0), sl(f1)), minG = min(p$Gm[p$R > 0]))
}
S0 <- exp(-tt^1.5); out <- list()
if (length(args) >= 3 && args[3] == "check") todo <- integer(0)
for (s in todo) {
  res <- mclapply(seq_len(R), function(r) { set.seed(100000 * s + r)
    tryCatch(one(scen$n[s], scen$family[s], scen$ktau[s], scen$design[s]), error = function(e) NULL) }, mc.cores = cores)
  res <- res[sapply(res, is.list)]
  arr <- simplify2array(lapply(res, `[[`, "S")); err <- arr - S0; sl <- sapply(res, `[[`, "slope")
  out[[length(out) + 1]] <- data.frame(scen[s, c("n", "design", "dep")], method = rep(c("default", "theory"), each = length(tt)),
    t = tt, bias = c(apply(err, c(1, 2), mean)), rmse = c(sqrt(apply(err^2, c(1, 2), mean))), reps = length(res),
    mean_abs_diff = rep(rowMeans(abs(arr[, 1, ] - arr[, 2, ])), 2), max_abs_diff = max(abs(arr[, 1, ] - arr[, 2, ])),
    bound_active = mean(sl[2, ] > B - 1e-6), default_slope_above_B = mean(sl[1, ] > B),
    below_gstar = mean(sapply(res, `[[`, "minG") < gstar), J_theory = ceiling(scen$n[s]^(1 / 5)) + 1, row.names = NULL)
  cat(sprintf("%-8s %-10s n=%5d done\n", scen$design[s], scen$dep[s], scen$n[s]))
  write.csv(do.call(rbind, out), "results/sim_bounded.csv", row.names = FALSE)
}

# Check of where the slope bound is attained (third argument "check"): Clayton, tau_K = 0.5, four groups, n = 2000,
# first 200 seeds. For each sample: the pieces of the grid on which the slope is at the bound, the number of events of
# interest whose regressor falls in those pieces, and the change in the estimate of S_T when the bound is raised to 100.
if (length(args) >= 3 && args[3] == "check") {
  kn <- seq(log(gstar), 0, length.out = 7)
  ck <- do.call(rbind, mclapply(1:200, function(r) { set.seed(r); d <- sim_data(2000, "clayton", 0.5, "four")
    p <- acg_prep(d$x, d$cause, acg_cells(d$z), tau); f <- acg_fit(p = p, kn = kn, smax = B, eval_times = tt)
    f2 <- acg_fit(p = p, kn = kn, smax = 100, eval_times = tt); w <- which(diff(f$beta) / diff(kn) > B - 1e-6)
    cnt <- table(cut(log(pmax(rep(p$Gm[p$R > 0], p$d[p$R > 0]), gstar)), kn, include.lowest = TRUE))
    data.frame(seed = r, at_bound = length(w) > 0, lowest_piece = if (length(w)) min(w) else NA,
               events_in_pieces = if (length(w)) sum(cnt[w]) else NA, events = sum(p$d), change_S = max(abs(f$S_T - f2$S_T))) }, mc.cores = cores))
  write.csv(ck, "results/sim_bounded_check.csv", row.names = FALSE)
}
