# Monte Carlo study: coverage of percentile bootstrap intervals for S_T(t), for the
# proposed estimator and for the Clayton fit (same resamples).
# Usage: Rscript sim_boot.R [R] [B] [cores]
args <- commandArgs(TRUE)
R <- if (length(args) >= 1) as.integer(args[1]) else 1000
B <- if (length(args) >= 2) as.integer(args[2]) else 300
cores <- if (length(args) >= 3) as.integer(args[3]) else 10
extra <- length(args) >= 4 && args[4] == "extra"   # weak binary and continuous designs
source("R/acg.R"); source("R/dgp.R"); library(parallel)
tau <- 1; tt <- c(0.25, 0.5, 0.75, 1); S0 <- exp(-tt^1.5); k <- length(tt)
scen <- expand.grid(n = c(500, 2000), design = c("binary", "four"),
                    dep = c("indep", "clayton50", "frank50", "gumbel50"), stringsAsFactors = FALSE)
if (extra) scen <- expand.grid(n = c(500, 2000), design = c("binary_weak", "cont"),
                               dep = c("indep", "clayton50", "frank50"), stringsAsFactors = FALSE)
outfile <- if (extra) "results/sim_boot_extra.csv" else "results/sim_boot.csv"
scen$family <- sub("[0-9]+$", "", scen$dep)
scen$ktau <- ifelse(scen$family == "indep", 0, 0.5)
both <- function(x, cause, z) {
  p <- acg_prep(x, cause, acg_cells(z, if (is.numeric(z) && length(unique(z)) > 10) acg_bins(length(z)) else NULL), tau)
  c(acg_fit(p = p, eval_times = tt)$S_T, acg_clayton(p = p, eval_times = tt)$S_T)
}
out <- vector("list", nrow(scen))
for (s in seq_len(nrow(scen))) {
  t0 <- Sys.time()
  res <- mclapply(seq_len(R), function(r) {
    set.seed(500000 * s + r)
    d <- sim_data(scen$n[s], scen$family[s], scen$ktau[s], scen$design[s]); n <- length(d$x)
    est <- tryCatch(both(d$x, d$cause, d$z), error = function(e) NULL)
    if (is.null(est)) return(NULL)
    bs <- matrix(NA_real_, 2 * k, B)
    for (b in seq_len(B)) { i <- sample.int(n, n, replace = TRUE)
      v <- tryCatch(both(d$x[i], d$cause[i], d$z[i]), error = function(e) NULL)
      if (!is.null(v)) bs[, b] <- v }
    q <- apply(bs, 1, quantile, c(0.025, 0.975), na.rm = TRUE)
    rbind(cover = q[1, ] <= rep(S0, 2) & rep(S0, 2) <= q[2, ], len = q[2, ] - q[1, ],
          se = apply(bs, 1, sd, na.rm = TRUE), est = est)
  }, mc.cores = cores)
  res <- res[sapply(res, is.matrix)]
  arr <- simplify2array(res)
  out[[s]] <- data.frame(scen[s, ], method = rep(c("acg", "clayton"), each = k), t = tt,
                         coverage = rowMeans(arr["cover", , ]), length = rowMeans(arr["len", , ]),
                         boot_se = rowMeans(arr["se", , ]), mc_sd = apply(arr["est", , ], 1, sd),
                         reps = length(res), B = B, row.names = NULL)
  cat(sprintf("%2d/%d %-8s %-10s n=%5d  %.0fs\n", s, nrow(scen), scen$design[s], scen$dep[s],
              scen$n[s], as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  write.csv(do.call(rbind, out), outfile, row.names = FALSE)
}
