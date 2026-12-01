# Comparison with the semiparametric estimator of Deresa and Van Keilegom (2024) on the
# first R data sets of selected scenarios of sim_main.R and sim_robust.R (same seeds, so the
# data sets are identical); the other estimators are recomputed on the same data.
# Usage: Rscript sim_semipar.R [R] [cores]
# With the environment variable DEPCENS_VARIANT=lnorm it uses the first R data sets of
# sim_lnorm.R instead (four groups, n = 500 and 2000) and writes results/sim_semipar_lnorm.csv.
# With DEPCENS_REFIT_ACG=1 the semiparametric fits are not repeated: only the rows of the proposed estimator
# in the existing result file are recomputed, on the same data sets (used after a change of the estimator).
args <- commandArgs(TRUE)
R <- if (length(args) >= 1) as.integer(args[1]) else 200
cores <- if (length(args) >= 2) as.integer(args[2]) else 10
source("R/acg.R"); source("R/dgp.R"); source("R/param.R"); source("R/semipar.R"); library(parallel)
tau <- 1; tt <- c(0.25, 0.5, 0.75, 1)
main <- expand.grid(n = c(500, 1000, 2000, 4000), design = c("binary", "binary_weak", "four", "cont"),
                    dep = c("indep", "clayton25", "clayton50", "frank50", "gumbel50", "frankm25"), stringsAsFactors = FALSE)
cases <- c("gauss", "joe", "flex_clayton", "flex_frank", "viol_T", "viol_cop", "heavy", "heavy_frank")
rob <- merge(expand.grid(n = c(250, 500, 2000), design = c("binary", "four"), stringsAsFactors = FALSE),
             data.frame(case = cases, stringsAsFactors = FALSE), by = NULL)
rob <- rob[rob$n != 250 | rob$case %in% c("heavy", "heavy_frank"), ]
rob <- rob[order(rob$case, rob$design, rob$n), ]; rownames(rob) <- NULL
todo <- rbind(
  data.frame(src = "main", n = rep(c(500, 2000), 4), design = "four",
             dep = rep(c("indep", "clayton50", "frank50", "gumbel50"), each = 2), stringsAsFactors = FALSE),
  data.frame(src = "robust", n = rep(c(500, 2000), 2), design = "four",
             dep = rep(c("flex_clayton", "flex_frank"), each = 2), stringsAsFactors = FALSE))
variant <- Sys.getenv("DEPCENS_VARIANT", "")
lnsc <- expand.grid(n = c(500, 1000, 2000, 4000),
                    dep = c("indep", "clayton25", "clayton50", "frank50", "gumbel50", "frankm25"), stringsAsFactors = FALSE)
if (variant == "lnorm") todo <- data.frame(src = "lnorm", n = rep(c(500, 2000), 4), design = "four",
  dep = rep(c("indep", "clayton50", "frank50", "gumbel50"), each = 2), stringsAsFactors = FALSE)
todo$s <- if (variant == "lnorm") match(paste(todo$n, todo$dep), paste(lnsc$n, lnsc$dep)) else ifelse(todo$src == "main",
  match(paste(todo$n, todo$design, todo$dep), paste(main$n, main$design, main$dep)),
  match(paste(todo$n, todo$design, todo$dep), paste(rob$n, rob$design, rob$case)))
gen <- function(sc, r) {
  if (sc$src == "main") { set.seed(100000 * sc$s + r)
    fam <- sub("m?[0-9]+$", "", sc$dep); kt <- if (fam == "indep") 0 else 0.5
    d <- sim_data(sc$n, fam, kt, sc$design); d$S0 <- exp(-tt^1.5)
  } else if (sc$src == "lnorm") { set.seed(500000 * sc$s + r)
    fam <- sub("m?[0-9]+$", "", sc$dep); kt <- if (fam == "indep") 0 else 0.5
    d <- sim_data2(sc$n, fam, kt, sc$design, "lnorm"); d$S0 <- d$S_T(tt)
  } else { set.seed(300000 * sc$s + r)
    fam <- sub("^flex_", "", sc$dep)
    d <- sim_data2(sc$n, fam, 0.5, sc$design, "flex", "none"); d$S0 <- d$S_T(tt) }
  d
}
outfile <- if (variant == "lnorm") "results/sim_semipar_lnorm.csv" else "results/sim_semipar.csv"
if (Sys.getenv("DEPCENS_REFIT_ACG", "") == "1") {
  old <- read.csv(outfile); stopifnot(all(old$reps == R))            # no data set was dropped, so the sets coincide
  for (i in seq_len(nrow(todo))) { sc <- todo[i, ]
    res <- mclapply(seq_len(R), function(r) { d <- gen(sc, r)
      acg_fit(d$x, d$cause, acg_cells(d$z), tau, eval_times = tt)$S_T - d$S0 }, mc.cores = cores)
    E <- do.call(cbind, res); stopifnot(ncol(E) == R)
    j <- old$n == sc$n & old$design == sc$design & old$dep == sc$dep & old$method == "acg"; stopifnot(sum(j) == length(tt), all(old$t[j] == tt))
    old$bias[j] <- rowMeans(E); old$rmse[j] <- sqrt(rowMeans(E^2)); cat(i, "/", nrow(todo), "\n")
  }
  write.csv(old, outfile, row.names = FALSE); quit(save = "no")
}
out <- list()
for (i in seq_len(nrow(todo))) {
  sc <- todo[i, ]; t0 <- Sys.time()
  res <- mclapply(seq_len(R), function(r) tryCatch({
    d <- gen(sc, r); p <- acg_prep(d$x, d$cause, acg_cells(d$z), tau)
    sp <- semipar_fit(d$x, d$cause, d$z, sc$design, tt)
    S <- cbind(km = km_naive(d$x, d$cause, tt), acg = acg_fit(p = p, eval_times = tt)$S_T,
               clayton = acg_clayton(p = p, eval_times = tt)$S_T,
               param = param_fit(d$x, d$cause, param_Z(d$z, sc$design), tt)$S_T, semipar = sp$S_T)
    list(E = S - d$S0, cop = sp$cop)
  }, error = function(e) NULL), mc.cores = cores)
  ok <- sapply(res, is.list); res <- res[ok]
  arr <- simplify2array(lapply(res, `[[`, "E"))
  out[[i]] <- data.frame(sc[, c("n", "design", "dep")], method = rep(dimnames(arr)[[2]], each = length(tt)), t = tt,
    bias = c(apply(arr, c(1, 2), mean)), rmse = c(sqrt(apply(arr^2, c(1, 2), mean))), reps = length(res),
    cop_frank = mean(sapply(res, `[[`, "cop") == "Frank"), cop_gumbel = mean(sapply(res, `[[`, "cop") == "Gumbel"), row.names = NULL)
  cat(sprintf("%2d/%d %-13s n=%4d %.0fs\n", i, nrow(todo), sc$dep, sc$n, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  write.csv(do.call(rbind, out), outfile, row.names = FALSE)
}
