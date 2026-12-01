# Monte Carlo check of the variance formulas (corollary on variance estimation, R/avar.R) for a link that
# is NOT of Clayton form: psi is piecewise linear in log u with a kink at u = 0.5, slope 3 above the kink
# and 0.5 below it. The knots are fixed in advance and the model is correctly specified; the shape
# constraints are inactive. Four cells of unequal size. Usage: Rscript sim_avar_nl.R [reps] [cores]
args <- commandArgs(TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 1000
cores <- if (length(args) >= 2) as.integer(args[2]) else 10
source("R/acg.R"); source("R/avar.R")
glo <- 1e-4; kn <- c(log(glo), log(0.5), 0); delta0 <- c(0.5, 3)        # slopes: below and above the kink
tau <- 1; times <- c(0.5, 1); pz <- c(0.4, 0.3, 0.2, 0.1); rate <- c(0.3, 0.7, 1.4, 2.8)

# exact generator phi(u) = int_{log u}^0 exp{-psi(e^s)} ds for a piecewise linear psi, with psi(1) = 0
mk_gen <- function(kn, delta) {
  J <- length(kn); h <- diff(kn); pk <- numeric(J); for (j in (J - 1):1) pk[j] <- pk[j + 1] - delta[j] * h[j]
  piece <- function(j, s) { a <- exp(-pk[j + 1]); z <- s - kn[j + 1]
    if (abs(delta[j]) < 1e-12) -a * z else a * expm1(-delta[j] * z) / delta[j] }
  Phi <- numeric(J); for (j in (J - 1):1) Phi[j] <- Phi[j + 1] + piece(j, kn[j])
  psi <- function(u) { s <- log(u); j <- pmin(pmax(findInterval(s, kn, rightmost.closed = TRUE), 0), J - 1)
    ifelse(j == 0, pk[1], pk[pmax(j, 1) + 1] + delta[pmax(j, 1)] * (s - kn[pmax(j, 1) + 1])) }
  phi <- function(u) { s <- log(u); j <- pmin(findInterval(s, kn, rightmost.closed = TRUE), J - 1); out <- numeric(length(u))
    lo <- j == 0; out[lo] <- Phi[1] + exp(-pk[1]) * (kn[1] - s[lo])
    for (i in seq_len(J - 1)) { m <- j == i; out[m] <- Phi[i + 1] + piece(i, s[m]) }
    out }
  inv <- function(y) { s <- numeric(length(y)); lo <- y >= Phi[1]; s[lo] <- kn[1] - (y[lo] - Phi[1]) * exp(pk[1])
    for (i in seq_len(J - 1)) { m <- !lo & y >= Phi[i + 1] & y < Phi[i]; r <- (y[m] - Phi[i + 1]) * exp(pk[i + 1])
      s[m] <- kn[i + 1] - if (abs(delta[i]) < 1e-12) r else log1p(delta[i] * r) / delta[i] }
    exp(s) }
  list(psi = psi, phi = phi, inv = inv)
}
# Archimedean sampler through Kendall's distribution (Genest and Rivest): K(w) = w - phi(w)/phi'(w)
r_arch <- function(n, g) {
  s <- runif(n); t <- runif(n); K <- function(w) w + g$phi(w) * w * exp(g$psi(w))
  lo <- rep(0, n); hi <- rep(1, n)
  for (it in 1:60) { mid <- (lo + hi) / 2; up <- K(mid) < t; lo[up] <- mid[up]; hi[!up] <- mid[!up] }
  w <- (lo + hi) / 2; f <- g$phi(w); cbind(g$inv(s * f), g$inv((1 - s) * f))
}
g0 <- mk_gen(kn, delta0)
gen <- function(n) { z <- sample(4, n, replace = TRUE, prob = pz); uv <- r_arch(n, g0)
  tt <- (-log(uv[, 1]))^(1 / 1.5); cc <- (-log(uv[, 2]) / rate[z])^(1 / 1.5); d <- runif(n, 0, 3)
  list(x = pmin(tt, cc, d), cause = ifelse(tt <= pmin(cc, d), 1L, ifelse(cc <= d, 2L, 0L)), z = z) }
one <- function(r, n) { set.seed(91123 + r); d <- gen(n)
  a <- tryCatch({ p <- acg_prep(d$x, d$cause, d$z, tau); f <- acg_fit(p = p, lambda = 0, kn = kn, eval_times = times)
    v <- acg_avar(d$x, d$cause, d$z, tau, f, times, p = p)
    c(est = c(v$slope, v$S), se = c(v$se_slope, v$se_S), naive = c(v$se_naive, NA, NA)) }, error = function(e) NULL)
  a }
if (length(args) >= 3 && args[3] == "check") {     # sampler check: Kendall's tau of a pure Clayton link
  gc <- mk_gen(c(log(1e-12), 0), 2); set.seed(1); uv <- r_arch(4000, gc)
  cat("Clayton theta = 2: Kendall tau", cor(uv[, 1], uv[, 2], method = "kendall"), "(theory 0.5)\n")
  minG <- g0$inv(g0$phi(exp(-tau^1.5)) + g0$phi(exp(-max(rate) * tau^1.5)))
  cat("smallest G_k(tau) in the design:", minG, " lower knot:", glo, "\n"); quit(save = "no")
}
truth <- c(delta0, exp(-times^1.5)); lab <- c("slope below 0.5", "slope above 0.5", paste0("S_T(", times, ")"))
res <- list()
for (n in c(1000, 4000)) {
  M <- do.call(rbind, parallel::mclapply(seq_len(reps), one, n = n, mc.cores = cores))
  est <- M[, 1:4]; se <- M[, 5:8]; nv <- M[, 9:12]
  cov <- function(s) sapply(1:4, function(j) mean(abs(est[, j] - truth[j]) <= 1.96 * s[, j], na.rm = TRUE))
  res[[length(res) + 1]] <- data.frame(n, reps = nrow(M), quantity = lab, truth, mean = colMeans(est), mc_sd = apply(est, 2, sd),
    mean_se = colMeans(se, na.rm = TRUE), mean_se_naive = c(colMeans(nv[, 1:2]), NA, NA), coverage = cov(se),
    coverage_naive = c(cov(nv)[1:2], NA, NA), row.names = NULL)
}
res <- do.call(rbind, res); write.csv(res, "results/sim_avar_nl.csv", row.names = FALSE); print(res, digits = 3, row.names = FALSE)
