# Monte Carlo check of the asymptotic variances in the stratified model with a common Clayton link
# (theorem "Stratified model with a common link"): plug-in standard errors of theta-hat, of the
# survival function of each stratum, of the standardised survival function, and the plug-in
# correlation between the survival estimators of two strata, against their Monte Carlo counterparts.
# Usage: Rscript sim_avar_strat.R [reps] [cores]
args <- commandArgs(TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 1000
cores <- if (length(args) >= 2) as.integer(args[2]) else 10
source("R/dgp.R"); source("R/acg.R"); source("R/acg_strat.R")

rho <- c(0.5, 0.3, 0.2)            # stratum proportions
scl <- c(1, 0.8, 1.25)             # time scale of the stratum: S_T(t | w) = exp{-(t / scl_w)^1.5}
tau <- 1.2; times <- c(0.5, 1)
# Fixed basis b(u) = log max(u, gstar), with gstar below the smallest G_kw(tau) of the design (0.0009),
# so that the Clayton link is correctly specified on the whole range of the regressor. The fit and the
# plug-in variances use this same basis and its derivative.
gstar <- 1e-4

# three strata; within each, the four-group design of sim_data with all times multiplied by scl_w
sim_strat <- function(n, family, ktau = 0.5) {
  w <- sample(seq_along(rho), n, replace = TRUE, prob = rho)
  d <- sim_data(n, family, ktau, "four")
  list(x = d$x * scl[w], cause = d$cause, z = d$z, w = w)
}

# plug-in variances for the common Clayton link psi(u) = theta log u
acgs_clayton_avar <- function(x, cause, cell, stratum, tau, times) {
  n <- length(x); m <- max(stratum); nw <- tabulate(stratum, m); rh <- nw / n
  ps <- lapply(seq_len(m), function(r) { i <- stratum == r; acg_prep(x[i], cause[i], cell[i], tau) })
  names(ps) <- seq_len(m)
  f <- acgs_clayton(ps, eval_times = times, u_lo = gstar); th <- f$theta; S <- f$S_T          # times x strata
  # per stratum: score kernel u_i of every exit before tau, and what the baseline kernel needs
  B <- lapply(seq_len(m), function(r) {
    p <- ps[[r]]; i <- which(stratum == r); xr <- x[i]; cr <- cause[i]; kr <- cell[i]; et <- p$et; ne <- length(et)
    lG <- log(pmax(p$Gm, gstar)); lG[p$R == 0] <- 0; w <- p$R * exp(th * lG)
    dps <- th * (p$Gm > gstar)                               # u psi'(u): theta above gstar, zero below
    S0 <- rowSums(w) / nw[r]; bb <- rowSums(w * lG) / rowSums(w); cen <- lG - bb
    tailH <- apply(dps * cen * p$d, 2, function(v) rev(cumsum(rev(v))))
    dA <- rowSums(p$d) / (nw[r] * S0)
    cumX <- apply(dps * p$d / (nw[r] * S0), 2, cumsum)
    e <- which(cr > 0 & xr <= tau); k <- kr[e]; xi <- xr[e]
    Rk <- sapply(seq_along(e), function(j) sum(kr == k[j] & xr >= xi[j]))
    j1 <- findInterval(xi, et, left.open = TRUE) + 1
    Gam <- ifelse(j1 <= ne, tailH[cbind(pmin(j1, ne), k)], 0) / Rk
    is1 <- cr[e] == 1; mm <- match(xi, et)
    u <- ifelse(is1, cen[cbind(ifelse(is1, mm, 1), k)], 0) + Gam
    list(et = et, S0 = S0, bb = bb, dA = dA, cumX = cumX, k = k, xi = xi, Rk = Rk, j1 = j1, is1 = is1,
         mm = mm, u = u, sig = sum(p$d * cen^2))
  })
  Sig <- sum(sapply(B, `[[`, "sig")) / n
  u <- unlist(lapply(B, `[[`, "u")); own <- rep(seq_len(m), sapply(B, function(b) length(b$u)))
  Om <- sum(u^2) / n
  cfun <- function(uu) integrate(function(s) pmax(s, log(gstar)) * exp(-th * pmax(s, log(gstar))), log(uu), 0)$value
  # kernel of sqrt(n){S_w-hat(t) - S_w(t)} / f_w(t) for every exit: baseline part (own stratum) + link part
  kern <- function(r, a) { b <- B[[r]]; t <- times[a]; jt <- findInterval(t, b$et)
    dt <- (cfun(S[a, r]) - sum((b$bb * b$dA)[seq_len(jt)])) / Sig
    cumXt <- b$cumX[cbind(jt, b$k)]; before <- ifelse(b$j1 > 1, b$cumX[cbind(pmax(b$j1 - 1, 1), b$k)], 0)
    Xi <- ifelse(b$xi <= t, (cumXt - before) * nw[r] / b$Rk, 0)
    base <- ifelse(b$is1 & b$xi <= t, 1 / b$S0[ifelse(b$is1, b$mm, 1)], 0) + Xi
    v <- dt * u; v[own == r] <- v[own == r] + base / rh[r]; v }
  fw <- S * pmax(S, gstar)^th
  V <- lapply(seq_along(times), function(a) sapply(seq_len(m), function(r) fw[a, r] * kern(r, a)))  # exits x strata
  se_S <- t(sapply(V, function(v) sqrt(colSums(v^2)) / n))                                         # times x strata
  Sbar <- drop(S %*% rh)
  se_bar <- sapply(seq_along(times), function(a)
    sqrt(sum(drop(V[[a]] %*% rh)^2) / n^2 + sum(rh * (S[a, ] - Sbar[a])^2) / n))
  a <- length(times); cor12 <- sum(V[[a]][, 1] * V[[a]][, 2]) / n^2 / (se_S[a, 1] * se_S[a, 2])
  list(theta = th, se = sqrt(Om / n) / Sig, S = S, se_S = se_S, Sbar = Sbar, se_bar = se_bar, cor12 = cor12)
}

one <- function(r, n, family) {
  set.seed(81122 + r); d <- sim_strat(n, family)
  a <- tryCatch(acgs_clayton_avar(d$x, d$cause, d$z, d$w, tau, times), error = function(e) NULL)
  if (is.null(a)) return(NULL)
  c(theta = a$theta, se = a$se, S = c(a$S), seS = c(a$se_S), Sbar = a$Sbar, sebar = a$se_bar, cor12 = a$cor12)
}
summarise <- function(M, family, n) {
  th0 <- if (family == "indep") 0 else kendall_to_theta(family, 0.5)
  Strue <- sapply(scl, function(s) exp(-(times / s)^1.5)); barTrue <- drop(Strue %*% rho)
  lab <- c("theta", paste0("S(", rep(times, length(scl)), " | w=", rep(seq_along(scl), each = length(times)), ")"),
           paste0("S_std(", times, ")"))
  est <- M[, c("theta", paste0("S", 1:6), paste0("Sbar", 1:2))]
  se <- M[, c("se", paste0("seS", 1:6), paste0("sebar", 1:2))]
  truth <- c(th0, c(Strue), barTrue)
  out <- data.frame(family, n, reps = nrow(M), quantity = lab, truth = truth, mean = colMeans(est),
    mc_sd = apply(est, 2, sd), mean_se = colMeans(se, na.rm = TRUE),
    coverage = sapply(seq_along(truth), function(j) mean(abs(est[, j] - truth[j]) <= 1.96 * se[, j], na.rm = TRUE)))
  # correlation between the estimators of strata 1 and 2 at the last time point
  out <- rbind(out, data.frame(family, n, reps = nrow(M), quantity = "cor{S(1 | w=1), S(1 | w=2)}", truth = NA,
    mean = NA, mc_sd = cor(M[, "S2"], M[, "S4"]), mean_se = mean(M[, "cor12"], na.rm = TRUE), coverage = NA))
  rownames(out) <- NULL; out
}
res <- list()
for (family in c("clayton", "indep")) for (n in c(1500, 6000)) {
  M <- do.call(rbind, parallel::mclapply(seq_len(reps), one, n = n, family = family, mc.cores = cores))
  res[[length(res) + 1]] <- summarise(M, family, n)
}
res <- do.call(rbind, res); write.csv(res, "results/sim_avar_strat.csv", row.names = FALSE)
print(res, digits = 3, row.names = FALSE)
