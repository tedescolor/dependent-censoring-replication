# Plug-in asymptotic variances for a link in the hat-function basis with FIXED knots
# (Corollary "Variance estimation"): psi_beta(u) = sum_j beta_j B_j(log u), beta_1 = 0, constant below
# the first knot. `fit` is the output of acg_fit(..., lambda = 0) or acg_clayton on the same data.
# Returns the covariance matrix of the slopes of psi in log u (one per interval between knots; for
# two knots this is the Clayton parameter) and standard errors of S_T(times). Source acg.R first.
acg_avar <- function(x, cause, cell, tau, fit, times = NULL, p = NULL) {
  if (is.null(p)) p <- acg_prep(x, cause, cell, tau)
  n <- length(x); kn <- fit$kn; J <- length(kn); b <- fit$beta; et <- p$et; ne <- length(et); K <- p$K; q <- J - 1
  s <- log(pmin(pmax(p$Gm, exp(kn[1])), 1)); s[p$R == 0] <- 0          # clipped regressor, as in the fit
  X <- acg_hat(c(s), kn); eta <- matrix(X %*% b, ne, K); w <- p$R * exp(eta); S0 <- rowSums(w) / n
  Xa <- array(X[, -1, drop = FALSE], c(ne, K, q))                       # free coordinates 2..J
  bb <- sapply(seq_len(q), function(j) rowSums(w * Xa[, , j]) / rowSums(w)); bb <- matrix(bb, ne, q)
  cen <- Xa - aperm(array(bb, c(ne, q, K)), c(1, 3, 2))
  # u psi'(u): slope of the piece containing log G (derivative from the left), zero below the first knot
  slope <- diff(b) / diff(kn)
  dps <- matrix(c(0, slope)[findInterval(c(log(pmax(p$Gm, 1e-300))), kn, left.open = TRUE) + 1], ne, K)
  Sig <- crossprod(matrix(cen, ne * K, q) * sqrt(c(p$d))) / n
  tailH <- array(0, c(ne, K, q))
  for (j in seq_len(q)) tailH[, , j] <- apply(dps * cen[, , j] * p$d, 2, function(v) rev(cumsum(rev(v))))
  dA <- rowSums(p$d) / (n * S0)
  cumX <- apply(dps * p$d / (n * S0), 2, cumsum)
  i <- which(cause > 0 & x <= tau); k <- cell[i]; xi <- x[i]
  o <- order(cell, x); xs <- x[o]; cs <- cell[o]                        # number at risk in the cell at x_i
  Rk <- sapply(seq_along(i), function(a) sum(cs == k[a] & xs >= xi[a]))
  j1 <- findInterval(xi, et, left.open = TRUE) + 1
  is1 <- cause[i] == 1; mm <- match(xi, et)
  U <- matrix(0, length(i), q)
  for (j in seq_len(q)) {
    Gam <- ifelse(j1 <= ne, tailH[cbind(pmin(j1, ne), k, j)], 0) / Rk
    U[, j] <- ifelse(is1, cen[cbind(ifelse(is1, mm, 1), k, j)], 0) + Gam
  }
  Om <- crossprod(U) / n; Si <- solve(Sig)
  Vb <- Si %*% Om %*% Si / n                                            # covariance of beta_2..beta_J
  A <- matrix(0, q, q); h <- diff(kn)                                   # slopes = A beta_free
  for (j in seq_len(q)) { A[j, j] <- 1 / h[j]; if (j > 1) A[j, j - 1] <- -1 / h[j] }
  out <- list(slope = slope, V_slope = A %*% Vb %*% t(A), V_naive = A %*% Si %*% t(A) / n, Sigma = Sig, Omega = Om)
  out$se_slope <- sqrt(diag(out$V_slope)); out$se_naive <- sqrt(diag(out$V_naive))
  if (!is.null(times)) {
    S <- acg_surv(fit, times)
    out$S <- S; out$se_S <- sapply(seq_along(times), function(a) { t <- times[a]; jt <- findInterval(t, et)
      if (jt == 0 || is.na(S[a])) return(NA_real_)
      sg <- seq(log(S[a]), 0, length.out = 2001); Xg <- acg_hat(sg, kn); e <- exp(-drop(Xg %*% b))
      f <- Xg[, -1, drop = FALSE] * e                                    # c(u) = int b(e^s) exp{-psi(e^s)} ds
      cv <- colSums((f[-1, , drop = FALSE] + f[-nrow(f), , drop = FALSE]) / 2) * (sg[2] - sg[1])
      dt <- Si %*% (cv - colSums((bb * dA)[seq_len(jt), , drop = FALSE]))
      cumXt <- cumX[cbind(jt, k)]; before <- ifelse(j1 > 1, cumX[cbind(pmax(j1 - 1, 1), k)], 0)
      Xi <- ifelse(xi <= t, (cumXt - before) * n / Rk, 0)
      v <- ifelse(is1 & xi <= t, 1 / S0[ifelse(is1, mm, 1)], 0) + drop(U %*% dt) + Xi
      S[a] * exp(acg_psi(fit, S[a])) * sqrt(sum(v^2)) / n })
  }
  out
}
