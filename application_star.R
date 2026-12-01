# Empirical application: pre-MELD liver waiting list, OPTN STAR file (cohort from star_cohort.R).
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)
# T = death on the list or removal as too sick, C = deceased-donor transplant, Z = ABO blood group.
# The cohort stays in data/; this script writes aggregated results only (estimates, intervals,
# counts by blood group, all far above any small-cell threshold).
# Usage: Rscript application_star.R [B] [cores]
args <- commandArgs(TRUE)
B <- if (length(args) >= 1) as.integer(args[1]) else 1000
cores <- if (length(args) >= 2) as.integer(args[2]) else 10
source("R/acg.R"); source("R/param.R"); library(survival)
d <- as.data.frame(readRDS("data/liver_cohort.rds"))
d$g4 <- d$abo
d$g3 <- factor(ifelse(d$abo %in% c("B", "AB"), "B/AB", as.character(d$abo)), levels = c("O", "A", "B/AB"))
d$era <- factor(ifelse(d$year <= 1996, "1990-1996", "1997-2002"))
tau <- 730; tt <- c(90, 180, 365, 730); tg <- seq(10, tau, by = 10)
stopifnot(min(table(d$g4, d$cause)) >= 10)                  # no small cells in any reported count

# ---- descriptives and the log-rank diagnostic --------------------------------
desc <- do.call(rbind, lapply(levels(d$g4), function(g) {
  i <- d$g4 == g
  data.frame(group = g, n = sum(i), deaths = sum(d$cause[i] == 1), transplants = sum(d$cause[i] == 2),
             censored = sum(d$cause[i] == 0),
             median_days_to_tx = unname(summary(survfit(Surv(x, cause == 2) ~ 1, d[i, ]))$table["median"]),
             G_365 = summary(survfit(Surv(x, cause > 0) ~ 1, d[i, ]), times = 365)$surv)
}))
lr <- function(ev, g) { s <- survdiff(Surv(d$x, ev) ~ g); c(chisq = s$chisq, df = length(s$n) - 1,
                                                            p = pchisq(s$chisq, length(s$n) - 1, lower.tail = FALSE)) }
tests <- rbind(death_g4 = lr(d$cause == 1, d$g4), transplant_g4 = lr(d$cause == 2, d$g4),
               death_g3 = lr(d$cause == 1, d$g3))
cx <- coxph(Surv(x, cause == 1) ~ g4 + age + sex + year, data = d)
write.csv(desc, "results/app_star_descriptives.csv", row.names = FALSE)
write.csv(signif(tests, 4), "results/app_star_logrank.csv")
capture.output(summary(cx), file = "results/app_star_cox_death.txt")

# ---- estimation with bootstrap -------------------------------------------------
boot_all <- function(dd, z, tau, times, J = NULL, ug = NULL, nb = B) {
  n <- nrow(dd)
  est <- function(i) {
    p <- acg_prep(dd$x[i], dd$cause[i], acg_cells(as.integer(z[i])), tau)
    f <- acg_fit(p = p, J = J, eval_times = times); fc <- acg_clayton(p = p, eval_times = times)
    list(f = f, v = c(km = km_naive(dd$x[i], dd$cause[i], times), acg = f$S_T, clayton = fc$S_T,
                      theta = fc$theta, J = f$J, wcl = f$w_clayton, lr_indep = 2 * (fc$loglik - f$loglik_indep),
                      lr_clayton = 2 * (f$loglik - fc$loglik)))
  }
  e0 <- est(seq_len(n))
  if (is.null(ug)) ug <- seq(e0$f$u_lo, 1, length.out = 60)
  psi <- function(f) acg_psi(f, ug) - acg_psi(f, 1)
  bs <- parallel::mclapply(seq_len(nb), function(b) { set.seed(20261120 + b)
    e <- tryCatch(est(sample.int(n, n, TRUE)), error = function(e) NULL)
    if (is.null(e)) NULL else c(e$v, psi = psi(e$f)) }, mc.cores = cores)
  bs <- do.call(cbind, bs[!sapply(bs, is.null)])
  e <- c(e0$v, psi = psi(e0$f))
  list(est = e, lo = apply(bs, 1, quantile, 0.025), hi = apply(bs, 1, quantile, 0.975),
       se = apply(bs, 1, sd), ug = ug, boot = bs, fit = e0$f, nboot = ncol(bs))
}
main <- boot_all(d, d$g4, tau, c(tt, tg), nb = B)
saveRDS(main[c("est", "lo", "hi", "se", "ug", "nboot")], "results/app_star_main.rds")
k <- length(tt); nt <- k + length(tg)
ix <- function(m) match(paste0(m, seq_len(nt)), names(main$est))
labs <- c(km = "Kaplan--Meier", acg = "Proposed", clayton = "Clayton")
tab <- do.call(rbind, lapply(names(labs), function(m) { i <- ix(m)[1:k]
  data.frame(method = labs[[m]], day = tt, estimate = main$est[i], lo = main$lo[i], hi = main$hi[i],
             se = main$se[i], row.names = NULL) }))

# parametric competitor (Weibull margins, copula chosen by likelihood), point estimate and bootstrap
xt <- pmin(d$x, tau); ct <- ifelse(d$x > tau, 0L, d$cause)       # same administrative censoring at tau
pf <- function(i) param_fit(xt[i] / 365.25, ct[i], param_Z(d$g4[i], "four"), tt / 365.25)   # years: the bounds in param.R assume unit time scale
p0 <- pf(seq_len(nrow(d)))
pb <- parallel::mclapply(seq_len(min(B, 200)), function(b) { set.seed(30261120 + b)
  tryCatch(pf(sample.int(nrow(d), nrow(d), TRUE))$S_T, error = function(e) rep(NA, k)) }, mc.cores = cores)
pb <- do.call(cbind, pb)
tab <- rbind(tab, data.frame(method = paste0("Parametric (", p0$family, ")"), day = tt, estimate = p0$S_T,
                             lo = apply(pb, 1, quantile, 0.025, na.rm = TRUE),
                             hi = apply(pb, 1, quantile, 0.975, na.rm = TRUE),
                             se = apply(pb, 1, sd, na.rm = TRUE)))
write.csv(tab, "results/app_star_main.csv", row.names = FALSE)
th <- c(main$est["theta"], main$lo["theta"], main$hi["theta"])
write.csv(data.frame(quantity = c("clayton_theta", "kendall_tau", "lr_indep_vs_clayton", "p_value",
                                  "lr_clayton_vs_sieve", "mean_J", "clayton_weight", "boot_mean_clayton_weight",
                                  "param_theta", "nboot"),
                     est = c(th[1], th[1] / (th[1] + 2), main$est["lr_indep"],
                             pchisq(main$est["lr_indep"], 1, lower.tail = FALSE), main$est["lr_clayton"],
                             main$est["J"], main$est["wcl"], mean(main$boot["wcl", ]),
                             p0$theta, main$nboot),
                     lo = c(th[2], th[2] / (th[2] + 2), rep(NA, 8)),
                     hi = c(th[3], th[3] / (th[3] + 2), rep(NA, 8))),
          "results/app_star_clayton.csv", row.names = FALSE)

# ---- figure ---------------------------------------------------------------------
kms <- summary(survfit(Surv(x, cause == 1) ~ 1, data = d), times = tg, extend = TRUE)
ia <- ix("acg")[-(1:k)]; ip <- grep("^psi", names(main$est))
pdf("output/figures/application.pdf", width = 9, height = 4)
par(mfrow = c(1, 2), mar = c(4, 4, 2, 1), cex = 0.85)
plot(tg, main$est[ia], type = "n", ylim = c(0.6, 1), xlab = "Days since listing",
     ylab = "Survival on the list", main = "(a) Latent waiting-list survival")
polygon(c(tg, rev(tg)), c(main$lo[ia], rev(main$hi[ia])), col = "grey80", border = NA)
polygon(c(tg, rev(tg)), c(kms$lower, rev(kms$upper)), col = adjustcolor("steelblue", 0.3), border = NA)
lines(tg, main$est[ia], lwd = 2); lines(tg, kms$surv, lwd = 2, col = "steelblue", lty = 2)
legend("bottomleft", c("Proposed estimator (95% bootstrap band)", "Kaplan-Meier (95% band)"), lwd = 2,
       lty = c(1, 2), col = c("black", "steelblue"), bty = "n")
yl <- range(c(main$lo[ip], main$hi[ip], -1, 1)); yl <- pmax(pmin(yl, 6), -6)
plot(main$ug, main$est[ip], type = "n", ylim = yl, xlab = "u",
     ylab = expression(psi(u) - psi(1)), main = "(b) Link function")
polygon(c(main$ug, rev(main$ug)), c(pmax(main$lo[ip], -6), rev(pmin(main$hi[ip], 6))), col = "grey80", border = NA)
lines(main$ug, main$est[ip], lwd = 2)
abline(h = 0, lty = 2, col = "steelblue", lwd = 2)
legend("topleft", c("Estimate (95% bootstrap band)", "Independent censoring"), lwd = 2, lty = c(1, 2),
       col = c("black", "steelblue"), bty = "n")
dev.off()

# ---- sensitivity ------------------------------------------------------------------
sens <- list()
for (lab in c("main: 4 groups, tau=730", "J=4", "J=8", "3 groups (B and AB merged)", "tau=365",
              "listed 1990-1996", "listed 1997-2002")) {
  dd <- d; z <- d$g4; ta <- tau; J <- NULL
  if (lab == "J=4") J <- 4; if (lab == "J=8") J <- 8
  if (lab == "3 groups (B and AB merged)") z <- d$g3; if (lab == "tau=365") ta <- 365
  if (grepl("^listed", lab)) { i <- d$era == sub("listed ", "", lab); dd <- d[i, ]; z <- d$g4[i] }
  r <- boot_all(dd, z, ta, 365, J = J, ug = 1, nb = min(B, 500))
  sens[[lab]] <- data.frame(analysis = lab, n = nrow(dd), method = unname(labs), S365 = r$est[1:3],
                            lo = r$lo[1:3], hi = r$hi[1:3], clayton_theta = r$est["theta"],
                            theta_lo = r$lo["theta"], theta_hi = r$hi["theta"], J = r$est["J"], row.names = NULL)
}
write.csv(do.call(rbind, sens), "results/app_star_sensitivity.csv", row.names = FALSE)
writeLines(capture.output(sessionInfo()), "results/sessionInfo_application_star.txt")
print(desc); print(signif(tests, 3)); print(tab, digits = 3); print(read.csv("results/app_star_clayton.csv"))
print(do.call(rbind, sens), digits = 3)
