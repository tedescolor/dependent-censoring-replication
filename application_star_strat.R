# Stratified application: pre-MELD liver waiting list, OPTN STAR file (cohort from star_cohort.R).
# T = death on the list or removal as too sick, C = deceased-donor transplant, Z = ABO blood group,
# W = primary diagnosis at listing (five groups). Candidates with no reported diagnosis (mostly listed before
# 1997) are described, left out of the main analysis and brought back as a sixth stratum in the sensitivity
# analysis. The exclusion holds within the strata; the generator is common to the strata (acg_strat.R) or
# specific to each stratum (acg.R, by stratum).
# The cohort stays in data/; this script writes aggregated results only (estimates, intervals and
# counts by stratum, with every stratum x blood group x outcome cell checked to be at least 10).
# Usage: Rscript application_star_strat.R [B] [cores]
args <- commandArgs(TRUE)
B <- if (length(args) >= 1) as.integer(args[1]) else 1000
cores <- if (length(args) >= 2) as.integer(args[2]) else 10
source("R/acg.R"); source("R/acg_strat.R"); source("R/avar.R"); library(survival)
d <- as.data.frame(readRDS("data/liver_cohort.rds"))
g <- as.integer(d$dgn); g[is.na(g)] <- 0L                   # 0: diagnosis not reported (mostly before 1997)
d$dg <- factor(ifelse(g == 0, "Not reported", ifelse(g >= 4100 & g <= 4110, "Acute liver failure",
                ifelse(g %in% c(4204, 4206, 4593), "Hepatitis C",
                ifelse(g %in% 4215:4219, "Alcohol",
                ifelse(g == 4220 | (g >= 4230 & g <= 4245), "Cholestatic", "Other"))))),
               levels = c("Acute liver failure", "Hepatitis C", "Alcohol", "Cholestatic", "Other", "Not reported"))
d$ag <- cut(d$age, c(17, 44, 54, 64, Inf), labels = c("18-44", "45-54", "55-64", "65+"))
d$s1 <- factor(ifelse(as.integer(d$stat) %in% c(6010, 6011, 6012), "Status 1", "Other status"))
d$era <- factor(ifelse(d$year <= 1996, "1990-1996", "1997-2002"))
tau <- 730; tt <- c(365, 730); tg <- seq(10, tau, by = 10); ev <- c(tt, tg)
stopifnot(min(table(d$dg, d$abo, d$cause)) >= 10)

# ---- descriptives and log-rank diagnostics within strata ------------------------
desc <- do.call(rbind, lapply(levels(d$dg), function(s) { i <- d$dg == s
  lr <- survdiff(Surv(x, cause == 1) ~ abo, d[i, ])
  data.frame(stratum = s, n = sum(i), deaths = sum(d$cause[i] == 1), transplants = sum(d$cause[i] == 2),
             censored = sum(d$cause[i] == 0), status1_share = mean(d$s1[i] == "Status 1"),
             share_1990_1996 = mean(d$era[i] == "1990-1996"),
             median_days_to_tx = unname(summary(survfit(Surv(x, cause == 2) ~ 1, d[i, ]))$table["median"]),
             logrank_death_abo = lr$chisq, p = pchisq(lr$chisq, 3, lower.tail = FALSE)) }))
write.csv(desc, "results/app_strat_desc.csv", row.names = FALSE)
dall <- d                                                   # all candidates, six strata (sensitivity)
d <- droplevels(d[d$dg != "Not reported", ])                # main analysis: reported diagnosis, five strata
stopifnot(min(table(d$dg, d$abo, d$cause)) >= 10, min(table(d$ag, d$abo, d$cause)) >= 10,
          min(table(d$s1, d$abo, d$cause)) >= 10, min(table(d$era)) >= 10)
write.csv(data.frame(cohort = c("All candidates", "Reported diagnosis"), n = c(nrow(dall), nrow(d)),
                     deaths = c(sum(dall$cause == 1), sum(d$cause == 1)),
                     transplants = c(sum(dall$cause == 2), sum(d$cause == 2)),
                     share_1990_1996 = c(mean(dall$era == "1990-1996"), mean(d$era == "1990-1996"))),
          "results/app_strat_cohort.csv", row.names = FALSE)
# blood groups in the main cohort: counts, median time to transplant, log-rank of transplant across groups
abo <- do.call(rbind, lapply(levels(d$abo), function(z) { i <- d$abo == z
  data.frame(abo = z, n = sum(i), deaths = sum(d$cause[i] == 1), transplants = sum(d$cause[i] == 2),
             median_days_to_tx = unname(summary(survfit(Surv(x, cause == 2) ~ 1, d[i, ]))$table["median"])) }))
abo$logrank_tx_abo <- survdiff(Surv(x, cause == 2) ~ abo, d)$chisq
abo$logrank_death_abo_unstratified <- survdiff(Surv(x, cause == 1) ~ abo, d)$chisq
stopifnot(min(abo$deaths, abo$transplants) >= 10)
write.csv(abo, "results/app_strat_abo.csv", row.names = FALSE)
slr <- survdiff(Surv(x, cause == 1) ~ abo + strata(dg), d)
write.csv(data.frame(test = "stratified log-rank of death by ABO", chisq = slr$chisq, df = 3,
                     p = pchisq(slr$chisq, 3, lower.tail = FALSE)), "results/app_strat_logrank.csv", row.names = FALSE)

# ---- estimation -------------------------------------------------------------------
# one call: common-generator fit, separate fits and Kaplan-Meier, by stratum and standardised
est <- function(i, strat, J = NULL, times = ev, sep = TRUE, ug = NULL) {
  x <- d$x[i]; ca <- d$cause[i]; z <- as.integer(d$abo[i]); s <- droplevels(strat[i]); L <- levels(s)
  w <- as.numeric(table(s)) / length(s)
  ps <- acgs_prep(x, ca, z, s, tau)
  f <- acgs_fit(ps, J = J, eval_times = times); fc <- acgs_clayton(ps, eval_times = times)
  km <- sapply(L, function(l) km_naive(x[s == l], ca[s == l], times))
  out <- list(com = f$S_T, km = km, com_std = drop(f$S_T %*% w), km_std = drop(km %*% w),
              cla_std = drop(fc$S_T %*% w),
              par = c(theta = fc$theta, J = f$J, wcl = f$w_clayton, ll_indep = f$loglik_indep,
                      ll_cla = fc$loglik, ll_sieve = f$loglik))
  if (sep) {
    fs <- lapply(ps, function(p) list(f = acg_fit(p = p, J = J, eval_times = times), c = acg_clayton(p = p)))
    out$sep <- sapply(fs, function(a) a$f$S_T); out$sep_std <- drop(out$sep %*% w)
    out$theta_sep <- sapply(fs, function(a) a$c$theta)
    out$par <- c(out$par, ll_cla_sep = sum(sapply(fs, function(a) a$c$loglik)),
                 ll_sieve_sep = sum(sapply(fs, function(a) a$f$loglik)))
  }
  if (!is.null(ug)) out$psi <- acg_psi(f, ug) - acg_psi(f, 1)
  out$u_lo <- f$u_lo; out
}
boot <- function(strat, nb, seed, ...) {
  n <- nrow(d); e0 <- est(seq_len(n), strat, ...)
  bs <- parallel::mclapply(seq_len(nb), function(b) { set.seed(seed + b)
    tryCatch(unlist(est(sample.int(n, n, TRUE), strat, ...)), error = function(e) NULL) }, mc.cores = cores)
  bs <- do.call(cbind, bs[!sapply(bs, is.null)]); v <- unlist(e0)
  list(e0 = e0, est = v, lo = apply(bs, 1, quantile, 0.025), hi = apply(bs, 1, quantile, 0.975),
       boot = bs, nboot = ncol(bs))
}
u0 <- est(seq_len(nrow(d)), d$dg, times = tt, sep = FALSE)$u_lo; ug <- seq(u0, 1, length.out = 60)
m <- boot(d$dg, B, 40261121, ug = ug)
L <- levels(d$dg); nt <- length(ev); k <- length(tt)
pick <- function(block, col = NULL) {            # rows of unlist(est) for a block (matrix blocks by column)
  nm <- names(m$est); i <- which(startsWith(nm, block) & !startsWith(nm, paste0(block, "_")))
  if (is.null(col)) i else i[(col - 1) * nt + seq_len(nt)]
}
row <- function(i, lab, s) data.frame(stratum = s, method = lab, day = ev, estimate = m$est[i], lo = m$lo[i],
                                      hi = m$hi[i], row.names = NULL)
tab <- do.call(rbind, c(lapply(seq_along(L), function(j) rbind(
  row(pick("km", j), "Kaplan--Meier", L[j]), row(pick("com", j), "Proposed, common generator", L[j]),
  row(pick("sep", j), "Proposed, separate generators", L[j]))),
  list(row(pick("km_std"), "Kaplan--Meier", "All (standardised)"),
       row(pick("com_std"), "Proposed, common generator", "All (standardised)"),
       row(pick("sep_std"), "Proposed, separate generators", "All (standardised)"),
       row(pick("cla_std"), "Clayton, common", "All (standardised)"))))
mt <- tab[tab$day %in% tt, ]; write.csv(mt[!duplicated(mt[, c("stratum", "method", "day")]), ], "results/app_strat_main.csv", row.names = FALSE)
saveRDS(list(curves = tab, ug = ug, psi = data.frame(u = ug, est = m$est[pick("psi")], lo = m$lo[pick("psi")],
                                                     hi = m$hi[pick("psi")])), "results/app_strat_curves.rds")

# difference Kaplan-Meier minus proposed (common generator), with bootstrap intervals
dif <- do.call(rbind, lapply(c(seq_along(L), 0), function(j) {
  a <- if (j) pick("km", j)[1:k] else pick("km_std")[1:k]; b <- if (j) pick("com", j)[1:k] else pick("com_std")[1:k]
  bd <- m$boot[a, , drop = FALSE] - m$boot[b, , drop = FALSE]
  data.frame(stratum = if (j) L[j] else "All (standardised)", day = tt, km_minus_proposed = m$est[a] - m$est[b],
             lo = apply(bd, 1, quantile, 0.025), hi = apply(bd, 1, quantile, 0.975), row.names = NULL) }))
write.csv(dif, "results/app_strat_diff.csv", row.names = FALSE)

# dependence: common and stratum-specific Clayton parameters, likelihood ratio statistics
p <- function(nm) m$est[paste0("par.", nm)]
ts <- which(startsWith(names(m$est), "theta_sep"))
th <- rbind(data.frame(stratum = "Common", theta = p("theta"), lo = m$lo["par.theta"], hi = m$hi["par.theta"]),
            data.frame(stratum = L, theta = m$est[ts], lo = m$lo[ts], hi = m$hi[ts]))
th$kendall_tau <- th$theta / (th$theta + 2)
write.csv(th, "results/app_strat_theta.csv", row.names = FALSE)
lrs <- c(indep_vs_common_clayton = 2 * (p("ll_cla") - p("ll_indep")),
         common_clayton_vs_common_sieve = 2 * (p("ll_sieve") - p("ll_cla")),
         common_vs_separate_clayton = 2 * (p("ll_cla_sep") - p("ll_cla")))
write.csv(data.frame(statistic = names(lrs), value = lrs, df = c(1, NA, length(L) - 1),
                     p_nominal = c(pchisq(lrs[1], 1, lower.tail = FALSE), NA,
                                   pchisq(lrs[3], length(L) - 1, lower.tail = FALSE)),
                     mean_J = p("J"), clayton_weight = p("wcl"),
                     boot_mean_clayton_weight = mean(m$boot["par.wcl", ]), nboot = m$nboot),
          "results/app_strat_tests.csv", row.names = FALSE)

# Wald test of a common Clayton parameter across strata (corollary on tests, part iii): stratum-specific
# estimates with standard errors that account for the estimated regressor (R/avar.R). The lower knot is
# fixed in advance at u = 0.01, below the overall survival of every cell, as the fixed-knot theorem requires.
ulo <- 0.01
wald <- do.call(rbind, lapply(L, function(l) { i <- d$dg == l; x <- d$x[i]; ca <- d$cause[i]; z <- as.integer(d$abo[i])
  p <- acg_prep(x, ca, z, tau); stopifnot(min(p$Gm[p$R > 0]) > ulo)
  f <- acg_clayton(p = p, u_lo = ulo); a <- acg_avar(x, ca, z, tau, f)
  data.frame(stratum = l, theta = a$slope, se = a$se_slope, se_naive = a$se_naive) }))
pw <- 1 / wald$se^2; tw <- sum(pw * wald$theta) / sum(pw); Q <- sum(pw * (wald$theta - tw)^2)
wald <- rbind(wald, data.frame(stratum = "Pooled (precision-weighted)", theta = tw, se = sqrt(1 / sum(pw)), se_naive = NA))
wald$Q <- Q; wald$df <- length(L) - 1; wald$p <- pchisq(Q, length(L) - 1, lower.tail = FALSE)
write.csv(wald, "results/app_strat_wald.csv", row.names = FALSE)

# ---- figure: drawn by make_figures.R from results/app_strat_curves.rds -----------------

# ---- sensitivity: other stratifications and settings (common generator) ---------------
sens <- list()
add <- function(lab, r, nstr) {
  e <- r$est; i <- function(b) which(startsWith(names(e), b))[1]      # first time = 365 days
  sens[[lab]] <<- data.frame(analysis = lab, strata = nstr, method = c("Kaplan--Meier", "Proposed"),
    S365 = e[c(i("km_std"), i("com_std"))], lo = r$lo[c(i("km_std"), i("com_std"))],
    hi = r$hi[c(i("km_std"), i("com_std"))], theta = e["par.theta"], theta_lo = r$lo["par.theta"],
    theta_hi = r$hi["par.theta"], J = e["par.J"], row.names = NULL)
}
nb <- min(B, 300)
add("Diagnosis (main)", boot(d$dg, nb, 50261121, times = tt, sep = FALSE), nlevels(d$dg))
add("No stratification", boot(factor(rep("all", nrow(d))), nb, 50261121, times = tt, sep = FALSE), 1)
add("Age class", boot(d$ag, nb, 50261121, times = tt, sep = FALSE), nlevels(d$ag))
add("Status 1 at listing", boot(d$s1, nb, 50261121, times = tt, sep = FALSE), 2)
da <- interaction(d$dg, d$era, drop = TRUE)
if (min(table(da, d$abo, d$cause)) >= 10) add("Diagnosis and period", boot(da, nb, 50261121, times = tt, sep = FALSE), nlevels(da))
dm <- d; d <- dall
add("All candidates, not reported as a stratum", boot(d$dg, nb, 50261121, times = tt, sep = FALSE), nlevels(d$dg))
d <- dm
add("Diagnosis, J=4", boot(d$dg, nb, 50261121, times = tt, sep = FALSE, J = 4), nlevels(d$dg))
add("Diagnosis, J=8", boot(d$dg, nb, 50261121, times = tt, sep = FALSE, J = 8), nlevels(d$dg))
write.csv(do.call(rbind, sens), "results/app_strat_sens.csv", row.names = FALSE)
# ---- balance of the covariates across blood groups, within diagnoses (aggregated; shares with a count below 10 are suppressed)
bal <- function(dd) {
  sh <- function(v) if (sum(v) < 10 || sum(!v) < 10) NA else mean(v)
  smd <- function(m, s) { k <- !is.na(m); if (sum(k) < 2) NA else (max(m[k]) - min(m[k])) / s }     # largest difference between two groups, in standard deviations
  do.call(rbind, lapply(setdiff(levels(dd$dg), "Not reported"), function(l) { x <- dd[dd$dg == l, ]; g <- droplevels(x$abo)
    fem <- x$sex == "F"; s1 <- x$s1 == "Status 1"; early <- x$era == "1990-1996"
    out <- data.frame(stratum = l, abo = levels(g), n = as.vector(table(g)), age_mean = tapply(x$age, g, mean),
                      female = tapply(fem, g, sh), status1 = tapply(s1, g, sh), listed_1990_1996 = tapply(early, g, sh), row.names = NULL)
    out$smd_age <- smd(out$age_mean, sd(x$age)); out$smd_female <- smd(out$female, sqrt(mean(fem) * (1 - mean(fem))))
    out$smd_status1 <- smd(out$status1, sqrt(mean(s1) * (1 - mean(s1)))); out$smd_early <- smd(out$listed_1990_1996, sqrt(mean(early) * (1 - mean(early))))
    out$p_age <- anova(lm(age ~ g, x))[1, 5]; out$p_female <- chisq.test(table(fem, g))$p.value
    out$p_status1 <- chisq.test(table(s1, g))$p.value; out$p_early <- chisq.test(table(early, g))$p.value
    out }))
}
write.csv(bal(dall), "results/app_strat_balance.csv", row.names = FALSE)

writeLines(capture.output(sessionInfo()), "results/sessionInfo_application_star_strat.txt")
for (f in c("desc", "cohort", "abo", "logrank", "main", "diff", "theta", "tests", "wald", "sens", "balance")) {
  cat("\n==", f, "\n"); print(read.csv(sprintf("results/app_strat_%s.csv", f)), digits = 3) }
