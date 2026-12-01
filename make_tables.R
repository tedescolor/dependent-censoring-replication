# Builds the LaTeX tables from results/*.csv (figures: make_figures.R).
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)
d <- read.csv("results/sim_main.csv")
deplab <- c(indep = "Independence", clayton25 = "Clayton, $\\tau_K=0.25$", clayton50 = "Clayton, $\\tau_K=0.5$",
            frank50 = "Frank, $\\tau_K=0.5$", gumbel50 = "Gumbel, $\\tau_K=0.5$", frankm25 = "Frank, $\\tau_K=-0.25$")
deslab <- c(binary = "Binary, strong", binary_weak = "Binary, weak", four = "Four groups", cont = "Continuous")
meth <- c("km", "acg", "clayton", "param"); mlab <- c("KM", "Proposed", "Clayton", "Param.")
summ <- function(x) c(bias1 = x$bias[x$t == 1], maxb = max(abs(x$bias)), rmse = sqrt(mean(x$rmse^2)))
S <- do.call(rbind, lapply(split(d, list(d$n, d$design, d$dep, d$method), drop = TRUE), function(x)
  data.frame(n = x$n[1], design = x$design[1], dep = x$dep[1], method = x$method[1], t(summ(x)))))
write.csv(S, "results/sim_main_summary.csv", row.names = FALSE)
get <- function(n, des, dep, m, v) S[S$n == n & S$design == des & S$dep == dep & S$method == m, v]
f1 <- function(x) formatC(100 * x, format = "f", digits = 1)
f2 <- function(x) formatC(x, format = "f", digits = 2)
f3 <- function(x) formatC(x, format = "f", digits = 3)

perf_table <- function(designs, ns, file, caption, label) {
  L <- c("\\begin{table}[!htbp]\\centering\\small", paste0("\\caption{", caption, "}\\label{", label, "}"),
         "\\setlength{\\tabcolsep}{4pt}\\resizebox{\\textwidth}{!}{%", "\\begin{tabular}{llr rrrr rrrr}", "\\toprule",
         " & & & \\multicolumn{4}{c}{Largest absolute bias ($\\times100$)} & \\multicolumn{4}{c}{RMSE ($\\times100$)}\\\\",
         "\\cmidrule(lr){4-7}\\cmidrule(lr){8-11}",
         paste0("Design & Dependence & $n$ & ", paste(rep(paste(mlab, collapse = " & "), 2), collapse = " & "), "\\\\"), "\\midrule")
  for (des in designs) {
    first_des <- TRUE
    for (dep in names(deplab)) for (n in ns) {
      L <- c(L, paste0(if (first_des) deslab[des] else "", " & ", if (n == ns[1]) deplab[dep] else "", " & ", n, " & ",
                       paste(sapply(meth, function(m) f1(get(n, des, dep, m, "maxb"))), collapse = " & "), " & ",
                       paste(sapply(meth, function(m) f1(get(n, des, dep, m, "rmse"))), collapse = " & "), "\\\\"))
      first_des <- FALSE
    }
    if (des != tail(designs, 1)) L <- c(L, "\\midrule")
  }
  writeLines(c(L, "\\bottomrule", "\\end{tabular}}", "\\end{table}"), file)
}
note <- " KM: Kaplan--Meier; Proposed: partial likelihood on the piecewise linear sieve, averaged over the number of knots; Clayton: the same partial likelihood restricted to the Clayton family; Param.: fully parametric maximum likelihood with Weibull margins and a Clayton, Frank or Gumbel copula selected by likelihood, in the spirit of \\citet{czado2023}. The bias is the largest in absolute value over $t\\in\\{0.25,0.5,0.75,1\\}$; RMSE is the root of the mean squared error averaged over the same times. 1000 replications."
perf_table(c("binary", "four"), c(500, 2000), "output/tab_sim_main.tex",
           paste0("Estimation of $S_T$ with a categorical excluded covariate.", note), "tab:simmain")
perf_table(c("binary_weak", "cont"), c(500, 2000), "output/tab_sim_weak.tex",
           paste0("Estimation of $S_T$ with a weak binary covariate and with a continuous covariate (quantile bins).", note), "tab:simweak")

# generator error (proposed, Clayton) and tests of independent censoring
g <- unique(d[d$method == "acg", c("n", "design", "dep", "gen_err", "reject", "reject_lr")])
gc <- unique(d[d$method == "clayton", c("n", "design", "dep", "gen_err")])
L <- c("\\begin{table}[!htbp]\\centering\\small",
       "\\caption{Generator error $\\int_{0.3}^1|\\widehat\\phi-\\phi_0|\\dd u/0.7$ with both generators scaled to $\\phi(0.3)=1$ ($\\times100$), for the proposed estimator and for the Clayton fit.}\\label{tab:simgen}",
       "\\begin{tabular}{ll rrrr rrrr}", "\\toprule",
       " & & \\multicolumn{4}{c}{Proposed} & \\multicolumn{4}{c}{Clayton}\\\\",
       "\\cmidrule(lr){3-6}\\cmidrule(lr){7-10}",
       "Design & Dependence & 500 & 1000 & 2000 & 4000 & 500 & 1000 & 2000 & 4000\\\\", "\\midrule")
L2 <- c("\\begin{table}[!htbp]\\centering\\small",
       "\\caption{Rejection rates of two 5\\% tests of independent censoring: the log-rank test of Corollary~\\ref{cor:logrank} across cells, and the one-degree-of-freedom likelihood ratio test of $\\theta=0$ in the Clayton working model \\eqref{eq:claytoncox}.}\\label{tab:simtest}",
       "\\begin{tabular}{ll rrrr rrrr}", "\\toprule",
       " & & \\multicolumn{4}{c}{Log-rank across cells} & \\multicolumn{4}{c}{Likelihood ratio, Clayton}\\\\",
       "\\cmidrule(lr){3-6}\\cmidrule(lr){7-10}",
       "Design & Dependence & 500 & 1000 & 2000 & 4000 & 500 & 1000 & 2000 & 4000\\\\", "\\midrule")
for (des in names(deslab)) {
  for (dep in names(deplab)) {
    x <- g[g$design == des & g$dep == dep, ]; x <- x[order(x$n), ]
    y <- gc[gc$design == des & gc$dep == dep, ]; y <- y[order(y$n), ]
    pre <- paste0(if (dep == "indep") deslab[des] else "", " & ", deplab[dep], " & ")
    L <- c(L, paste0(pre, paste(f1(x$gen_err), collapse = " & "), " & ", paste(f1(y$gen_err), collapse = " & "), "\\\\"))
    L2 <- c(L2, paste0(pre, paste(f2(x$reject), collapse = " & "), " & ", paste(f2(x$reject_lr), collapse = " & "), "\\\\"))
  }
  if (des != "cont") { L <- c(L, "\\midrule"); L2 <- c(L2, "\\midrule") }
}
writeLines(c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}"), "output/tab_sim_gen.tex")
writeLines(c(L2, "\\bottomrule", "\\end{tabular}", "\\end{table}"), "output/tab_sim_test.tex")

# summary of the log-normal design, used by make_figures.R
LN <- NULL
if (file.exists("results/sim_lnorm.csv")) {
  ln <- read.csv("results/sim_lnorm.csv")
  LN <- do.call(rbind, lapply(split(ln, list(ln$n, ln$dep, ln$method), drop = TRUE), function(x)
    data.frame(n = x$n[1], dep = x$dep[1], method = x$method[1], maxb = max(abs(x$bias)), rmse = sqrt(mean(x$rmse^2)))))
  write.csv(LN, "results/sim_lnorm_summary.csv", row.names = FALSE)
}
# the figures are drawn by make_figures.R

# bootstrap coverage
if (file.exists("results/sim_boot.csv")) {
  b <- read.csv("results/sim_boot.csv")
  if (file.exists("results/sim_boot_extra.csv")) b <- rbind(b, read.csv("results/sim_boot_extra.csv"))
  L <- c("\\begin{table}[!htbp]\\centering\\small",
         paste0("\\caption{Coverage of nominal 95\\% percentile bootstrap intervals for $S_T(t)$, for the proposed estimator and for the Clayton fit, and ratio of the mean bootstrap standard error to the Monte Carlo standard deviation for the proposed estimator. ",
                b$reps[1], " replications, ", b$B[1], " bootstrap samples.}\\label{tab:simboot}"),
         "\\setlength{\\tabcolsep}{4pt}\\resizebox{\\textwidth}{!}{%", "\\begin{tabular}{llr rrrr rrrr rrrr}", "\\toprule",
         " & & & \\multicolumn{4}{c}{Coverage, proposed} & \\multicolumn{4}{c}{SE ratio, proposed} & \\multicolumn{4}{c}{Coverage, Clayton}\\\\",
         "\\cmidrule(lr){4-7}\\cmidrule(lr){8-11}\\cmidrule(lr){12-15}",
         paste0("Design & Dependence & $n$ & ", paste(rep("0.25 & 0.5 & 0.75 & 1", 3), collapse = " & "), "\\\\"), "\\midrule")
  for (des in unique(b$design)) { if (des != unique(b$design)[1]) L <- c(L, "\\midrule")
  for (dep in unique(b$dep)) for (n in unique(b$n)) {
    x <- b[b$design == des & b$dep == dep & b$n == n & b$method == "acg", ]; if (!nrow(x)) next
    y <- b[b$design == des & b$dep == dep & b$n == n & b$method == "clayton", ]
    L <- c(L, paste0(if (dep == unique(b$dep)[1] && n == min(b$n)) deslab[des] else "", " & ", if (n == min(b$n)) deplab[dep] else "", " & ", n, " & ",
                     paste(f3(x$coverage), collapse = " & "), " & ", paste(f2(x$boot_se / x$mc_sd), collapse = " & "), " & ",
                     paste(f3(y$coverage), collapse = " & "), "\\\\"))
  }}
  writeLines(c(L, "\\bottomrule", "\\end{tabular}}", "\\end{table}"), "output/tab_sim_boot.tex")
  i4 <- grep("^Four groups", L); iend <- grep("^\\\\midrule$", L); iend <- iend[iend > i4][1]
  if (is.na(iend)) iend <- length(L) + 1
  hdr <- L[1:grep("^Design & Dependence", L)]
  hdr <- sub("\\\\label\\{tab:simboot\\}", "\\\\label{tab:simbootmain}", sub("\\\\caption\\{", "\\\\caption{Four groups. ", hdr))
  body <- sub("^Four groups", "", L[i4:(iend - 1)])
  hdr <- sub("Design & ", "", sub("\\\\begin\\{tabular\\}\\{llr", "\\\\begin{tabular}{lr", hdr))
  hdr <- sub("^ & & & ", " & & ", hdr)
  hdr <- sub("\\{4-7\\}(.*)\\{8-11\\}(.*)\\{12-15\\}", "{3-6}\\1{7-10}\\2{11-14}", hdr)
  writeLines(c(hdr, "\\midrule", sub("^ & ", "", body),
               "\\bottomrule", "\\end{tabular}}", "\\end{table}"), "output/tab_sim_boot_main.tex")
}

# sensitivity to the number of knots and to the number of bins
if (file.exists("results/sim_sens.csv")) {
  v <- read.csv("results/sim_sens.csv")
  cf <- c("AVG6", "AVG10", "AIC6", "J=2", "J=3", "J=4", "J=6", "J=8", "PEN8"); Ls <- c("L=4", "L=8", "L=16")
  L <- c("\\begin{table}[!htbp]\\centering\\small",
         "\\caption{Sensitivity of the proposed estimator: RMSE of $\\widehat S_T$ ($\\times100$), averaged over $t\\in\\{0.25,0.5,0.75,1\\}$. Categorical designs: average over $J=2,\\dots,6$ knots (the default) or $2,\\dots,10$; selection of a single $J\\le6$ by AIC; a fixed number of knots $J$, where $J=2$ is the Clayton fit; and, for comparison, eight knots with a roughness penalty whose smoothing parameter is chosen by AIC (Pen.). Continuous design: number of bins $L$, with the default rule for the knots. 500 replications.}\\label{tab:simsens}",
         "\\setlength{\\tabcolsep}{4pt}\\begin{tabular}{llr rr r rrrrr r}", "\\toprule",
         " & & & \\multicolumn{2}{c}{Average} & AIC & \\multicolumn{5}{c}{Fixed $J$} & \\\\", "\\cmidrule(lr){4-5}\\cmidrule(lr){7-11}",
         "Design & Dependence & $n$ & $J\\le6$ & $J\\le10$ & $J\\le6$ & 2 & 3 & 4 & 6 & 8 & Pen.\\\\", "\\midrule")
  row <- function(des, dep, n, cfs) { x <- v[v$design == des & v$dep == dep & v$n == n, ]
    paste0(if (dep == unique(v$dep)[1] && n == min(v$n)) deslab[des] else "", " & ", if (n == min(v$n)) deplab[dep] else "",
           " & ", n, " & ", paste(f1(x$rmse[match(cfs, x$config)]), collapse = " & "), "\\\\") }
  for (des in c("binary", "four")) { for (dep in unique(v$dep)) for (n in unique(v$n)) L <- c(L, row(des, dep, n, cf)); L <- c(L, "\\midrule") }
  L <- c(L, " & & & $L=4$ & $L=8$ & $L=16$ & & & & & & \\\\", "\\cmidrule(lr){4-6}")
  for (dep in unique(v$dep)) for (n in unique(v$n)) L <- c(L, sub("\\\\\\\\$", " & & & & & & \\\\\\\\", row("cont", dep, n, Ls)))
  writeLines(c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}"), "output/tab_sim_sens.tex")
}

if (file.exists("results/app_star_sensitivity.csv")) {
a <- read.csv("results/app_star_main.csv")
L <- c("\\begin{table}[!htbp]\\centering\\small",
       "\\caption{Latent survival on the liver waiting list, four blood groups, $\\tau=730$ days. Percentile bootstrap intervals, 1000 samples (200 for the parametric fit). Based on OPTN data as of October 2, 2026.}\\label{tab:app}",
       "\\setlength{\\tabcolsep}{4pt}\\resizebox{\\textwidth}{!}{%", "\\begin{tabular}{l cccc}", "\\toprule", "Method & 90 days & 180 days & 365 days & 730 days\\\\", "\\midrule")
for (m in unique(a$method)) { x <- a[a$method == m, ]
  L <- c(L, paste0(sub("\\(([a-z])", "(\\U\\1", m, perl = TRUE), " & ",
                   paste(sprintf("%.3f (%.3f, %.3f)", x$estimate, x$lo, x$hi), collapse = " & "), "\\\\")) }
writeLines(c(L, "\\bottomrule", "\\end{tabular}}", "\\end{table}"), "output/tab_app.tex")
s <- read.csv("results/app_star_sensitivity.csv")
L <- c("\\begin{table}[!htbp]\\centering\\small",
       "\\caption{Sensitivity of the estimated one-year latent survival on the list and of the Clayton parameter, with 95\\% percentile bootstrap intervals (500 samples).}\\label{tab:appsens}",
       "\\setlength{\\tabcolsep}{4pt}\\resizebox{\\textwidth}{!}{%", "\\begin{tabular}{l r cccc}", "\\toprule",
       "Analysis & $n$ & Kaplan--Meier & Proposed & Clayton & $\\widehat\\theta$\\\\", "\\midrule")
for (an in unique(s$analysis)) { x <- s[s$analysis == an, ]
  lab <- sub("^listed (\\d{4})-(\\d{4})", "Listed \\1--\\2", sub("main: ", "Main: ", an))
  lab <- gsub("J=([0-9]+)", "$J=\\1$", gsub("tau=([0-9]+)", "$\\\\tau=\\1$", lab))
  L <- c(L, paste0(lab, " & ", format(x$n[1], big.mark = ","), " & ",
                   paste(sprintf("%.3f (%.3f, %.3f)", x$S365[1:3], x$lo[1:3], x$hi[1:3]), collapse = " & "), " & ",
                   sprintf("%.2f (%.2f, %.2f)", x$clayton_theta[1], x$theta_lo[1], x$theta_hi[1]), "\\\\")) }
writeLines(c(L, "\\bottomrule", "\\end{tabular}}", "\\end{table}"), "output/tab_app_sens.tex")
dd <- read.csv("results/app_star_descriptives.csv")
rows <- sprintf("%s & %s & %s & %s & %s & %.0f & %.3f\\\\", dd$group, format(dd$n, big.mark = ","),
                format(dd$deaths, big.mark = ","), format(dd$transplants, big.mark = ","),
                format(dd$censored, big.mark = ","), dd$median_days_to_tx, dd$G_365)
writeLines(c("\\begin{table}[!htbp]\\centering\\small",
  "\\caption{Adult candidates first listed for a liver transplant in the United States between 1 January 1990 and 26 February 2002, by blood group. Deaths include removals as too sick to transplant; transplants are from deceased donors. The median time to transplant is the Kaplan--Meier median with deaths and other exits treated as censored. $G(365)$ is the product-limit estimate of the probability of being alive, on the list and untransplanted at one year.}\\label{tab:appdesc}",
  "\\begin{tabular}{lrrrrrr}", "\\toprule",
  "Group & $n$ & Deaths & Transplants & Censored & Median days to transplant & $G(365)$\\\\", "\\midrule",
  rows, "\\bottomrule", "\\end{tabular}", "\\end{table}"), "output/tab_app_desc.tex")
}

# robustness study
if (file.exists("results/sim_robust.csv")) {
  r <- read.csv("results/sim_robust.csv")
  R <- do.call(rbind, lapply(split(r, list(r$n, r$design, r$case, r$method), drop = TRUE), function(x)
    data.frame(n = x$n[1], design = x$design[1], case = x$case[1], method = x$method[1],
               maxb = max(abs(x$bias)), rmse = sqrt(mean(x$rmse^2)))))
  write.csv(R, "results/sim_robust_summary.csv", row.names = FALSE)
  clab <- c(gauss = "Gaussian copula", joe = "Joe copula", flex_clayton = "Flexible margins, Clayton",
            flex_frank = "Flexible margins, Frank", viol_T = "$Z$ affects $T$", viol_cop = "$Z$ affects the copula",
            heavy = "Heavy censoring, Clayton", heavy_frank = "Heavy censoring, Frank")
  fx <- function(v) ifelse(is.na(v), "--", f1(v))
  L <- c("\\begin{table}[!htbp]\\centering\\small",
         "\\caption{Robustness. Largest absolute bias and RMSE of estimators of $S_T$ ($\\times100$) under misspecification and harder designs; Kendall's $\\tau_K=0.5$ throughout (the Clayton parameter ranges from $\\tau_K=0.4$ to $0.6$ across cells when $Z$ affects the copula). Columns as in Table~\\ref{tab:simmain}. 1000 replications.}\\label{tab:simrobust}",
         "\\setlength{\\tabcolsep}{4pt}\\resizebox{\\textwidth}{!}{%", "\\begin{tabular}{llr rrrr rrrr}", "\\toprule",
         " & & & \\multicolumn{4}{c}{Largest absolute bias ($\\times100$)} & \\multicolumn{4}{c}{RMSE ($\\times100$)}\\\\",
         "\\cmidrule(lr){4-7}\\cmidrule(lr){8-11}",
         paste0("Case & Design & $n$ & ", paste(rep(paste(mlab, collapse = " & "), 2), collapse = " & "), "\\\\"), "\\midrule")
  for (cs in names(clab)) {
    first <- TRUE
    for (des in c("binary", "four")) for (n in sort(unique(R$n[R$case == cs]))) {
      g <- function(m, v) R[R$n == n & R$design == des & R$case == cs & R$method == m, v]
      L <- c(L, paste0(if (first) clab[cs] else "", " & ", if (n == min(R$n[R$case == cs])) deslab[des] else "", " & ", n, " & ",
                       paste(sapply(meth, function(m) fx(g(m, "maxb"))), collapse = " & "), " & ",
                       paste(sapply(meth, function(m) fx(g(m, "rmse"))), collapse = " & "), "\\\\"))
      first <- FALSE
    }
    if (cs != tail(names(clab), 1)) L <- c(L, "\\midrule")
  }
  writeLines(c(L, "\\bottomrule", "\\end{tabular}}", "\\end{table}"), "output/tab_sim_robust.tex")
}

# comparison with the semiparametric (Deresa and Van Keilegom, 2024) and neural (DCSurvival) competitors
if (file.exists("results/sim_semipar.csv")) {
  # Weibull rows (sim_semipar, sim_dcs) and log-normal rows (suffix _lnorm, dep prefixed by ln_)
  rd <- function(f, pre = "") if (file.exists(f)) { x <- read.csv(f)[, c("n", "dep", "method", "t", "bias", "rmse")]
    x$dep <- paste0(pre, x$dep); x } else NULL
  cp <- rbind(rd("results/sim_semipar.csv"), rd("results/sim_dcs.csv"),
              rd("results/sim_semipar_lnorm.csv", "ln_"), rd("results/sim_dcs_lnorm.csv", "ln_"))
  C <- do.call(rbind, lapply(split(cp, list(cp$n, cp$dep, cp$method), drop = TRUE), function(x)
    data.frame(n = x$n[1], dep = x$dep[1], method = x$method[1], maxb = max(abs(x$bias)), rmse = sqrt(mean(x$rmse^2)))))
  write.csv(C, "results/sim_comp_summary.csv", row.names = FALSE)
  cm <- c("km", "acg", "clayton", "param", "semipar", "dcs")
  cl <- c("KM", "Proposed", "Clayton", "Param.", "Semipar.", "Neural")
  dl <- c(indep = "Independence", clayton50 = "Clayton", frank50 = "Frank", gumbel50 = "Gumbel",
          ln_indep = "Independence", ln_clayton50 = "Clayton", ln_frank50 = "Frank", ln_gumbel50 = "Gumbel")
  hd <- c(indep = "Weibull margins", ln_indep = "Log-normal $T$, log-logistic $C$")
  fx <- function(v) ifelse(length(v) == 0 || is.na(v), "--", f1(v))
  L <- c("\\begin{table}[!htbp]\\centering\\small",
         "\\caption{Four groups: largest absolute bias and RMSE of estimators of $S_T$ ($\\times100$), Kendall's $\\tau_K=0.5$ under dependence. Semipar.: \\citet{deresa2024}; Neural: DCSurvival \\citep{zhang2024}. First 200 data sets of each scenario (first 100 for the neural estimator); the bias is the largest in absolute value over $t\\in\\{0.25,0.5,0.75,1\\}$ and RMSE is averaged over the same times.}\\label{tab:simcomp}",
         "\\setlength{\\tabcolsep}{4pt}\\resizebox{\\textwidth}{!}{%", "\\begin{tabular}{lr rrrrrr rrrrrr}", "\\toprule",
         " & & \\multicolumn{6}{c}{Largest absolute bias ($\\times100$)} & \\multicolumn{6}{c}{RMSE ($\\times100$)}\\\\",
         "\\cmidrule(lr){3-8}\\cmidrule(lr){9-14}",
         paste0("Case & $n$ & ", paste(rep(paste(cl, collapse = " & "), 2), collapse = " & "), "\\\\"), "\\midrule")
  for (dp in names(dl)) {
    if (dp %in% names(hd)) L <- c(L, paste0("\\multicolumn{14}{l}{\\emph{", hd[dp], "}}\\\\"))
    for (n in c(500, 2000)) {
      g <- function(m, v) C[C$n == n & C$dep == dp & C$method == m, v]
      L <- c(L, paste0(if (n == 500) dl[dp] else "", " & ", n, " & ",
                       paste(sapply(cm, function(m) fx(g(m, "maxb"))), collapse = " & "), " & ",
                       paste(sapply(cm, function(m) fx(g(m, "rmse"))), collapse = " & "), "\\\\"))
    }
    if (dp != tail(names(dl), 1)) L <- c(L, "\\midrule")
  }
  writeLines(c(L, "\\bottomrule", "\\end{tabular}}", "\\end{table}"), "output/tab_sim_comp.tex")
}

# stratified application (aggregated results from application_star_strat.R)
if (file.exists("results/app_strat_sens.csv")) {
  nm <- function(s) s
  f3 <- function(e, l, h) sprintf("%.3f (%.3f, %.3f)", e, l, h)
  dd <- read.csv("results/app_strat_desc.csv")
  rows <- sprintf("%s & %s & %s & %s & %s & %.0f & %.0f & %.0f & %.1f & %s\\\\", nm(dd$stratum), format(dd$n, big.mark = ","),
                  format(dd$deaths, big.mark = ","), format(dd$transplants, big.mark = ","),
                  format(dd$censored, big.mark = ","), 100 * dd$share_1990_1996, 100 * dd$status1_share, dd$median_days_to_tx,
                  dd$logrank_death_abo, ifelse(dd$p < 0.001, "$<0.001$", sprintf("%.3f", dd$p)))
  writeLines(c("\\begin{table}[!htbp]\\centering\\small",
    "\\caption{The cohort by primary diagnosis at listing. Candidates without a reported diagnosis (last row) are left out of the main analysis. Status 1 is the share of candidates listed in the most urgent status. The median time to transplant is the Kaplan--Meier median with deaths and other exits treated as censored. The last two columns give the log-rank test of death across blood groups within the stratum, with transplant treated as censoring (3 degrees of freedom).}\\label{tab:stratdesc}",
    "\\setlength{\\tabcolsep}{4pt}\\resizebox{\\textwidth}{!}{%", "\\begin{tabular}{lrrrrrrrrr}", "\\toprule",
    "Diagnosis & $n$ & Deaths & Transplants & Censored & Listed 1990--1996 (\\%) & Status 1 (\\%) & Median days to transplant & $\\chi^2$ & $p$\\\\",
    "\\midrule", rows[dd$stratum != "Not reported"], "\\addlinespace", rows[dd$stratum == "Not reported"],
    "\\bottomrule", "\\end{tabular}}", "\\end{table}"), "output/tab_strat_desc.tex")
  a <- read.csv("results/app_strat_main.csv"); df <- read.csv("results/app_strat_diff.csv")
  th <- read.csv("results/app_strat_theta.csv")
  L <- c("\\begin{table}[!htbp]\\centering\\small",
    "\\caption{Latent survival on the liver waiting list by diagnosis, for the 55,027 candidates with a reported diagnosis, with the blood group excluded within each diagnosis. Common: one generator for all diagnoses; separate: one generator per diagnosis. The last row weights the diagnoses by their share of the cohort. $\\widehat\\theta$ is the Clayton parameter fitted within the diagnosis (common fit in the last row). Percentile bootstrap intervals, 1000 samples. Based on OPTN data as of October 2, 2026.}\\label{tab:stratfull}",
    "\\setlength{\\tabcolsep}{4pt}\\resizebox{\\textwidth}{!}{%", "\\begin{tabular}{l l cccc c}", "\\toprule",
    "Diagnosis & Days & Kaplan--Meier & Proposed, common & Proposed, separate & Kaplan--Meier minus common & $\\widehat\\theta$\\\\", "\\midrule")
  for (s in unique(a$stratum)) for (dy in c(365, 730)) {
    g <- function(m) { x <- a[a$stratum == s & a$day == dy & a$method == m, ]; f3(x$estimate, x$lo, x$hi) }
    x <- df[df$stratum == s & df$day == dy, ]
    t1 <- th[th$stratum == ifelse(s == "All (standardised)", "Common", s), ]
    L <- c(L, paste0(if (dy == 365) nm(s) else "", " & ", dy, " & ", g("Kaplan--Meier"), " & ",
                     g("Proposed, common generator"), " & ", g("Proposed, separate generators"), " & ",
                     f3(x$km_minus_proposed, x$lo, x$hi), " & ",
                     if (dy == 365) sprintf("%.2f (%.2f, %.2f)", round(t1$theta, 2) + 0, t1$lo, t1$hi) else "", "\\\\"),
           if (dy == 730 && s != "All (standardised)") "\\addlinespace")
  }
  writeLines(c(L, "\\bottomrule", "\\end{tabular}}", "\\end{table}"), "output/tab_strat_full.tex")
  # compact version for the main text: Kaplan-Meier and the proposed estimator with a common generator
  f3b <- function(m, s, dy, ci) { x <- a[a$stratum == s & a$day == dy & a$method == m, ]
    if (ci) sprintf("%.2f (%.2f, %.2f)", x$estimate, x$lo, x$hi) else sprintf("%.2f", x$estimate) }
  rows <- sapply(unique(a$stratum), function(s) paste0(nm(s), " & ", f3b("Kaplan--Meier", s, 365, FALSE), " & ",
    f3b("Proposed, common generator", s, 365, TRUE), " & ", f3b("Kaplan--Meier", s, 730, FALSE), " & ",
    f3b("Proposed, common generator", s, 730, TRUE), "\\\\"))
  ns <- length(rows)
  writeLines(c("\\begin{table}[!htbp]\\centering\\small",
    "\\caption{Latent survival on the liver waiting list by diagnosis: Kaplan--Meier, which treats transplantation as independent censoring, and the proposed estimator with the blood group excluded within diagnoses, with 95\\% bootstrap intervals. The last row weights the diagnoses by their share of the cohort. Table~\\ref{tab:stratfull} in Appendix~\\ref{app:application} gives the full results. Based on OPTN data as of October 2, 2026.}\\label{tab:strat}",
    "\\begin{tabular}{l cc cc}", "\\toprule",
    " & \\multicolumn{2}{c}{One year} & \\multicolumn{2}{c}{Two years}\\\\", "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}",
    "Diagnosis & Kaplan--Meier & Proposed & Kaplan--Meier & Proposed\\\\", "\\midrule",
    rows[-ns], "\\addlinespace", rows[ns], "\\bottomrule", "\\end{tabular}", "\\end{table}"), "output/tab_strat.tex")
  s <- read.csv("results/app_strat_sens.csv")
  L <- c("\\begin{table}[!htbp]\\centering\\small",
    "\\caption{Sensitivity of the standardised one-year latent survival on the list and of the common Clayton parameter to the choice of strata and of the number of knots, with 95\\% percentile bootstrap intervals (300 samples). All rows use the candidates with a reported diagnosis, except the row with all candidates, which adds those without a reported diagnosis as a sixth stratum.}\\label{tab:stratsens}",
    "\\begin{tabular}{l r ccc}", "\\toprule",
    "Strata & Number & Kaplan--Meier & Proposed & $\\widehat\\theta$\\\\", "\\midrule")
  for (an in unique(s$analysis)) { x <- s[s$analysis == an, ]
    L <- c(L, paste0(gsub("J=([0-9]+)", "$J=\\1$", sub("All candidates, not reported as a stratum", "Diagnosis, all candidates", an)), " & ", x$strata[1], " & ", f3(x$S365[1], x$lo[1], x$hi[1]), " & ",
                     f3(x$S365[2], x$lo[2], x$hi[2]), " & ",
                     sprintf("%.2f (%.2f, %.2f)", x$theta[1], x$theta_lo[1], x$theta_hi[1]), "\\\\")) }
  writeLines(c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}"), "output/tab_strat_sens.tex")
}

# Monte Carlo check of the asymptotic variance (sim_avar.R)
if (file.exists("results/sim_avar.csv")) {
  r <- read.csv("results/sim_avar.csv"); f <- function(x, d = 3) ifelse(is.na(x), "", formatC(x, format = "f", digits = d))
  q <- sub("theta", "$\\\\theta$", sub("S_T\\((.*)\\)", "$S_T(\\1)$", r$quantity)); first <- r$quantity == "theta"
  L <- sprintf("%s & %s & %d & %s & %s & %s & %s & %s & %s\\\\", ifelse(first, r$design, ""),
               ifelse(first, ifelse(r$family == "indep", "independence", "Clayton"), ""), r$n, q, f(r$mc_sd),
               f(r$mean_se), f(r$mean_se_naive), f(r$coverage), f(r$coverage_naive))
  writeLines(c("\\begin{table}[!htbp]\\centering\\small",
    "\\caption{Clayton link: Monte Carlo standard deviation, mean estimated standard error from Corollary~\\ref{cor:var}, and coverage of 95\\% Wald intervals, 1000 replications. Naive: standard error from the inverse information, which ignores the estimation of the regressor.}\\label{tab:simavar}",
    "\\setlength{\\tabcolsep}{4pt}\\begin{tabular}{llrlrrrrr}", "\\toprule",
    "Covariate & Copula & $n$ & Quantity & MC sd & Mean se & Naive se & Cov. & Naive cov.\\\\", "\\midrule", L,
    "\\bottomrule", "\\end{tabular}", "\\end{table}"), "output/tab_sim_avar.tex")
}

# Monte Carlo check of the asymptotic variance in the stratified model (sim_avar_strat.R)
if (file.exists("results/sim_avar_strat.csv")) {
  r <- read.csv("results/sim_avar_strat.csv"); f <- function(x, d = 3) ifelse(is.na(x), "", sprintf("%.*f", as.integer(d), x))
  ns <- sort(unique(r$n)); a <- r[r$n == ns[1], ]; b <- r[r$n == ns[2], ]; stopifnot(a$quantity == b$quantity, a$family == b$family)
  q <- a$quantity
  q <- sub("^theta$", "$\\\\theta$", q)
  q <- sub("^S\\((.*) \\| w=(.)\\)$", "$S_T(\\1\\\\mid \\2)$", q)
  q <- sub("^S_std\\((.*)\\)$", "$S_T(\\1)$, standardised", q)
  q <- sub("^cor.*$", "Correlation, strata 1 and 2, $t=1$", q)
  first <- a$quantity == "theta"; dg <- ifelse(grepl("^S", a$quantity), 4, 3)   # standard errors of S_T with four decimals
  L <- sprintf("%s & %s & %s & %s & %s & %s & %s & %s\\\\", ifelse(first, ifelse(a$family == "indep", "independence", "Clayton"), ""), q,
               f(a$mc_sd, dg), f(a$mean_se, dg), f(a$coverage), f(b$mc_sd, dg), f(b$mean_se, dg), f(b$coverage))
  writeLines(c("\\begin{table}[!htbp]\\centering\\small",
    "\\caption{Stratified model with a common Clayton link, three strata: Monte Carlo standard deviation, mean estimated standard error from Corollary~\\ref{cor:stratavar}, and coverage of 95\\% Wald intervals, 1000 replications. Last row of each block: Monte Carlo correlation between the estimators of strata 1 and 2, and mean estimated correlation.}\\label{tab:simavarstrat}",
    "\\setlength{\\tabcolsep}{3pt}\\begin{tabular}{ll rrr rrr}", "\\toprule",
    sprintf(" & & \\multicolumn{3}{c}{$n=%d$} & \\multicolumn{3}{c}{$n=%d$}\\\\", ns[1], ns[2]),
    "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}",
    "Copula & Quantity & MC & Estimated & Cov. & MC & Estimated & Cov.\\\\", "\\midrule", L,
    "\\bottomrule", "\\end{tabular}", "\\end{table}"), "output/tab_sim_avar_strat.tex")
}

# Variance formulas for a link that is not of Clayton form (sim_avar_nl.R)
if (file.exists("results/sim_avar_nl.csv")) {
  r <- read.csv("results/sim_avar_nl.csv"); f <- function(x, d = 3) ifelse(is.na(x), "", formatC(x, format = "f", digits = d))
  q <- r$quantity; q <- sub("^slope below 0.5$", "Slope of $\\\\psi$ in $\\\\log u$, $u<0.5$", q)
  q <- sub("^slope above 0.5$", "Slope of $\\\\psi$ in $\\\\log u$, $u>0.5$", q); q <- sub("^S_T\\((.*)\\)$", "$S_T(\\1)$", q)
  L <- sprintf("%d & %s & %s & %s & %s & %s & %s & %s & %s & %s\\\\", r$n, q, f(r$truth), f(r$mean), f(r$mc_sd), f(r$mean_se),
               f(r$mean_se_naive), f(r$coverage), f(r$coverage_naive), "")
  L <- sub(" & \\\\\\\\$", "\\\\\\\\", L)
  writeLines(c("\\begin{table}[!htbp]\\centering\\small",
    "\\caption{A link that is not of Clayton form (piecewise linear in $\\log u$ with a kink at $u=0.5$, fixed knots, four cells of unequal size): Monte Carlo standard deviation, mean estimated standard error from Corollary~\\ref{cor:var}, and coverage of 95\\% Wald intervals, 1000 replications. Naive: standard error from the inverse information.}\\label{tab:simavarnl}",
    "\\setlength{\\tabcolsep}{4pt}\\begin{tabular}{rlrrrrrrr}", "\\toprule",
    "$n$ & Quantity & Truth & Mean & MC sd & Mean se & Naive se & Cov. & Naive cov.\\\\", "\\midrule", L,
    "\\bottomrule", "\\end{tabular}", "\\end{table}"), "output/tab_sim_avar_nl.tex")
}

# The estimator of the consistency theorem against the default one (sim_bounded.R)
if (file.exists("results/sim_bounded.csv")) {
  b <- read.csv("results/sim_bounded.csv")
  key <- paste(b$n, b$design, b$dep); a <- b[b$method == "default", ]; th <- b[b$method == "theory", ]
  stopifnot(all(paste(a$n, a$design, a$dep, a$t) == paste(th$n, th$design, th$dep, th$t)))
  sc <- unique(a[, c("design", "dep", "n")]); deps <- c(indep = "Independence", clayton25 = "Clayton, 0.25", clayton50 = "Clayton, 0.5",
    frank50 = "Frank, 0.5", gumbel50 = "Gumbel, 0.5", frankm25 = "Frank, $-0.25$")
  rows <- do.call(rbind, lapply(names(deps), function(dp) do.call(rbind, lapply(c("binary", "four"), function(ds) {
    i <- a$design == ds & a$dep == dp
    data.frame(dep = deps[dp], design = ds,
      rmse_def = 100 * max(a$rmse[i & a$n == 500]), rmse_th = 100 * max(th$rmse[i & th$n == 500]),
      rmse_def4 = 100 * max(a$rmse[i & a$n == 4000]), rmse_th4 = 100 * max(th$rmse[i & th$n == 4000]),
      ratio_lo = min(th$rmse[i] / a$rmse[i]), ratio_hi = max(th$rmse[i] / a$rmse[i]),
      mad = 100 * max(a$mean_abs_diff[i]), active = 100 * max(th$bound_active[i])) }))))
  f1 <- function(x) formatC(x, format = "f", digits = 1); f2 <- function(x) formatC(x, format = "f", digits = 2)
  L <- sprintf("%s & %s & %s & %s & %s & %s & %s--%s & %s & %s\\\\", ifelse(rows$design == "binary", rows$dep, ""), rows$design,
               f1(rows$rmse_def), f1(rows$rmse_th), f1(rows$rmse_def4), f1(rows$rmse_th4), f2(rows$ratio_lo), f2(rows$ratio_hi),
               f2(rows$mad), f1(rows$active))
  writeLines(c("\\begin{table}[!htbp]\\centering\\small",
    "\\caption{The estimator of Theorem~\\ref{thm:consistency} (slopes at most $\\Theta=10$; $J_n=\\lceil n^{1/5}\\rceil+1$ knots, equally spaced in $\\log u$ on $[\\log g_*,0]$ with $g_*=0.005$) against the default estimator, on the data sets of Table~\\ref{tab:simmain}. Largest RMSE over the four time points ($\\times100$); range over time points and sample sizes of the ratio of the two RMSEs; largest mean absolute difference between the two estimates of $S_T$ ($\\times100$); largest share of samples in which the slope bound is active (\\%). Copulas are labelled by family and Kendall's tau. 1000 replications.}\\label{tab:simbounded}",
    "\\setlength{\\tabcolsep}{4pt}\\begin{tabular}{ll rr rr c rr}", "\\toprule",
    " & & \\multicolumn{2}{c}{RMSE, $n=500$} & \\multicolumn{2}{c}{RMSE, $n=4000$} & & & \\\\",
    "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}",
    "Copula & Design & Default & Theorem & Default & Theorem & Ratio & Diff. & Active\\\\", "\\midrule", L,
    "\\bottomrule", "\\end{tabular}", "\\end{table}"), "output/tab_sim_bounded.tex")
}

# Strength of the excluded covariate (sim_strength.R)
if (file.exists("results/sim_strength_point.csv")) {
  a <- read.csv("results/sim_strength_point.csv"); key <- c("kappa", "p1", "dep", "n")
  mx <- function(m, v) { x <- aggregate(a[a$method == m, v], a[a$method == m, key], max); names(x)[5] <- "v"; x }
  u <- unique(a[, c(key, "gdiff", "theta_se_median")])
  get <- function(x, k, p, d, n, col = "v") x[[col]][x$kappa == k & x$p1 == p & x$dep == d & x$n == n]
  ra <- mx("acg", "rmse"); rk <- mx("km", "rmse")
  bt <- if (file.exists("results/sim_strength_boot.csv")) read.csv("results/sim_strength_boot.csv") else NULL
  cv <- function(k, p, d) { if (is.null(bt)) return("--"); i <- bt$kappa == k & bt$p1 == p & bt$dep == d & bt$method == "acg"
    if (!any(i)) "--" else sprintf("%.2f", min(bt$coverage[i])) }
  f1 <- function(x) formatC(100 * x, format = "f", digits = 1); deps <- c("indep", "clayton50", "frank50")
  L <- unlist(lapply(c(0.5, 0.15), function(p) c(sprintf("\\multicolumn{14}{l}{\\emph{%s}}\\\\", if (p == 0.5) "Balanced groups" else "Fast group 15\\% of the sample"),
    sapply(sort(unique(a$kappa)), function(k) paste0(sprintf("%s & %.3f", format(k), mean(u$gdiff[u$kappa == k & u$p1 == p])), paste0(sapply(deps, function(d)
      sprintf(" & %.2f & %s & %s & %s", get(u, k, p, d, 1000, "theta_se_median"), f1(get(ra, k, p, d, 1000)), f1(get(ra, k, p, d, 4000)), cv(k, p, d))), collapse = ""), "\\\\")))))
  writeLines(c("\\begin{table}[!htbp]\\centering\\small",
    "\\caption{Strength of the excluded covariate: binary covariate with ratio $\\kappa$ between the censoring rates of the two groups. $\\delta_G$: mean difference between the estimated overall survival of the two groups at $\\tau$ (average over copulas and sample sizes). For each copula: median standard error of the Clayton parameter at $n=1000$ (se); largest RMSE of the proposed estimator over the four time points ($\\times100$) at $n=1000$ and $n=4000$; smallest coverage over the four time points of 95\\% percentile bootstrap intervals at $n=1000$ (cov.). The largest RMSE of Kaplan--Meier is 1.0 to 2.4 under independence and 6.1 to 13.8 under dependence. 1000 replications; coverage from 500 replications with 200 resamples.}\\label{tab:simstrength}",
    "\\setlength{\\tabcolsep}{3.5pt}\\begin{tabular}{rr rrrr rrrr rrrr}", "\\toprule",
    " & & \\multicolumn{4}{c}{Independence} & \\multicolumn{4}{c}{Clayton, 0.5} & \\multicolumn{4}{c}{Frank, 0.5}\\\\",
    "\\cmidrule(lr){3-6}\\cmidrule(lr){7-10}\\cmidrule(lr){11-14}",
    "$\\kappa$ & $\\delta_G$ & se & 1000 & 4000 & cov. & se & 1000 & 4000 & cov. & se & 1000 & 4000 & cov.\\\\", "\\midrule", L,
    "\\bottomrule", "\\end{tabular}", "\\end{table}"), "output/tab_sim_strength.tex")
}

# Balance of the covariates across blood groups within diagnoses (application_star_strat.R)
if (file.exists("results/app_strat_balance.csv")) {
  b <- read.csv("results/app_strat_balance.csv")
  rg <- function(v, d, sc = 1) { v <- v[!is.na(v)]; sprintf(paste0("%.", d, "f--%.", d, "f"), sc * min(v), sc * max(v)) }
  rows <- sapply(unique(b$stratum), function(l) { x <- b[b$stratum == l, ]
    sprintf("%s & %s & %.2f & %s & %.2f & %s & %.2f & %s & %.2f\\\\", l, rg(x$age_mean, 1), x$smd_age[1], rg(x$female, 0, 100), x$smd_female[1],
            rg(x$status1, 1, 100), x$smd_status1[1], rg(x$listed_1990_1996, 0, 100), x$smd_early[1]) })
  writeLines(c("\\begin{table}[!htbp]\\centering\\small",
    "\\caption{Balance of the available covariates across the four blood groups, within diagnoses, for the candidates with a reported diagnosis. For each covariate: the range of the group means or shares across blood groups, and the largest difference between two groups in units of the standard deviation within the diagnosis (SMD). Shares based on fewer than 10 candidates are left out of the range. Based on OPTN data as of October 2, 2026.}\\label{tab:stratbalance}",
    "\\setlength{\\tabcolsep}{4pt}\\resizebox{\\textwidth}{!}{%", "\\begin{tabular}{l cr cr cr cr}", "\\toprule",
    " & \\multicolumn{2}{c}{Age (years)} & \\multicolumn{2}{c}{Female (\\%)} & \\multicolumn{2}{c}{Status 1 (\\%)} & \\multicolumn{2}{c}{Listed 1990--1996 (\\%)}\\\\",
    "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(lr){8-9}",
    "Diagnosis & range & SMD & range & SMD & range & SMD & range & SMD\\\\", "\\midrule", rows,
    "\\bottomrule", "\\end{tabular}}", "\\end{table}"), "output/tab_strat_balance.tex")
}
