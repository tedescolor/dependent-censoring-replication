# Draws the three figures of the paper from aggregated results only (results/*.csv, results/*.rds).
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)
# No patient-level data are read here. Run from the root of the repository: Rscript make_figures.R
#
# Style: widths equal to the text width (16 cm), so the 9 pt font is printed at 9 pt; greyscale-safe
# (estimators are told apart by line type and plotting symbol, not by colour); plain panel titles;
# axis labels only on the outer panels; horizontal tick labels.

out <- "output/figures"
W <- 16 / 2.54                                # text width in inches
setpar <- function(...) par(mgp = c(2, 0.5, 0), tcl = -0.3, las = 1, font.main = 1, cex.main = 1,
                            cex.axis = 0.9, cex.lab = 1, ...)
ax <- function(side, ...) axis(side, lwd = 0, lwd.ticks = 0.6, ...)
ktitle <- function(fam, tau) if (tau < 0) bquote(.(fam) * ",  " * tau[K] == -.(abs(tau))) else
  bquote(.(fam) * ",  " * tau[K] == .(tau))

# ---- Figure 1: RMSE against n -----------------------------------------------------------
S <- read.csv("results/sim_main_summary.csv")
LN <- read.csv("results/sim_lnorm_summary.csv")
meth <- c("km", "acg", "clayton", "param")
mlab <- c("Kaplan–Meier", "Proposed", "Clayton fit", "Parametric fit")
sty <- list(km = list(lty = 2, pch = 1, col = "grey45"), acg = list(lty = 1, pch = 16, col = "black"),
            clayton = list(lty = 4, pch = 2, col = "black"), param = list(lty = 3, pch = 0, col = "grey25"))
deps <- c(indep = "Independence", clayton50 = "Clayton", frank50 = "Frank", gumbel50 = "Gumbel")
yt <- c(0.01, 0.02, 0.05, 0.1)

cairo_pdf(file.path(out, "sim_rmse.pdf"), width = W, height = 0.58 * W, pointsize = 9, family = "Latin Modern Roman", symbolfamily = cairoSymbolFont("Latin Modern Math", usePUA = FALSE))
setpar(mfrow = c(2, 4), cex = 1, mar = c(1.2, 1.2, 1.6, 0.4), oma = c(2.4, 3.0, 2.4, 1.6))
for (row in 1:2) for (j in seq_along(deps)) {
  dep <- names(deps)[j]
  x <- if (row == 1) S[S$design == "four" & S$dep == dep, ] else LN[LN$dep == dep, ]
  plot(NA, xlim = c(450, 4400), ylim = c(0.008, 0.13), log = "xy", axes = FALSE, xlab = "", ylab = "")
  abline(h = yt, col = "grey90", lwd = 0.6)
  for (m in meth) {
    y <- x[x$method == m, ]; y <- y[order(y$n), ]; s <- sty[[m]]
    lines(y$n, y$rmse, lty = s$lty, col = s$col, lwd = 1.2)
    points(y$n, y$rmse, pch = s$pch, col = s$col, cex = 0.9)
  }
  ax(1, at = c(500, 1000, 2000, 4000), labels = row == 2)
  ax(2, at = yt, labels = if (j == 1) format(yt) else FALSE)
  box(lwd = 0.6)
  if (row == 1) title(main = if (dep == "indep") "Independence" else ktitle(deps[j], 0.5))
  if (j == length(deps)) mtext(if (row == 1) "Weibull margins" else "Log-normal margins",
                    side = 4, line = 0.6, las = 0, cex = 0.85)
}
mtext(expression("Sample size, " * italic(n)), side = 1, outer = TRUE, line = 1.4)
mtext("Root mean squared error", side = 2, outer = TRUE, line = 1.9, las = 0)
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE); plot.new()
legend("top", mlab, lty = sapply(sty, `[[`, "lty"), pch = sapply(sty, `[[`, "pch"),
       col = sapply(sty, `[[`, "col"), lwd = 1.2, horiz = TRUE, bty = "n", inset = 0.005, seg.len = 3, x.intersp = 0.6, text.width = 0.16)
dev.off()

# ---- Figure 2: estimated link in the simulation ------------------------------------------
ps <- read.csv("results/sim_psi.csv")
pdeps <- list(clayton50 = c("Clayton", 0.5), frank50 = c("Frank", 0.5), gumbel50 = c("Gumbel", 0.5),
              frankm25 = c("Frank", -0.25))
cairo_pdf(file.path(out, "sim_psi.pdf"), width = W, height = 0.36 * W, pointsize = 9, family = "Latin Modern Roman", symbolfamily = cairoSymbolFont("Latin Modern Math", usePUA = FALSE))
setpar(mfrow = c(1, 4), cex = 1, mar = c(1.2, 1.2, 1.6, 0.4), oma = c(2.4, 3.0, 2.0, 0))
for (j in seq_along(pdeps)) {
  dep <- names(pdeps)[j]
  x <- ps[ps$design == "four" & ps$dep == dep & ps$n == 2000, ]
  plot(NA, xlim = c(0.3, 0.95), ylim = c(-2.5, 2.5), axes = FALSE, xlab = "", ylab = "")
  abline(h = 0, col = "grey90", lwd = 0.6)
  polygon(c(x$u, rev(x$u)), c(x$q05, rev(x$q95)), col = "grey85", border = NA)
  lines(x$u, x$mean, lwd = 1.5); lines(x$u, x$truth, lwd = 1.5, lty = 2, col = "grey30")
  ax(1, at = c(0.3, 0.5, 0.7, 0.9)); ax(2, at = -2:2, labels = j == 1); box(lwd = 0.6)
  title(main = ktitle(pdeps[[j]][1], as.numeric(pdeps[[j]][2])))
}
mtext(expression(italic(u)), side = 1, outer = TRUE, line = 1.2)
mtext(expression(psi(italic(u)) - psi(0.6)), side = 2, outer = TRUE, line = 1.7, las = 0)
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE); plot.new()
legend("top", c("Mean estimate", "Truth", "5% and 95% quantiles"), lwd = c(1.5, 1.5, 6), lty = c(1, 2, 1),
       col = c("black", "grey30", "grey85"), horiz = TRUE, bty = "n", inset = 0.01, seg.len = 3, x.intersp = 0.6,
       text.width = 0.2)
dev.off()

# ---- Figure 3: application ---------------------------------------------------------------
# Needs the aggregated results of application_star_strat.R, which require the OPTN data.
if (!file.exists("results/app_strat_curves.rds")) quit(save = "no")
ap <- readRDS("results/app_strat_curves.rds")
cv <- ap$curves; ps <- ap$psi
strata <- c("Acute liver failure", "Hepatitis C", "Alcohol", "Cholestatic", "Other", "All (standardised)")
curve <- function(s, m) {
  x <- cv[cv$stratum == s & cv$method == m, ]; x <- x[!duplicated(x$day), ]; x <- x[order(x$day), ]
  rbind(data.frame(day = 0, estimate = 1, lo = 1, hi = 1), x[, c("day", "estimate", "lo", "hi")])
}
cairo_pdf(file.path(out, "application_strat.pdf"), width = W, height = 0.6 * W, pointsize = 9, family = "Latin Modern Roman", symbolfamily = cairoSymbolFont("Latin Modern Math", usePUA = FALSE))
setpar(mfrow = c(2, 4), cex = 1, mar = c(2.6, 1.2, 1.6, 0.6), oma = c(0, 3.0, 0, 0))
for (j in seq_along(strata)) {
  a <- curve(strata[j], "Proposed, common generator"); b <- curve(strata[j], "Kaplan--Meier")
  ya <- a$day / 365.25; yb <- b$day / 365.25
  plot(NA, xlim = c(0, 2), ylim = c(0.5, 1), axes = FALSE, xlab = "", ylab = "")
  abline(h = seq(0.5, 1, 0.1), col = "grey90", lwd = 0.6)
  polygon(c(ya, rev(ya)), c(a$lo, rev(a$hi)), col = "grey80", border = NA)
  lines(ya, a$estimate, lwd = 1.5); lines(yb, b$estimate, lwd = 1.5, lty = 2, col = "grey30")
  ax(1, at = 0:2, labels = TRUE); ax(1, at = c(0.5, 1.5), labels = FALSE, tcl = -0.2)
  ax(2, at = seq(0.5, 1, 0.1), labels = j %in% c(1, 5)); box(lwd = 0.6)
  title(main = sub("All \\(standardised\\)", "All, standardised", strata[j]))
  if (j %in% c(1, 5)) mtext("Survival on the list", side = 2, line = 2.2, las = 0)
  mtext("Years since listing", side = 1, line = 1.5, cex = 0.9)
}
par(mar = c(2.6, 2.6, 1.6, 0.6))
plot(NA, xlim = c(0.1, 1), ylim = c(-2, 0.4), axes = FALSE, xlab = "", ylab = "")
polygon(c(ps$u, rev(ps$u)), c(ps$lo, rev(ps$hi)), col = "grey80", border = NA)
abline(h = 0, lty = 3, lwd = 1)
lines(ps$u, ps$est, lwd = 1.5)
ax(1, at = c(0.2, 0.6, 1)); ax(1, at = c(0.4, 0.8), labels = FALSE, tcl = -0.2); ax(2, at = c(-2, -1, 0))
box(lwd = 0.6); title(main = "Common link")
mtext(expression(psi(italic(u)) - psi(1)), side = 2, line = 1.6, las = 0, cex = 0.9)
mtext(expression(italic(u)), side = 1, line = 1.5, cex = 0.9)
par(mar = c(2.6, 0.2, 1.6, 0))
plot.new()
legend("left", c("Proposed", "95% band", "Kaplan\u2013Meier", "Independence"),
       lwd = c(1.5, 6, 1.5, 1), lty = c(1, 1, 2, 3), col = c("black", "grey80", "grey30", "black"),
       bty = "n", seg.len = 2.4, y.intersp = 1.5, x.intersp = 0.6)
dev.off()
cat("figures written\n")
