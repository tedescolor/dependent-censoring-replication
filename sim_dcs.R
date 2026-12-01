# DCSurvival comparison: writes the first R data sets of the scenarios of sim_semipar.R
# (same seeds, hence the same data) to dcs_in/, or reads the fits from dcs_out/ and
# summarises them. Usage: Rscript sim_dcs.R write [R] [chunk] | Rscript sim_dcs.R collect
# With DEPCENS_VARIANT=lnorm the folders are dcs_in_lnorm/, dcs_out_lnorm/ and the summary
# results/sim_dcs_lnorm.csv.
args <- commandArgs(TRUE); mode <- args[1]
R <- if (length(args) >= 2) as.integer(args[2]) else 100
chunk <- if (length(args) >= 3) as.integer(args[3]) else 2
source("R/acg.R"); source("R/dgp.R")
tt <- c(0.25, 0.5, 0.75, 1)
src <- readLines("sim_semipar.R")                    # reuse the scenario table and the generator
eval(parse(text = src[grep("^main <- ", src):(grep("^out <- list", src) - 1)]))
sfx <- if (variant == "lnorm") "_lnorm" else ""
din <- paste0("dcs_in", sfx); dout <- paste0("dcs_out", sfx)
if (mode == "write") {
  dir.create(din, showWarnings = FALSE); dir.create(dout, showWarnings = FALSE)
  for (i in seq_len(nrow(todo))) for (j in seq(1, R, by = chunk)) {
    rows <- lapply(j:min(j + chunk - 1, R), function(r) {
      d <- gen(todo[i, ], r); Z <- stats::model.matrix(~ factor(d$z))[, -1, drop = FALSE]
      colnames(Z) <- paste0("z", seq_len(ncol(Z))); data.frame(id = r, x = d$x, cause = d$cause, Z) })
    write.csv(do.call(rbind, rows), sprintf("%s/s%02d_r%03d.csv", din, i, j), row.names = FALSE)
  }
} else {
  out <- list()
  for (i in seq_len(nrow(todo))) {
    f <- list.files(dout, sprintf("^s%02d_", i), full.names = TRUE); if (!length(f)) next
    fits <- do.call(rbind, lapply(f, read.csv)); fits <- fits[fits$epochs >= 0 & is.finite(fits$S3), ]
    S0 <- t(sapply(fits$id, function(r) gen(todo[i, ], r)$S0))
    E <- as.matrix(fits[, paste0("S", 0:3)]) - S0
    out[[i]] <- data.frame(todo[i, c("n", "design", "dep")], method = "dcs", t = tt, bias = colMeans(E),
                           rmse = sqrt(colMeans(E^2)), reps = nrow(E), failed = R - nrow(E),
                           epochs = mean(fits$epochs), row.names = NULL)
  }
  write.csv(do.call(rbind, out), paste0("results/sim_dcs", sfx, ".csv"), row.names = FALSE)
}
