# Rebound of each stored run relative to the baseline losses (2026-12-11, user
# definition A): at the peak of the termination loss, the year of the 20-year
# window from T (GSA_WINDOW) in which the world GDP lost to the termination
# (sustained less terminated, % of SSP GDP) is largest, that loss divided by
# the loss of the never-deployed path in the same year (- never, % of SSP
# GDP): the share of the no-SAI climate damage that comes back on termination.
# Runs without a termination by H - GSA_WINDOW: 0. Kept as they are where the
# never-deployed loss is near zero or negative (user decision: the asinh scale
# of the indices handles the extremes).
# Writes <store>/rebound.rds (id, peak_year, term_loss, never_loss, rebound_peak;
# not the "rebound" of gsa_outputs(), terminated vs never over the window),
# read by termination_gsa_compact.R and termination_gsa_combined_figures.R.
# From the project root, with the store's environment variables, e.g.:
#   GSA_ECON=rff GSA_HORIZON=2300 GSA_TERM=hazard GSA_DEPLOY=fraction Rscript termination_gsa_rebound.R

source("termination_gsa_setup.R")
sample <- readRDS(file.path(GSA_DIR, "sample.rds"))
stopifnot(all(file.exists(gsa_row_file(sample$id))))
reb <- do.call(rbind, lapply(sample$id, function(id) {
  r <- readRDS(gsa_row_file(id))
  T0 <- r$row$termination
  if (is.na(T0)) return(data.frame(id = id, peak_year = NA_integer_, term_loss = 0, never_loss = NA_real_, rebound_peak = 0))
  years <- as.integer(names(r$world_gdp))
  win <- years >= T0 & years < T0 + GSA_WINDOW
  loss <- r$global$sustained[win, "total"] - r$global$terminated[win, "total"]
  k <- which.max(loss)
  nev <- -r$global$never[win, "total"][k]
  data.frame(id = id, peak_year = years[win][k], term_loss = loss[k], never_loss = nev, rebound_peak = loss[k] / nev)
}))
saveRDS(reb, file.path(GSA_DIR, "rebound.rds"))
t <- !is.na(reb$peak_year)
message(sprintf("%s: rebound of %d runs (%d with a termination); median %.3f, 5-95%% %.3f - %.3f; peak in the last window year %.0f%%; never-deployed loss <= 0 in %d",
                GSA_DIR, nrow(reb), sum(t), stats::median(reb$rebound_peak[t]), stats::quantile(reb$rebound_peak[t], 0.05),
                stats::quantile(reb$rebound_peak[t], 0.95), 100 * mean(reb$peak_year[t] == sample$termination[match(reb$id[t], sample$id)] + GSA_WINDOW - 1L),
                sum(reb$never_loss[t] <= 0)))
