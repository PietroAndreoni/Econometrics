# The undiscounted 20-year cost of each stored run: the GDP lost to the
# termination (terminated vs sustained) over the GSA_WINDOW years from T, % of
# world GDP in those years, no discounting (gsa_outputs() with disc = 1,
# npv_at_T). Writes <store>/loss20.rds (id, loss20), read by
# termination_gsa_hazard_curve.R with HAZARD_METRIC=loss20.
# From the project root: GSA_HORIZON=2300 Rscript termination_gsa_loss20.R

source("termination_gsa_setup.R")
sample <- readRDS(file.path(GSA_DIR, "sample.rds"))
stopifnot(all(file.exists(gsa_row_file(sample$id))))
loss20 <- vapply(sample$id, function(id) gsa_outputs(readRDS(gsa_row_file(id)), disc = 1)$npv_at_T, 0)
saveRDS(data.frame(id = sample$id, loss20 = loss20), file.path(GSA_DIR, "loss20.rds"))
message(sprintf("%s: loss20 of %d runs; median %.3f, 95th percentile %.3f, max %.2f", GSA_DIR, length(loss20),
                stats::median(loss20, na.rm = TRUE), stats::quantile(loss20, 0.95, na.rm = TRUE), max(loss20, na.rm = TRUE)))
