# The largest loss of world GDP growth in the 10 years after termination of
# each stored run: max over t = T..T+9 of growth(sustained) - growth(terminated)
# (pp a year; growth of world GDP, the run's own weights, as growth_fall of
# gsa_outputs() but over 10 years instead of GSA_WINDOW). No termination by
# H - GSA_WINDOW: NA here (the compact analysis and figures count it as 0).
# Writes <store>/growth10.rds (id, growth_fall10).
# From the project root, with the store's environment, e.g.
#   GSA_ECON=rff GSA_HORIZON=2300 GSA_TERM=hazard GSA_DEPLOY=fraction Rscript termination_gsa_growth10.R

source("termination_gsa_setup.R")
GROWTH_YEARS <- 10L
sample <- readRDS(file.path(GSA_DIR, "sample.rds"))
stopifnot(all(file.exists(gsa_row_file(sample$id))))
growth_fall10 <- function(r) {
  T0 <- r$row$termination
  if (is.na(T0)) return(NA_real_)
  years <- as.integer(names(r$world_gdp))
  level <- function(p) r$world_gdp * (1 + r$global[[p]][, "total"] / 100)
  growth <- function(x) c(NA, 100 * (x[-1] / x[-length(x)] - 1))
  win <- years >= T0 & years < T0 + GROWTH_YEARS
  stopifnot(sum(win) == GROWTH_YEARS)
  max((growth(level("sustained")) - growth(level("terminated")))[win], na.rm = TRUE)
}
g <- vapply(sample$id, function(id) growth_fall10(readRDS(gsa_row_file(id))), 0)
saveRDS(data.frame(id = sample$id, growth_fall10 = g), file.path(GSA_DIR, "growth10.rds"))
message(sprintf("%s: growth_fall10 of %d runs (%d with a termination); median %.3f, 95th percentile %.3f, max %.2f pp",
                GSA_DIR, length(g), sum(!is.na(g)), stats::median(g, na.rm = TRUE),
                stats::quantile(g, 0.95, na.rm = TRUE), max(g, na.rm = TRUE)))
