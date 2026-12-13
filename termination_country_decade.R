# Each country's largest 10-year loss after a termination per C of warming
# released, from the saved runs of termination_country_falls.R (SSP1-2.6
# terminated in 2060, SSP2-4.5 in 2070, SSP3-7.0 in 2040; settings 2-4 of the
# snapshot "Comparison_arms_with_spells"; held at 1.5 C, uniform pattern,
# tau = 4 years; estimated coefficients, mean over 100 noise paths): the
# largest sum over 10 consecutive years from the termination of the growth gap
# (sustained less terminated, pp; about the % of GDP lost by the end of the
# decade), over the warming released in the decade after termination; the mean
# over the three runs.
#
# From the project root: Rscript termination_country_decade.R
# Writes results/termination_growth/termination_country_decade.csv.

`%||%` <- function(a, b) if (is.null(a)) b else a
source(file.path("apps", "response_explorer", "R", "projection.R"))
OUT_DIR <- file.path("results", "termination_growth")
HELD <- 1.5
TAU <- 4
WINDOW <- 10L
SCEN <- readRDS(file.path("results", "response_explorer", "scenarios.rds"))
saved <- readRDS(file.path(OUT_DIR, "termination_country_runs.rds"))

country_growth <- function(r) {
  loss <- tapply(r$countries$loss, list(r$countries$iso3, r$countries$year), sum)
  gdp <- SCEN$ssp$gdp[SCEN$ssp$gdp$ssp == r$ssp, ]
  gdp <- tapply(gdp$gdp, list(gdp$iso3, gdp$year), sum)[rownames(loss), colnames(loss), drop = FALSE]
  level <- gdp * (1 + loss / 100)
  cbind(NA, 100 * (level[, -1, drop = FALSE] / level[, -ncol(level), drop = FALSE] - 1))
}
worst_window <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < WINDOW) return(NA_real_)
  max(stats::filter(x, rep(1, WINDOW), sides = 1), na.rm = TRUE)
}
per_run <- do.call(rbind, lapply(saved, function(r) {
  g <- SCEN$gmt[SCEN$gmt$scenario == r$forcing, ]
  background <- stats::setNames(g$median, g$year)
  at <- as.character(r$termination + 10L)
  release <- unname(termination_path(background, HELD, r$termination, TAU)[at] - termination_path(background, HELD)[at])
  g_term <- country_growth(r$terminated)
  g_sust <- country_growth(r$sustained)[rownames(g_term), , drop = FALSE]
  after <- as.integer(colnames(g_term)) >= r$termination
  decade <- apply((g_sust - g_term)[, after, drop = FALSE], 1, worst_window)
  data.frame(setting = r$setting, run = sprintf("%s %d", r$forcing, r$termination), release = release,
             iso3 = names(decade), decade = unname(decade), per_c = unname(decade) / release)
}))
out <- stats::aggregate(per_c ~ setting + iso3, per_run, mean)
utils::write.csv(out, file.path(OUT_DIR, "termination_country_decade.csv"), row.names = FALSE)
print(stats::aggregate(per_c ~ setting, out, stats::quantile, c(0.1, 0.5, 0.9)))
