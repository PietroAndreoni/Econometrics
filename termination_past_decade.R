# The 10-year loss the impact functions assign to a decade of warming like the
# last one, as a reference for termination_bubbles_plot.R: settings 2-4 of the
# snapshot "Comparison_arms_with_spells", SSP2-4.5 (FaIR median; SSP2
# economy), natural variability as joint 5-year blocks (100 paths, the app's
# seed), uniform pattern. Two global warming paths from 2025: held at its 2025
# level, and rising for 10 years at the rate of 2013-2023 (FaIR median), then
# held. The loss: the sum over the 10 years of the growth gap (held less
# rising, pp; about the % of GDP lost by the end of the decade), the units of
# the largest 10-year loss after termination; median and 2.5-97.5% over the
# draws (coefficients with a noise path each).
#
# Saves the whole projections to results/termination_growth/past_decade_runs.rds
# (reused if present) and writes past_decade_loss.csv.
# From the project root: Rscript termination_past_decade.R

suppressPackageStartupMessages({
  library(ggplot2)
  library(fixest)
})
`%||%` <- function(a, b) if (is.null(a)) b else a
for (f in c("response.R", "projection.R", "fit.R", "exposure.R")) source(file.path("apps", "response_explorer", "R", f))

OUT_DIR <- file.path("results", "termination_growth")
RUNS_FILE <- file.path(OUT_DIR, "past_decade_runs.rds")
SETTINGS <- 2:4
FORCING <- "ssp245"
NOISE <- "blocks"
N_PATHS <- 100L
DECADE <- 10L

EXPLORER <- readRDS(file.path("results", "response_explorer", "panels.rds"))
SCEN <- readRDS(file.path("results", "response_explorer", "scenarios.rds"))
snap <- readRDS(file.path("results", "response_explorer", "app_snapshots", "Comparison_arms_with_spells.rds"))

spec_of <- function(n) {
  i <- snap$settings[[n]]$inputs
  moderators <- i$moderators
  o <- list(gdp = i$gdp, climate = i$climate, weight = i$weight, units = c(TM = i$units_T, RR = i$units_P),
            baseline = i$baseline, style = i$style, form = c(TM = i$form_T, RR = i$form_P),
            symmetric = c(TM = isTRUE(i$symmetric_T), RR = isTRUE(i$symmetric_P)), lags = 0L,
            inter = list(TM = i$inter_T %||% character(0), RR = i$inter_P %||% character(0)),
            shape = c(TM = i$shape_T, RR = i$shape_P), fe = i$fe, effects = i$effects,
            convergence = i$convergence, convergence_iv = isTRUE(i$convergence_iv),
            quad = c(TM = i$quad_T, RR = i$quad_P), moderators = moderators,
            spell_rule = if (moderators == "spells") i$spell_rule, share_trailing = FALSE, dev_sd = i$dev_sd,
            outcome = i$outcome, income_form = c(TM = i$income_form_T, RR = i$income_form_P),
            xi = c(TM = i$xi_T, RR = i$xi_P), controls = i$controls %||% character(0),
            outliers = if (isTRUE(i$drop_outliers)) i$outlier_tail else "none")
  stopifnot(i$exposure_mode == "none", i$exposure_mode_P == "none", i$convergence == "none", !isTRUE(i$use_lags))
  trailing <- i$baseline %in% TRAILING_BASELINES
  dev_sd <- if (identical(i$dev_sd, "fixed") || moderators == "fixed") "fixed" else "trailing"
  list(label = snap$settings[[n]]$label, n = n, model = explorer_model(o, EXPLORER),
       units = EXPLORER$units[[paste(i$gdp, i$climate, i$baseline, i$weight, i$units_T, sep = " | ")]],
       sd_mode = if (trailing && dev_sd == "trailing") "moving" else "fixed",
       clim_mode = switch(moderators, fixed = "fixed", trailing = "baseline",
                          spells = if (trailing) paste0("spells_", i$spell_rule) else "baseline"),
       cap = c(TM = isTRUE(i$cap_T), RR = isTRUE(i$cap_P)))
}

g <- SCEN$gmt[SCEN$gmt$scenario == FORCING, ]
background <- stats::setNames(g$median, g$year)
rate <- (background[["2023"]] - background[["2013"]]) / 10
y <- as.integer(names(background))
b0 <- background[[as.character(PROJECTION_FROM)]]
held <- background
held[y >= PROJECTION_FROM] <- b0
rising <- held
rising[y >= PROJECTION_FROM] <- b0 + rate * pmin(y[y >= PROJECTION_FROM] - PROJECTION_FROM, DECADE)

if (file.exists(RUNS_FILE)) {
  saved <- readRDS(RUNS_FILE)
} else {
  saved <- lapply(SETTINGS, function(n) {
    s <- spec_of(n)
    variability <- EXPLORER$variability[[paste(s$model$gdp, s$model$climate, s$model$weight %||% "population", sep = " | ")]]
    run <- function(gmt) project_setting(s, SCEN, FORCING, gmt = gmt, variability = variability, noise = NOISE,
                                         n_paths = N_PATHS, keep_draws = TRUE)
    message(s$label)
    list(setting = s$label, rate = rate, held = run(held), rising = run(rising))
  })
  dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
  saveRDS(saved, RUNS_FILE)
}

out <- do.call(rbind, lapply(saved, function(r) {
  gap <- world_growth(r$held$world_gdp, r$held$draws$loss) - world_growth(r$rising$world_gdp, r$rising$draws$loss)
  yrs <- as.integer(names(r$held$world_gdp))
  w <- colSums(gap[yrs > PROJECTION_FROM & yrs <= PROJECTION_FROM + DECADE, , drop = FALSE])
  data.frame(setting = r$setting, rate_per_decade = 10 * r$rate, past_decade = stats::median(w),
             past_decade_low = unname(stats::quantile(w, 0.025)), past_decade_high = unname(stats::quantile(w, 0.975)))
}))
print(out, row.names = FALSE)
utils::write.csv(out, file.path(OUT_DIR, "past_decade_loss.csv"), row.names = FALSE)
