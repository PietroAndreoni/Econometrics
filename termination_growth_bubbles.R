# Largest fall of world GDP growth caused by a termination shock, against the
# warming geoengineering masked when it stopped: settings 2, 3 and 4 of the app
# snapshot "Comparison_arms_with_spells" (20-year deviations with a fixed SD;
# linear arms, quadratic arms, quadratic arms held through one-SD spells),
# every forcing (FaIR median), geoengineering holding warming at 1.5 C from
# 2025 with the uniform pattern, terminated in each of 2040, ..., 2090 (catch-up
# time 4 years), economic development following each forcing's SSP, natural
# variability as joint 5-year blocks (100 paths), as on the app's
# Geoengineering page of the snapshot.
#
# For each run: masked warming, the background warming less the sustained one
# in the termination year (C); the largest fall of world GDP growth, the
# largest over the years from the termination of the growth with sustained
# geoengineering less that with termination (pp a year), at each coefficient
# draw with its noise path (the same draws and noise in both runs): the median
# and the 2.5-97.5% range (the impact function's uncertainty and natural
# variability together).
#
# From the project root: Rscript termination_growth_bubbles.R
# Also the rebound: the largest shortfall of world GDP after the termination
# against never deploying (% of that GDP; negative: always above it).
# Writes results/termination_growth/termination_growth_bubbles.csv and the
# per-draw series (termination_draws.rds); the plots:
# termination_bubbles_plot.R.

suppressPackageStartupMessages({
  library(ggplot2)
  library(fixest)
})
`%||%` <- function(a, b) if (is.null(a)) b else a
for (f in c("response.R", "projection.R", "fit.R", "exposure.R")) source(file.path("apps", "response_explorer", "R", f))

SNAPSHOT <- file.path("results", "response_explorer", "app_snapshots", "Comparison_arms_with_spells.rds")
OUT_DIR <- file.path("results", "termination_growth")
SETTINGS <- 2:4
HELD <- 1.5
TAU <- 4
YEARS <- seq(2040L, 2090L, by = 10L)
NOISE <- "blocks"
N_PATHS <- 100L

EXPLORER <- readRDS(file.path("results", "response_explorer", "panels.rds"))
SCEN <- readRDS(file.path("results", "response_explorer", "scenarios.rds"))
snap <- readRDS(SNAPSHOT)

# A setting of the snapshot as the app builds it (only the options these
# settings use: no exposure, lags, controls, convergence or caps).
spec_of <- function(n) {
  i <- snap$settings[[n]]$inputs
  moderators <- i$moderators
  o <- list(gdp = i$gdp, climate = i$climate, weight = i$weight, units = c(TM = i$units_T, RR = i$units_P),
            baseline = i$baseline, style = i$style, form = c(TM = i$form_T, RR = i$form_P),
            symmetric = c(TM = isTRUE(i$symmetric_T), RR = isTRUE(i$symmetric_P)),
            lags = if (isTRUE(i$use_lags)) i$lags else 0L,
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
specs <- lapply(SETTINGS, spec_of)
# Quadratic arms with the marginal effect capped at the sample support (the
# app's option, R/response.R arm_value()): in each country-year whose
# deviation is beyond the 1st or 99th percentile of the deviations in the
# data, each squared arm goes on along its tangent at the edge.
CAPPED_LABEL <- "Deviations, quadratic arms, capped at support"
capped <- specs[[which(SETTINGS == 3L)]]
capped$label <- CAPPED_LABEL
support <- EXPLORER$support[["PWT | ERA5 | 20-year | population | SD | linear | "]]
capped$model$support_edge <- lapply(c(TM = "TM", RR = "RR"), function(v) {
  unname(unlist(support[support$variable == v, c("q01", "q99")]))
})
specs <- c(specs, list(capped))
# `Rscript termination_growth_bubbles.R capped`: only the capped setting, its
# results merged into the saved ones (those of the other settings kept).
ONLY_CAPPED <- "capped" %in% commandArgs(TRUE)
if (ONLY_CAPPED) specs <- list(capped)

forcings <- names(SCEN$scenarios)
runs <- list()
# The per-draw series of each run (years from the termination x draws): the
# growth gap, sustained less terminated (pp), and the GDP shortfall against
# never deploying (%), for other measures (termination_bubbles_plot.R).
series <- list()
# Each country's largest growth fall after the termination against sustained
# geoengineering (pp; at the estimated coefficients, mean over the noise
# paths): its GDP is the SSP's times 1 + its loss / 100.
country_falls <- list()
# The store of the projections (project_setting() results with the draws), one
# file per setting, forcing and path (never, sustained, terminated_<year>; held
# at HELD, tau TAU, uniform pattern, NOISE with N_PATHS): computed once,
# then read (also by termination_never_loss.R).
RUN_DIR <- file.path(OUT_DIR, "runs")
run_file <- function(setting, forcing, path) {
  file.path(RUN_DIR, paste0(gsub("[^A-Za-z0-9]+", "_", setting), "__", forcing, "__", path, ".rds"))
}
run_cached <- function(setting, forcing, path, compute) {
  f <- run_file(setting, forcing, path)
  if (file.exists(f)) return(readRDS(f))
  r <- compute()
  dir.create(RUN_DIR, showWarnings = FALSE, recursive = TRUE)
  saveRDS(r, f)
  r
}
worst_decade <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 10L) return(NA_real_)
  max(stats::filter(x, rep(1, 10L), sides = 1), na.rm = TRUE)
}
country_growth <- function(r) {
  loss <- tapply(r$countries$loss, list(r$countries$iso3, r$countries$year), sum)
  gdp <- SCEN$ssp$gdp[SCEN$ssp$gdp$ssp == r$ssp, ]
  gdp <- tapply(gdp$gdp, list(gdp$iso3, gdp$year), sum)[rownames(loss), colnames(loss), drop = FALSE]
  level <- gdp * (1 + loss / 100)
  cbind(NA, 100 * (level[, -1, drop = FALSE] / level[, -ncol(level), drop = FALSE] - 1))
}
for (s in specs) {
  m <- s$model
  variability <- EXPLORER$variability[[paste(m$gdp, m$climate, m$weight %||% "population", sep = " | ")]]
  for (forcing in forcings) {
    g <- SCEN$gmt[SCEN$gmt$scenario == forcing, ]
    background <- stats::setNames(g$median, g$year)
    sustained <- termination_path(background, HELD)
    # Every projection is saved (RUN_DIR, one file each) and read back when
    # there: no path is projected twice.
    project <- function(gmt, path) {
      run_cached(s$label, forcing, path, function() {
        project_setting(s, SCEN, forcing, gmt = gmt, variability = variability, noise = NOISE, n_paths = N_PATHS,
                        keep_draws = TRUE)
      })
    }
    base <- project(sustained, "sustained")
    g_sustained <- world_growth(base$world_gdp, base$draws$loss)
    # Never deployed: the background warming itself (GDP relative to the SSP's, 1 + loss / 100).
    never <- project(background, "never")
    gdp_never <- 1 + never$draws$loss / 100
    for (y in YEARS) {
      t0 <- Sys.time()
      term <- project(termination_path(background, HELD, y, TAU), paste0("terminated_", y))
      fall <- g_sustained - world_growth(term$world_gdp, term$draws$loss)
      after <- as.integer(names(base$world_gdp)) >= y
      worst <- apply(fall[after, , drop = FALSE], 2, max, na.rm = TRUE)
      # Rebound: the largest shortfall of GDP after the termination against
      # never deploying (%; negative: always above it).
      shortfall <- 100 * (1 - (1 + term$draws$loss / 100) / gdp_never)
      rebound <- apply(shortfall[after, , drop = FALSE], 2, max, na.rm = TRUE)
      # (At the estimate with the mean over the noise paths: the point series.)
      point <- max((base$global$growth - term$global$growth)[after], na.rm = TRUE)
      masked <- unname(background[as.character(y)] - sustained[as.character(y)])
      g_term <- country_growth(term)
      g_sust <- country_growth(base)[rownames(g_term), , drop = FALSE]
      cols <- as.integer(colnames(g_term)) >= y
      cfall <- apply((g_sust - g_term)[, cols, drop = FALSE], 1, max, na.rm = TRUE)
      # The largest 10-year loss (sum over 10 consecutive years from the
      # termination of the growth gap, pp), the country's and the world's (at
      # the estimated coefficients, mean over the noise paths).
      cdecade <- apply((g_sust - g_term)[, cols, drop = FALSE], 1, function(x) worst_decade(x[is.finite(x)]))
      wdecade <- worst_decade((base$global$growth - term$global$growth)[after])
      country_falls[[length(country_falls) + 1]] <- data.frame(setting = s$label, forcing = forcing, termination = y,
                                                               masked = masked, iso3 = names(cfall), fall = unname(cfall),
                                                               decade = unname(cdecade), world_decade = wdecade)
      series[[length(series) + 1]] <- list(setting = s$label, forcing = forcing, termination = y, masked = masked,
                                           years = as.integer(names(base$world_gdp))[after],
                                           gap = fall[after, , drop = FALSE], shortfall = shortfall[after, , drop = FALSE])
      runs[[length(runs) + 1]] <- data.frame(
        setting = s$label, forcing = forcing, rcp = SCEN$scenarios[[forcing]], termination = y, masked = masked,
        fall_median = stats::median(worst), fall_low = unname(stats::quantile(worst, 0.025)),
        fall_high = unname(stats::quantile(worst, 0.975)), fall_point = point,
        rebound_median = stats::median(rebound), rebound_low = unname(stats::quantile(rebound, 0.025)),
        rebound_high = unname(stats::quantile(rebound, 0.975)))
      message(sprintf("%-32s %s %d: masked %.2f C, largest fall %.2f [%.2f, %.2f] pp, rebound %.2f%% (%.0f s)", s$label, forcing, y,
                      masked, stats::median(worst), stats::quantile(worst, 0.025), stats::quantile(worst, 0.975), stats::median(rebound),
                      as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    }
  }
}
res <- do.call(rbind, runs)
falls <- do.call(rbind, country_falls)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
if (ONLY_CAPPED) {
  # Keep the saved results of the other settings.
  done <- vapply(specs, `[[`, "", "label")
  old <- utils::read.csv(file.path(OUT_DIR, "termination_growth_bubbles.csv"))
  res <- rbind(old[!old$setting %in% done, ], res)
  series <- c(Filter(function(r) !r$setting %in% done, readRDS(file.path(OUT_DIR, "termination_draws.rds"))), series)
  falls_file <- file.path(OUT_DIR, "termination_growth_country_falls.csv")
  if (file.exists(falls_file)) {
    old <- utils::read.csv(falls_file)
    falls <- rbind(old[!old$setting %in% done, ], falls)
  }
}
saveRDS(series, file.path(OUT_DIR, "termination_draws.rds"))
# (Not termination_country_falls.csv: termination_country_falls.R writes that.)
utils::write.csv(falls, file.path(OUT_DIR, "termination_growth_country_falls.csv"), row.names = FALSE)
utils::write.csv(res, file.path(OUT_DIR, "termination_growth_bubbles.csv"), row.names = FALSE)
message("Wrote ", file.path(OUT_DIR, "termination_growth_bubbles.csv"), "; plot with Rscript termination_bubbles_plot.R")
