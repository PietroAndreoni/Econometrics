# How far out of the estimation sample the local warming of a termination goes:
# for each run of termination_growth_bubbles.R (forcing x termination year;
# held at 1.5 C, uniform pattern, tau = 4 years), each country's T deviation
# from its trailing 20-year mean in its fixed SD (the regressor of the
# snapshot's settings: PWT x ERA5, 20-year deviations, fixed SD), from its
# CMIP6 slope times global warming over the 1970-2023 mean plus natural
# variability (detrended historical T, joint 5-year blocks, 100 paths, the
# app's seed), in the 10 years from the termination. Out of sample: beyond the
# 99th percentile of the deviations in the data (build_models.R support; unit
# effects and linear trends, as the settings; 1% of the data by construction).
#
# For each run: the population share (SSP2 2025) of country-years beyond it,
# mean over the noise paths (%), with geoengineering terminated and sustained;
# and the share of population in countries whose mean forced deviation over
# the decade is beyond it.
#
# From the project root: Rscript termination_oos.R
# Writes results/termination_growth/termination_oos.csv and, by country,
# termination_oos_countries.csv.

suppressPackageStartupMessages(library(ggplot2))
`%||%` <- function(a, b) if (is.null(a)) b else a
for (f in c("response.R", "projection.R")) source(file.path("apps", "response_explorer", "R", f))

OUT_DIR <- file.path("results", "termination_growth")
WINDOW <- 20L
DECADE <- 10L
HELD <- 1.5
TAU <- 4
N_PATHS <- 100L
FORCINGS <- c("ssp119", "ssp126", "ssp434", "ssp245", "ssp460", "ssp370", "ssp585")
YEARS <- seq(2040L, 2090L, by = 10L)

SCEN <- readRDS(file.path("results", "response_explorer", "scenarios.rds"))
PANELS <- readRDS(file.path("results", "response_explorer", "panels.rds"))
q99 <- PANELS$support[["PWT | ERA5 | 20-year | population | SD | linear | "]]
q99 <- unname(q99$q99[q99$variable == "TM"])
variability <- PANELS$variability[["PWT | ERA5 | population"]]
units <- PANELS$units[["PWT | ERA5 | 20-year | population | SD"]]
pattern <- SCEN$pattern$population

gdp <- SCEN$ssp$gdp[SCEN$ssp$gdp$ssp == "SSP2" & SCEN$ssp$gdp$year == PROJECTION_FROM, ]
pc <- SCEN$ssp$gdppc[SCEN$ssp$gdppc$ssp == "SSP2" & SCEN$ssp$gdppc$year == PROJECTION_FROM, ]
gdp_c <- c(tapply(gdp$gdp, gdp$iso3, sum))
pop <- gdp_c / c(tapply(pc$gdppc, pc$iso3, sum))[names(gdp_c)]
iso <- Reduce(intersect, list(rownames(variability$TM), units$GID_0, pattern$iso3[is.finite(pattern$t_slope)],
                              names(pop)[is.finite(pop) & pop > 0]))
w <- as.numeric(pop[iso] / sum(pop[iso]))
slope <- pattern$t_slope[match(iso, pattern$iso3)]
sd_t <- units$sd_T[match(iso, units$GID_0)]

history <- seq(PROJECTION_FROM - 31L, PROJECTION_TO)
idx <- with_seed(VARIABILITY_SEED, noise_indices(N_PATHS, length(history), length(variability$years), VARIABILITY_BLOCK))
noise <- variability$TM[iso, idx, drop = FALSE]  # countries x (years x paths)

# The population share of country-years beyond q99 in years `at` (mean over
# the paths) and of countries whose mean forced deviation there is beyond it.
exceed <- function(gmt, reference, at) {
  rows <- match(at, history)
  share <- numeric(N_PATHS)
  forced_out <- 0
  country <- stats::setNames(numeric(length(iso)), iso)
  for (i in seq_along(iso)) {
    forced <- slope[[i]] * (unname(gmt[as.character(history)]) - reference)
    X <- forced + matrix(noise[i, ], length(history))
    dev <- (X[rows, , drop = FALSE] - window_means(X, rows, WINDOW)) / sd_t[[i]]
    share <- share + w[[i]] * colMeans(dev > q99)
    country[[i]] <- 100 * mean(dev > q99)
    fdev <- (forced[rows] - window_means(matrix(forced), rows, WINDOW)[, 1]) / sd_t[[i]]
    forced_out <- forced_out + w[[i]] * (mean(fdev) > q99)
  }
  countries[[length(countries) + 1]] <<- country
  c(share = 100 * mean(share), forced_countries = 100 * forced_out)
}
countries <- list()

by_country <- list()
out <- do.call(rbind, lapply(FORCINGS, function(forcing) {
  g <- SCEN$gmt[SCEN$gmt$scenario == forcing, ]
  background <- stats::setNames(g$median, g$year)
  reference <- mean(background[as.character(1970:2023)])
  sustained <- termination_path(background, HELD)
  do.call(rbind, lapply(YEARS, function(y) {
    at <- y + seq_len(DECADE) - 1L
    a <- exceed(termination_path(background, HELD, y, TAU), reference, at)
    by_country[[length(by_country) + 1]] <<- data.frame(forcing = forcing, termination = y, iso3 = iso,
                                                         oos_share = unname(countries[[length(countries)]]))
    b <- exceed(sustained, reference, at)
    data.frame(forcing = forcing, termination = y, q99 = q99, oos_share = a[["share"]],
               oos_forced_countries = a[["forced_countries"]], oos_share_sustained = b[["share"]])
  }))
}))
print(out, row.names = FALSE, digits = 3)
utils::write.csv(out, file.path(OUT_DIR, "termination_oos.csv"), row.names = FALSE)
# Each country's share of out-of-sample years (%) in the decade from each termination.
utils::write.csv(do.call(rbind, by_country), file.path(OUT_DIR, "termination_oos_countries.csv"), row.names = FALSE)
