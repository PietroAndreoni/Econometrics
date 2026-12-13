# Countries' growth falls after a termination shock, per C of warming released,
# against income, on three runs that differ in the termination's timing and in
# the background forcing (SSP1-2.6 terminated in 2060, SSP2-4.5 in 2070,
# SSP3-7.0 in 2040), under settings 2, 3 and 4 of the app snapshot
# "Comparison_arms_with_spells" (as termination_growth_bubbles.R: held at 1.5 C,
# uniform pattern, tau = 4 years, joint 5-year blocks, 100 paths).
#
# Saves every run's whole projection (sustained and terminated:
# project_setting() results with the draws) to
# results/termination_growth/termination_country_runs.rds, so that other
# measures need no rerun; with `REUSE` TRUE it reads them back.
#
# For each country and run: the largest fall of its GDP growth after the
# termination against sustained geoengineering (pp; at the estimated
# coefficients, mean over the noise paths), over the warming released in the
# decade after termination (C; global warming 10 years on less that of
# sustained geoengineering). Checks that the per-C falls agree across the three
# runs, then plots their mean against GDP per capita (SSP, 2025), by World Bank
# specification (colour), region (shape) and population (size).
#
# From the project root: Rscript termination_country_falls.R
# Writes results/termination_growth/termination_country_falls.{csv,png}.

suppressPackageStartupMessages({
  library(ggplot2)
  library(fixest)
})
`%||%` <- function(a, b) if (is.null(a)) b else a
for (f in c("response.R", "projection.R", "fit.R", "exposure.R")) source(file.path("apps", "response_explorer", "R", f))

OUT_DIR <- file.path("results", "termination_growth")
RUNS_FILE <- file.path(OUT_DIR, "termination_country_runs.rds")
REUSE <- file.exists(RUNS_FILE)
RUNS <- data.frame(forcing = c("ssp126", "ssp245", "ssp370"), termination = c(2060L, 2070L, 2040L))
SETTINGS <- 2:4
HELD <- 1.5
TAU <- 4
NOISE <- "blocks"
N_PATHS <- 100L

EXPLORER <- readRDS(file.path("results", "response_explorer", "panels.rds"))
SCEN <- readRDS(file.path("results", "response_explorer", "scenarios.rds"))
snap <- readRDS(file.path("results", "response_explorer", "app_snapshots", "Comparison_arms_with_spells.rds"))

# The settings as the app builds them (as termination_growth_bubbles.R).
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

background_of <- function(forcing) {
  g <- SCEN$gmt[SCEN$gmt$scenario == forcing, ]
  stats::setNames(g$median, g$year)
}
if (REUSE) {
  saved <- readRDS(RUNS_FILE)
} else {
  saved <- list()
  for (n in SETTINGS) {
    s <- spec_of(n)
    variability <- EXPLORER$variability[[paste(s$model$gdp, s$model$climate, s$model$weight %||% "population", sep = " | ")]]
    for (k in seq_len(nrow(RUNS))) {
      forcing <- RUNS$forcing[[k]]
      y <- RUNS$termination[[k]]
      background <- background_of(forcing)
      project <- function(gmt) {
        project_setting(s, SCEN, forcing, gmt = gmt, variability = variability, noise = NOISE, n_paths = N_PATHS,
                        keep_draws = TRUE)
      }
      t0 <- Sys.time()
      saved[[length(saved) + 1]] <- list(setting = s$label, forcing = forcing, termination = y,
                                         sustained = project(termination_path(background, HELD)),
                                         terminated = project(termination_path(background, HELD, y, TAU)))
      message(sprintf("%s %s %d (%.0f s)", s$label, forcing, y, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    }
  }
  dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
  saveRDS(saved, RUNS_FILE)
}

# Each country's growth (% a year): the SSP's GDP times 1 + its loss / 100.
country_growth <- function(r) {
  loss <- tapply(r$countries$loss, list(r$countries$iso3, r$countries$year), sum)
  gdp <- SCEN$ssp$gdp[SCEN$ssp$gdp$ssp == r$ssp, ]
  gdp <- tapply(gdp$gdp, list(gdp$iso3, gdp$year), sum)[rownames(loss), colnames(loss), drop = FALSE]
  level <- gdp * (1 + loss / 100)
  cbind(NA, 100 * (level[, -1, drop = FALSE] / level[, -ncol(level), drop = FALSE] - 1))
}
falls <- do.call(rbind, lapply(saved, function(r) {
  background <- background_of(r$forcing)
  at <- as.character(r$termination + 10L)
  release <- unname(termination_path(background, HELD, r$termination, TAU)[at] - termination_path(background, HELD)[at])
  g_term <- country_growth(r$terminated)
  g_sust <- country_growth(r$sustained)[rownames(g_term), , drop = FALSE]
  after <- as.integer(colnames(g_term)) >= r$termination
  fall <- apply((g_sust - g_term)[, after, drop = FALSE], 1, max, na.rm = TRUE)
  data.frame(setting = r$setting, run = sprintf("%s %d", r$forcing, r$termination), release = release,
             iso3 = names(fall), fall = unname(fall), per_c = unname(fall) / release)
}))

# Agreement across the runs: the correlation of the countries' per-C falls
# between each pair of runs, and the median ratio to the countries' mean.
check <- do.call(rbind, lapply(split(falls, falls$setting), function(d) {
  w <- stats::reshape(d[c("iso3", "run", "per_c")], idvar = "iso3", timevar = "run", direction = "wide")
  m <- as.matrix(w[-1])
  cc <- stats::cor(m, use = "pairwise.complete.obs")
  data.frame(setting = d$setting[[1]], runs = paste(sub("per_c.", "", colnames(m)), collapse = " / "),
             release = paste(sprintf("%.2f", tapply(d$release, d$run, mean)[sub("per_c.", "", colnames(m))]), collapse = " / "),
             min_correlation = min(cc[upper.tri(cc)]),
             median_ratio_to_mean = paste(sprintf("%.2f", apply(m / rowMeans(m), 2, stats::median, na.rm = TRUE)),
                                          collapse = " / "))
}))
print(check, row.names = FALSE)

# Income (SSP2 GDP per capita, 2025), population (SSP2, 2025), World Bank region.
pick <- function(tab, column) {
  x <- tab[tab$ssp == "SSP2" & tab$year == PROJECTION_FROM, ]
  c(tapply(x[[column]], x$iso3, sum))
}
gdppc <- pick(SCEN$ssp$gdppc, "gdppc")
pop <- pick(SCEN$ssp$gdp, "gdp")[names(gdppc)] / gdppc
wb <- jsonlite::fromJSON(file.path("data", "country_groups", "wb_countries.json"))[[2]]
region <- stats::setNames(trimws(wb$region$value), wb$id)

pooled <- stats::aggregate(per_c ~ setting + iso3, falls, mean)
pooled$income <- gdppc[pooled$iso3]
pooled$population <- pop[pooled$iso3]
pooled$region <- region[pooled$iso3]
pooled <- pooled[is.finite(pooled$income) & !is.na(pooled$region), ]
pooled$setting <- factor(pooled$setting, levels = unique(falls$setting))
utils::write.csv(pooled, file.path(OUT_DIR, "termination_country_falls.csv"), row.names = FALSE)

p <- ggplot(pooled, aes(income, per_c, colour = setting, shape = region)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_point(aes(size = population / 1e6), alpha = 0.6, stroke = 0.7) +
  scale_x_log10(labels = scales::label_dollar(accuracy = 1)) +
  scale_colour_manual(values = c("#2a78d6", "#1baf7a", "#eb6834"), name = "Specification") +
  scale_shape_manual(values = c(16, 17, 15, 18, 8, 3, 4), name = "World Bank region") +
  scale_size_area(max_size = 9, breaks = c(10, 100, 1000), name = "Population 2025 (m)") +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1)),
         shape = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(x = "GDP per capita, 2025 (SSP2, log scale)",
       y = "Largest fall of the country's GDP growth after termination\nper C of warming released (pp per C)",
       title = "Termination shocks by country: growth fall per C of released warming against income",
       subtitle = paste0("Mean over three runs (SSP1-2.6 terminated in 2060, SSP2-4.5 in 2070, SSP3-7.0 in 2040) of the ",
                         "country's largest growth fall against sustained geoengineering over the warming released\nin the ",
                         "decade after termination; held at ", HELD, " C, uniform pattern, tau = ", TAU, " years; estimated ",
                         "coefficients, mean over ", N_PATHS, " noise paths.")) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "right", panel.grid.minor = element_blank(), plot.subtitle = element_text(size = 8.5))
ggsave(file.path(OUT_DIR, "termination_country_falls.png"), p, width = 11, height = 7, dpi = 170, bg = "white")
message("Wrote ", file.path(OUT_DIR, "termination_country_falls.png"))
