# A high termination (SSP3-7.0 terminated in 2080; held at 1.5 C, uniform
# pattern, tau = 4 years) under settings 2-4 of the snapshot
# "Comparison_arms_with_spells" (joint 5-year blocks, 100 paths), with the
# response as estimated and with its marginal effect capped at the sample
# support: beyond the 1st and 99th percentiles of the deviations in the data
# (build_models.R support; T -2.33 / 2.44 SD, P -2.35 / 2.91 SD) each squared
# arm continues along its tangent at the edge, so the response goes on
# linearly with the slope it has at the edge (the climate interactions of the
# arms likewise). Inside the support nothing changes; linear arms are
# unchanged (constant marginal effect), so they are run once.
#
# Saves every projection to results/termination_growth/termination_capped_runs.rds
# (reused if present). Writes termination_capped.{csv,png}: world growth gap
# after termination, worst-decade loss and rebound, and the country maps of the
# worst-decade loss per C released, as estimated and capped (quadratic arms).
#
# From the project root: Rscript termination_capped.R

suppressPackageStartupMessages({
  library(ggplot2)
  library(fixest)
  library(patchwork)
})
`%||%` <- function(a, b) if (is.null(a)) b else a
for (f in c("response.R", "projection.R", "fit.R", "exposure.R")) source(file.path("apps", "response_explorer", "R", f))

OUT_DIR <- file.path("results", "termination_growth")
RUNS_FILE <- file.path(OUT_DIR, "termination_capped_runs.rds")
FORCING <- "ssp370"
TERMINATION <- 2080L
SETTINGS <- 2:4
HELD <- 1.5
TAU <- 4
NOISE <- "blocks"
N_PATHS <- 100L
DECADE <- 10L

EXPLORER <- readRDS(file.path("results", "response_explorer", "panels.rds"))
SCEN <- readRDS(file.path("results", "response_explorer", "scenarios.rds"))
snap <- readRDS(file.path("results", "response_explorer", "app_snapshots", "Comparison_arms_with_spells.rds"))
SUPPORT <- EXPLORER$support[["PWT | ERA5 | 20-year | population | SD | linear | "]]
SUPPORT <- lapply(stats::setNames(c("TM", "RR"), c("TM", "RR")), function(v) {
  unname(unlist(SUPPORT[SUPPORT$variable == v, c("q01", "q99")]))
})

# The capped arms: the app's option (R/response.R arm_value()), the model with
# the support edges of its deviations.
capped_spec <- function(s) {
  s$model$support_edge <- SUPPORT
  s
}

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
paths <- list(never = background, sustained = termination_path(background, HELD),
              terminated = termination_path(background, HELD, TERMINATION, TAU))
at <- as.character(TERMINATION + DECADE)
release <- unname(paths$terminated[at] - paths$sustained[at])

if (file.exists(RUNS_FILE)) {
  saved <- readRDS(RUNS_FILE)
} else {
  saved <- list()
  for (n in SETTINGS) {
    s <- spec_of(n)
    variability <- EXPLORER$variability[[paste(s$model$gdp, s$model$climate, s$model$weight %||% "population", sep = " | ")]]
    quadratic <- any(grepl("_(pos|neg|sym)2", names(s$model$coef)))
    for (capped in if (quadratic) c(FALSE, TRUE) else FALSE) {
      sc <- if (capped) capped_spec(s) else s
      t0 <- Sys.time()
      runs <- lapply(paths, function(gmt) {
        project_setting(sc, SCEN, FORCING, gmt = gmt, variability = variability, noise = NOISE, n_paths = N_PATHS,
                        keep_draws = TRUE)
      })
      saved[[length(saved) + 1]] <- c(list(setting = s$label, capped = capped), runs)
      message(sprintf("%s, capped %s (%.0f s)", s$label, capped, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    }
    # Linear arms: the capped response is the estimated one.
    if (!quadratic) saved[[length(saved) + 1]] <- utils::modifyList(saved[[length(saved)]], list(capped = TRUE))
  }
  dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
  saveRDS(saved, RUNS_FILE)
}

# World: growth gap (sustained less terminated, pp) by year and draw; the
# worst 10-year sum and the rebound (largest shortfall against never deploying).
years <- as.integer(names(saved[[1]]$sustained$world_gdp))
after <- years >= TERMINATION
roll <- function(x) max(stats::filter(x, rep(1, DECADE), sides = 1), na.rm = TRUE)
world <- lapply(saved, function(r) {
  gap <- world_growth(r$sustained$world_gdp, r$sustained$draws$loss) -
    world_growth(r$terminated$world_gdp, r$terminated$draws$loss)
  shortfall <- 100 * (1 - (1 + r$terminated$draws$loss / 100) / (1 + r$never$draws$loss / 100))
  decade <- apply(gap[after, , drop = FALSE], 2, roll)
  rebound <- apply(shortfall[after, , drop = FALSE], 2, max, na.rm = TRUE)
  q <- function(x, p) unname(stats::quantile(x, p, na.rm = TRUE))
  list(path = data.frame(setting = r$setting, capped = r$capped, year = years[after],
                         gap = apply(gap[after, , drop = FALSE], 1, stats::median),
                         low = apply(gap[after, , drop = FALSE], 1, q, 0.025),
                         high = apply(gap[after, , drop = FALSE], 1, q, 0.975)),
       summary = data.frame(setting = r$setting, capped = r$capped, release = release,
                            decade = stats::median(decade), decade_low = q(decade, 0.025), decade_high = q(decade, 0.975),
                            rebound = stats::median(rebound), rebound_low = q(rebound, 0.025),
                            rebound_high = q(rebound, 0.975)))
})
summary <- do.call(rbind, lapply(world, `[[`, "summary"))
path <- do.call(rbind, lapply(world, `[[`, "path"))
print(summary, row.names = FALSE, digits = 3)

# Countries: worst 10-year sum of the growth gap per C released.
country_growth <- function(r) {
  loss <- tapply(r$countries$loss, list(r$countries$iso3, r$countries$year), sum)
  gdp <- SCEN$ssp$gdp[SCEN$ssp$gdp$ssp == r$ssp, ]
  gdp <- tapply(gdp$gdp, list(gdp$iso3, gdp$year), sum)[rownames(loss), colnames(loss), drop = FALSE]
  level <- gdp * (1 + loss / 100)
  cbind(NA, 100 * (level[, -1, drop = FALSE] / level[, -ncol(level), drop = FALSE] - 1))
}
countries <- do.call(rbind, lapply(saved, function(r) {
  g_term <- country_growth(r$terminated)
  g_sust <- country_growth(r$sustained)[rownames(g_term), , drop = FALSE]
  cols <- as.integer(colnames(g_term)) >= TERMINATION
  d <- apply((g_sust - g_term)[, cols, drop = FALSE], 1, function(x) roll(x[is.finite(x)]))
  data.frame(setting = r$setting, capped = r$capped, iso3 = names(d), decade = unname(d), per_c = unname(d) / release)
}))
utils::write.csv(merge(summary, aggregate(per_c ~ setting + capped, countries, stats::median),
                       by = c("setting", "capped")),
                 file.path(OUT_DIR, "termination_capped.csv"), row.names = FALSE)
utils::write.csv(countries, file.path(OUT_DIR, "termination_capped_countries.csv"), row.names = FALSE)

# Figure.
LEVELS <- unique(summary$setting)
COLOURS <- stats::setNames(c("#2a78d6", "#1baf7a", "#eb6834"), LEVELS)
lab <- function(capped) ifelse(capped, "Capped at the support", "As estimated")
path$setting <- factor(path$setting, LEVELS)
path$response <- lab(path$capped)
summary$setting <- factor(summary$setting, LEVELS)
summary$response <- factor(lab(summary$capped), lab(c(FALSE, TRUE)))
dodge <- position_dodge(width = 0.5)

top <- ggplot(path[!(path$capped & grepl("linear", path$setting)), ],
              aes(year, gap, colour = setting, linetype = response, fill = setting)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_ribbon(data = function(d) d[!d$capped, ], aes(ymin = low, ymax = high), alpha = 0.12, colour = NA) +
  geom_line(linewidth = 0.8) +
  scale_colour_manual(values = COLOURS, name = "Specification") +
  scale_fill_manual(values = COLOURS, guide = "none") +
  scale_linetype_manual(values = c(`As estimated` = "solid", `Capped at the support` = "22"), name = "Response") +
  labs(x = NULL, y = "World growth gap,\nsustained less terminated (pp)",
       title = "World growth after termination") +
  theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank())
bars <- function(y, lo, hi, ylab, title) {
  ggplot(summary, aes(setting, .data[[y]], colour = setting, shape = response)) +
    geom_hline(yintercept = 0, colour = "grey50") +
    geom_pointrange(aes(ymin = .data[[lo]], ymax = .data[[hi]]), position = dodge, size = 0.5) +
    scale_colour_manual(values = COLOURS, guide = "none") +
    scale_shape_manual(values = c(16, 1), guide = "none") +
    scale_x_discrete(labels = function(x) sub("^Deviations, ", "", x)) +
    labs(x = NULL, y = ylab, title = title) +
    theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank())
}
decade <- bars("decade", "decade_low", "decade_high", "pp (about % of GDP)", "Worst 10-year loss")
rebound <- bars("rebound", "rebound_low", "rebound_high", "% of GDP", "Rebound: shortfall against never deploying")

wb <- jsonlite::fromJSON(file.path("data", "country_groups", "wb_countries.json"))[[2]]
world_map <- sf::st_transform(SCEN$world[SCEN$world$iso3 != "ATA", ], "+proj=robin")
q <- countries[grepl("quadratic arms$", countries$setting), ]
q$response <- factor(lab(q$capped), lab(c(FALSE, TRUE)))
maps <- do.call(rbind, lapply(split(q, q$response), function(x) {
  m <- world_map
  m$per_c <- x$per_c[match(m$iso3, x$iso3)]
  m$response <- x$response[[1]]
  m
}))
map <- ggplot(maps) +
  geom_sf(aes(fill = per_c), colour = "white", linewidth = 0.05) +
  facet_wrap(~response, ncol = 1) +
  scale_fill_distiller(palette = "YlOrRd", direction = 1, na.value = "grey90", limits = c(0, NA),
                       oob = scales::squish, name = "pp per C\nreleased") +
  labs(title = "Worst 10-year loss per C released, quadratic arms") +
  theme_void(base_size = 10) + theme(strip.text = element_text(face = "bold"), legend.position = "right")

left <- top / (decade | rebound) + plot_layout(heights = c(1.3, 1), guides = "collect") &
  theme(legend.position = "bottom", legend.box = "vertical")
p <- wrap_plots(wrap_elements(full = left), wrap_elements(full = map), nrow = 1, widths = c(1.3, 1)) +
  plot_annotation(
    title = sprintf("Termination of SSP3-7.0 in %d (%.2f C released in the decade): response as estimated and capped at the sample support",
                    TERMINATION, release),
    subtitle = paste0("Held at ", HELD, " C until ", TERMINATION, ", uniform pattern, tau = ", TAU, " years; settings of ",
                      "\"Comparison_arms_with_spells\"; joint 5-year blocks, ", N_PATHS, " noise paths; medians and 2.5-97.5% ",
                      "over draws (band: as estimated); filled points: as estimated, open: capped.\nCapped: beyond the 1st/99th percentiles of the deviations (T ",
                      sprintf("%.2f/%.2f", SUPPORT$TM[[1]], SUPPORT$TM[[2]]), " SD, P ",
                      sprintf("%.2f/%.2f", SUPPORT$RR[[1]], SUPPORT$RR[[2]]),
                      " SD) the response goes on linearly with its slope at the edge; linear arms unchanged."),
    theme = theme(plot.title = element_text(face = "bold"), plot.subtitle = element_text(size = 8.5)))
ggsave(file.path(OUT_DIR, "termination_capped.png"), p, width = 16, height = 9, dpi = 170, bg = "white")
message("Wrote ", file.path(OUT_DIR, "termination_capped.png"))
