# How the impact functions behave without geoengineering: world GDP loss
# against global warming, decade by decade, for every forcing (FaIR median;
# economic development following each forcing's SSP) under the four
# specifications of termination_growth_bubbles.R (settings 2-4 of the snapshot
# "Comparison_arms_with_spells" and the quadratic arms capped at the sample
# support), natural variability as joint 5-year blocks (100 paths).
#
# For each decade 2030-39, ..., 2090-99: the mean global warming (C above
# 1850-1900), the mean world GDP loss (% of GDP against no climate change,
# accumulated from 2025; at the estimated coefficients, mean over the noise
# paths; 2.5-97.5% over coefficient draws with a noise path each, in the CSV)
# and the rate of warming (C per decade: least-squares slope over the decade).
#
# The never-deployed projections are read from, or saved to, the store of
# termination_growth_bubbles.R (results/termination_growth/runs). Writes never_loss_decades.{csv,png}.
# From the project root: Rscript termination_never_loss.R

suppressPackageStartupMessages({
  library(ggplot2)
  library(fixest)
})
`%||%` <- function(a, b) if (is.null(a)) b else a
for (f in c("response.R", "projection.R", "fit.R", "exposure.R")) source(file.path("apps", "response_explorer", "R", f))

OUT_DIR <- file.path("results", "termination_growth")
NOISE <- "blocks"
N_PATHS <- 100L
DECADES <- seq(2030L, 2090L, by = 10L)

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
background_of <- function(forcing) {
  g <- SCEN$gmt[SCEN$gmt$scenario == forcing, ]
  stats::setNames(g$median, g$year)
}
forcings <- names(SCEN$scenarios)

# The store of termination_growth_bubbles.R: one file per setting, forcing and
# path; the never-deployed paths are read from it, or computed and saved there.
RUN_DIR <- file.path(OUT_DIR, "runs")
run_file <- function(setting, forcing, path) {
  file.path(RUN_DIR, paste0(gsub("[^A-Za-z0-9]+", "_", setting), "__", forcing, "__", path, ".rds"))
}
{
  specs <- lapply(2:4, spec_of)
  # Quadratic arms capped at the support (the app's option, R/response.R arm_value()).
  capped <- specs[[2]]
  capped$label <- "Deviations, quadratic arms, capped at support"
  support <- EXPLORER$support[["PWT | ERA5 | 20-year | population | SD | linear | "]]
  capped$model$support_edge <- lapply(c(TM = "TM", RR = "RR"), function(v) {
    unname(unlist(support[support$variable == v, c("q01", "q99")]))
  })
  specs <- c(specs[1:2], list(capped), specs[3])
  saved <- list()
  for (s in specs) {
    m <- s$model
    variability <- EXPLORER$variability[[paste(m$gdp, m$climate, m$weight %||% "population", sep = " | ")]]
    for (forcing in forcings) {
      f <- run_file(s$label, forcing, "never")
      if (file.exists(f)) {
        r <- readRDS(f)
      } else {
        t0 <- Sys.time()
        r <- project_setting(s, SCEN, forcing, gmt = background_of(forcing), variability = variability, noise = NOISE,
                             n_paths = N_PATHS, keep_draws = TRUE)
        dir.create(RUN_DIR, showWarnings = FALSE, recursive = TRUE)
        saveRDS(r, f)
        message(sprintf("%s %s (%.0f s)", s$label, forcing, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
      }
      saved[[length(saved) + 1]] <- list(setting = s$label, forcing = forcing, result = r)
    }
  }
}

d <- do.call(rbind, lapply(saved, function(r) {
  gmt <- background_of(r$forcing)
  g <- r$result$global
  years <- as.integer(rownames(g))
  do.call(rbind, lapply(DECADES, function(first) {
    y <- first + 0:9
    t <- unname(gmt[as.character(y)])
    draws <- colMeans(r$result$draws$loss[years %in% y, , drop = FALSE])
    data.frame(setting = r$setting, forcing = r$forcing, rcp = SCEN$scenarios[[r$forcing]], decade = first,
               warming = mean(t), rate = 10 * unname(stats::coef(stats::lm(t ~ y))[2]),
               loss = mean(g$estimate[years %in% y]),
               loss_low = unname(stats::quantile(draws, 0.025)), loss_high = unname(stats::quantile(draws, 0.975)))
  }))
}))
utils::write.csv(d, file.path(OUT_DIR, "never_loss_decades.csv"), row.names = FALSE)

SETTINGS <- c("Deviations, linear arms", "Deviations, quadratic arms", "Deviations, quadratic arms, capped at support",
              "Deviations, quadratic + spells")
d$setting <- factor(sub("^Deviations, ", "", d$setting), sub("^Deviations, ", "", SETTINGS))
d$rcp <- factor(d$rcp, unique(SCEN$scenarios[forcings]))
p <- ggplot(d, aes(warming, loss, group = rcp)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_path(colour = "grey70", linewidth = 0.4) +
  geom_point(aes(colour = rate, shape = rcp), size = 2.6, stroke = 0.8) +
  facet_wrap(~setting, nrow = 2) +
  scale_colour_viridis_c(option = "plasma", end = 0.92, direction = -1, name = "Rate of warming\nin the decade\n(C per decade)") +
  scale_shape_manual(values = c(1, 17, 15, 18, 8, 3, 4)[seq_along(levels(d$rcp))], name = "Forcing") +
  labs(x = "Global warming, decade mean (C above 1850-1900)",
       y = "World GDP effect, decade mean\n(% of GDP against no climate change)",
       title = "No geoengineering: world GDP effect against global warming, decade by decade",
       subtitle = paste0("Decades 2030-39 to 2090-99 (grey lines join each forcing's decades); FaIR median warming; ",
                         "economic development follows each forcing's SSP; losses accumulate from 2025;\nestimated ",
                         "coefficients, mean over ", N_PATHS, " noise paths (joint 5-year blocks). Rate: least-squares slope ",
                         "of global warming over the decade.")) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), plot.subtitle = element_text(size = 8.5),
        panel.border = element_rect(colour = "grey80", fill = NA), strip.text = element_text(face = "bold"))
ggsave(file.path(OUT_DIR, "never_loss_decades.png"), p, width = 12, height = 8, dpi = 170, bg = "white")
message("Wrote ", file.path(OUT_DIR, "never_loss_decades.png"))
