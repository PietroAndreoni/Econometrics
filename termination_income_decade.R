# Countries' termination losses against their income: for each run of
# termination_growth_bubbles.R shown in the decade figures (forcings without
# SSP1-1.9 and SSP5-8.5, terminations 2040-2080; all four specifications) and
# with a world loss of at least MIN_WORLD pp, each country's largest 10-year
# loss after termination (sum over 10 consecutive years of the growth gap,
# sustained less terminated, pp; estimated coefficients, mean over the noise
# paths) per C of the warming released in the decade, against its GDP per
# capita in 2025 (SSP2).
#
# Each country an ellipse: centred on its median over the runs, as tall as the
# interquartile range over them, as wide as its population (2025) allows. Line
# and ribbon: population-weighted quantile regression of all country-runs on log income (natural
# spline, 4 df): median, and 10th-90th percentiles.
#
# From the project root: Rscript termination_income_decade.R (no projections:
# reads termination_growth_country_falls.csv).
# Writes results/termination_growth/termination_income_decade.{csv,png}.

suppressPackageStartupMessages(library(ggplot2))
`%||%` <- function(a, b) if (is.null(a)) b else a
source(file.path("apps", "response_explorer", "R", "projection.R"))

OUT_DIR <- file.path("results", "termination_growth")
DROP_FORCINGS <- c("ssp119", "ssp585")
DROP_YEARS <- 2090L
MIN_WORLD <- 1
HELD <- 1.5
TAU <- 4
SCEN <- readRDS(file.path("results", "response_explorer", "scenarios.rds"))

cd <- utils::read.csv(file.path(OUT_DIR, "termination_growth_country_falls.csv"))
cd <- cd[!cd$forcing %in% DROP_FORCINGS & !cd$termination %in% DROP_YEARS & cd$world_decade >= MIN_WORLD &
           is.finite(cd$decade), ]
# The warming released in the decade after termination (C).
runs <- unique(cd[c("forcing", "termination")])
runs$release <- vapply(seq_len(nrow(runs)), function(i) {
  g <- SCEN$gmt[SCEN$gmt$scenario == runs$forcing[[i]], ]
  background <- stats::setNames(g$median, g$year)
  at <- as.character(runs$termination[[i]] + 10L)
  unname(termination_path(background, HELD, runs$termination[[i]], TAU)[at] - termination_path(background, HELD)[at])
}, 0)
cd <- merge(cd, runs, by = c("forcing", "termination"))
cd$per_c <- cd$decade / cd$release

# Income and population (SSP2, 2025), World Bank region.
pick <- function(tab, column) {
  x <- tab[tab$ssp == "SSP2" & tab$year == PROJECTION_FROM, ]
  c(tapply(x[[column]], x$iso3, sum))
}
gdppc <- pick(SCEN$ssp$gdppc, "gdppc")
pop <- pick(SCEN$ssp$gdp, "gdp")[names(gdppc)] / gdppc
wb <- jsonlite::fromJSON(file.path("data", "country_groups", "wb_countries.json"))[[2]]
region <- stats::setNames(trimws(wb$region$value), wb$id)
cd$income <- gdppc[cd$iso3]
cd <- cd[is.finite(cd$income) & !is.na(region[cd$iso3]), ]
n_runs <- nrow(unique(cd[c("setting", "forcing", "termination")]))

countries <- do.call(rbind, lapply(split(cd, cd$iso3), function(d) {
  q <- stats::quantile(d$per_c, c(0.25, 0.5, 0.75), names = FALSE)
  data.frame(iso3 = d$iso3[[1]], income = d$income[[1]], population = unname(pop[d$iso3[[1]]]),
             region = unname(region[d$iso3[[1]]]), q25 = q[[1]], median = q[[2]], q75 = q[[3]], runs = nrow(d))
}))
utils::write.csv(countries, file.path(OUT_DIR, "termination_income_decade.csv"), row.names = FALSE)

# The ellipses, in log10 income: half-width from population.
theta <- seq(0, 2 * pi, length.out = 60)
half_width <- 0.015 + 0.07 * sqrt(countries$population / max(countries$population, na.rm = TRUE))
ellipses <- do.call(rbind, lapply(seq_len(nrow(countries)), function(i) {
  k <- countries[i, ]
  data.frame(iso3 = k$iso3, region = k$region, population = k$population,
             income = 10^(log10(k$income) + half_width[[i]] * cos(theta)),
             per_c = k$median + (k$q75 - k$q25) / 2 * sin(theta))
}))
ellipses <- ellipses[order(-ellipses$population), ]
ellipses$iso3 <- factor(ellipses$iso3, unique(ellipses$iso3))

# Quantile regression of all country-runs on log income.
grid <- data.frame(income = exp(seq(log(min(cd$income)), log(max(cd$income)), length.out = 200)))
# (Population-weighted: each country-run by the country's population 2025.)
cd$population <- unname(pop[cd$iso3])
fits <- quantreg::rq(per_c ~ splines::ns(log(income), df = 4), tau = c(0.1, 0.5, 0.9), data = cd,
                     weights = population)
pred <- stats::predict(fits, newdata = grid)
grid$low <- pred[, 1]
grid$mid <- pred[, 2]
grid$high <- pred[, 3]

LABEL <- c("IND", "CHN", "USA", "BRA", "NGA", "IDN", "DEU", "RUS", "COD", "PAK", "ETH", "JPN")
labels <- countries[countries$iso3 %in% LABEL, ]
p <- ggplot() +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_ribbon(data = grid, aes(income, ymin = low, ymax = high), fill = "grey55", alpha = 0.22) +
  geom_polygon(data = ellipses, aes(income, per_c, group = iso3, fill = region, alpha = population), colour = NA) +
  scale_alpha_continuous(trans = "log10", range = c(0.2, 0.85), guide = "none") +
  geom_line(data = grid, aes(income, mid), colour = "grey10", linewidth = 0.9) +
  ggrepel::geom_text_repel(data = labels, aes(income, median, label = iso3), size = 2.9, seed = 1,
                           min.segment.length = 0.1, box.padding = 0.4) +
  scale_x_log10(labels = scales::label_dollar(accuracy = 1)) +
  scale_fill_brewer(palette = "Set2", name = "World Bank region") +
  labs(x = "GDP per capita, 2025 (SSP2, log scale)",
       y = "Largest 10-year loss after termination\nper C of warming released (pp per C)",
       title = "Termination losses against income: every run and specification",
       subtitle = paste0("Each country's largest 10-year loss after termination (sum of the growth gap against sustained ",
                         "geoengineering) per C released in the decade, over ", n_runs, " runs\n(4 specifications x ",
                         "forcings x termination years, as in the decade figures; world loss of at least ", MIN_WORLD,
                         " pp). Ellipses: each country's median (centre) and interquartile range\nover the runs (height); ",
                         "width and opacity: population 2025. Line and band: population-weighted quantile regression of all country-runs on log income ",
                         "(median, 10th-90th percentiles).")) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), plot.subtitle = element_text(size = 8.5), legend.position = "right")
ggsave(file.path(OUT_DIR, "termination_income_decade.png"), p, width = 11, height = 7, dpi = 170, bg = "white")
message("Wrote ", file.path(OUT_DIR, "termination_income_decade.png"), " (", n_runs, " runs)")
