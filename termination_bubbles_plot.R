# The bubble plots of termination_growth_bubbles.R from its csv: the largest
# fall of world GDP growth after a termination (against sustained
# geoengineering) and the rebound (the largest shortfall of world GDP after the
# termination against never deploying; negative: always above it), against
# the masked warming, by specification (colour), forcing (shape) and
# termination year (size), with the 2.5-97.5% range of the coefficient draws,
# each with a natural-variability path.
#
# Shown: the forcings and termination years below (the csv keeps them all).
#
# From the project root, after termination_growth_bubbles.R:
#   Rscript termination_bubbles_plot.R
# Also from the per-draw series: the largest 10-year loss and the total dip.
# Writes results/termination_growth/termination_{growth,rebound,decade,dip}_bubbles.png.

suppressPackageStartupMessages(library(ggplot2))

OUT_DIR <- file.path("results", "termination_growth")
DROP_FORCINGS <- c("ssp119", "ssp585")
DROP_YEARS <- 2090L
SETTINGS <- c("Deviations, linear arms", "Deviations, quadratic arms", "Deviations, quadratic arms, capped at support",
              "Deviations, quadratic + spells")
COLOURS <- c("#2a78d6", "#1baf7a", "#0b5d3f", "#eb6834")
HELD <- 1.5
TAU <- 4
N_PATHS <- 100L

res <- utils::read.csv(file.path(OUT_DIR, "termination_growth_bubbles.csv"))
res <- res[!res$forcing %in% DROP_FORCINGS & !res$termination %in% DROP_YEARS, ]
forcing_label <- function(x) sub("^ssp([0-9])([0-9])([0-9])$", "SSP\\1-\\2.\\3", x)
res$forcing_label <- factor(forcing_label(res$forcing), levels = forcing_label(sort(unique(res$forcing))))

# From the per-draw series (termination_draws.rds), for each draw:
#   the largest 10-year loss, the largest sum over 10 consecutive years from the
#   termination of the growth gap (sustained less terminated, pp; about the %
#   of GDP lost in the worst decade);
#   the total dip, the largest fall of the terminated path's growth against the
#   sustained one (the gap with the sign reversed) over a run of consecutive
#   years each lower than the one before (pp, from the year before the run's
#   first fall to its last year), and that run's length (years);
# their median and 2.5-97.5% over the draws.
WINDOW <- 10L
draws <- readRDS(file.path(OUT_DIR, "termination_draws.rds"))
worst_window <- function(x) {
  if (length(x) < WINDOW) return(NA_real_)
  max(stats::filter(x, rep(1, WINDOW), sides = 1), na.rm = TRUE)
}
dip_of <- function(x) {
  d <- diff(-x)
  falling <- !is.na(d) & d < 0
  if (!any(falling)) return(c(depth = 0, years = 0))
  run <- cumsum(!falling)
  depth <- tapply(-d[falling], run[falling], sum)
  years <- tapply(d[falling], run[falling], length)
  k <- which.max(depth)
  c(depth = unname(depth[k]), years = unname(years[k]))
}
summary_of <- function(v, name) {
  out <- c(stats::median(v), stats::quantile(v, c(0.025, 0.975), names = FALSE))
  stats::setNames(as.list(out), paste0(name, c("_median", "_low", "_high")))
}
extra <- do.call(rbind, lapply(draws, function(r) {
  w <- apply(r$gap, 2, worst_window)
  dips <- apply(r$gap, 2, dip_of)
  data.frame(setting = r$setting, forcing = r$forcing, termination = r$termination,
             summary_of(w, "decade"), summary_of(dips["depth", ], "dip"),
             dip_years = stats::median(dips["years", ]))
}))
res <- merge(res, extra, by = c("setting", "forcing", "termination"))
res$setting <- factor(res$setting, levels = SETTINGS)
# The warming the termination releases in its first decade: global warming 10
# years after the termination less that of sustained geoengineering then (C):
# the masked warming plus the background's warming meanwhile, which a fast
# background adds after an early termination.
TAU_PATH <- TAU
source(file.path("apps", "response_explorer", "R", "projection.R"))
scen <- readRDS(file.path("results", "response_explorer", "scenarios.rds"))
res$release <- vapply(seq_len(nrow(res)), function(i) {
  g <- scen$gmt[scen$gmt$scenario == res$forcing[[i]], ]
  background <- stats::setNames(g$median, g$year)
  at <- as.character(res$termination[[i]] + 10L)
  unname(termination_path(background, HELD, res$termination[[i]], TAU_PATH)[at] - termination_path(background, HELD)[at])
}, 0)
XLABS <- c(masked = "Masked warming at termination (C of global warming)",
           release = "Warming released in the decade after termination (C of global warming: 10 years on, over sustained)")
years <- sort(unique(res$termination))
note <- paste0("Held at ", HELD, " C, uniform pattern, tau = ", TAU,
               " years; snapshot Comparison_arms_with_spells, settings 2-4; economic development follows each forcing's SSP. ",
               "Capped at support: quadratic arms going on linearly, with their slope at the edge, in the country-years\n",
               "beyond the 1st/99th percentiles of the deviations in the data. ",
               "Points: median over ", N_PATHS, " coefficient draws, each with a natural-variability path ",
               "(joint 5-year blocks); bars: 2.5-97.5%.
Without SSP1-1.9, SSP5-8.5 and terminations in 2090.")

# The 2008 financial crisis and the COVID shock for reference, from world GDP
# in PWT 11.0 (rgdpna summed over the countries with GDP in both years, as the
# app's history; the model's world GDP is also total GDP): the fall of world
# growth in 2009 and 2020 below its mean over the 5 years before (pp), and the
# shortfall of world GDP in that year against the GDP of the year before grown
# at that mean (%).
pwt <- readxl::read_excel(file.path("data", "pwt110.xlsx"), sheet = "Data")
pwt <- data.frame(iso = pwt$countrycode, year = as.integer(pwt$year), gdp = suppressWarnings(as.numeric(pwt$rgdpna)))
pwt <- pwt[is.finite(pwt$gdp) & pwt$gdp > 0, ]
pwt$before <- pwt$gdp[match(paste(pwt$iso, pwt$year - 1L), paste(pwt$iso, pwt$year))]
pwt <- pwt[is.finite(pwt$before), ]
world <- tapply(pwt$gdp, pwt$year, sum) / tapply(pwt$before, pwt$year, sum) - 1
crises <- do.call(rbind, lapply(c(`2008 financial crisis (2009)` = 2009L, `COVID shock (2020)` = 2020L), function(y) {
  g <- world[as.character(y)]
  trend <- mean(world[as.character(y - 5:1)])
  data.frame(year = y, fall = 100 * (trend - g), shortfall = 100 * (1 - (1 + g) / (1 + trend)))
}))
crises$label <- rownames(crises)
message(paste(sprintf("%s: growth fall %.2f pp, GDP shortfall %.2f%%", crises$label, crises$fall, crises$shortfall),
              collapse = "\n"))

# Decade impacts of the Great Depression, the 2008 financial crisis and the
# COVID shock, from world GDP in the Maddison Project Database 2023 (GDP per
# capita times population, summed over the countries with GDP in both years;
# 51-55 countries in the 1920s-30s, 169 since 1950): the gap to the pre-crisis
# trend, the sum over the 10 years from the crisis's first year (1930, 2008,
# 2020; COVID to 2022, the last year: 3 years) of the trend growth less the
# growth, rebounds included (pp; about the % of GDP below the trend at the end,
# the units of the largest 10-year loss). Trend: the mean growth of the 10
# years before.
mpd <- haven::read_dta(file.path("data", "maddison", "mpd2023.dta"))
mpd <- data.frame(iso = as.character(mpd$countrycode), year = as.integer(mpd$year),
                  gdp = as.numeric(mpd$gdppc) * as.numeric(mpd$pop))
mpd <- mpd[is.finite(mpd$gdp) & mpd$gdp > 0 & mpd$year >= 1900, ]
mpd$before <- mpd$gdp[match(paste(mpd$iso, mpd$year - 1L), paste(mpd$iso, mpd$year))]
mpd <- mpd[is.finite(mpd$before), ]
mpd_growth <- 100 * (tapply(mpd$gdp, mpd$year, sum) / tapply(mpd$before, mpd$year, sum) - 1)
decade_crises <- do.call(rbind, lapply(list(`Great Depression (1930-39)` = 1930L, `2008 financial crisis (2008-17)` = 2008L,
                                            `COVID shock (2020-22, 3 years)` = 2020L), function(first) {
  years <- intersect(as.character(first + 0:9), names(mpd_growth))
  trend <- mean(mpd_growth[as.character(first - 10:1)])
  data.frame(trend = trend, decade = sum(trend - mpd_growth[years]), n_years = length(years))
}))
decade_crises$label <- factor(rownames(decade_crises), levels = rownames(decade_crises))
PAST_FILE <- file.path(OUT_DIR, "past_decade_loss.csv")
past_decade <- if (file.exists(PAST_FILE)) utils::read.csv(PAST_FILE)
if (!is.null(past_decade)) past_decade$setting <- factor(past_decade$setting, levels = SETTINGS)
message(paste(sprintf("%s: 10-year trend %.2f%%, gap %.1f pp over %d years", decade_crises$label,
                      decade_crises$trend, decade_crises$decade, decade_crises$n_years), collapse = "\n"))

# The bubble plot of y (with its range low-high) against the masked warming,
# with each specification's least-squares line of the medians on the masked
# warming (its slope in the legend, per C), and `crisis` the column of
# `crises` drawn as reference lines (NULL: none).
bubbles <- function(y, low, high, ylab, title, subtitle, crisis = NULL, unit = "", x = "masked", xlab = XLABS[["masked"]], fit = TRUE) {
  dodge <- position_dodge(width = 0.04)
  slopes <- vapply(split(res, res$setting), function(d) unname(stats::coef(stats::lm(d[[y]] ~ d[[x]]))[2]), 0)
  labels <- sub("^Deviations, ", "", names(slopes))
  labels <- if (fit) sprintf("%s (%.1f%s per C)", labels, slopes, unit) else labels
  p <- ggplot(res, aes(.data[[x]], .data[[y]], colour = setting, shape = forcing_label, group = setting)) +
    geom_hline(yintercept = 0, colour = "grey40")
  if (!is.null(crisis)) {
    reference <- if (crisis == "decade") decade_crises else crises
    if (crisis == "decade") {
      # The 10-year loss each impact function gives a decade of warming at the
      # 2013-2023 rate (termination_past_decade.R), in the specification's colour.
      if (!is.null(past_decade)) {
        p <- p + geom_hline(data = past_decade, aes(yintercept = past_decade, colour = setting), linetype = "longdash",
                            linewidth = 0.6, alpha = 0.8, show.legend = FALSE)
      }
    }
    p <- p + geom_hline(data = reference, aes(yintercept = .data[[crisis]], linetype = label), colour = "grey25",
                        linewidth = 0.5, inherit.aes = FALSE) +
      scale_linetype_manual(values = c("solid", "22", "dotted")[seq_len(nrow(reference)) + (nrow(reference) < 3)],
                            name = if (crisis == "decade") "World GDP, Maddison 2023" else "World GDP, PWT 11.0")
  }
  if (fit) {
    p <- p + geom_smooth(aes(.data[[x]], .data[[y]], colour = setting), method = "lm", formula = y ~ x, se = FALSE,
                         linewidth = 0.8, inherit.aes = FALSE, show.legend = FALSE)
  }
  p +
    geom_errorbar(aes(ymin = .data[[low]], ymax = .data[[high]]), width = 0, alpha = 0.45, linewidth = 0.5,
                  position = dodge) +
    geom_point(aes(size = termination), alpha = 0.85, stroke = 0.8, position = dodge) +
    scale_size_continuous(range = c(1.5, 5), breaks = years, name = "Termination year") +
    scale_shape_manual(values = c(17, 15, 18, 8, 3)[seq_along(levels(res$forcing_label))], name = "Forcing") +
    scale_colour_manual(values = COLOURS, labels = labels, name = if (fit) "Specification (fitted slope)" else "Specification", drop = FALSE) +
    labs(x = xlab, y = ylab, title = title,
         subtitle = paste0(subtitle, "\n", note)) +
    theme_minimal(base_size = 10) +
    theme(legend.position = "right", panel.grid.minor = element_blank(), plot.subtitle = element_text(size = 8.5))
}

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
ggsave(file.path(OUT_DIR, "termination_growth_bubbles.png"),
       bubbles("fall_median", "fall_low", "fall_high", "Largest fall of world GDP growth after termination (pp a year)",
               "Termination shocks: largest fall of world GDP growth against the masked warming",
               paste("Against sustained geoengineering: the largest over the years from the termination of the growth difference;",
                     "lines: least-squares fit of the medians;\nhorizontal lines: world growth in 2009 and 2020 below its mean of the 5 years before."),
               crisis = "fall", unit = " pp"),
       width = 10.5, height = 6.5, dpi = 170, bg = "white")
ggsave(file.path(OUT_DIR, "termination_rebound_bubbles.png"),
       bubbles("rebound_median", "rebound_low", "rebound_high",
               "Rebound: largest GDP shortfall after termination\nagainst never deploying (% of GDP)",
               "Termination shocks: does GDP fall below the path without geoengineering?",
               paste("Largest over the years from the termination to 2100 of 1 - GDP terminated / GDP never deployed;",
                     "positive: more losses than never deploying, negative: always above it;\nlines: least-squares fit of the medians."),
               unit = "%"),
       width = 10.5, height = 6.5, dpi = 170, bg = "white")
# Below the main panel: the rebound, the largest shortfall of world GDP after
# the termination against never deploying (as termination_rebound_bubbles.png);
# on the right, the map of where the losses fall (below).
with_rebound <- function(p, x, xlab) {
  lim <- range(res[[x]])
  rebound <- ggplot(res, aes(.data[[x]], rebound_median, colour = setting, shape = forcing_label)) +
    geom_hline(yintercept = 0, colour = "grey40") +
    geom_errorbar(aes(ymin = rebound_low, ymax = rebound_high), width = 0, alpha = 0.3, linewidth = 0.4,
                  position = position_dodge(width = 0.04)) +
    geom_point(aes(size = termination), alpha = 0.85, stroke = 0.7, position = position_dodge(width = 0.04)) +
    scale_size_continuous(range = c(1.2, 4), breaks = years) +
    scale_shape_manual(values = c(17, 15, 18, 8, 3)[seq_along(levels(res$forcing_label))]) +
    scale_colour_manual(values = COLOURS, drop = FALSE) +
    coord_cartesian(xlim = lim) +
    labs(x = xlab, y = "Rebound: largest GDP shortfall\nagainst never deploying (%)",
         subtitle = paste("Bottom: the largest shortfall of world GDP after the termination against never deploying\n",
                          "(positive: below the path without geoengineering); median and 2.5-97.5% of the draws.")) +
    theme_minimal(base_size = 10) +
    guides(colour = "none", shape = "none", size = "none") +
    theme(panel.grid.minor = element_blank(), plot.subtitle = element_text(size = 8))
  left <- patchwork::wrap_plots(p + coord_cartesian(xlim = lim) + theme(axis.title.x = element_blank()), rebound,
                                ncol = 1, heights = c(3, 1.6)) +
    patchwork::plot_layout(guides = "collect") &
    theme(legend.position = "right", legend.box = "vertical", legend.title = element_text(size = 9),
          legend.text = element_text(size = 8), legend.key.size = grid::unit(0.9, "lines"))
  if (is.null(map)) return(left)
  patchwork::wrap_plots(patchwork::wrap_elements(full = left), patchwork::wrap_elements(full = map), nrow = 1,
                        widths = c(1.75, 1))
}

# The map: for each run shown (forcing and termination year, every
# specification) each country's largest 10-year loss after termination over
# the world's (both at the estimated coefficients, mean over the noise paths;
# termination_growth_bubbles.R), so relative to the global loss and per C of
# warming alike (the same warming in both); the mean over the runs. Only runs
# whose world loss is at least MIN_WORLD pp (a ratio to a near-zero loss is
# noise). Dotted: countries on the same side of the world's loss (above or
# below) in fewer than AGREE of the runs.
COUNTRY_FILE <- file.path(OUT_DIR, "termination_growth_country_falls.csv")
MIN_WORLD <- 1
AGREE <- 0.9
# (No dots near the world's loss, the two bins around 1: there the side is
# uncertain by construction.)
NEAR <- c(0.75, 1.25)
cd <- if (file.exists(COUNTRY_FILE)) utils::read.csv(COUNTRY_FILE)
map <- if (!is.null(cd) && "decade" %in% names(cd)) {
  cd <- cd[!cd$forcing %in% DROP_FORCINGS & !cd$termination %in% DROP_YEARS & cd$world_decade >= MIN_WORLD &
             is.finite(cd$decade), ]
  cd$ratio <- cd$decade / cd$world_decade
  n_runs <- nrow(unique(cd[c("setting", "forcing", "termination")]))
  by_country <- do.call(rbind, lapply(split(cd, cd$iso3), function(d) {
    above <- mean(d$ratio > 1)
    data.frame(iso3 = d$iso3[[1]], ratio = mean(d$ratio), agree = max(above, 1 - above))
  }))
  world <- sf::st_transform(scen$world[scen$world$iso3 != "ATA", ], "+proj=robin")
  world$ratio <- by_country$ratio[match(world$iso3, by_country$iso3)]
  world$agree <- by_country$agree[match(world$iso3, by_country$iso3)]
  # The dots: a regular grid of points (every 220 km) in the countries where
  # the runs disagree.
  unsure <- sf::st_make_valid(world[is.finite(world$agree) & world$agree < AGREE &
                                      (world$ratio < NEAR[[1]] | world$ratio > NEAR[[2]]), ])
  grid <- sf::st_make_grid(world, cellsize = 220000, what = "centers")
  dots <- grid[lengths(sf::st_intersects(grid, unsure)) > 0]
  breaks <- c(0.5, 0.75, 1, 1.25, 1.5, 2, 3)
  ggplot(world) +
    geom_sf(aes(fill = ratio), colour = "white", linewidth = 0.08) +
    geom_sf(data = sf::st_sf(geometry = dots), size = 0.25, colour = "grey15", alpha = 0.8) +
    scale_fill_fermenter(palette = "YlOrRd", direction = 1, breaks = breaks, limits = c(-1, 10), na.value = "grey88",
                         name = "Country's 10-year loss over the world's",
                         guide = guide_coloursteps(barwidth = 16, barheight = 0.55, title.position = "top",
                                                   show.limits = FALSE)) +
    labs(title = "Where the losses fall, relative to the world",
         subtitle = paste0("Largest 10-year loss after termination over the world's (so per C of warming released ",
                           "alike),\nmean over ", n_runs, " runs: the runs shown (", length(unique(cd$setting)),
                           " specifications x forcings x termination years) with a world loss of at least ", MIN_WORLD,
                           " pp.\nDarker: larger losses than the world's (1: as the world). Dots: fewer than ",
                           100 * AGREE, "% of the runs agree\non whether the country loses more or less than the world ",
                           sprintf("(not shown within %.2f-%.2f).", NEAR[[1]], NEAR[[2]]))) +
    theme_void(base_size = 10) +
    theme(legend.position = "bottom", plot.title = element_text(size = 10.5), plot.subtitle = element_text(size = 8),
          legend.title = element_text(size = 8.5), legend.text = element_text(size = 7.5))
}

ggsave(file.path(OUT_DIR, "termination_decade_bubbles.png"),
       with_rebound(x = "masked", xlab = XLABS[["masked"]], p = bubbles("decade_median", "decade_low", "decade_high",
               "Largest 10-year loss after termination\n(sum of the yearly growth gap, pp; about % of GDP)",
               "Termination shocks: worst decade of growth losses against the masked warming",
               paste("Against sustained geoengineering: the largest sum over 10 consecutive years from the termination of",
                     "the growth gap, draw by draw;\ngrey: past crises' gap to the",
                     "10-year pre-crisis trend, rebounds included; coloured dashes: each",
                     "specification's\n10-year loss from a decade of warming at the 2013-2023 rate (0.30 C)."), crisis = "decade", unit = " pp",
               fit = FALSE)),
       width = 17, height = 10, dpi = 170, bg = "white")
ggsave(file.path(OUT_DIR, "termination_dip_bubbles.png"),
       bubbles("dip_median", "dip_low", "dip_high", "Total dip after termination (pp of world GDP growth)",
               "Termination shocks: total dip of world GDP growth against the masked warming",
               paste("The largest fall of the terminated path's growth against the sustained one over consecutive years each",
                     "lower than the one before, draw by draw;\nlines: least-squares fit of the medians."), unit = " pp"),
       width = 10.5, height = 6.5, dpi = 170, bg = "white")
# The same against the warming released in the first decade.
for (k in list(c("growth", "fall", "Largest fall of world GDP growth after termination (pp a year)", " pp"),
               c("rebound", "rebound", "Rebound: largest GDP shortfall after termination\nagainst never deploying (% of GDP)", "%"),
               c("decade", "decade", "Largest 10-year loss after termination\n(sum of the yearly growth gap, pp; about % of GDP)", " pp"),
               c("dip", "dip", "Total dip after termination (pp of world GDP growth)", " pp"))) {
  strip <- k[[1]] == "decade"
  plot <- bubbles(paste0(k[[2]], "_median"), paste0(k[[2]], "_low"), paste0(k[[2]], "_high"), k[[3]],
                 "Termination shocks against the warming released in the decade after termination",
                 paste0("x: global warming 10 years after the termination less that of sustained geoengineering (the masked ",
                        "warming plus the background's warming meanwhile);\n",
                        if (strip) paste0("grey: past crises' gap to the 10-year pre-crisis trend, rebounds included;\n",
                                          "coloured dashes: each specification's 10-year loss from a decade of warming ",
                                          "at the 2013-2023 rate (0.30 C).") else "lines: least-squares fit of the medians."),
                 crisis = switch(k[[1]], growth = "fall", decade = "decade"), unit = k[[4]], x = "release", xlab = XLABS[["release"]],
                 fit = !strip)
  ggsave(file.path(OUT_DIR, paste0("termination_", k[[1]], "_bubbles_release.png")),
         if (strip) with_rebound(plot, "release", XLABS[["release"]]) else plot,
         width = if (strip) 17 else 10.5, height = if (strip) 10 else 6.5, dpi = 170, bg = "white")
}
message("Wrote the plots in ", OUT_DIR)
