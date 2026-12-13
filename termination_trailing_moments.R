# How fast the trailing 20-year mean and SD of temperature move after a
# termination shock: the world's population-weighted temperature (the
# countries' CMIP6 patterns times FaIR global warming, SSP2-4.5 median, held
# at 1.5 C from 2025 and terminated in 2070 with tau = 4 years, as the
# response explorer's Geoengineering page), plus the natural variability of
# the population-weighted mean of the countries' detrended historical T
# (PWT x ERA5 panel, joint 5-year blocks, 100 paths, the app's seed).
#
# Panels: the temperature and its trailing 20-year mean; the trailing SD of
# the path (as in the estimation) against the fixed SD and the SD the
# projections use (the natural SD widened by the forced change in the window);
# and the deviation in SD units with each SD.
#
# From the project root: Rscript termination_trailing_moments.R
# Writes results/termination_moments/termination_trailing_moments.png.

suppressPackageStartupMessages(library(ggplot2))
`%||%` <- function(a, b) if (is.null(a)) b else a
for (f in c("response.R", "projection.R")) source(file.path("apps", "response_explorer", "R", f))

WINDOW <- 20L
TERMINATION <- 2070L
N_PATHS <- 100L
SCEN <- readRDS(file.path("results", "response_explorer", "scenarios.rds"))
PANELS <- readRDS(file.path("results", "response_explorer", "panels.rds"))
variability <- PANELS$variability[["PWT | ERA5 | population"]]
pattern <- SCEN$pattern$population

# The countries' weights: SSP2 population of 2025.
gdp <- SCEN$ssp$gdp[SCEN$ssp$gdp$ssp == "SSP2" & SCEN$ssp$gdp$year == PROJECTION_FROM, ]
pc <- SCEN$ssp$gdppc[SCEN$ssp$gdppc$ssp == "SSP2" & SCEN$ssp$gdppc$year == PROJECTION_FROM, ]
gdp_c <- c(tapply(gdp$gdp, gdp$iso3, sum))
pc_c <- c(tapply(pc$gdppc, pc$iso3, sum))
pop <- gdp_c / pc_c[names(gdp_c)]
iso <- Reduce(intersect, list(rownames(variability$TM), pattern$iso3[is.finite(pattern$t_slope)],
                              names(pop)[is.finite(pop) & pop > 0]))
w <- as.numeric(pop[iso] / sum(pop[iso]))
slope <- sum(w * pattern$t_slope[match(iso, pattern$iso3)])
pool <- colSums(w * variability$TM[iso, , drop = FALSE])
fixed_sd <- stats::sd(pool)

# The forced paths (C against the 1970-2023 climate) and the noise.
g <- SCEN$gmt[SCEN$gmt$scenario == "ssp245", ]
background <- stats::setNames(g$median, g$year)
history <- seq(PROJECTION_FROM - 31L, PROJECTION_TO)
reference <- mean(background[as.character(1970:2023)])
paths <- list(`no geoengineering` = background,
              `sustained at 1.5 C` = termination_path(background, 1.5),
              `terminated in 2070` = termination_path(background, 1.5, TERMINATION, 4))
idx <- with_seed(VARIABILITY_SEED, noise_indices(N_PATHS, length(history), length(variability$years), VARIABILITY_BLOCK))
noise <- matrix(pool[idx], length(history))

years <- seq(PROJECTION_FROM, PROJECTION_TO)
rows <- match(years, history)
band <- function(M) {
  q <- apply(M, 1, stats::quantile, c(0.05, 0.5, 0.95), na.rm = TRUE)
  data.frame(low = q[1, ], mid = q[2, ], high = q[3, ])
}
out <- do.call(rbind, lapply(names(paths), function(p) {
  forced <- slope * (unname(paths[[p]][as.character(history)]) - reference)
  X <- forced + noise
  M <- window_means(X, rows, WINDOW)
  S <- t(vapply(rows, function(r) apply(X[r - WINDOW:1, , drop = FALSE], 2, stats::sd), numeric(N_PATHS)))
  # The projections' SD: the natural one widened by the forced change in the window.
  S_proj <- vapply(rows, function(r) sqrt(fixed_sd^2 + mean((forced[r - WINDOW:1] - mean(forced[r - WINDOW:1]))^2)), 0)
  piece <- function(quantity, M, extra = NULL) cbind(path = p, quantity = quantity, year = years, band(M), extra)
  rbind(
    piece("T", X[rows, , drop = FALSE], data.frame(example = X[rows, 1], forced = forced[rows])),
    piece("trailing mean", M, data.frame(example = M[, 1], forced = window_means(matrix(forced), rows, WINDOW)[, 1])),
    piece("trailing SD", S, data.frame(example = S[, 1], forced = S_proj)),
    piece("deviation, trailing SD", (X[rows, , drop = FALSE] - M) / S, data.frame(example = ((X[rows, 1] - M[, 1]) / S[, 1]), forced = NA)),
    piece("deviation, fixed SD", (X[rows, , drop = FALSE] - M) / fixed_sd, data.frame(example = (X[rows, 1] - M[, 1]) / fixed_sd, forced = NA))
  )
}))
out <- out[out$path != "no geoengineering", ]
out$path <- factor(out$path, levels = names(paths)[-1])
colours <- c(`sustained at 1.5 C` = "#2a78d6", `terminated in 2070` = "#eb6834")
zoom <- out$year >= 2040

# Panel A: T and the trailing mean.
a <- out[zoom & out$quantity %in% c("T", "trailing mean"), ]
pa <- ggplot(a, aes(year, colour = path, fill = path)) +
  geom_vline(xintercept = TERMINATION, colour = "grey75") +
  geom_ribbon(data = a[a$quantity == "trailing mean", ], aes(ymin = low, ymax = high), alpha = 0.15, colour = NA) +
  geom_line(data = a[a$quantity == "T", ], aes(y = example), linewidth = 0.3, alpha = 0.7) +
  geom_line(data = a[a$quantity == "T", ], aes(y = forced), linetype = "22", linewidth = 0.6) +
  geom_line(data = a[a$quantity == "trailing mean", ], aes(y = mid), linewidth = 1) +
  scale_colour_manual(values = colours, name = NULL) + scale_fill_manual(values = colours, guide = "none") +
  labs(x = NULL, y = "C against 1970-2023",
       title = "A. World temperature and its trailing 20-year mean",
       subtitle = "thin: one noise path; dashed: forced signal; thick: median trailing mean, band 5-95% of 100 paths") +
  theme_minimal(base_size = 10) + theme(legend.position = "top", panel.grid.minor = element_blank())

# Panel B: the SD.
b <- out[zoom & out$quantity == "trailing SD", ]
pb <- ggplot(b, aes(year, colour = path, fill = path)) +
  geom_vline(xintercept = TERMINATION, colour = "grey75") +
  geom_hline(yintercept = fixed_sd, colour = "grey30", linetype = "dotted") +
  geom_ribbon(aes(ymin = low, ymax = high), alpha = 0.15, colour = NA) +
  geom_line(aes(y = mid), linewidth = 1) +
  geom_line(aes(y = forced), linetype = "22", linewidth = 0.6) +
  scale_colour_manual(values = colours, name = NULL) + scale_fill_manual(values = colours, guide = "none") +
  labs(x = NULL, y = "C",
       title = "B. Trailing 20-year SD",
       subtitle = sprintf("thick: median SD of each path's 20 years before (as in the estimation), band 5-95%%; dashed: the projections' SD\n(natural SD widened by the forced change); dotted: fixed SD (%.2f C)", fixed_sd)) +
  theme_minimal(base_size = 10) + theme(legend.position = "none", panel.grid.minor = element_blank())

# Panel C: the deviation with each SD.
cc <- out[zoom & out$quantity %in% c("deviation, trailing SD", "deviation, fixed SD"), ]
pc_ <- ggplot(cc, aes(year, colour = path, fill = path)) +
  geom_vline(xintercept = TERMINATION, colour = "grey75") +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_ribbon(aes(ymin = low, ymax = high), alpha = 0.15, colour = NA) +
  geom_line(aes(y = mid), linewidth = 1) +
  facet_wrap(~quantity, nrow = 1) +
  scale_colour_manual(values = colours, name = NULL) + scale_fill_manual(values = colours, guide = "none") +
  labs(x = NULL, y = "SD",
       title = "C. Deviation from the trailing 20-year mean, over the trailing or the fixed SD",
       subtitle = "median and 5-95% of the paths") +
  theme_minimal(base_size = 10) + theme(legend.position = "none", panel.grid.minor = element_blank())

dir.create(file.path("results", "termination_moments"), showWarnings = FALSE, recursive = TRUE)
png(file.path("results", "termination_moments", "termination_trailing_moments.png"), width = 1800, height = 2100, res = 170)
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(3, 1, heights = c(1.1, 1, 1))))
print(pa, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(pb, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
print(pc_, vp = grid::viewport(layout.pos.row = 3, layout.pos.col = 1))
invisible(dev.off())

# Numbers for the text.
key <- function(q, y, p = "terminated in 2070") out[out$quantity == q & out$year == y & out$path == p, c("low", "mid", "high")]
cat(sprintf("fixed SD %.3f C; world slope %.2f C per C of global warming\n", fixed_sd, slope))
for (y in c(2069, 2072, 2075, 2080, 2085, 2090, 2095, 2100)) {
  cat(sprintf("%d  T %.2f  mean %.2f  SD %.3f (proj %.3f)  dev/trailSD %.1f  dev/fixedSD %.1f\n", y,
              key("T", y)$mid, key("trailing mean", y)$mid, key("trailing SD", y)$mid,
              out$forced[out$quantity == "trailing SD" & out$year == y & out$path == "terminated in 2070"],
              key("deviation, trailing SD", y)$mid, key("deviation, fixed SD", y)$mid))
}
