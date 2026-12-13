# The two cost measures together, by colour, from the curves of a store
# (termination_gsa_hazard_direct.R and termination_gsa_masked_curve.R, both
# metrics):
#   gsa_hazard_combined.png  against the annual hazard: the present cost (NPV:
#     discounted to 2025, % of the PV of world GDP 2025-H) and the 20-year
#     loss (undiscounted, % of world GDP over the 20 years from T; 0 without a
#     termination). Different denominators and scales: a panel each (own y
#     axis), the colour naming the measure; by group, a row each.
#   gsa_masked_combined.png  against the warming masked at T (runs with a
#     termination): the present cost (NPV to 2025, as above) and the
#     undiscounted 20-year loss, a panel each (own y axis); the cost per
#     C masked; by group.
#   gsa_cost_combined_<output>.png  one output (FIG_OUTPUT): distribution,
#     sensitivity indices and its mean against four inputs (see below).
# Mean (line, points) with its 95% bootstrap interval (band).
# From the project root, with the store's environment variables, e.g.:
#   GSA_ECON=rff GSA_HORIZON=2300 GSA_TERM=hazard GSA_DEPLOY=fraction Rscript termination_gsa_combined_figures.R

source("termination_gsa_setup.R")
suppressPackageStartupMessages(library(ggplot2))
# Categorical slots 1 and 2 of the dataviz reference palette (light mode).
COLS <- c("#257de0", "#f47230")
read_curve <- function(file, measure) {
  x <- utils::read.csv(file.path(GSA_DIR, file), check.names = FALSE)
  x$measure <- measure
  x
}
group_levels <- function(x) setdiff(unique(x$group), "all")
theme_set(theme_minimal(base_size = 10) +
            theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 10),
                  strip.text = element_text(face = "bold", hjust = 0), legend.position = "top",
                  legend.justification = "left"))
GROUP_WORD <- if (GSA_ECON == "rff") "quintile of the RFF draw's cumulative CO2 2020-2300" else "scenario"

# Hazard -------------------------------------------------------------------------
M_NPV <- paste0("Present cost (NPV to 2025, % of PV of world GDP 2025-", GSA_HORIZON, ")")
M_L20 <- "20-year loss after termination (undiscounted, % of world GDP in the window)"
hz <- rbind(read_curve("hazard_direct.csv", M_NPV), read_curve("hazard_direct_loss20.csv", M_L20))
hz$measure <- factor(hz$measure, c(M_NPV, M_L20))
hz_cols <- stats::setNames(COLS, levels(hz$measure))
x_h <- scale_x_log10(breaks = c(1e-3, 3e-3, 1e-2, 3e-2, 1e-1), labels = c("0.1%", "0.3%", "1%", "3%", "10%"))
hz_all <- hz[hz$group == "all", ]
h1 <- ggplot(hz_all, aes(h, mean, colour = measure, fill = measure)) +
  geom_ribbon(aes(ymin = mean_low, ymax = mean_high), alpha = 0.18, colour = NA) +
  geom_line(linewidth = 1) + geom_point(size = 1.5) +
  facet_wrap(~measure, nrow = 1, scales = "free_y", labeller = label_wrap_gen(60)) +
  scale_colour_manual(values = hz_cols, name = NULL) + scale_fill_manual(values = hz_cols, name = NULL) + x_h +
  labs(title = "Expected cost of termination against its annual probability: all runs",
       x = "Annual probability of termination (hazard)", y = "Mean (95% bootstrap interval)") +
  theme(legend.position = "none")
hz_g <- hz[hz$group != "all", ]
hz_g$group <- factor(hz_g$group, group_levels(hz))
hz_g$row <- factor(ifelse(hz_g$measure == M_NPV, "Present cost (NPV)", "20-year loss"), c("Present cost (NPV)", "20-year loss"))
h2 <- ggplot(hz_g, aes(h, mean, colour = measure, fill = measure)) +
  geom_ribbon(aes(ymin = mean_low, ymax = mean_high), alpha = 0.18, colour = NA) +
  geom_line(linewidth = 0.9) +
  facet_grid(row ~ group, scales = "free_y") +
  scale_colour_manual(values = hz_cols, name = NULL) + scale_fill_manual(values = hz_cols, name = NULL) +
  scale_x_log10(breaks = c(1e-3, 1e-2, 1e-1), labels = c("0.1%", "1%", "10%")) +
  labs(title = paste("By", GROUP_WORD), x = "Annual probability of termination", y = "Mean") +
  theme(legend.position = "none")
fig_h <- patchwork::wrap_plots(h1, h2, ncol = 1, heights = c(1, 1.3)) +
  patchwork::plot_annotation(caption = paste0(
    "Runs binned by hazard (log-uniform 0.1-10%, termination year drawn from it); no termination by ",
    GSA_HORIZON - GSA_WINDOW, " counts as zero. Blue: present cost; orange: 20-year loss (own scales: different denominators)."))
ggsave(file.path(GSA_DIR, "gsa_hazard_combined.png"), fig_h, width = 15, height = 9.5, dpi = 200, bg = "white")

# Masked warming -------------------------------------------------------------------
# The present cost (NPV to 2025, as against the hazard) and the 20-year loss
# of the runs with a termination: different denominators, a panel each.
mk <- rbind(read_curve("masked_curve_present.csv", M_NPV), read_curve("masked_curve_loss20.csv", M_L20))
mk$measure <- factor(mk$measure, c(M_NPV, M_L20))
mk$row <- factor(ifelse(mk$measure == M_NPV, "Present cost (NPV)", "20-year loss"), c("Present cost (NPV)", "20-year loss"))
x_m <- scale_x_log10(breaks = c(0.01, 0.03, 0.1, 0.3, 1, 3), labels = c("0.01", "0.03", "0.1", "0.3", "1", "3"))
mk_all <- mk[mk$group == "all", ]
m1 <- ggplot(mk_all, aes(masked, mean, colour = measure, fill = measure)) +
  geom_ribbon(aes(ymin = mean_low, ymax = mean_high), alpha = 0.18, colour = NA) +
  geom_line(linewidth = 1) + geom_point(size = 1.5) +
  facet_wrap(~measure, nrow = 1, scales = "free_y", labeller = label_wrap_gen(60)) +
  scale_colour_manual(values = hz_cols, name = NULL) + scale_fill_manual(values = hz_cols, name = NULL) + x_m +
  labs(title = "Cost of termination against the warming it unmasks: runs with a termination",
       x = "Warming masked at termination (C, log scale)", y = "Mean (95% bootstrap interval)") +
  theme(legend.position = "none")
m2 <- ggplot(mk_all, aes(masked, per_c_median, colour = measure, fill = measure)) +
  geom_ribbon(aes(ymin = per_c_p25, ymax = per_c_p75), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1) + geom_point(size = 1.5) +
  facet_wrap(~row, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = hz_cols, name = NULL) + scale_fill_manual(values = hz_cols, name = NULL) + x_m +
  labs(title = "Cost per C masked (median, interquartile range)", x = "Warming masked at termination (C, log scale)",
       y = "Per C") +
  theme(legend.position = "none")
mk_g <- mk[mk$group != "all", ]
mk_g$group <- factor(mk_g$group, group_levels(mk))
m3 <- ggplot(mk_g, aes(masked, mean, colour = measure, fill = measure)) +
  geom_ribbon(aes(ymin = mean_low, ymax = mean_high), alpha = 0.18, colour = NA) +
  geom_line(linewidth = 0.9) +
  facet_grid(row ~ group, scales = "free_y") +
  scale_colour_manual(values = hz_cols, name = NULL) + scale_fill_manual(values = hz_cols, name = NULL) +
  scale_x_log10(breaks = c(0.01, 0.1, 1), labels = c("0.01", "0.1", "1")) +
  labs(title = paste("By", GROUP_WORD), x = "Warming masked at termination (C)", y = "Mean") +
  theme(legend.position = "none")
fig_m <- patchwork::wrap_plots(m1, m2, m3, ncol = 1, heights = c(1, 0.8, 1.3)) +
  patchwork::plot_annotation(caption = paste(
    "Runs with a termination masking >= 0.01 C, bins of equal counts (16; 8 by group). Blue: present cost (discounted to 2025",
    "at the run's rate); orange: 20-year loss (undiscounted). Own scales: different denominators."))
ggsave(file.path(GSA_DIR, "gsa_masked_combined.png"), fig_m, width = 15, height = 12, dpi = 200, bg = "white")
# gsa_cost_combined_<output>.png (2026-12-11, one output per figure; the
# output chosen by FIG_OUTPUT: "loss20" (default) or "loss20_per_C"):
#   top left   the output's distribution, asinh scale (asinh(y / s), s = median
#              |y|, y != 0; axis in its units). loss20: grey, all runs (no
#              termination by H - GSA_WINDOW: 0, included); outline, the runs
#              with a termination. loss20_per_C: the runs masking >= 0.1 C.
#   top right  its sensitivity indices (gsa_plot_compact(), from
#              indices_compact.csv of termination_gsa_compact.R: run that
#              first), the inputs of the bottom panel coloured as there.
#   bottom     2 x 2 panels: the mean of the output in bins of each of the four
#              inputs with the largest index (coloured by rank, as their
#              names in the indices), x the input in its own units
#              (factors: a point per level), y the bin mean over the
#              output's median (1 = the median run; one y axis); 95%
#              bootstrap bands.
# Outputs (user decision, 2026-12-11): the undiscounted 20-year loss (all
# runs) and the same per C masked at T (runs masking >= MIN_MASKED_C).
# The curves (unnormalised means and the median): input_curves_<output>.csv.
FIG_OUTPUT <- Sys.getenv("FIG_OUTPUT", "loss20")
stopifnot(FIG_OUTPUT %in% names(GSA_COMPACT_OUTPUTS))
compact <- utils::read.csv(file.path(GSA_DIR, "indices_compact.csv"))
n_inputs <- length(intersect(unique(compact$input), names(GSA_LABELS)))
BINS_X <- 16L
R_BOOT_X <- 500L
MIN_MASKED_C <- 0.1
runs <- readRDS(file.path(GSA_DIR, "outputs.rds"))
runs <- runs[!runs$id %in% utils::read.csv(file.path(GSA_DIR, "exploded.csv"))$id, ]
l20 <- readRDS(file.path(GSA_DIR, "loss20.rds"))
runs$loss20 <- l20$loss20[match(runs$id, l20$id)]
runs$loss20[is.na(runs$termination)] <- 0
runs$loss20_per_C <- ifelse(!is.na(runs$masked) & runs$masked >= MIN_MASKED_C, runs$loss20 / runs$masked, NA_real_)
# Largest growth loss in the 10 years after T (termination_gsa_growth10.R), zero without a termination.
if (FIG_OUTPUT == "growth_fall10") {
  g10 <- readRDS(file.path(GSA_DIR, "growth10.rds"))
  runs$growth_fall10 <- g10$growth_fall10[match(runs$id, g10$id)]
  runs$growth_fall10[is.na(runs$termination)] <- 0
}
# Outputs on all runs (zero without a termination): density of all runs + the terminated ones.
WITH_ZEROS <- FIG_OUTPUT %in% c("loss20", "growth_fall10", "npv_present")
r <- runs[!is.na(runs[[FIG_OUTPUT]]), ]
r$y <- r[[FIG_OUTPUT]]
MED <- stats::median(r$y)

# The bottom panels: the four inputs with the largest index for this output
# (the all-run index where there is one, else the runs with a termination),
# coloured by rank (categorical slots 1-4 of the dataviz reference palette,
# light mode), the same colours on their names in the indices.
ix <- compact[compact$output == FIG_OUTPUT & compact$input %in% names(GSA_LABELS), ]
ix <- if (any(ix$subset == "all")) ix[ix$subset == "all", ] else ix
CURVE_INPUTS <- ix$input[order(-ix$index)][1:4]
INPUT_COLS <- stats::setNames(c("#257de0", "#f47230", "#00b894", "#f2a600"), CURVE_INPUTS)
COL_OF <- c(tau = "tau_used")
FACTORS <- c("scenario", "structure", "cmip6")
STRUCT_SHORT <- c("Symmetric", "Linear arms", "Quadratic arms", "Quadratic + spells")
if (length(GSA_SETTINGS) == 8L) STRUCT_SHORT <- c("Sym", "Lin", "Quad", "Q+spells", "Sym cap", "Lin cap", "Quad cap", "Q+spells cap")  # GSA_CAP = "both"
boot_mean <- function(y, seed) {
  set.seed(seed)
  b <- replicate(R_BOOT_X, mean(sample(y, replace = TRUE)))
  c(mean(y), stats::quantile(b, c(0.025, 0.975), names = FALSE))
}
# Mean (95% bootstrap interval) of the output by bin of input v: BINS_X bins of
# equal counts at the median value of each (factors: a bin per level, at its
# position).
curve_of <- function(v) {
  col <- if (v %in% names(COL_OF)) COL_OF[[v]] else v
  val <- r[[col]]
  if (v %in% FACTORS) {
    lev <- switch(v, scenario = GSA_SCENARIO_ORDER, structure = as.character(GSA_SETTINGS), sort(unique(as.character(val))))
    bin <- match(as.character(val), lev)
    x_of <- function(k) k
  } else {
    bin <- cut(rank(val, ties.method = "first"), seq(0, length(val), length.out = BINS_X + 1L), labels = FALSE)
    x_of <- function(k) stats::median(val[bin == k])
  }
  do.call(rbind, lapply(sort(unique(bin)), function(k) {
    m <- boot_mean(r$y[bin == k], 20261211L + k)
    data.frame(input = v, x = x_of(k), n = sum(bin == k), median = MED, mean = m[1], mean_low = m[2], mean_high = m[3],
               rel = m[1], rel_low = m[2], rel_high = m[3])  # in output units (one output a figure)
  }))
}
cur <- lapply(stats::setNames(CURVE_INPUTS, CURVE_INPUTS), curve_of)
utils::write.csv(do.call(rbind, cur), file.path(GSA_DIR, paste0("input_curves_", FIG_OUTPUT, ".csv")), row.names = FALSE)
Y_RANGE <- range(0, MED, unlist(lapply(cur[!names(cur) %in% FACTORS], function(d) c(d$rel_low, d$rel_high))))
# The x axis of each input in its own units.
x_scale_of <- function(v) {
  switch(v,
         hazard = scale_x_log10(breaks = c(1e-3, 3e-3, 1e-2, 3e-2, 1e-1), labels = c("0.1%", "0.3%", "1%", "3%", "10%")),
         rate = if (GSA_DEPLOY == "fraction") scale_x_continuous(labels = scales::percent) else scale_x_continuous(),
         u_beta = , u_beta_P = scale_x_continuous(labels = scales::percent),
         ptp = scale_x_continuous(labels = scales::percent),
         scenario = scale_x_continuous(breaks = seq_along(GSA_SCENARIO_ORDER), labels = toupper(GSA_SCENARIO_ORDER)),
         structure = scale_x_continuous(breaks = seq_along(GSA_SETTINGS), labels = STRUCT_SHORT, expand = expansion(add = 0.4)),
         scale_x_continuous())
}
X_LAB <- c(hazard = "Annual probability of termination",
           rate = if (GSA_COUPLING == "warming") "Disposition u_x (the share at rho = 0)" else if (GSA_DEPLOY == "fraction") "Share of background warming removed by SAI" else "Target warming rate",
           rho = "rho: -1 complementarity (less masking when warming is fast), +1 substitution",
           u_beta = "Draw quantile of the impact coefficients (1: most severe warm-T coefficient)",
           u_beta_P = "P-severity quantile of the draw (1: most severe world P loss of sustained SAI at the reference)",
           cum_co2 = "Cumulative CO2 emissions 2020-2300 of the RFF-SP draw (GtC)", scenario = "Scenario (in order of forcing)",
           structure = "Impact-function structure", tau = "Rebound time (years)", ptp = "Pure rate of time preference", eta = "Elasticity of marginal utility",
           sensitivity = "Climate sensitivity proxy of the FaIR member")
# Continuous inputs: the binned mean (line, 95% band) on the y axis shared by
# the continuous panels. Factors (scenario, structure, CMIP6 model): a box
# per level of the runs' values (box: quartiles; whiskers:
# 5th-95th percentiles), the mean as a diamond with its 95% interval; own y
# axis (the runs spread far beyond the bin means).
box_of <- function(v) {
  col <- if (v %in% names(COL_OF)) COL_OF[[v]] else v
  lev <- switch(v, scenario = GSA_SCENARIO_ORDER, structure = as.character(GSA_SETTINGS), sort(unique(as.character(r[[col]]))))
  k <- match(as.character(r[[col]]), lev)
  do.call(rbind, lapply(sort(unique(k)), function(j) {
    q <- stats::quantile(r$y[k == j], c(0.05, 0.25, 0.5, 0.75, 0.95), names = FALSE)
    data.frame(x = j, ymin = q[1], lower = q[2], middle = q[3], upper = q[4], ymax = q[5])
  }))
}
Y_UNIT <- c(loss20 = "20-year loss (% of GDP)", loss20_per_C = "loss per C masked (% of GDP per C)",
            growth_fall10 = "growth loss (pp a year)", npv_present = "present cost (% of discounted GDP)")
input_panel <- function(v, i) {
  d <- cur[[v]]
  col <- INPUT_COLS[[v]]
  left <- i %% 2 == 1
  ttl <- labs(title = sprintf("%d. %s", i, GSA_LABELS[[v]]), x = if (v %in% names(X_LAB)) X_LAB[[v]] else GSA_LABELS[[v]])
  th <- theme(plot.title = element_text(face = "bold", size = 10, colour = col), panel.grid.minor = element_blank())
  if (v %in% FACTORS) {
    b <- box_of(v)
    return(ggplot() +
             geom_hline(yintercept = MED, colour = "grey40", linetype = "22", linewidth = 0.4) +
             geom_boxplot(data = b, aes(x = x, ymin = ymin, lower = lower, middle = middle, upper = upper, ymax = ymax,
                                        group = x), stat = "identity", fill = col, colour = col, alpha = 0.25, width = 0.55) +
             geom_errorbar(data = d, aes(x = x, ymin = rel_low, ymax = rel_high), colour = "grey15", width = 0.12) +
             geom_point(data = d, aes(x = x, y = rel), shape = 23, fill = "white", colour = "grey15", size = 2.4) +
             x_scale_of(v) +
             scale_y_continuous(name = paste("Runs:", Y_UNIT[[FIG_OUTPUT]]),
                                limits = c(min(0, b$ymin), NA), expand = expansion(mult = c(0.01, 0.03))) +
             ttl + th)
  }
  ggplot(d, aes(x, rel)) +
    geom_hline(yintercept = MED, colour = "grey40", linetype = "22", linewidth = 0.4) +
    geom_ribbon(aes(ymin = rel_low, ymax = rel_high), fill = col, alpha = 0.18) +
    geom_line(colour = col, linewidth = 1) + geom_point(colour = col, size = 1.5) +
    x_scale_of(v) +
    scale_y_continuous(name = paste("Bin mean:", Y_UNIT[[FIG_OUTPUT]]), limits = Y_RANGE,
                       expand = expansion(mult = c(0.01, 0.03))) +
    ttl + th +
    theme(axis.title.y = if (left || any(CURVE_INPUTS[c(i - 1L)] %in% FACTORS)) element_text() else element_blank(),
          axis.text.y = if (left || any(CURVE_INPUTS[c(i - 1L)] %in% FACTORS)) element_text() else element_blank())
}
p_curve <- patchwork::wrap_plots(Map(input_panel, CURVE_INPUTS, seq_along(CURVE_INPUTS)), nrow = 2)

# Distribution (top left).
s <- stats::median(abs(r$y[r$y != 0]))
tr <- scales::trans_new("asinh_s", function(x) asinh(x / s), function(x) s * sinh(x))
cand <- sort(c(0, outer(c(1, 3), 10^(-3:3)), -outer(c(1, 3), 10^(-3:3))))
br <- cand[cand >= min(r$y) & cand <= max(r$y)]
br <- br[order(abs(br))]
keep <- numeric(0)
for (b in br) if (all(abs(asinh(b / s) - asinh(keep / s)) >= 0.45)) keep <- c(keep, b)
fmt <- function(x) format(x, drop0trailing = TRUE, scientific = FALSE, trim = TRUE)
X_UNIT <- c(loss20 = "20-year loss (% of world GDP in the window)",
            loss20_per_C = "20-year loss per C masked (% of world GDP in the window per C)",
            growth_fall10 = "Largest growth loss in the 10 years after termination (pp a year)",
            npv_present = "Present cost (% of discounted world GDP 2025-horizon)")
INK <- "grey15"
p_dens <- if (WITH_ZEROS) {
  term <- !is.na(r$termination)
  ggplot() +
    geom_density(data = data.frame(y = r$y), aes(y), fill = "grey75", colour = "grey60", alpha = 0.8, adjust = 0.8) +
    geom_density(data = data.frame(y = r$y[term]), aes(y), colour = INK, linewidth = 0.8, adjust = 0.8) +
    geom_vline(xintercept = stats::median(r$y[term]), colour = INK, linetype = "22", linewidth = 0.4) +
    labs(subtitle = sprintf("Grey: all %d runs (the %.0f%% without a termination at 0). Line: the %d with a termination, median %.3g (dashed)",
                            nrow(r), 100 * mean(!term), sum(term), stats::median(r$y[term])))
} else {
  ggplot(data.frame(y = r$y), aes(y)) +
    geom_density(fill = "grey75", colour = INK, linewidth = 0.8, alpha = 0.8, adjust = 0.8) +
    geom_vline(xintercept = MED, colour = INK, linetype = "22", linewidth = 0.4) +
    labs(subtitle = sprintf("The %d runs masking >= %.1f C (%.0f%% of all); median %.3g (dashed)", nrow(r), MIN_MASKED_C,
                            100 * nrow(r) / nrow(runs), MED))
}
p_dens <- p_dens + scale_x_continuous(trans = tr, breaks = sort(keep), labels = fmt) +
  labs(title = "Distribution", x = paste(X_UNIT[[FIG_OUTPUT]], "(asinh scale)"), y = "Density") +
  theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        plot.subtitle = element_text(size = 8, colour = "grey35"))

# Indices (top right), the bottom panel's inputs in their colours.
p_ind <- gsa_plot_compact(compact, outputs = FIG_OUTPUT, input_cols = INPUT_COLS) +
  labs(title = "Sensitivity indices (optimal transport, asinh scale)") +
  theme(plot.title = element_text(face = "bold", size = 10), strip.text = element_blank())

fig_c <- patchwork::wrap_plots(patchwork::wrap_plots(p_dens, p_ind, nrow = 1, widths = c(1, 1.25)), p_curve,
                               ncol = 1, heights = c(1, 1.5)) +
  patchwork::plot_annotation(
    title = sub("\n", " ", GSA_COMPACT_OUTPUTS[[FIG_OUTPUT]]),
    caption = paste0(
      if (WITH_ZEROS) paste0("All runs; no termination by ", GSA_HORIZON - GSA_WINDOW, " counts as zero. ") else
        paste0("Runs masking >= ", MIN_MASKED_C, " C at termination. "),
      "Indices: ", if (WITH_ZEROS) "circles all runs, squares runs with a termination; " else "",
      "filled: above its dummy; coloured: the four largest, drawn below in rank order.\n",
      "Bottom: mean and 95% bootstrap interval of the runs in ", BINS_X, " bins of equal counts of each input ",
      "(dashed: the median run, ", signif(MED, 3), "), one y axis for the continuous inputs; factors: box plots of the runs' values
",
      "per level (box: quartiles; whiskers: 5th-95th percentiles; diamond: mean, 95% interval), own y axis."),
    theme = theme(plot.title = element_text(face = "bold", size = 12), plot.caption = element_text(hjust = 0)))
out_png <- file.path(GSA_DIR, paste0("gsa_cost_combined_", FIG_OUTPUT, ".png"))
ggsave(out_png, fig_c, width = 14, height = 0.28 * n_inputs + 10, dpi = 200, bg = "white")
message("Wrote ", file.path(GSA_DIR, "gsa_hazard_combined.png"), ", gsa_masked_combined.png and ", out_png)
