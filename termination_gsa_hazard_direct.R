# Cost of a termination against its annual probability (hazard), from a store
# of the hazard design (GSA_TERM = "hazard", termination_gsa_setup.R): each run
# draws its hazard h (log-uniform 1e-3 - 1e-1) and its termination year from
# it (geometric from 2030; none by H - 20: zero cost). The curve is then read
# off the runs directly, no reweighting: the runs binned by log10 h (BINS
# equal bins over the prior), in each the mean (the expected cost, with a 95%
# bootstrap interval over the bin's runs), median, quartiles and 2.5-97.5%, and
# the share of runs with a termination (against 1 - (1 - h)^L at the bin's
# centre). For comparison, the reweighting curve of the uniform-T store of the
# same design (termination_gsa_hazard_curve.R's hazard_curve.csv), where it
# exists. All runs, and by group (RFF: quintiles of cumulative CO2; SSP:
# scenario) with BINS_GROUP bins.
# Cost measures (HAZARD_METRIC): "present" (npv_present, discounted to 2025,
# % of the PV of world GDP 2025-H) or "loss20" (the GDP lost over the 20 years
# from T, undiscounted, % of world GDP in those years; loss20.rds; zero
# without a termination).
# Writes <store>/hazard_direct[_loss20].csv and gsa_hazard_direct[_loss20].png.
# From the project root, e.g.:
#   GSA_ECON=rff GSA_HORIZON=2300 GSA_TERM=hazard Rscript termination_gsa_hazard_direct.R

Sys.setenv(GSA_TERM = "hazard")
source("termination_gsa_setup.R")
suppressPackageStartupMessages(library(ggplot2))
BINS <- 16L
BINS_GROUP <- 8L
R_BOOT <- 500L
SEED <- 20261210L
out <- readRDS(file.path(GSA_DIR, "outputs.rds"))
METRIC <- Sys.getenv("HAZARD_METRIC", "present")
stopifnot(METRIC %in% c("present", "loss20"))
if (METRIC == "loss20") {
  l20 <- readRDS(file.path(GSA_DIR, "loss20.rds"))
  out$npv_present <- l20$loss20[match(out$id, l20$id)]
  out$npv_present[is.na(out$termination)] <- 0
}
stopifnot(all(is.finite(out$npv_present)))
SUFFIX <- if (METRIC == "loss20") "_loss20" else ""
LAST <- GSA_HORIZON - GSA_WINDOW
YEARS <- LAST - GSA_TERM_FIRST + 1L
# Runs with |cost if it happens| > 100% of GDP left out (as the analysis).
EXPLODED <- out$id[!is.na(out$termination) & (abs(out$npv_at_T) > 100 | !is.finite(out$npv_at_T))]
out <- out[!out$id %in% EXPLODED, ]
message(sprintf("%d runs (%d left out with |cost| > 100%% of GDP); %.0f%% with a termination by %d",
                nrow(out), length(EXPLODED), 100 * mean(!is.na(out$termination)), LAST))
Y_ALL <- if (METRIC == "loss20") "20-year GDP loss after termination (% of world GDP, undiscounted; 0 without)" else
  paste0("Present cost (% of PV of world GDP 2025-", GSA_HORIZON, ")")

curve_of <- function(d, bins) {
  edges <- seq(-3, -1, length.out = bins + 1L)
  b <- cut(log10(d$hazard), edges, include.lowest = TRUE, labels = FALSE)
  do.call(rbind, lapply(seq_len(bins), function(k) {
    y <- d$npv_present[b == k]
    h <- 10^mean(edges[k + 0:1])
    set.seed(SEED + k)
    boot <- replicate(R_BOOT, mean(sample(y, replace = TRUE)))
    q <- stats::quantile(y, c(0.025, 0.25, 0.5, 0.75, 0.975), names = FALSE)
    data.frame(h = h, h_low = 10^edges[k], h_high = 10^edges[k + 1L], n = length(y),
               p_term = mean(!is.na(d$termination[b == k])), p_term_theory = 1 - (1 - h)^YEARS,
               mean = mean(y), mean_low = stats::quantile(boot, 0.025, names = FALSE),
               mean_high = stats::quantile(boot, 0.975, names = FALSE),
               p025 = q[1], p25 = q[2], median = q[3], p75 = q[4], p975 = q[5])
  }))
}
all_runs <- curve_of(out, BINS)
if (GSA_ECON == "rff") {
  q <- stats::quantile(out$cum_co2, seq(0, 1, 0.2))
  out$group <- cut(out$cum_co2, q, include.lowest = TRUE, labels = sprintf("CO2 Q%d: %.0f-%.0f GtC", 1:5, q[-6], q[-1]))
  GROUP_TITLE <- "Expected cost (mean, 95% interval) by quintile of the RFF draw's cumulative CO2 2020-2300"
} else {
  out$group <- factor(SCEN$scenarios[out$scenario], unname(SCEN$scenarios[GSA_SCENARIO_ORDER]))
  GROUP_TITLE <- "Expected cost (mean, 95% interval) by scenario"
}
by_group <- do.call(rbind, lapply(levels(out$group), function(g) cbind(group = g, curve_of(out[out$group == g, ], BINS_GROUP))))
by_group$group <- factor(by_group$group, levels(out$group))
utils::write.csv(rbind(cbind(group = "all", all_runs), by_group),
                 file.path(GSA_DIR, paste0("hazard_direct", SUFFIX, ".csv")), row.names = FALSE)

# The reweighting curve of the uniform-T store (same design otherwise).
uniform_csv <- file.path(sub("_hz", "", GSA_DIR, fixed = TRUE), paste0("hazard_curve", SUFFIX, ".csv"))
rew <- if (file.exists(uniform_csv)) {
  x <- utils::read.csv(uniform_csv)
  x[x$scenario == "all" & x$h >= 1e-3 & x$h <= 1e-1, ]
}

INK <- "#2a5d8f"
REF <- "#c0632b"
theme_set(theme_minimal(base_size = 10) +
            theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 10)))
x_axis <- scale_x_log10(breaks = c(1e-3, 3e-3, 1e-2, 3e-2, 1e-1), labels = c("0.1%", "0.3%", "1%", "3%", "10%"))
p1 <- ggplot(all_runs, aes(h)) +
  geom_ribbon(aes(ymin = p025, ymax = p975), fill = INK, alpha = 0.12) +
  geom_ribbon(aes(ymin = p25, ymax = p75), fill = INK, alpha = 0.3) +
  geom_line(aes(y = median), colour = INK, linewidth = 0.6, linetype = "22") +
  geom_line(aes(y = mean), colour = INK, linewidth = 1) + x_axis +
  labs(title = "Cost of termination against its annual probability: all runs, drawn hazard",
       x = "Annual probability of termination (hazard)", y = Y_ALL)
p2 <- ggplot(all_runs, aes(h)) +
  geom_ribbon(aes(ymin = mean_low, ymax = mean_high), fill = INK, alpha = 0.25) +
  geom_line(aes(y = mean), colour = INK, linewidth = 1) +
  geom_point(aes(y = mean), colour = INK, size = 1.6) +
  (if (!is.null(rew)) geom_line(data = rew, aes(y = mean), colour = REF, linewidth = 0.8, linetype = "42")) +
  x_axis +
  labs(title = "Expected cost (mean, 95% bootstrap interval)",
       subtitle = if (!is.null(rew)) "Dashed orange: reweighting of the uniform-year runs (same draws otherwise)",
       x = "Annual probability of termination (hazard)", y = NULL)
p3 <- ggplot(all_runs, aes(h)) +
  geom_line(aes(y = 100 * p_term_theory), colour = "grey55", linewidth = 0.8) +
  geom_point(aes(y = 100 * p_term), colour = INK, size = 1.8) + x_axis +
  labs(title = paste("Runs with a termination by", LAST), subtitle = "Points: runs; grey: 1 - (1 - h)^L",
       x = "Annual probability of termination (hazard)", y = "%")
p4 <- ggplot(by_group, aes(h, mean)) +
  geom_ribbon(aes(ymin = mean_low, ymax = mean_high), fill = INK, alpha = 0.2) +
  geom_line(colour = INK, linewidth = 0.9) +
  facet_wrap(~group, nrow = 1) +
  scale_x_log10(breaks = c(1e-3, 1e-2, 1e-1), labels = c("0.1%", "1%", "10%")) +
  labs(title = GROUP_TITLE, x = "Annual probability of termination", y = "Expected cost") +
  theme(strip.text = element_text(face = "bold", hjust = 0))
fig <- patchwork::wrap_plots(patchwork::wrap_plots(p1, p2, p3, nrow = 1, widths = c(1.2, 1.2, 0.8)), p4, ncol = 1, heights = c(1.2, 1)) +
  patchwork::plot_annotation(caption = paste0(
    nrow(out), " runs, hazard log-uniform 0.1-10%, termination year drawn from it (geometric from ", GSA_TERM_FIRST,
    "); no termination by ", LAST, " counts as zero cost", if (length(EXPLODED)) paste0("; ", length(EXPLODED), " runs with |cost| > 100% of GDP left out"),
    ". Bins: ", BINS, " (groups ", BINS_GROUP, ") equal in log h. Solid: mean; dashed: median; bands: interquartile and 2.5-97.5%."))
ggsave(file.path(GSA_DIR, paste0("gsa_hazard_direct", SUFFIX, ".png")), fig, width = 15, height = 8.5, dpi = 200, bg = "white")

peak <- all_runs[which.max(all_runs$mean), ]
message(sprintf("Expected cost peaks in the bin at h = %.4f: mean %.3f [%.3f, %.3f], median %.3f; share terminated %.0f%%",
                peak$h, peak$mean, peak$mean_low, peak$mean_high, peak$median, 100 * peak$p_term))
for (g in levels(by_group$group)) {
  d <- by_group[by_group$group == g, ]
  k <- which.max(d$mean)
  message(sprintf("%-26s peak h = %.4f, mean %.3f [%.3f, %.3f]", g, d$h[k], d$mean[k], d$mean_low[k], d$mean_high[k]))
}
