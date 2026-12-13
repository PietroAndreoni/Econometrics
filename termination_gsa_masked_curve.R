# Cost of a termination against the warming it unmasks (B(T) - S(T), C), from
# the runs of a termination GSA store with a termination (the companion of
# termination_gsa_hazard_direct.R): the runs binned by masked warming (BINS
# bins of equal counts over the runs masking >= MIN_MASKED C; log axis), in
# each the mean (95% bootstrap interval over the bin's runs), median,
# quartiles and 2.5-97.5%, and the cost per C masked (median, quartiles);
# the mean by group (RFF: quintile of cumulative CO2; SSP: scenario) with
# BINS_GROUP bins.
# Cost measure (MASKED_METRIC): "at_T" (default; npv_at_T, the cost if it
# happens: discounted to T at the run's rate, % of the window's GDP) or
# "loss20" (the same undiscounted; loss20.rds) or "present" (npv_present:
# discounted to 2025 at the run's rate, % of the PV of world GDP 2025-H).
# Writes <store>/masked_curve[_loss20].csv and gsa_masked_curve[_loss20].png.
# From the project root, with the store's environment variables, e.g.:
#   GSA_ECON=rff GSA_HORIZON=2300 GSA_TERM=hazard GSA_DEPLOY=fraction Rscript termination_gsa_masked_curve.R

source("termination_gsa_setup.R")
suppressPackageStartupMessages(library(ggplot2))
BINS <- 16L
BINS_GROUP <- 8L
MIN_MASKED <- 0.01
R_BOOT <- 500L
SEED <- 20261210L
out <- readRDS(file.path(GSA_DIR, "outputs.rds"))
METRIC <- Sys.getenv("MASKED_METRIC", "at_T")
stopifnot(METRIC %in% c("at_T", "loss20", "present"))
if (METRIC == "loss20") {
  l20 <- readRDS(file.path(GSA_DIR, "loss20.rds"))
  out$npv_at_T <- l20$loss20[match(out$id, l20$id)]
}
SUFFIX <- switch(METRIC, at_T = "", loss20 = "_loss20", present = "_present")
# The present cost (NPV discounted to 2025, % of the PV of world GDP 2025-H):
# the runs with |cost if it happens| > 100% still left out below.
if (METRIC == "present") out$y_present <- out$npv_present
Y_LAB <- if (METRIC == "loss20") "20-year GDP loss after termination (% of world GDP, undiscounted)" else
  "Cost if it happens (% of the window's GDP, discounted to T)"
if (METRIC == "present") Y_LAB <- paste0("Present cost (NPV to 2025, % of PV of world GDP 2025-", GSA_HORIZON, ")")
d <- out[!is.na(out$termination) & is.finite(out$npv_at_T) & abs(out$npv_at_T) <= 100, ]
n_term <- nrow(d)
d <- d[d$masked >= MIN_MASKED, ]
message(sprintf("%d runs with a termination; %d masking >= %.2f C (binned)", n_term, nrow(d), MIN_MASKED))
d$y <- if (METRIC == "present") d$y_present else d$npv_at_T
d$per_c <- d$y / d$masked

curve_of <- function(x, bins) {
  edges <- unique(stats::quantile(x$masked, seq(0, 1, length.out = bins + 1L), names = FALSE))
  b <- cut(x$masked, edges, include.lowest = TRUE, labels = FALSE)
  do.call(rbind, lapply(sort(unique(b)), function(k) {
    y <- x$y[b == k]
    set.seed(SEED + k)
    boot <- replicate(R_BOOT, mean(sample(y, replace = TRUE)))
    q <- stats::quantile(y, c(0.025, 0.25, 0.5, 0.75, 0.975), names = FALSE)
    pc <- stats::quantile(x$per_c[b == k], c(0.25, 0.5, 0.75), names = FALSE)
    data.frame(masked = stats::median(x$masked[b == k]), low_edge = edges[k], high_edge = edges[k + 1L], n = length(y),
               mean = mean(y), mean_low = stats::quantile(boot, 0.025, names = FALSE),
               mean_high = stats::quantile(boot, 0.975, names = FALSE),
               p025 = q[1], p25 = q[2], median = q[3], p75 = q[4], p975 = q[5],
               per_c_p25 = pc[1], per_c_median = pc[2], per_c_p75 = pc[3])
  }))
}
all_runs <- curve_of(d, BINS)
d$group <- gsa_run_groups(d)
GROUP_TITLE <- if (GSA_ECON == "rff") "Mean cost (95% interval) by quintile of the RFF draw's cumulative CO2 2020-2300" else
  "Mean cost (95% interval) by scenario"
by_group <- do.call(rbind, lapply(levels(d$group), function(g) {
  x <- d[d$group == g, ]
  if (nrow(x) < 2L * BINS_GROUP) return(NULL)
  cbind(group = g, curve_of(x, BINS_GROUP))
}))
by_group$group <- factor(by_group$group, levels(d$group))
utils::write.csv(rbind(cbind(group = "all", all_runs), by_group),
                 file.path(GSA_DIR, paste0("masked_curve", SUFFIX, ".csv")), row.names = FALSE)

INK <- "#2a5d8f"
theme_set(theme_minimal(base_size = 10) +
            theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 10)))
x_axis <- scale_x_log10(breaks = c(0.01, 0.03, 0.1, 0.3, 1, 3), labels = c("0.01", "0.03", "0.1", "0.3", "1", "3"))
X_LAB <- "Warming masked at termination (C, log scale; bins of equal counts)"
p1 <- ggplot(all_runs, aes(masked)) +
  geom_ribbon(aes(ymin = p025, ymax = p975), fill = INK, alpha = 0.12) +
  geom_ribbon(aes(ymin = p25, ymax = p75), fill = INK, alpha = 0.3) +
  geom_line(aes(y = median), colour = INK, linewidth = 0.6, linetype = "22") +
  geom_line(aes(y = mean), colour = INK, linewidth = 1) + x_axis +
  labs(title = "Cost of termination against the warming it unmasks", x = X_LAB, y = Y_LAB)
p2 <- ggplot(all_runs, aes(masked)) +
  geom_ribbon(aes(ymin = mean_low, ymax = mean_high), fill = INK, alpha = 0.25) +
  geom_line(aes(y = mean), colour = INK, linewidth = 1) +
  geom_point(aes(y = mean), colour = INK, size = 1.6) + x_axis +
  labs(title = "Mean cost (95% bootstrap interval)", x = X_LAB, y = NULL)
p3 <- ggplot(all_runs, aes(masked)) +
  geom_ribbon(aes(ymin = per_c_p25, ymax = per_c_p75), fill = INK, alpha = 0.25) +
  geom_line(aes(y = per_c_median), colour = INK, linewidth = 1) +
  geom_point(aes(y = per_c_median), colour = INK, size = 1.6) + x_axis +
  labs(title = "Cost per C masked", subtitle = "Median and interquartile range (flat: cost proportional to masking)",
       x = X_LAB, y = if (METRIC == "present") "% of PV of GDP per C" else "% of window GDP per C")
p4 <- ggplot(by_group, aes(masked, mean)) +
  geom_ribbon(aes(ymin = mean_low, ymax = mean_high), fill = INK, alpha = 0.2) +
  geom_line(colour = INK, linewidth = 0.9) +
  facet_wrap(~group, nrow = 1) +
  scale_x_log10(breaks = c(0.01, 0.1, 1), labels = c("0.01", "0.1", "1")) +
  labs(title = GROUP_TITLE, x = "Warming masked at termination (C)", y = "Mean cost") +
  theme(strip.text = element_text(face = "bold", hjust = 0))
fig <- patchwork::wrap_plots(patchwork::wrap_plots(p1, p2, p3, nrow = 1), p4, ncol = 1, heights = c(1.2, 1)) +
  patchwork::plot_annotation(caption = paste0(
    nrow(d), " runs with a termination masking >= ", MIN_MASKED, " C (of ", n_term, " with a termination). Bins: ", BINS,
    " (groups ", BINS_GROUP, ") of equal counts. Solid: mean; dashed: median; bands: interquartile and 2.5-97.5%."))
ggsave(file.path(GSA_DIR, paste0("gsa_masked_curve", SUFFIX, ".png")), fig, width = 15, height = 8.5, dpi = 200, bg = "white")
fit <- stats::lm(y ~ 0 + masked, d)
message(sprintf("Cost per C masked: median %.2f; least-squares slope through 0 %.2f; mean cost in the top bin (masked %.2f C) %.2f",
                stats::median(d$per_c), stats::coef(fit), all_runs$masked[nrow(all_runs)], all_runs$mean[nrow(all_runs)]))
