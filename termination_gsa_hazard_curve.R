# Cost of a termination against its annual probability (hazard), from the
# runs of the termination GSA (results/termination_gsa/outputs.rds, horizon
# 2100). The runs draw the termination year T uniformly over 2030-2080, so the
# cost at a constant hazard h is their reweighting: a run counts with
#   w_h(T) = 51 h (1 - h)^(T - 2030) / N   (termination in its year),
# plus a mass (1 - h)^51 at zero cost (no termination by 2080). Over a grid of
# h (log scale, beyond the GSA's prior 1e-3 - 1e-1 to show the tails): the
# weighted mean (the expected cost), median, quartiles and 2.5-97.5%, of
#   npv_present   GDP lost to the termination (vs sustained geoengineering)
#                 over the 20 years from T, discounted to 2025 at the run's
#                 rate, % of the discounted world GDP 2025-2100;
# and the probability of a termination by 2080, all runs and by scenario.
# Writes results/termination_gsa/hazard_curve.csv and gsa_hazard_curve.png.
# From the project root: Rscript termination_gsa_hazard_curve.R

# With the environment variable GSA_HORIZON = 2200: the extended store
# (results/termination_gsa_2200/outputs.rds), terminations 2030-2180 (151
# years), "by 2180" in place of "by 2080", PV over 2025-2200.

suppressPackageStartupMessages(library(ggplot2))
HORIZON <- as.integer(Sys.getenv("GSA_HORIZON", "2100"))
# The store's folder, as termination_gsa_setup.R names it (GSA_FAIR).
FAIR <- Sys.getenv("GSA_FAIR", "deterministic")
CAP <- Sys.getenv("GSA_CAP", if (FAIR == "deterministic") "1" else "0") == "1"
RANK <- Sys.getenv("GSA_RANK", if (FAIR == "deterministic") "warm" else "severity")
ECON <- Sys.getenv("GSA_ECON", "ssp")
OUT <- file.path("results", paste0(if (ECON == "rff") "termination_gsa_rff" else "termination_gsa",
                                   if (FAIR == "deterministic") "_det",
                                   if (FAIR == "deterministic" && !CAP) "_nocap",
                                   if (FAIR == "stochastic" && CAP) "_cap",
                                   if (FAIR == "deterministic" && RANK == "severity") "_sev",
                                   if (FAIR == "stochastic" && RANK == "warm") "_warm",
                                   if (Sys.getenv("GSA_TAU", "prior") == "member") "_mtau",
                                   if (HORIZON != 2100L) paste0("_", HORIZON)))
out <- readRDS(file.path(OUT, "outputs.rds"))
# Cost measure (HAZARD_METRIC): "present" (default; npv_present, discounted to
# 2025, % of the PV of world GDP 2025-H) or "loss20" (the GDP lost over the 20
# years from the termination, undiscounted, % of world GDP in those years:
# npv_at_T at a zero discount rate; loss20.rds, termination_gsa_loss20.R).
METRIC <- Sys.getenv("HAZARD_METRIC", "present")
stopifnot(METRIC %in% c("present", "loss20"))
if (METRIC == "loss20") {
  l20 <- readRDS(file.path(OUT, "loss20.rds"))
  out$npv_present <- l20$loss20[match(out$id, l20$id)]
  stopifnot(all(is.finite(out$npv_present)))
}
SUFFIX <- if (METRIC == "loss20") "_loss20" else ""
Y_ALL <- if (METRIC == "loss20") "20-year GDP loss after termination (% of world GDP, undiscounted)" else
  paste0("Present cost (% of PV of world GDP 2025-", HORIZON, ")")
Y_SCEN <- if (METRIC == "loss20") "20-year GDP loss (%, undiscounted)" else "Present cost (% of PV of GDP)"
SCEN <- readRDS(file.path("results", "response_explorer", "scenarios.rds"))
FIRST <- 2030L
LAST <- HORIZON - 20L
YEARS <- LAST - FIRST + 1L
stopifnot(min(out$termination) >= FIRST, max(out$termination) <= LAST)
# Runs whose cost over the window exceeds 100% of GDP in absolute value are not
# meaningful (quadratic arms extrapolated far outside the estimation support,
# with several C masked at T in the 2200 store): left out, and counted.
EXPLODED <- out$id[abs(out$npv_at_T) > 100 | !is.finite(out$npv_at_T)]
out <- out[!out$id %in% EXPLODED, ]
message(sprintf("Left out %d runs with |cost| > 100%% of GDP: %s", length(EXPLODED), paste(EXPLODED, collapse = ", ")))
H <- 10^seq(-4, log10(0.5), length.out = 120)

wquantile <- function(x, w, p) {
  o <- order(x)
  cw <- cumsum(w[o]) / sum(w)
  vapply(p, function(q) x[o][which(cw >= q)[1]], 0)
}
curve_of <- function(d) {
  do.call(rbind, lapply(H, function(h) {
    w <- YEARS * h * (1 - h)^(d$termination - FIRST) / nrow(d)
    none <- (1 - h)^YEARS
    x <- c(d$npv_present, 0)
    wt <- c(w, none)
    q <- wquantile(x, wt, c(0.025, 0.25, 0.5, 0.75, 0.975))
    data.frame(h = h, p_term = 1 - none, mean = sum(x * wt) / sum(wt),
               p025 = q[1], p25 = q[2], median = q[3], p75 = q[4], p975 = q[5])
  }))
}
all_runs <- curve_of(out)
# Panels: the SSP-RCP scenarios, or (RFF design) the quintiles of the draws'
# cumulative CO2 2020-2300 over the runs (column `scenario` either way).
if (ECON == "rff") {
  q <- stats::quantile(out$cum_co2, seq(0, 1, 0.2))
  out$group <- cut(out$cum_co2, q, include.lowest = TRUE,
                   labels = sprintf("CO2 Q%d: %.0f-%.0f GtC", 1:5, q[-6], q[-1]))
  by_scen <- do.call(rbind, lapply(levels(out$group), function(g) cbind(scenario = g, curve_of(out[out$group == g, ]))))
  by_scen$scenario <- factor(by_scen$scenario, levels(out$group))
  GROUP_TITLE <- "Expected cost (mean) by quintile of the RFF draw's cumulative CO2 emissions 2020-2300"
} else {
  order_scen <- c("ssp119", "ssp126", "ssp434", "ssp245", "ssp460", "ssp370", "ssp585")
  by_scen <- do.call(rbind, lapply(order_scen, function(s) cbind(scenario = SCEN$scenarios[[s]], curve_of(out[out$scenario == s, ]))))
  by_scen$scenario <- factor(by_scen$scenario, unname(SCEN$scenarios[order_scen]))
  GROUP_TITLE <- "Expected cost (mean) by scenario"
}
utils::write.csv(rbind(cbind(scenario = "all", all_runs), by_scen), file.path(OUT, paste0("hazard_curve", SUFFIX, ".csv")), row.names = FALSE)

INK <- "#2a5d8f"
prior <- annotate("rect", xmin = 1e-3, xmax = 1e-1, ymin = -Inf, ymax = Inf, fill = "grey92")
p_term_axis <- scale_x_log10(
  breaks = c(1e-4, 1e-3, 1e-2, 1e-1, 0.5), labels = c("0.01%", "0.1%", "1%", "10%", "50%"),
  sec.axis = sec_axis(~ ., breaks = c(1e-4, 1e-3, 1e-2, 1e-1, 0.5),
                      labels = function(b) paste0(signif(100 * (1 - (1 - b)^YEARS), 2), "%"),
                      name = paste("Probability of a termination by", LAST)))
theme_set(theme_minimal(base_size = 10) +
            theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 10)))
p1 <- ggplot(all_runs, aes(h)) + prior +
  geom_ribbon(aes(ymin = p025, ymax = p975), fill = INK, alpha = 0.12) +
  geom_ribbon(aes(ymin = p25, ymax = p75), fill = INK, alpha = 0.3) +
  geom_line(aes(y = median), colour = INK, linewidth = 0.6, linetype = "22") +
  geom_line(aes(y = mean), colour = INK, linewidth = 1) +
  p_term_axis +
  labs(title = "Cost of termination against its annual probability: all runs",
       x = "Annual probability of termination (hazard; grey: the GSA's prior range)",
       y = Y_ALL)
p1_zoom <- p1 + coord_cartesian(ylim = c(0, max(all_runs$mean) * 2.5)) +
  labs(title = "The same, zoomed on the expected cost", y = NULL)
p2 <- ggplot(by_scen, aes(h, mean)) + prior +
  geom_line(colour = INK, linewidth = 0.9) +
  facet_wrap(~scenario, nrow = 1) +
  scale_x_log10(breaks = c(1e-3, 1e-1), labels = c("0.1%", "10%")) +
  labs(title = GROUP_TITLE, x = "Annual probability of termination",
       y = Y_SCEN) +
  theme(strip.text = element_text(face = "bold", hjust = 0))
fig <- patchwork::wrap_plots(patchwork::wrap_plots(p1, p1_zoom, nrow = 1), p2, ncol = 1, heights = c(1.2, 1)) +
  patchwork::plot_annotation(caption = paste("Solid line: mean (expected cost); dashed: median; dark band: interquartile range;",
                                             "light band: 2.5-97.5%. Reweighting of the ", nrow(out), " runs", if (length(EXPLODED)) paste0(" (", length(EXPLODED), " with |cost| > 100% of GDP left out)") else "", " (uniform termination year ", FIRST, "-", LAST, ");",
                                             "no termination by ", LAST, " counts as zero cost."))
ggsave(file.path(OUT, paste0("gsa_hazard_curve", SUFFIX, ".png")), fig, width = 13, height = 8.5, dpi = 200, bg = "white")

peak <- all_runs[which.max(all_runs$mean), ]
message(sprintf("Expected cost peaks at h = %.3f (P termination by the end %.0f%%): mean %.3f, median %.3f",
                peak$h, 100 * peak$p_term, peak$mean, peak$median))
for (s in levels(by_scen$scenario)) {
  d <- by_scen[by_scen$scenario == s, ]
  k <- which.max(d$mean)
  message(sprintf("%-9s peak h = %.3f (P by the end %3.0f%%), mean %.3f; at h = 1e-3 %.3f; at h = 0.5 %.3f", s, d$h[k],
                  100 * d$p_term[k], d$mean[k], d$mean[which.min(abs(d$h - 1e-3))], d$mean[nrow(d)]))
}
