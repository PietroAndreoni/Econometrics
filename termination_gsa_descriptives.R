# Descriptive statistics of the termination GSA runs (results/termination_gsa/
# outputs.rds, termination_gsa_analyze.R): median, quartiles and 2.5-97.5%
# range over the runs of
#   masked      warming masked at the termination, B(T) - S(T) (C), by scenario;
#   per C       the cost of the termination if it happens (npv_at_T: GDP lost
#               against sustained geoengineering over the 20 years from T,
#               discounted to T, % of that GDP) of the runs masking about 1 C
#               (0.75-1.25) and about 2 C (1.5-2.5) at T, by impact structure;
#   rate        the warming masked by SAI at the start of deployment: the
#               2025-2035 trend of the background less that of the sustained path (C per decade), by
#               scenario;
#   cost        npv_at_T by scenario (all runs, also those masking ~0), with
#               the mean.
# Writes results/termination_gsa/descriptives.csv and gsa_descriptives.png.
# From the project root: Rscript termination_gsa_descriptives.R

source("termination_gsa_setup.R")
suppressPackageStartupMessages(library(ggplot2))
OUT <- GSA_DIR
out <- readRDS(file.path(OUT, "outputs.rds"))
inputs <- gsa_inputs()

# Warming masked by SAI at the start of deployment (C per decade): the linear
# trend over 2025-2035 of the background less that of the sustained path.
yrs <- 2025:2035
trend <- function(x) 10 * unname(stats::coef(stats::lm(x[as.character(yrs)] ~ yrs))[2])
out$start_rate <- mapply(function(s, m, rate) {
  B <- inputs$fair$temperature[[s]][m, ]
  trend(B) - trend(termination_path(B, rate, NULL, mode = "rate"))
}, out$scenario, out$member, out$rate)

scen_label <- stats::setNames(unname(SCEN$scenarios[GSA_SCENARIO_ORDER]), GSA_SCENARIO_ORDER)
out$scenario_label <- factor(scen_label[out$scenario], scen_label)
struct_label <- vapply(GSA_SETTINGS, function(s) sub("^Deviations, ", "", snap$settings[[s]]$label), "")
out$structure_label <- factor(struct_label[out$structure], struct_label)
BINS <- c("~1 C masked (0.75-1.25)", "~2 C masked (1.5-2.5)")
out$bin <- factor(ifelse(out$masked >= 0.75 & out$masked < 1.25, BINS[1],
                         ifelse(out$masked >= 1.5 & out$masked < 2.5, BINS[2], NA)), BINS)

stats_of <- function(d, value, by, measure) {
  s <- lapply(split(d[[value]], d[[by]], drop = TRUE), function(x) {
    q <- stats::quantile(x, c(0.025, 0.25, 0.5, 0.75, 0.975), names = FALSE)
    data.frame(n = length(x), p025 = q[1], p25 = q[2], median = q[3], p75 = q[4], p975 = q[5], mean = mean(x))
  })
  data.frame(measure = measure, group = factor(names(s), levels(d[[by]])), do.call(rbind, s), row.names = NULL)
}
masked <- stats_of(out, "masked", "scenario_label", "Warming masked at termination (C)")
rate <- stats_of(out, "start_rate", "scenario_label", "Warming masked by SAI at deployment start (C per decade)")
cost <- stats_of(out, "npv_at_T", "scenario_label", "Cost of termination if it happens (% of GDP, 20 years)")
binned <- do.call(rbind, lapply(levels(droplevels(out$bin[!is.na(out$bin)])), function(b) {
  d <- out[!is.na(out$bin) & out$bin == b, ]
  x <- stats_of(d, "npv_at_T", "structure_label", "Cost of termination per masked warming (% of GDP, 20 years)")
  x$bin <- b
  x
}))
utils::write.csv(rbind(cbind(masked, bin = NA), cbind(rate, bin = NA), cbind(cost, bin = NA), binned),
                 file.path(OUT, "descriptives.csv"), row.names = FALSE)

INK <- "#2a5d8f"
interval_plot <- function(s, title, ylab, mean_point = FALSE, x = "group") {
  p <- ggplot(s, aes(x = .data[[x]])) +
    geom_linerange(aes(ymin = p025, ymax = p975), colour = INK, linewidth = 0.5) +
    geom_linerange(aes(ymin = p25, ymax = p75), colour = INK, linewidth = 2.5, alpha = 0.45) +
    geom_point(aes(y = median), colour = INK, size = 2.2) +
    labs(title = title, x = NULL, y = ylab) +
    theme_minimal(base_size = 10) +
    theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold", size = 10), axis.text.x = element_text(angle = 30, hjust = 1))
  if (mean_point) p <- p + geom_point(aes(y = mean), shape = 4, colour = "grey20", size = 2.2, stroke = 0.8)
  p
}
p1 <- interval_plot(masked, "Warming masked at termination", "C")
p2 <- interval_plot(binned, "Cost per masked warming, by impact function", "% of GDP over the 20 years from T",
                    mean_point = TRUE) +
  facet_wrap(~bin) + geom_text(aes(y = p975, label = paste0("n=", n)), vjust = -0.6, size = 2.6, colour = "grey30") +
  theme(strip.text = element_text(face = "bold", hjust = 0))
p3 <- interval_plot(rate, "Warming masked by SAI at deployment start (2025-2035 trend)", "C per decade")
p4 <- interval_plot(cost, "Cost of termination if it happens", "% of GDP over the 20 years from T", mean_point = TRUE)
caption <- "Dot: median; thick bar: interquartile range; thin line: 2.5-97.5% range; cross: mean. 4,096 runs."
fig <- patchwork::wrap_plots(p1, p3, p4, p2, ncol = 2) + patchwork::plot_annotation(caption = caption)
ggsave(file.path(OUT, "gsa_descriptives.png"), fig, width = 12, height = 8.5, dpi = 200, bg = "white")

fmt <- function(s) print(data.frame(group = s$group, n = s$n, median = round(s$median, 3), iqr = paste(round(s$p25, 3), round(s$p75, 3), sep = "-"),
                                    range95 = paste(round(s$p025, 3), round(s$p975, 3), sep = "-"), mean = round(s$mean, 3)), row.names = FALSE)
for (s in list(masked, rate, cost)) { message(s$measure[1]); fmt(s) }
message("Cost per masked warming"); for (b in unique(binned$bin)) { message(b); fmt(binned[binned$bin == b, ]) }
k <- out$masked >= 0.1
message("Cost if it happens, runs masking >= 0.1 C"); fmt(stats_of(out[k, ], "npv_at_T", "scenario_label", "cost"))
