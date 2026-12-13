# Cost of a termination by World Bank income group, split into the part of the
# T deviations and the part of the P deviations: the GSA store
# (runs/row_<id>.rds, totals) and its T / P split (runs_tp/row_<id>.rds,
# termination_gsa_run.R components).
#
# Cost if it happens (npv_at_T, as termination_gsa_analyze.R): the group's GDP
# lost to the termination (sustained less terminated) over the GSA_WINDOW = 20
# years from T, discounted to T at the run's rate, % of the group's GDP over
# the window (each country's GDP: its SSP's). For the total, the T part and
# the P part (each country's effect of that variable's deviations alone; % of
# GDP, so the parts add up to the total only approximately: exactly in log
# points). Groups: WB income classification (data/country_groups/wb_countries.json).
#
# RFF design (GSA_ECON = rff): each country's GDP the run's RFF draw's;
# panels by quintile of the draw's cumulative CO2 in place of the scenario.
#
# Writes results/termination_gsa/income_tp.rds (by run), income_tp_summary.csv
# (median, quartiles, 2.5-97.5%, mean by group x component, all runs and by
# scenario) and gsa_income_tp.png. From the project root:
#   Rscript termination_gsa_income_tp.R

source("termination_gsa_setup.R")
suppressPackageStartupMessages(library(ggplot2))
OUT <- GSA_DIR
sample <- readRDS(file.path(GSA_DIR, "sample.rds"))
stopifnot(all(file.exists(gsa_tp_file(sample$id))))

wb <- jsonlite::fromJSON(file.path("data", "country_groups", "wb_countries.json"))[[2]]
income_group <- stats::setNames(wb$incomeLevel$id, wb$id)
GROUPS <- c("Low income" = "LIC", "Lower middle income" = "LMC", "Upper middle income" = "UMC", "High income" = "HIC")

file <- file.path(OUT, "income_tp.rds")
if (file.exists(file)) {
  res <- readRDS(file)
} else {
  res <- do.call(rbind, lapply(sample$id, function(id) {
    r <- readRDS(gsa_row_file(id))
    tp <- readRDS(gsa_tp_file(id))
    years <- as.integer(colnames(r$countries$sustained))
    T0 <- r$row$termination
    win <- years >= T0 & years < T0 + GSA_WINDOW
    D <- gsa_row_discount(r$row)  # Ramsey factors
    dT <- unname(D[as.character(years[win])] / D[[as.character(T0)]])
    iso <- rownames(r$countries$sustained)
    G <- gsa_country_gdp(r$row)
    gdp <- matrix(NA_real_, length(iso), sum(win))
    have <- iso %in% rownames(G)
    gdp[have, ] <- G[iso[have], as.character(years[win]), drop = FALSE]
    parts <- list(Total = r$countries, T = tp$T, P = tp$P)
    out <- expand.grid(group = names(GROUPS), component = names(parts), stringsAsFactors = FALSE)
    out$cost <- mapply(function(g, z) {
      k <- iso %in% names(income_group)[income_group == GROUPS[[g]]] & stats::complete.cases(gdp)
      lost <- gdp[k, , drop = FALSE] * (parts[[z]]$sustained[k, win, drop = FALSE] - parts[[z]]$terminated[k, win, drop = FALSE]) / 100
      100 * sum(lost %*% dT) / sum(gdp[k, , drop = FALSE] %*% dT)
    }, out$group, out$component)
    cbind(id = id, scenario = r$row$scenario %||% NA_character_, structure = r$row$structure, masked = r$masked, check = tp$check, out)
  }))
  saveRDS(res, file)
}
message(sprintf("Largest difference of the rerun's global totals from the store: %.1e", max(res$check)))

res$group <- factor(res$group, names(GROUPS))
res$component <- factor(res$component, c("Total", "T", "P"))
# Panels: the scenario, or (RFF) the quintile of the draw's cumulative CO2.
runs_d <- if (GSA_ECON == "rff") merge(sample, gsa_rff_descriptors(), by = "id") else sample
runs_d$group_label <- gsa_run_groups(runs_d)
res$scenario_label <- runs_d$group_label[match(res$id, runs_d$id)]
summ <- function(d, by) {
  s <- stats::aggregate(d$cost, d[by], function(x) {
    c(n = length(x), stats::quantile(x, c(0.025, 0.25, 0.5, 0.75, 0.975), names = FALSE), mean = mean(x))
  })
  cbind(s[by], stats::setNames(as.data.frame(s$x), c("n", "p025", "p25", "median", "p75", "p975", "mean")))
}
all_runs <- summ(res, c("group", "component"))
by_scen <- summ(res, c("scenario_label", "group", "component"))
# The P part's share of the cost: |P| / (|T| + |P|), median by group.
w <- reshape(res[res$component != "Total", c("id", "group", "component", "cost")], idvar = c("id", "group"),
             timevar = "component", direction = "wide")
w$p_share <- abs(w$cost.P) / (abs(w$cost.T) + abs(w$cost.P))
share <- stats::aggregate(p_share ~ group, w, function(x) stats::quantile(x, c(0.25, 0.5, 0.75), na.rm = TRUE))
utils::write.csv(rbind(cbind(scenario_label = "all", all_runs), by_scen), file.path(OUT, "income_tp_summary.csv"),
                 row.names = FALSE)

INK <- "#2a5d8f"
plot_of <- function(s, title) {
  ggplot(s, aes(x = group)) +
    geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_linerange(aes(ymin = p025, ymax = p975), colour = INK, linewidth = 0.5) +
    geom_linerange(aes(ymin = p25, ymax = p75), colour = INK, linewidth = 2.5, alpha = 0.45) +
    geom_point(aes(y = median), colour = INK, size = 2.2) +
    geom_point(aes(y = mean), shape = 4, colour = "grey20", size = 2.2, stroke = 0.8) +
    facet_wrap(~component, nrow = 1, scales = "free_y", labeller = labeller(component = c(Total = "Total", T = "Temperature part",
                                                                        P = "Precipitation part"))) +
    labs(title = title, x = NULL, y = "% of the group's GDP over the 20 years from T") +
    theme_minimal(base_size = 10) +
    theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold", size = 10), strip.text = element_text(face = "bold", hjust = 0),
          axis.text.x = element_text(angle = 25, hjust = 1))
}
p1 <- plot_of(all_runs, "Cost of termination if it happens, by income group: all runs")
MID <- if (GSA_ECON == "rff") levels(res$scenario_label)[3] else "SSP2-4.5"
p2 <- plot_of(by_scen[by_scen$scenario_label == MID, ], paste(MID, "runs only"))
fig <- patchwork::wrap_plots(p1, p2, ncol = 1) +
  patchwork::plot_annotation(caption = sprintf("Dot: median; thick bar: interquartile range; thin line: 2.5-97.5%% range; cross: mean. %d runs (%d in %s).", length(unique(res$id)), length(unique(res$id[res$scenario_label == MID])), MID))
ggsave(file.path(OUT, "gsa_income_tp.png"), fig, width = 11, height = 8.5, dpi = 200, bg = "white")

fmt <- function(s) print(data.frame(s[setdiff(names(s), c("n", "p025", "p25", "median", "p75", "p975", "mean"))],
                                    median = round(s$median, 3), iqr = paste(round(s$p25, 2), round(s$p75, 2), sep = " - "),
                                    range95 = paste(round(s$p025, 2), round(s$p975, 2), sep = " - "), mean = round(s$mean, 3)),
                         row.names = FALSE)
fmt(all_runs)
message("P share of the cost (quartiles)")
print(data.frame(group = share$group, round(share$p_share, 3)), row.names = FALSE)
message("Medians by scenario (Total / T / P)")
print(stats::xtabs(median ~ scenario_label + group, by_scen[by_scen$component == "P", ]), digits = 3)
