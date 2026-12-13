# Figures of the termination GSA indices, from <store>/indices.csv
# (termination_gsa_analyze.R, which sources this at its end):
#   gsa_indices.png          every output, two rows: the raw outputs and the
#                            asinh-scaled ones (asinh(y / median |y|));
#   gsa_indices_subsets.png  cost if it happens by impact structure and for
#                            the runs masking >= 0.1 C, the same two rows.
# On its own (redraws without recomputing), from the project root, with the
# store's environment variables: GSA_HORIZON=2300 Rscript termination_gsa_figures.R

if (!exists("GSA_DIR")) source("termination_gsa_setup.R")
OUT <- GSA_DIR
M_FIG <- 15L
tab <- utils::read.csv(file.path(OUT, "indices.csv"))
tab$relevant <- as.logical(tab$relevant)
OUTPUT_LABELS <- c(npv_present = "Present cost (% of PV of GDP)", npv_at_T = "Cost if it happens (% of window GDP)",
                   growth_fall = "Largest fall of world growth (pp)", rebound = "Terminated vs never deployed (%)",
                   by_income = "Cost by income group (4-vector)", cost_per_C = "Cost per C masked (runs >= 0.1 C)", "npv_present (hazard)" = "Present cost with a termination hazard")
# Hazard design: the present cost over all runs (zero without a termination),
# the others over the runs with one.
if (GSA_TERM == "hazard") {
  OUTPUT_LABELS[c("npv_present", "npv_at_T", "growth_fall", "rebound", "by_income")] <-
    c("Present cost, all runs (% of PV of GDP)", "Cost if it happens (terminated runs)",
      "Largest fall of world growth (terminated)", "Terminated vs never deployed (terminated)",
      "Cost by income group (terminated)")
}
TRANSFORM_LABELS <- c(raw = "Raw outputs", asinh = "asinh-scaled outputs")
with_rows <- function(d) {
  d$transform <- factor(TRANSFORM_LABELS[d$transform], TRANSFORM_LABELS)
  d
}
main <- tab[tab$M == M_FIG & ((tab$subset %in% c("all", "terminated") & tab$output %in% c("npv_present", "npv_at_T", "growth_fall",
                                                                         "rebound", "by_income", "cost_per_C")) |
                                tab$subset == "hazard"), ]
main$output <- factor(OUTPUT_LABELS[main$output], OUTPUT_LABELS)
gsa_plot_indices(with_rows(main), file.path(OUT, "gsa_indices.png"), "output", 21, 9.5, rows = "transform")
sub <- tab[tab$output == "npv_at_T" & tab$M == M_FIG & !tab$subset %in% c("all", "terminated", "hazard"), ]
sub$subset <- factor(sub$subset, c(paste("structure", GSA_SETTINGS), "masked >= 0.1 C"),
                     c(vapply(GSA_SETTINGS, function(s) snap$settings[[s]]$label, ""), "Runs masking >= 0.1 C at T"))
gsa_plot_indices(with_rows(sub), file.path(OUT, "gsa_indices_subsets.png"), "subset", 18, 9.5, rows = "transform")
