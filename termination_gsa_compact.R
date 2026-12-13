# Compact chart of the termination GSA indices (hazard design), asinh scale only
# (asinh(y / median |y|, y != 0), as termination_gsa_analyze.R). Outputs
# (since 2026-12-11, user decision: no present cost, no peak rebound):
#   loss20        the 20-year loss: GDP lost over the 20 years from T,
#                 undiscounted, % of world GDP in those years
#                 (termination_gsa_loss20.R); on all runs (no termination by
#                 H - GSA_WINDOW: 0, subset "all") and on the runs with a
#                 termination (subset "terminated");
#   loss20_per_C  the same per C of warming masked at T (B(T) - S(T)), on the
#                 runs with a termination masking >= MIN_MASKED_C (0.1 C, as
#                 cost_per_C in termination_gsa_analyze.R; subset "masked");
#   growth_fall10 (2026-12-12) the largest loss of world GDP growth in the 10
#                 years from T, terminated vs sustained, pp a year
#                 (termination_gsa_growth10.R); subsets "all" (0 without a
#                 termination) and "terminated", as loss20;
#   npv_present   (2026-12-12) the present cost: the 20-year loss discounted
#                 to 2025 with the run's Ramsey rate (ptp + eta g, g the
#                 baseline per-capita growth), % of discounted world GDP 2025
#                 to the horizon (outputs.rds, zero without a termination);
#                 subsets "all" and "terminated".
# Inputs: the sampled factors with the hazard in place of the year (as the
# analysis without GSA_COMPOSITE), the P severity of the run's draw
# (u_beta_P, 2026-12-13: termination_gsa_rank_p.R, run that first), the
# dummies giving the noise floor; runs
# left out as in the analysis (exploded.csv, |cost| > 100% of GDP).
# Writes <store>/indices_compact.csv and gsa_indices_compact.png (also part
# of gsa_cost_combined.png, termination_gsa_combined_figures.R).
# From the project root, with the store's environment variables, e.g.:
#   GSA_ECON=rff GSA_HORIZON=2300 GSA_TERM=hazard GSA_DEPLOY=fraction Rscript termination_gsa_compact.R

source("termination_gsa_setup.R")
suppressPackageStartupMessages(library(ggplot2))
stopifnot(GSA_TERM == "hazard")
M <- 15L
R_BOOT <- 200L
SEED <- 20261209L
MIN_MASKED_C <- 0.1

out <- readRDS(file.path(GSA_DIR, "outputs.rds"))
l20 <- readRDS(file.path(GSA_DIR, "loss20.rds"))
out <- merge(out, l20, by = "id")
exploded <- utils::read.csv(file.path(GSA_DIR, "exploded.csv"))$id
out <- out[!out$id %in% exploded, ]
out$loss20[is.na(out$termination)] <- 0
out$loss20_per_C <- ifelse(!is.na(out$masked) & out$masked >= MIN_MASKED_C, out$loss20 / out$masked, NA_real_)
stopifnot(!anyNA(out$loss20))
# Largest growth loss in the 10 years after T (termination_gsa_growth10.R),
# zero without a termination, as the 20-year loss.
g10 <- readRDS(file.path(GSA_DIR, "growth10.rds"))
out$growth_fall10 <- g10$growth_fall10[match(out$id, g10$id)]
out$growth_fall10[is.na(out$termination)] <- 0
stopifnot(!anyNA(out$growth_fall10))
message(sprintf("%d runs, %d without a termination (zero cost), %d masking >= %.1f C, %d left out", nrow(out),
                sum(is.na(out$termination)), sum(!is.na(out$loss20_per_C)), MIN_MASKED_C, length(exploded)))

# Inputs as inputs_of() in termination_gsa_analyze.R (GSA_COMPOSITE = 0).
X <- if (GSA_ECON == "rff") {
  data.frame(cum_co2 = as.double(out$cum_co2), growth_early = as.double(out$growth_early),
             growth_late = as.double(out$growth_late), pop_2100 = as.double(out$pop_2100))
} else {
  data.frame(scenario = factor(out$scenario, GSA_SCENARIO_ORDER))
}
X <- cbind(X, data.frame(sensitivity = as.double(out$sensitivity), tau = as.double(out$tau_used),
                         hazard = as.double(out$hazard), structure = factor(out$structure, GSA_SETTINGS),
                         u_beta = as.double(out$u_beta), u_beta_P = gsa_u_beta_P(out$id), cmip6 = factor(out$cmip6), cider_w = as.double(out$cider_w),
                         north = as.double(out$north), rate = as.double(out$rate), noise_T = as.double(out$noise_T),
                         noise_P = as.double(out$noise_P), ptp = as.double(out$ptp), eta = as.double(out$eta)),
           gsa_dummies(nrow(out), SEED))
if (!is.null(out$rho)) X$rho <- as.double(out$rho)  # coupling factor (GSA_COUPLING = "warming")

asinh_scaled <- function(y) asinh(y / stats::median(abs(y[y != 0])))
term <- !is.na(out$termination)
masked <- !is.na(out$loss20_per_C)
SETS <- list(c("loss20", "all"), c("loss20", "terminated"), c("loss20_per_C", "masked"),
             c("growth_fall10", "all"), c("growth_fall10", "terminated"),
             c("npv_present", "all"), c("npv_present", "terminated"))
tab <- do.call(rbind, lapply(SETS, function(s) {
  k <- switch(s[2], all = rep(TRUE, nrow(out)), terminated = term, masked = masked)
  set.seed(SEED)
  res <- gsaot::ot_indices_1d(X[k, ], asinh_scaled(out[[s[1]]][k]), M, boot = TRUE, R = R_BOOT)
  message(s[1], " ", s[2], " done")
  gsa_indices_table(res, s[1], "asinh", s[2], M)
}))
tab <- gsa_mark_relevant(tab)
utils::write.csv(tab, file.path(GSA_DIR, "indices_compact.csv"), row.names = FALSE)

# Chart (gsa_plot_compact() in termination_gsa_setup.R, also part of
# gsa_cost_combined.png in termination_gsa_combined_figures.R).
p <- gsa_plot_compact(tab) +
  labs(caption = paste0("20-year loss: circles all ", nrow(out), " runs (the ", sum(!term), " without a termination by ",
                        GSA_HORIZON - GSA_WINDOW, " counting as zero), squares the ", sum(term),
                        " with a termination. Per C masked: the ", sum(masked), " runs masking >= ", MIN_MASKED_C,
                        " C. Inputs ranked by the mean of the circle index of the loss and the index per C."))
n_inputs <- length(intersect(unique(tab$input), names(GSA_LABELS)))
ggsave(file.path(GSA_DIR, "gsa_indices_compact.png"), p, width = 12, height = 0.3 * n_inputs + 2,
       dpi = 200, bg = "white")
message("Wrote ", file.path(GSA_DIR, "gsa_indices_compact.png"))
