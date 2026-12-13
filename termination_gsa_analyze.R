# Optimal-transport sensitivity indices (gsaot) of the impacts of a termination
# shock, from the store of termination_gsa_run.R.
#
# Outputs of each run (gsa_outputs(), the GSA_WINDOW = 20 years from the
# termination T, the run's discount rate):
#   npv_present   GDP lost to the termination (vs sustained), discounted to
#                 2025, % of the discounted world GDP 2025-2100;
#   npv_at_T      the same discounted to T, % of the window's GDP (severity);
#   growth_fall   largest fall of world GDP growth (pp a year);
#   rebound       terminated vs never deployed, as npv_at_T (negative: above
#                 never deploying);
#   by_income     npv_at_T of the four World Bank income groups (low, lower
#                 middle, upper middle, high; WB classification in
#                 data/country_groups/wb_countries.json), a 4-vector:
#                 Wasserstein-Bures indices (ot_indices_wb).
#
# Inputs (gsaot partitions a double into M quantile classes and gives each
# level of an integer or factor its own class):
#   scenario (7 levels), sensitivity (FaIR member's transient sensitivity
#   proxy), tau, termination (as a double: M classes), structure (4 levels),
#   u_beta (the draw's severity quantile), cmip6 (27 models: levels), cider_w,
#   north, rate, noise_T and noise_P (the run's noise path: mean population-
#   weighted deviation over the window, SD units), delta.
# Dummies (independent of the outputs) give the estimator's noise floor for
# each kind of class: dummy (double, M classes), dummy_4, dummy_7, dummy_27
# (integers with 4, 7, 27 levels, as structure, scenario, cmip6). An input is
# taken as relevant when its interval lies above that of its dummy. Also
# gsaot::irrelevance_threshold() (as G-FAIR).
#
# Indices on the outputs as they are and on asinh(y / s), s = median |y| (a
# log-like scale that keeps zeros and signs: OT indices change with the
# scale of y); 95% bootstrap intervals (R = 200, stratified). M = 15 (G-FAIR),
# with M = 10 and 25 for npv_at_T as a check.
#
# Subsets: each structure; runs masking at least 0.1 C at T.
# Hazard variant (npv_present): the uniform T reweighted to a constant annual
# termination hazard h (the run's `hazard`, log-uniform 1e-3 - 1e-1):
# termination in year t of 2030..(horizon - 20) with probability h (1 - h)^(t - 2030), none
# in the window with (1 - h)^L (L = its length, 51 to 2080; cost 0). Sampling-importance resampling of
# the runs (weight L h (1 - h)^(T - 2030)) and of a copy of each run without
# termination (weight (1 - h)^L), N draws; inputs hazard, terminated (yes / no) and T (without
# termination) in place of T.
#
# Hazard design (GSA_TERM = "hazard", 2026-12-10): the hazard is drawn and T
# derived from it, so no reweighting: npv_present on all runs (zero without a
# termination by H - 20) with inputs hazard, termination year (none coded
# H - 20 + 1) and terminated (yes / no); the other outputs and the subsets on
# the runs with a termination (subset "terminated"). The hazard variant above
# is skipped.
#
# Writes results/termination_gsa/: outputs.rds (outputs and inputs by run),
# indices.csv, indices.rds (the gsaot objects), gsa_indices.png,
# gsa_indices_subsets.png.
#
# From the project root: Rscript termination_gsa_analyze.R

source("termination_gsa_setup.R")
suppressPackageStartupMessages(library(ggplot2))
M <- 15L
R_BOOT <- 200L
SEED <- 20261209L
OUT <- GSA_DIR

sample <- readRDS(file.path(GSA_DIR, "sample.rds"))
stopifnot(all(file.exists(gsa_row_file(sample$id))))

# Outputs ---------------------------------------------------------------------
wb <- jsonlite::fromJSON(file.path("data", "country_groups", "wb_countries.json"))[[2]]
income_group <- stats::setNames(wb$incomeLevel$id, wb$id)
GROUPS <- c(low = "LIC", lower_middle = "LMC", upper_middle = "UMC", high = "HIC")
ssp_gdp <- lapply(stats::setNames(unique(SCEN$ssp$gdp$ssp), unique(SCEN$ssp$gdp$ssp)), function(s) {
  d <- SCEN$ssp$gdp[SCEN$ssp$gdp$ssp == s, ]
  tapply(d$gdp, list(d$iso3, d$year), sum)
})
# npv_at_T of each income group: its countries' GDP lost (sustained less
# terminated) over the window discounted to T, % of their window GDP.
group_npv <- function(r) {
  years <- as.integer(colnames(r$countries$sustained))
  T0 <- r$row$termination
  if (is.na(T0)) return(stats::setNames(rep(NA_real_, length(GROUPS)), names(GROUPS)))
  win <- years >= T0 & years < T0 + GSA_WINDOW
  D <- gsa_row_discount(r$row)  # Ramsey factors
  dT <- unname(D[as.character(years[win])] / D[[as.character(T0)]])
  iso <- rownames(r$countries$sustained)
  G <- if (GSA_ECON == "rff") gsa_rff_economy(r$rff[["sample"]])$gdp else ssp_gdp[[SCEN$ssp$of_scenario[[r$row$scenario]]]]
  gdp <- matrix(NA_real_, length(iso), sum(win))
  have <- iso %in% rownames(G)
  gdp[have, ] <- G[iso[have], as.character(years[win]), drop = FALSE]
  lost <- gdp * (r$countries$sustained[, win, drop = FALSE] - r$countries$terminated[, win, drop = FALSE]) / 100
  vapply(GROUPS, function(g) {
    k <- iso %in% names(income_group)[income_group == g] & stats::complete.cases(gdp)
    100 * sum(lost[k, , drop = FALSE] %*% dT) / sum(gdp[k, , drop = FALSE] %*% dT)
  }, 0)
}
outputs_file <- file.path(OUT, "outputs.rds")
if (file.exists(outputs_file)) {
  out <- readRDS(outputs_file)
} else {
  out <- do.call(rbind, lapply(sample$id, function(id) {
    r <- readRDS(gsa_row_file(id))
    o <- gsa_outputs(r)
    g <- group_npv(r)
    do.call(cbind, Filter(Negate(is.null), list(o, as.data.frame(t(stats::setNames(g, paste0("income_", names(GROUPS))))),
          data.frame(sensitivity = r$member_proxy, noise_T = r$noise_T, noise_P = r$noise_P,
                     peak_masked = r$peak_masked, draw = r$draw,
                     tau_used = r$tau %||% r$row$tau),
          # RFF design: the draw and its descriptors (gsa_rff_economy()).
          if (!is.null(r$rff)) data.frame(rff_sample = r$rff[["sample"]], cum_co2 = r$rff[["cum_co2"]],
                                          growth_early = r$rff[["growth_2020_2100"]],
                                          growth_late = r$rff[["growth_2100_2300"]], pop_2100 = r$rff[["pop_2100"]]))))
  }))
  out <- merge(sample, out, by = "id")
  saveRDS(out, outputs_file)
}
message(sprintf("Outputs of %d runs", nrow(out)))
# Runs whose cost over the window exceeds 100% of GDP in absolute value
# (quadratic arms far outside the estimation support, long horizons): left out
# of the indices (as termination_gsa_hazard_curve.R), listed in exploded.csv.
# (Hazard design: among the runs with a termination; the others have no cost.)
EXPLODED <- out$id[!is.na(out$termination) & (abs(out$npv_at_T) > 100 | !is.finite(out$npv_at_T))]
utils::write.csv(out[out$id %in% EXPLODED, intersect(c("id", "scenario", "rff_sample", "structure", "termination",
                                                         "peak_masked", "npv_at_T"), names(out))],
                 file.path(OUT, "exploded.csv"), row.names = FALSE)
out <- out[!out$id %in% EXPLODED, ]
message(sprintf("Left out %d runs with |cost| > 100%% of GDP: %s", length(EXPLODED), paste(EXPLODED, collapse = ", ")))
# GSA_OUTPUTS_ONLY=1 (2026-12-12): stop here, with outputs.rds and
# exploded.csv (all the combined figures need from this script; their indices
# come from termination_gsa_compact.R).
if (Sys.getenv("GSA_OUTPUTS_ONLY", "0") == "1") quit(save = "no")

# Inputs --------------------------------------------------------------------------
# RFF design: the draw's descriptors in place of the scenario (cumulative CO2,
# GDP per capita growth before and after 2100, population 2100); the rebound
# time the member's (tau_used).
# Hazard design (GSA_TERM = "hazard"): the hazard (the factor) and, derived
# from it and u_term, the termination year (no termination: coded
# GSA_HORIZON - GSA_WINDOW + 1, the top classes) and whether it occurs (a
# factor; left out when every run terminates, as in the conditional outputs).
# Warming masked at T (B(T) - S(T), C; 0 without a termination): a mediator of
# rate, forcing, sensitivity and T, added 2026-12-10 (its index: what knowing
# it tells; the others' indices are unchanged, gsaot taking one input at a
# time).
# Hazard design, since 2026-12-10 (user decision): only the sampled factors,
# the hazard in place of the year; the composite inputs (masked warming,
# termination year, terminated) left out. GSA_COMPOSITE = 1 keeps them (the
# first analysis of the hazard store, composite_* files).
GSA_COMPOSITE <- Sys.getenv("GSA_COMPOSITE", "0") == "1"
inputs_of <- function(d, seed = SEED) {
  X <- inputs_core(d, seed)
  if (!is.null(d$rho)) X$rho <- as.double(d$rho)  # coupling factor (GSA_COUPLING = "warming")
  if (GSA_TERM == "hazard" && !GSA_COMPOSITE) {
    X$termination <- NULL
    X$hazard <- as.double(d$hazard)
    return(X)
  }
  X$masked <- as.double(ifelse(is.na(d$masked), 0, d$masked))
  if (GSA_TERM != "hazard") return(X)
  X$termination <- as.double(ifelse(is.na(d$termination), GSA_HORIZON - GSA_WINDOW + 1L, d$termination))
  X$hazard <- as.double(d$hazard)
  if (length(unique(d$terminated)) > 1L) X$terminated <- factor(d$terminated, c(FALSE, TRUE))
  X
}
inputs_core <- function(d, seed = SEED) {
  if (GSA_ECON == "rff") {
    return(cbind(data.frame(cum_co2 = as.double(d$cum_co2), growth_early = as.double(d$growth_early),
                            growth_late = as.double(d$growth_late), pop_2100 = as.double(d$pop_2100),
                            sensitivity = as.double(d$sensitivity), tau = as.double(d$tau_used),
                            termination = as.double(d$termination), structure = factor(d$structure, GSA_SETTINGS),
                            u_beta = as.double(d$u_beta), cmip6 = factor(d$cmip6), cider_w = as.double(d$cider_w),
                            north = as.double(d$north), rate = as.double(d$rate), noise_T = as.double(d$noise_T),
                            noise_P = as.double(d$noise_P), ptp = as.double(d$ptp), eta = as.double(d$eta)),
                 gsa_dummies(nrow(d), seed)))
  }
  cbind(data.frame(scenario = factor(d$scenario, GSA_SCENARIO_ORDER), sensitivity = as.double(d$sensitivity),
                   tau = as.double(d$tau_used %||% d$tau), termination = as.double(d$termination),
                   structure = factor(d$structure, GSA_SETTINGS), u_beta = as.double(d$u_beta),
                   cmip6 = factor(d$cmip6), cider_w = as.double(d$cider_w), north = as.double(d$north),
                   rate = as.double(d$rate), noise_T = as.double(d$noise_T), noise_P = as.double(d$noise_P),
                   ptp = as.double(d$ptp), eta = as.double(d$eta)),
        gsa_dummies(nrow(d), seed))
}
X <- inputs_of(out)
# The conditional outputs (cost if it happens, growth fall, rebound, by income
# group, the subsets) on the runs with a termination: all of them in the
# uniform design; in the hazard design those terminating by H - GSA_WINDOW
# (subset "terminated"), the present cost on all runs (zero without one).
HZ <- GSA_TERM == "hazard"
cond <- !is.na(out$termination)
oc <- out[cond, ]
Xc <- inputs_of(oc)
ALL_C <- if (HZ) "terminated" else "all"

SCALAR <- c("npv_present", "npv_at_T", "growth_fall", "rebound")
asinh_scaled <- function(y) asinh(y / stats::median(abs(y[y != 0])))
indices_table <- function(res, output, transform, subset, m = M) gsa_indices_table(res, output, transform, subset, m)
run_1d <- function(x, y, output, transform, subset, m = M) {
  set.seed(SEED)
  res <- gsaot::ot_indices_1d(x, y, m, boot = TRUE, R = R_BOOT)
  list(table = indices_table(res, output, transform, subset, m), object = res)
}

results <- list()
tables <- list()
add <- function(r, key) {
  results[[key]] <<- r$object
  tables[[key]] <<- r$table
  message(sprintf("%-60s done", key))
}
# All runs, every scalar output, both scales.
for (y_name in SCALAR) {
  if (y_name == "npv_present") {
    xx <- X
    y <- out[[y_name]]
    sub <- "all"
  } else {
    xx <- Xc
    y <- oc[[y_name]]
    sub <- ALL_C
  }
  add(run_1d(xx, y, y_name, "raw", sub), paste(y_name, "raw", sub))
  add(run_1d(xx, asinh_scaled(y), y_name, "asinh", sub), paste(y_name, "asinh", sub))
}
# M as a check.
for (m in c(10L, 25L)) {
  add(run_1d(Xc, asinh_scaled(oc$npv_at_T), "npv_at_T", "asinh", ALL_C, m), paste("npv_at_T asinh", ALL_C, "M", m))
}
# Subsets: each structure (the structure input dropped), and masking >= 0.1 C.
for (s in GSA_SETTINGS) {
  k <- oc$structure == s
  xs <- Xc[k, setdiff(names(Xc), c("structure", gsa_dummy_of("structure"))), drop = FALSE]
  add(run_1d(xs, asinh_scaled(oc$npv_at_T[k]), "npv_at_T", "asinh", paste("structure", s)),
      paste("npv_at_T asinh structure", s))
}
k <- oc$masked >= 0.1
add(run_1d(Xc[k, ], asinh_scaled(oc$npv_at_T[k]), "npv_at_T", "asinh", "masked >= 0.1 C"),
    "npv_at_T asinh masked")
# Cost per degree masked (npv_at_T / masked, % of window GDP per C; runs
# masking >= 0.1 C): the size of the shock taken out, what decides the damage
# of a degree of termination.
cost_per_c <- oc$npv_at_T[k] / oc$masked[k]
add(run_1d(Xc[k, ], cost_per_c, "cost_per_C", "raw", ALL_C), paste("cost_per_C raw", ALL_C))
add(run_1d(Xc[k, ], asinh_scaled(cost_per_c), "cost_per_C", "asinh", ALL_C), paste("cost_per_C asinh", ALL_C))
message(sprintf("Cost per C masked (%d runs): median %.3f, 2.5-97.5%% %.3f - %.3f", sum(k), stats::median(cost_per_c),
                stats::quantile(cost_per_c, 0.025), stats::quantile(cost_per_c, 0.975)))

# Multivariate: npv_at_T of the income groups (Wasserstein-Bures).
Y_inc <- as.matrix(oc[, paste0("income_", names(GROUPS))])
ok <- stats::complete.cases(Y_inc)
set.seed(SEED)
wb_res <- gsaot::ot_indices_wb(Xc[ok, ], Y_inc[ok, ], M, boot = TRUE, R = R_BOOT)
add(list(table = indices_table(wb_res, "by_income", "raw", ALL_C), object = wb_res), paste("by_income raw", ALL_C))
Y_inc_a <- apply(Y_inc[ok, ], 2, asinh_scaled)
set.seed(SEED)
wb_res_a <- gsaot::ot_indices_wb(Xc[ok, ], Y_inc_a, M, boot = TRUE, R = R_BOOT)
add(list(table = indices_table(wb_res_a, "by_income", "asinh", ALL_C), object = wb_res_a), paste("by_income asinh", ALL_C))

# Hazard variant (uniform design only: the hazard design draws it) -------------------
ess <- NA_real_
if (!HZ) {
h <- out$hazard
HAZARD_YEARS <- GSA_HORIZON - GSA_WINDOW - 2030L + 1L   # 51 with the 2100 horizon
w_term <- HAZARD_YEARS * h * (1 - h)^(out$termination - 2030)
w_none <- (1 - h)^HAZARD_YEARS
pool <- rbind(transform(out, censored = FALSE, weight = w_term),
              transform(out, censored = TRUE, weight = w_none, npv_present = 0))
set.seed(SEED)
pick <- sample.int(nrow(pool), nrow(out), replace = TRUE, prob = pool$weight)
hz <- pool[pick, ]
ess <- sum(pool$weight)^2 / sum(pool$weight^2)
message(sprintf("Hazard variant: effective sample size %.0f of %d; %.0f%% of the draws without termination; %d distinct runs",
                ess, nrow(pool), 100 * mean(hz$censored), length(unique(hz$id))))
Xh <- inputs_of(hz)
Xh$hazard <- as.double(hz$hazard)
Xh$terminated <- as.integer(!hz$censored)
add(run_1d(Xh, hz$npv_present, "npv_present (hazard)", "raw", "hazard"), "npv_present raw hazard")
add(run_1d(Xh, asinh_scaled(hz$npv_present), "npv_present (hazard)", "asinh", "hazard"), "npv_present asinh hazard")
}

# Irrelevance thresholds as G-FAIR (one dummy, M classes).
thresholds <- do.call(rbind, lapply(SCALAR, function(y_name) {
  y <- if (y_name == "npv_present") out[[y_name]] else oc[[y_name]]
  set.seed(SEED)
  data.frame(output = y_name, transform = c("raw", "asinh"),
             threshold = c(gsaot::irrelevance_threshold(y, M, solver = "1d")$indices,
                           gsaot::irrelevance_threshold(asinh_scaled(y), M, solver = "1d")$indices))
}))

tab <- do.call(rbind, tables)
rownames(tab) <- NULL
# Relevant: the interval above its dummy's.
tab <- gsa_mark_relevant(tab)
utils::write.csv(tab, file.path(OUT, "indices.csv"), row.names = FALSE)
utils::write.csv(thresholds, file.path(OUT, "irrelevance_thresholds.csv"), row.names = FALSE)
saveRDS(list(results = results, thresholds = thresholds, hazard_ess = ess), file.path(OUT, "indices.rds"))

# Figures (termination_gsa_figures.R, which redraws them from indices.csv).
source("termination_gsa_figures.R")
message("Wrote ", file.path(OUT, "indices.csv"), " and the figures")
