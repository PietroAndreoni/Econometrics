# What decides a country's impact of sustained geoengineering (2026-12-13): a
# figure like gsa_cost_combined_<output>.png (termination_gsa_combined_figures.R),
# the output by country instead of one world output; one figure per component
# (PIMPACT_COMPONENT, default "P,T,total"; also "total_term": the total on
# the path that may terminate against never deploying, with WLD (the world)
# as a region, e.g. PIMPACT_ISO=IND,BRA,USA,WLD; the total is T + P in log points,
# checked exact against the store; and "damage_never", PIMPACT_UNIT=gdp2025
# only: the reference climate damage, never deployed against no climate impacts).
# Output, by country (PIMPACT_ISO, default "IND,BRA,USA"): the effect of the
# component's deviations on the sustained-deployment path minus that on the
# never-deployed (baseline) path, % of the country's GDP (log points),
# averaged over 2025-H with the run's Ramsey discount factors (as D_P in
# termination_gsa_pshare_country.R); negative: deployment lowers GDP. From
# the T / P split of the store (runs_tp/); all runs (for P, T and total the
# termination plays no part, so the hazard and the rebound time are extra
# noise-floor checks; for total_term they are inputs like the others).
# Inputs: as termination_gsa_compact.R, the natural variability described by
# the country's own mean T and P deviation over 2025-H (SD units, as
# termination_gsa_pshare_country.R), plus u_beta_P (the P severity of the
# run's draw, termination_gsa_rank_p.R: run that first). Indices: ot_indices_1d on the
# asinh-scaled output (asinh(y / median |y|)), M = 15, R = 200, by country.
# Figure gsa_impact_<component>_<ISO>_<ISO>...png:
#   top left   the output's distribution by country (asinh scale), colour =
#              country;
#   top right  the indices by country (colour = country; filled: above its
#              dummy), the four inputs drawn below in bold, numbered;
#   bottom     2 x 2: the mean of the output in 16 bins of equal counts of
#              each of four inputs, a line per country (95% bootstrap band);
#              factors: the mean per level with its 95% interval.
# The four inputs (user rule, 2026-12-13: important for every country, or
# very important for one or two but not the others): with r_c(i) the index of
# input i over the largest index of country c (inputs above their dummy in at
# least one country), common(i) = min_c r_c(i), specific(i) = max_c r_c(i) -
# min_c r_c(i); the four with the largest max(common, specific), each tagged
# by the larger of the two ("mostly X": the countries with r_c(i) above the midpoint
# of its min and max over the countries).
# Cached: run_summary.rds (gsa_run_summary(), termination_gsa_setup.R: all
# regions, all runs: discounted sums and means by path, shared by every
# component and unit), pimpact_indices_<component><unit>.csv (by country,
# computed once per country and sample size).
# From the project root, with the store's environment variables, e.g.:
#   GSA_ECON=rff GSA_HORIZON=2300 GSA_TERM=hazard GSA_DEPLOY=fraction GSA_COUPLING=warming GSA_CAP=both \
#   PIMPACT_ISO=IND,BRA,USA Rscript termination_gsa_pimpact.R

source("termination_gsa_setup.R")
suppressPackageStartupMessages(library(ggplot2))
ISO <- strsplit(Sys.getenv("PIMPACT_ISO", "IND,BRA,USA"), ",")[[1]]
COMPONENTS <- strsplit(Sys.getenv("PIMPACT_COMPONENT", "P,T,total"), ",")[[1]]
stopifnot(all(COMPONENTS %in% c("P", "T", "total", "total_term", "damage_never")))
M <- 15L
R_BOOT <- 200L
SEED <- 20261209L
BINS_X <- 16L
R_BOOT_X <- 500L
# Categorical slots 1-3 of the dataviz reference palette (light mode), by country order.
COUNTRY_COLS <- stats::setNames(c("#257de0", "#f47230", "#00b894", "#6a4ce2")[seq_along(ISO)], ISO)
stopifnot(length(ISO) <= 4L)
COUNTRY_NAME <- c(IND = "India", BRA = "Brazil", USA = "United States", CHN = "China", NGA = "Nigeria",
                  IDN = "Indonesia", DEU = "Germany", RUS = "Russia", MEX = "Mexico", ZAF = "South Africa", WLD = "World")
name_of <- function(iso) ifelse(iso %in% names(COUNTRY_NAME), COUNTRY_NAME[iso], iso)

# The outputs, from the per-run summary (2026-12-13; gsa_run_summary(),
# run_summary.rds: built once, extended for new rows; it replaces the per-
# figure caches pimpact_countries / _term / _term_usd / _term_gdp2025 /
# _never_gdp2025.rds, checked equal to them). Regions: the countries and WLD
# (the world: its global path and world GDP). By component and unit:
#   P, T, total   sustained against never deployed;
#   total_term    the path that may terminate (the sustained path where there
#                 is no termination by H - GSA_WINDOW) against never deployed;
#   damage_never  (reference) GDP lost on the never-deployed path against the
#                 undamaged baseline (no climate impacts); positive: a loss;
#   pct      discounted mean % of GDP (log points; total = T + P);
#   usd      NPV, trillion 2011 USD PPP discounted to 2025: each year each
#            path's own GDP level (the undamaged GDP times 1 + the path's
#            effect), the difference discounted with the run's Ramsey factors
#            (one set for both paths) and summed over 2025-H;
#   gdp2025  (user decision 2026-12-13, option 1) the same NPV over the
#            region's 2025 GDP: years of today's GDP.
sample <- readRDS(file.path(GSA_DIR, "sample.rds"))
UNIT_MODE <- Sys.getenv("PIMPACT_UNIT", "pct")
stopifnot(UNIT_MODE %in% c("pct", "usd", "gdp2025"))
SM <- gsa_run_summary(sample)
q <- function(name) SM[, , name]
DIFF <- list()
for (comp in COMPONENTS) {
  DIFF[[comp]] <- switch(UNIT_MODE,
    pct = switch(comp,
      P = q("mP_sustained") - q("mP_never"), T = q("mT_sustained") - q("mT_never"),
      total = q("mTot_sustained") - q("mTot_never"), total_term = q("mTot_terminated") - q("mTot_never"),
      damage_never = -q("mTot_never")),
    {
      npv <- switch(comp,
        P = , T = stop("P and T alone: pct only"),
        total = q("D_sustained") - q("D_never"), total_term = q("D_terminated") - q("D_never"),
        damage_never = q("D_base") - q("D_never"))
      if (UNIT_MODE == "usd") npv / 1e6 else npv / q("gdp2025")
    })
}
SUFFIX <- c(pct = "", usd = "_usd", gdp2025 = "_gdp2025")[[UNIT_MODE]]
UNIT_SHORT <- c(pct = "% of GDP, discounted mean 2025-H", usd = "NPV, trillion 2011 USD PPP discounted to 2025",
                gdp2025 = "NPV discounted to 2025 / 2025 GDP, years of today's GDP")[[UNIT_MODE]]
Y_LAB <- c(pct = "Bin mean (% of GDP)", usd = "Bin mean NPV (trillion USD, 2025)",
           gdp2025 = "Bin mean NPV (years of 2025 GDP)")[[UNIT_MODE]]
SUB_UNIT <- switch(UNIT_MODE,
  pct = paste0(" (% of GDP, log points), mean over 2025-", GSA_HORIZON, " with the run's Ramsey discount factors"),
  usd = paste0(": each path's own world GDP, the yearly difference discounted to 2025 with the run's Ramsey factors and summed over 2025-",
               GSA_HORIZON, " (NPV, trillion 2011 USD PPP)"),
  gdp2025 = paste0(": each path's own GDP (country: its GDP in the run's RFF draw), the yearly difference discounted to 2025 with the run's ",
                   "Ramsey factors and summed over 2025-", GSA_HORIZON, ", over the region's 2025 GDP (NPV in years of today's GDP)"))
for (comp in COMPONENTS) stopifnot(all(ISO %in% colnames(DIFF[[comp]])))

out <- readRDS(file.path(GSA_DIR, "outputs.rds"))
out <- out[match(sample$id, out$id), ]
stopifnot(identical(out$id, sample$id))

# Inputs (as termination_gsa_compact.R; the country's own noise) ------------------
inputs <- gsa_inputs()
prep <- gsa_prepare(spec_of(1))
rows <- which(prep$history >= PROJECTION_FROM)
noise_of <- function(iso) {
  # The world: the run's population-weighted noise descriptors (the 20 years
  # from T, the last 20 without a termination).
  if (iso == "WLD") return(list(T = as.double(out$noise_T), P = as.double(out$noise_P)))
  cn <- prep$countries[prep$countries$GID_0 == iso, ]
  stopifnot(nrow(cn) == 1L)
  nm <- function(v, sd) vapply(seq_len(ncol(inputs$noise)), function(k)
    mean(prep$variability[[v]][iso, inputs$noise[rows, k]]) / sd, 0)
  list(T = nm("TM", cn$sd_T)[out$noise], P = nm("RR", cn$sd_P)[out$noise])
}
X_of <- function(iso) {
  nz <- noise_of(iso)
  X <- if (GSA_ECON == "rff") {
    data.frame(cum_co2 = as.double(out$cum_co2), growth_early = as.double(out$growth_early),
               growth_late = as.double(out$growth_late), pop_2100 = as.double(out$pop_2100))
  } else data.frame(scenario = factor(out$scenario, GSA_SCENARIO_ORDER))
  X <- cbind(X, data.frame(sensitivity = as.double(out$sensitivity), tau = as.double(out$tau_used),
                           hazard = as.double(out$hazard), structure = factor(out$structure, GSA_SETTINGS),
                           u_beta = as.double(out$u_beta), u_beta_P = gsa_u_beta_P(out$id), cmip6 = factor(out$cmip6), cider_w = as.double(out$cider_w),
                           north = as.double(out$north), rate = as.double(out$rate), noise_T = nz$T,
                           noise_P = nz$P, ptp = as.double(out$ptp), eta = as.double(out$eta)),
             gsa_dummies(nrow(out), SEED))
  if (!is.null(out$rho)) X$rho <- as.double(out$rho)
  X
}
Xs <- lapply(stats::setNames(ISO, ISO), X_of)

WORD <- c(P = "P", T = "T", total = "Total (T + P)", total_term = "Total (T + P)", damage_never = "Climate damage (T + P)")
TITLE <- c(P = "Precipitation impact of sustained SAI", T = "Temperature impact of sustained SAI",
           total = "Total impact (T + P) of sustained SAI",
           total_term = "Total impact (T + P) of SAI that may be terminated",
           damage_never = "Reference: climate damage (T + P) without SAI")
WHAT <- c(P = "the P deviations", T = "the T deviations", total = "the T and P deviations together",
          total_term = "the T and P deviations together", damage_never = "the T and P deviations together")
PATHS_SHORT <- c(P = "sustained minus never deployed", T = "sustained minus never deployed",
                 total = "sustained minus never deployed", total_term = "deployed (may terminate) minus never deployed",
                 damage_never = "GDP lost, no climate impacts minus never deployed")
PATHS_LONG <- c(P = "sustained deployment minus never deployed", T = "sustained deployment minus never deployed",
                total = "sustained deployment minus never deployed",
                total_term = "deployment with its termination (the terminated path; sustained where none by H - 20) minus never deployed",
                damage_never = "GDP lost: the undamaged baseline (no climate impacts) minus the never-deployed path")
SIGN_NOTE <- c(P = "negative: deployment lowers GDP", T = "negative: deployment lowers GDP",
               total = "negative: deployment lowers GDP", total_term = "negative: deployment lowers GDP",
               damage_never = "positive: climate change lowers GDP")
wrap_text <- function(x, width = 210) paste(strwrap(x, width), collapse = "\n")
make_figure <- function(COMP) {
  dP_c <- DIFF[[COMP]]
  # Indices by country, cached ---------------------------------------------------------
  asinh_scaled <- function(y) asinh(y / stats::median(abs(y[y != 0])))
  ix_file <- file.path(GSA_DIR, paste0("pimpact_indices_", COMP, SUFFIX, ".csv"))
  tab <- if (file.exists(ix_file)) utils::read.csv(ix_file) else NULL
  tab <- tab[tab$n == nrow(sample), , drop = FALSE]  # indices of another sample are recomputed
  if (!is.null(tab) && !nrow(tab)) tab <- NULL
  for (iso in setdiff(ISO, tab$output)) {
    set.seed(SEED)
    res <- gsaot::ot_indices_1d(Xs[[iso]], asinh_scaled(dP_c[, iso]), M, boot = TRUE, R = R_BOOT)
    tab <- rbind(tab, gsa_mark_relevant(gsa_indices_table(res, iso, "asinh", "all", M)))
    utils::write.csv(tab, ix_file, row.names = FALSE)
    message(iso, " indices done")
  }
  ix <- tab[tab$output %in% ISO & tab$input %in% names(GSA_LABELS), ]

  # The four inputs ----------------------------------------------------------------------
  wide <- stats::reshape(ix[, c("output", "input", "index", "relevant")], idvar = "input", timevar = "output",
                         direction = "wide")
  idx <- as.matrix(wide[, paste0("index.", ISO)])
  rel <- as.matrix(wide[, paste0("relevant.", ISO)])
  r_c <- sweep(pmax(idx, 0), 2, apply(idx, 2, max), "/")
  sel <- data.frame(input = wide$input, common = apply(r_c, 1, min), specific = apply(r_c, 1, max) - apply(r_c, 1, min),
                    any_relevant = rowSums(rel) > 0, lead = ISO[apply(r_c, 1, which.max)])
  sel$score <- ifelse(sel$any_relevant, pmax(sel$common, sel$specific), -Inf)
  sel <- sel[order(-sel$score), ]
  CURVE_INPUTS <- sel$input[1:4]
  sel$kind <- ifelse(sel$common >= sel$specific, "common to all",
                     paste("mostly", vapply(seq_len(nrow(sel)), function(i) {
                      v <- r_c[match(sel$input[i], wide$input), ]
                      k <- which(v >= (min(v) + max(v)) / 2)
                       paste(name_of(ISO[k]), collapse = " and ")
                     }, "")))
  print(cbind(sel[, c("input", "common", "specific", "score", "kind")],
              round(idx[match(sel$input, wide$input), , drop = FALSE], 3)), digits = 3, row.names = FALSE)

  # Panels ---------------------------------------------------------------------------------
  theme_set(theme_minimal(base_size = 10) +
              theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 10),
                    legend.position = if (length(ISO) == 1L) "none" else "top", legend.justification = "left"))
  col_scale <- scale_colour_manual(values = COUNTRY_COLS, labels = name_of(ISO), name = NULL,
                                   guide = if (length(ISO) == 1L) "none" else "legend")
  fill_scale <- scale_fill_manual(values = COUNTRY_COLS, labels = name_of(ISO), name = NULL)
  long <- do.call(rbind, lapply(ISO, function(iso) data.frame(iso = factor(iso, ISO), y = dP_c[, iso])))
  UNIT <- paste0(WORD[[COMP]], " effect, ", PATHS_SHORT[[COMP]], " (", UNIT_SHORT, ")")

  # Distribution: asinh with one scale s for all countries (their pooled median |y|).
  s <- stats::median(abs(long$y[long$y != 0]))
  tr <- scales::trans_new("asinh_s", function(x) asinh(x / s), function(x) s * sinh(x))
  cand <- sort(c(0, outer(c(1, 3), 10^(-4:5)), -outer(c(1, 3), 10^(-4:5))))
  br <- cand[cand >= min(long$y) & cand <= max(long$y)]
  br <- br[order(abs(br))]
  keep <- numeric(0)
  for (b in br) if (all(abs(asinh(b / s) - asinh(keep / s)) >= 0.45)) keep <- c(keep, b)
  meds <- stats::aggregate(y ~ iso, long, stats::median)
  p_dens <- ggplot(long, aes(y, colour = iso, fill = iso)) +
    geom_density(alpha = 0.15, linewidth = 0.8, adjust = 0.8) +
    geom_vline(data = meds, aes(xintercept = y, colour = iso), linetype = "22", linewidth = 0.4) +
    scale_x_continuous(trans = tr, breaks = sort(keep), labels = function(x) format(x, drop0trailing = TRUE, scientific = FALSE, trim = TRUE)) +
    col_scale + fill_scale +
    labs(title = "Distribution", subtitle = paste0("All ", nrow(dP_c), " runs; medians (dashed): ",
                                                   paste(sprintf("%s %.3g", name_of(ISO), meds$y), collapse = ", ")),
         x = wrap_text(paste(UNIT, "(asinh scale)"), 70), y = "Density") +
    theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank(),
          plot.subtitle = element_text(size = 8, colour = "grey35"))

  # Indices by country, inputs ordered by their mean index over the countries.
  ord <- stats::aggregate(index ~ input, ix, mean)
  lev <- ord$input[order(ord$index)]
  d <- ix
  d$y <- match(d$input, lev) + (match(d$output, ISO) - (length(ISO) + 1) / 2) * 0.22
  d$iso <- factor(d$output, ISO)
  d$mark <- factor(ifelse(d$relevant, "above its dummy", "within the noise floor"), c("above its dummy", "within the noise floor"))
  lab <- ifelse(lev %in% CURVE_INPUTS, paste0(match(lev, CURVE_INPUTS), ". ", GSA_LABELS[lev]), GSA_LABELS[lev])
  p_ind <- ggplot(d, aes(y = y, colour = iso)) +
    geom_linerange(aes(xmin = low, xmax = high), linewidth = 0.55) +
    geom_point(aes(x = index, shape = mark), size = 1.9, fill = "white", stroke = 0.8) +
    col_scale + scale_shape_manual(values = c(16, 21), name = NULL) +
    scale_y_continuous(breaks = seq_along(lev), labels = lab, expand = expansion(add = 0.5)) +
    labs(title = "Sensitivity indices (optimal transport, asinh-scaled output; 95% bootstrap interval)",
         x = "Index", y = NULL) +
    theme(panel.grid.major.y = element_blank(), legend.position = "bottom",
          axis.text.y = element_text(face = ifelse(lev %in% CURVE_INPUTS, "bold", "plain"),
                                     colour = ifelse(lev %in% CURVE_INPUTS, "grey10", "grey40")))

  # Bottom: binned means by country.
  FACTORS <- c("scenario", "structure", "cmip6")
  COL_OF <- c(tau = "tau_used")
  STRUCT_SHORT <- if (length(GSA_SETTINGS) == 8L) c("Sym", "Lin", "Quad", "Q+spells", "Sym cap", "Lin cap", "Quad cap", "Q+spells cap") else
    c("Symmetric", "Linear arms", "Quadratic arms", "Quadratic + spells")
  boot_mean <- function(y, seed) {
    set.seed(seed)
    b <- replicate(R_BOOT_X, mean(sample(y, replace = TRUE)))
    c(mean(y), stats::quantile(b, c(0.025, 0.975), names = FALSE))
  }
  curve_of <- function(v, iso) {
    val <- if (v %in% c("noise_T", "noise_P")) Xs[[iso]][[v]] else out[[if (v %in% names(COL_OF)) COL_OF[[v]] else v]]
    y <- dP_c[, iso]
    if (v %in% FACTORS) {
      lv <- switch(v, scenario = GSA_SCENARIO_ORDER, structure = as.character(GSA_SETTINGS), sort(unique(as.character(val))))
      bin <- match(as.character(val), lv)
      x_of <- function(k) k
    } else {
      bin <- cut(rank(val, ties.method = "first"), seq(0, length(val), length.out = BINS_X + 1L), labels = FALSE)
      x_of <- function(k) stats::median(val[bin == k])
    }
    do.call(rbind, lapply(sort(unique(bin)), function(k) {
      m <- boot_mean(y[bin == k], 20261213L + k)
      data.frame(input = v, iso = iso, x = x_of(k), n = sum(bin == k), mean = m[1], low = m[2], high = m[3])
    }))
  }
  cur <- do.call(rbind, lapply(CURVE_INPUTS, function(v) do.call(rbind, lapply(ISO, function(iso) curve_of(v, iso)))))
  cur$iso <- factor(cur$iso, ISO)
  utils::write.csv(cur, file.path(GSA_DIR, paste0("pimpact_curves_", COMP, SUFFIX, "_", paste(ISO, collapse = "_"), ".csv")), row.names = FALSE)
  x_scale_of <- function(v) {
    switch(v,
           hazard = scale_x_log10(breaks = c(1e-3, 1e-2, 1e-1), labels = c("0.1%", "1%", "10%")),
           rate = , u_beta = , u_beta_P = , ptp = scale_x_continuous(labels = scales::percent),
           structure = scale_x_continuous(breaks = seq_along(GSA_SETTINGS), labels = STRUCT_SHORT),
           scenario = scale_x_continuous(breaks = seq_along(GSA_SCENARIO_ORDER), labels = toupper(GSA_SCENARIO_ORDER)),
           cmip6 = scale_x_continuous(breaks = seq_along(levels(factor(out$cmip6))),
                                      labels = sub("^[^.]+[.]([^.]+)[.].*$", "\\1", levels(factor(out$cmip6)))),
           scale_x_continuous())
  }
  X_LAB <- c(rate = "Disposition u_x (the share at rho = 0)", rho = "rho: -1 complementarity, +1 substitution",
             u_beta = "T-severity quantile of the draw (1: most severe)",
             u_beta_P = "P-severity quantile of the draw (1: most severe)", cider_w = "Weight of the CESM pattern (vs UKESM)",
             north = "Share of the injection in the north", noise_P = "Country's mean P deviation 2025-H (SD)",
             noise_T = "Country's mean T deviation 2025-H (SD)", cum_co2 = "Cumulative CO2 2020-2300 of the RFF-SP draw (GtC)",
             sensitivity = "Climate sensitivity proxy of the FaIR member", cmip6 = "CMIP6 model", structure = "Impact-function structure")
  input_panel <- function(v, i) {
    dd <- cur[cur$input == v, ]
    kind <- sel$kind[sel$input == v]
    p <- ggplot(dd, aes(x, mean, colour = iso, fill = iso)) +
      geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3)
    p <- if (v %in% FACTORS) {
      p + geom_errorbar(aes(ymin = low, ymax = high), width = 0.25, position = position_dodge(0.5)) +
        geom_point(size = 2, position = position_dodge(0.5))
    } else {
      p + geom_ribbon(aes(ymin = low, ymax = high), alpha = 0.15, colour = NA) +
        geom_line(linewidth = 1) + geom_point(size = 1.3)
    }
    p <- p + x_scale_of(v) + col_scale + fill_scale +
      labs(title = if (length(ISO) == 1L) sprintf("%d. %s", i, GSA_LABELS[[v]]) else sprintf("%d. %s (%s)", i, GSA_LABELS[[v]], kind),
           x = if (v %in% names(X_LAB)) X_LAB[[v]] else GSA_LABELS[[v]], y = Y_LAB) +
      theme(legend.position = "none")
    if (v == "cmip6") p <- p + theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 6))
    p
  }
  p_curve <- patchwork::wrap_plots(Map(input_panel, CURVE_INPUTS, seq_along(CURVE_INPUTS)), nrow = 2)

  n_inputs <- length(lev)
  fig <- patchwork::wrap_plots(patchwork::wrap_plots(p_dens, p_ind, nrow = 1, widths = c(1, 1.25)), p_curve,
                               ncol = 1, heights = c(1, 1.5)) +
    patchwork::plot_annotation(
      title = paste0(TITLE[[COMP]], ": ", paste(name_of(ISO), collapse = ", ")),
      subtitle = wrap_text(paste0("Effect of ", WHAT[[COMP]], " on GDP, ", PATHS_LONG[[COMP]], SUB_UNIT, "; ",
                        SIGN_NOTE[[COMP]])),
      caption = wrap_text(paste0(
        "Indices: filled, the interval above its dummy's. Bottom inputs (numbered): ",
        if (length(ISO) == 1L) "the four largest indices. " else paste0(
          "with r = index / the country's largest index, the four largest max(min r, max r - min r) over countries ",
          "(common to all: min r larger; mostly X: the countries with r above the midpoint of its min and max). "),
        "Bottom: mean and 95% bootstrap interval of the runs in ",
        BINS_X, " bins of equal counts (factors: by level). ",
        "Natural variability: the country's own mean deviation (World: the population-weighted mean over the 20 years from T, or the last 20 without one).")),
      theme = theme(plot.title = element_text(face = "bold", size = 12), plot.caption = element_text(hjust = 0),
                    plot.subtitle = element_text(size = 9)))
  out_png <- file.path(GSA_DIR, paste0("gsa_impact_", COMP, SUFFIX, "_", paste(ISO, collapse = "_"), ".png"))
  ggsave(out_png, fig, width = 14, height = 0.28 * n_inputs + 10, dpi = 200, bg = "white")
  message("Wrote ", out_png)
}
for (COMP in COMPONENTS) make_figure(COMP)
