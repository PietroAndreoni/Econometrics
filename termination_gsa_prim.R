# PRIM scenario discovery (2026-12-12) on the runs with a termination, with
# ema_workbench (python/prim_scenarios.py, conda env "ema"); R writes the
# inputs and targets, runs it, and charts the result. Targets (0/1):
#   top10_loss20  the 20-year loss (termination_gsa_loss20.R) in the top 10%
#                 of the runs with a termination;
#   recession     "causes a global recession", definition (b): terminated-path
#                 world GDP per capita falls in at least one of the 10 years
#                 from T (termination_gsa_recession.R);
#   recession_new (RFF) the same, on the runs without a baseline recession in
#                 the window (the falls the termination adds).
# Inputs: the sampled factors as termination_gsa_compact.R (hazard in place of
# the year, no dummies), plus for RFF baseline_recession: the baseline (no
# impacts, no SAI) world GDP per capita falls in at least one of the same 10
# years (gsa_baseline_growth(), the RFF draw log-linear between its 5-year
# points), and baseline_min_growth: its lowest per-capita growth in those
# years (%); both constant (no falls) for SSP, so left out there.
# Runs left out as in the analysis (exploded.csv).
# Writes <store>/prim/ (CSV from python, prim_<target>.png) and prints the boxes.
# From the project root, with the store's environment variables, e.g.
#   GSA_ECON=rff GSA_HORIZON=2300 GSA_TERM=hazard GSA_DEPLOY=fraction GSA_COUPLING=warming Rscript termination_gsa_prim.R

source("termination_gsa_setup.R")
suppressPackageStartupMessages(library(ggplot2))
stopifnot(GSA_TERM == "hazard")
TOP_SHARE <- 0.10
RECESSION_YEARS <- 10L
PRIM_DIR <- file.path(GSA_DIR, "prim")
dir.create(PRIM_DIR, showWarnings = FALSE)

out <- readRDS(file.path(GSA_DIR, "outputs.rds"))
out <- merge(out, readRDS(file.path(GSA_DIR, "loss20.rds")), by = "id")
out <- merge(out, readRDS(file.path(GSA_DIR, "recession.rds")), by = "id")
exploded <- utils::read.csv(file.path(GSA_DIR, "exploded.csv"))$id
out <- out[!out$id %in% exploded & !is.na(out$termination), ]
stopifnot(!anyNA(out$loss20), !anyNA(out$recession))

X <- if (GSA_ECON == "rff") {
  data.frame(cum_co2 = as.double(out$cum_co2), growth_early = as.double(out$growth_early),
             growth_late = as.double(out$growth_late), pop_2100 = as.double(out$pop_2100))
} else {
  data.frame(scenario__cat = as.character(out$scenario))
}
X <- cbind(X, data.frame(sensitivity = as.double(out$sensitivity), tau = as.double(out$tau_used),
                         hazard = as.double(out$hazard), structure__cat = as.character(out$structure),
                         u_beta = as.double(out$u_beta), u_beta_P = gsa_u_beta_P(out$id), cmip6__cat = as.character(out$cmip6),
                         cider_w = as.double(out$cider_w), north = as.double(out$north),
                         rate = as.double(out$rate), noise_T = as.double(out$noise_T),
                         noise_P = as.double(out$noise_P), ptp = as.double(out$ptp), eta = as.double(out$eta)))
if (!is.null(out$rho)) X$rho <- as.double(out$rho)
if (GSA_ECON == "rff") {
  sample <- readRDS(file.path(GSA_DIR, "sample.rds"))
  g <- gsa_baseline_growth()
  key <- vapply(match(out$id, sample$id), function(k) gsa_baseline_key(sample[k, ]), "")
  X$baseline_recession__cat <- vapply(seq_len(nrow(out)), function(k) {
    yrs <- as.character(out$termination[k] + seq_len(RECESSION_YEARS) - 1L)
    if (any(g[key[k], yrs] < 0)) "yes" else "no"
  }, "")
  # how close the baseline is to a fall: its lowest per-capita growth in the window (%)
  X$baseline_min_growth <- vapply(seq_len(nrow(out)), function(k)
    100 * min(g[key[k], as.character(out$termination[k] + seq_len(RECESSION_YEARS) - 1L)]), 0)
}
q <- stats::quantile(out$loss20, 1 - TOP_SHARE, names = FALSE)
Y <- data.frame(top10_loss20 = as.integer(out$loss20 >= q), recession = as.integer(out$recession))
# RFF: recession on the runs whose baseline does not fall in the window (the
# recessions the termination adds; NA elsewhere, left out by python).
if (!is.null(X$baseline_recession__cat))
  Y$recession_new <- ifelse(X$baseline_recession__cat == "no", Y$recession, NA_integer_)
utils::write.csv(X, file.path(PRIM_DIR, "prim_x.csv"), row.names = FALSE)
utils::write.csv(Y, file.path(PRIM_DIR, "prim_y.csv"), row.names = FALSE)
message(sprintf("%d runs with a termination; top 10%% of the 20-year loss: >= %.2f%% of GDP; recession in %.1f%%",
                nrow(out), q, 100 * mean(Y$recession)))
if (!is.null(X$baseline_recession__cat)) {
  tb <- table(baseline = X$baseline_recession__cat, recession = Y$recession)
  print(tb)
}

conda <- file.path(Sys.getenv("USERPROFILE"), "miniforge3", "Scripts", "conda.exe")
status <- system2(conda, c("run", "-n", "ema", "--no-capture-output", "python", "-I",
                           normalizePath("python/prim_scenarios.py"), normalizePath(PRIM_DIR), names(Y)))
stopifnot(status == 0)

# Chart: per box, each restricted input's kept range on its sampled range
# (0-1; categorical: the share of levels kept, labelled with the levels), the
# label giving the limits and the quasi-p-value; a tradeoff panel with the
# first box's peeling trajectory.
LAB <- c(GSA_LABELS, baseline_recession = "Baseline recession in the window (no impacts)",
         baseline_min_growth = "Baseline: lowest pc growth in the window (%)")
range01 <- function(v, x, i) { if (i == "hazard") { v <- log(v); x <- log(x) }; min(1, max(0, (v - min(x)) / (max(x) - min(x)))) }  # hazard: log scale (log-uniform)
for (t in names(Y)) {
  bx <- utils::read.csv(file.path(PRIM_DIR, sprintf("prim_%s_boxes.csv", t)))
  sm <- utils::read.csv(file.path(PRIM_DIR, sprintf("prim_%s_summary.csv", t)))
  cat("\n==== ", t, " (base rate ", round(mean(Y[[t]], na.rm = TRUE), 3), ")\n", sep = "")
  print(sm, digits = 3)
  xcol <- function(i) X[[i]] %||% X[[paste0(i, "__cat")]]
  num <- bx$kind == "numeric"
  # categorical: the levels dropped (shorter than the kept ones)
  bx$dropped <- vapply(seq_len(nrow(bx)), function(r) if (num[r]) "" else
    paste(setdiff(sort(unique(xcol(bx$input[r]))), strsplit(bx$levels[r], "|", fixed = TRUE)[[1]]), collapse = ", "), "")
  print(bx[, c("box", "input", "low", "high", "dropped", "qp")], digits = 3)
  bx$lo01 <- vapply(seq_len(nrow(bx)), function(r) if (num[r]) range01(bx$low[r], xcol(bx$input[r]), bx$input[r]) else 0, 0)
  bx$hi01 <- vapply(seq_len(nrow(bx)), function(r) if (num[r]) range01(bx$high[r], xcol(bx$input[r]), bx$input[r]) else
    bx$n_levels[r] / bx$n_levels_all[r], 0)
  bx$text <- ifelse(num, sprintf("%.3g to %.3g", bx$low, bx$high), paste("drops", gsub("(^|, )[^,.]+[.]([^,]+)[.]Amon", "\\1\\2", bx$dropped)))
  bx$text <- vapply(bx$text, function(z) paste(strwrap(z, 70), collapse = "
"), "")
  bx$text <- sprintf("%s  (qp %s)", bx$text, formatC(bx$qp, format = "g", digits = 2))
  bx$label <- unname(LAB[bx$input])
  bx$sig <- ifelse(bx$qp < 0.05, "qp < 0.05", "qp >= 0.05")
  sm$title <- sprintf("Box %d: density %.2f (base %.2f), coverage %.2f of all cases, %d runs",
                      sm$box, sm$density, sm$base_rate_step, sm$coverage_total, sm$n_box)
  bx$box_title <- factor(sm$title[match(bx$box, sm$box)], sm$title)
  bx$label <- factor(bx$label, rev(unique(bx$label)))
  p <- ggplot(bx, aes(y = label)) +
    geom_segment(aes(x = 0, xend = 1, yend = label), colour = "grey85", linewidth = 3) +
    geom_segment(aes(x = lo01, xend = hi01, yend = label, colour = sig), linewidth = 3) +
    geom_text(aes(x = 1.03, label = text), hjust = 0, size = 3) +
    scale_colour_manual(values = c("qp < 0.05" = "#257de0", "qp >= 0.05" = "#9fc3ef"), name = NULL) +
    scale_x_continuous(limits = c(0, 2.1), breaks = c(0, 0.5, 1), labels = c("min", "", "max")) +
    facet_wrap(~box_title, ncol = 1, scales = "free_y") +
    labs(x = "Kept range of the sampled range (categorical: share of levels kept)", y = NULL) +
    theme_minimal(base_size = 10) + theme(panel.grid = element_blank(), legend.position = "bottom")
  ttl <- sprintf("PRIM: %s (%s, %d runs with a termination)",
                         switch(t, recession = "global recession (definition b)", recession_new = "global recession, runs without a baseline recession", "top 10% of the 20-year loss"),
                         basename(GSA_DIR), sum(!is.na(Y[[t]])))
  tr <- utils::read.csv(file.path(PRIM_DIR, sprintf("prim_%s_trajectory_1.csv", t)))
  tr$sel <- seq_len(nrow(tr)) - 1L == sm$point[1]
  p2 <- ggplot(tr, aes(coverage, density, colour = res_dim)) + geom_point(size = 1.5) +
    geom_point(data = tr[tr$sel, ], shape = 21, size = 4, colour = "black") +
    scale_colour_viridis_c(name = "Restricted\ninputs") +
    labs(title = "Box 1 peeling trajectory (circled: selected, before pruning)") + theme_minimal(base_size = 10)
  h <- 1.5 + 0.45 * nrow(bx) + 0.6 * nrow(sm)
  ggsave(file.path(PRIM_DIR, sprintf("prim_%s.png", t)),
         patchwork::wrap_plots(p, p2, ncol = 2, widths = c(2.2, 1)) + patchwork::plot_annotation(title = ttl), width = 14, height = max(h, 4), dpi = 150, bg = "white")
}
