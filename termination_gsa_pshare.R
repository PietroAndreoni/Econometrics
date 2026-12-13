# What decides how much of the impact of SUSTAINED geoengineering comes from
# precipitation: optimal-transport indices (gsaot) over the runs of the
# termination GSA store (termination_gsa_run.R), sustained path only.
#
# For each run, the sustained path's effect on log GDP of the T deviations and
# of the P deviations (the global effects of the store, % of the SSP's GDP,
# back to log points: log(1 + x / 100); in log points the two add up exactly,
# the models having no T x P terms), averaged over 2025-2100 with the run's
# discount rate delta (weights (1 + delta)^-(t - 2025)): D_T and D_P (% log
# points a year, against the SSP without climate change beyond 1970-2023).
# Outputs:
#   p_share   |D_P| / (|D_T| + |D_P|)  (0: all T; 1: all P)
#   D_T, D_P  each on its own (asinh(y / median |y|), as in the main analysis)
#   T_and_P   (D_T, D_P) together (Wasserstein-Bures, ot_indices_wb)
# The same for the never-deployed path, as a reference (shares only, printed).
#
# Inputs: those of the main analysis that act on the sustained path (scenario,
# sensitivity, structure, u_beta, cmip6, cider_w, north, rate, delta) and the
# noise path, described over 2025-2100 (population-weighted mean deviation of
# T and P, SD units); not the termination year or tau. Dummies as in the main
# analysis. M = 15, 95% bootstrap intervals (R = 200).
# Horizon H (GSA_HORIZON): the averages over 2025-H. RFF design (GSA_ECON =
# rff): the draw's descriptors (cumulative CO2, GDP pc growth before and after
# 2100, population 2100) in place of the scenario; the income groups weighted
# by the draw's own country GDP. The sustained and never paths do not depend
# on the termination, so any store of the design serves (the uniform-T one).
#
# Writes results/termination_gsa/pshare.rds (outputs by run), pshare_indices.csv,
# gsa_pshare.png. From the project root: Rscript termination_gsa_pshare.R

source("termination_gsa_setup.R")
M <- 15L
R_BOOT <- 200L
SEED <- 20261209L
OUT <- GSA_DIR

sample <- readRDS(file.path(GSA_DIR, "sample.rds"))
stopifnot(all(file.exists(gsa_row_file(sample$id))))

# Outputs by run ----------------------------------------------------------------
pshare_file <- file.path(OUT, "pshare.rds")
if (file.exists(pshare_file)) {
  ps <- readRDS(pshare_file)
} else {
  ps <- do.call(rbind, lapply(sample$id, function(id) {
    r <- readRDS(gsa_row_file(id))
    years <- as.integer(rownames(r$global$sustained))
    d <- unname(gsa_row_discount(r$row)[as.character(years)])  # Ramsey factors
    avg <- function(path, z) 100 * sum(d * log1p(r$global[[path]][, z] / 100)) / sum(d)
    data.frame(id = id, D_T = avg("sustained", "T"), D_P = avg("sustained", "P"),
               never_T = avg("never", "T"), never_P = avg("never", "P"))
  }))
  saveRDS(ps, pshare_file)
}
ps$p_share <- abs(ps$D_P) / (abs(ps$D_T) + abs(ps$D_P))
ps$never_share <- abs(ps$never_P) / (abs(ps$never_T) + abs(ps$never_P))
d <- merge(sample, ps, by = "id")
# RFF design: the draw's descriptors (outputs.rds of termination_gsa_analyze.R).
if (GSA_ECON == "rff") d <- merge(d, gsa_rff_descriptors(), by = "id")
q <- function(x) paste(sprintf("%.3f", stats::quantile(x, c(0.05, 0.25, 0.5, 0.75, 0.95), na.rm = TRUE)), collapse = " / ")
message("P share, 5/25/50/75/95%: sustained ", q(d$p_share), "; never deployed ", q(d$never_share))
message("D_T sustained: ", q(d$D_T), "; D_P sustained: ", q(d$D_P))

# Noise descriptors over 2025-2100 -------------------------------------------------
inputs <- gsa_inputs()
prep <- gsa_prepare(spec_of(1))
cn <- prep$countries
cn <- cn[cn$GID_0 %in% names(inputs$pop), ]
rows <- which(prep$history >= PROJECTION_FROM)
pop <- inputs$pop[cn$GID_0]
noise_mean <- function(v, sd) {
  vapply(seq_len(ncol(inputs$noise)), function(k) {
    x <- prep$variability[[v]][cn$GID_0, inputs$noise[rows, k], drop = FALSE]
    sum(pop * rowMeans(x) / sd) / sum(pop)
  }, 0)
}
nT <- noise_mean("TM", cn$sd_T)
nP <- noise_mean("RR", cn$sd_P)

X <- data.frame(if (GSA_ECON == "rff") {
                  data.frame(cum_co2 = d$cum_co2, growth_early = d$growth_early, growth_late = d$growth_late,
                             pop_2100 = d$pop_2100)
                } else data.frame(scenario = factor(d$scenario, GSA_SCENARIO_ORDER)),
                sensitivity = inputs$fair$proxy[d$member], structure = factor(d$structure, GSA_SETTINGS),
                u_beta = as.double(d$u_beta), cmip6 = factor(d$cmip6), cider_w = as.double(d$cider_w),
                north = as.double(d$north), rate = as.double(d$rate), noise_T = nT[d$noise], noise_P = nP[d$noise],
                ptp = as.double(d$ptp), eta = as.double(d$eta))
X <- cbind(X, gsa_dummies(nrow(X), SEED))

# Indices ------------------------------------------------------------------------
asinh_scaled <- function(y) asinh(y / stats::median(abs(y[y != 0])))
run_1d <- function(y, output, transform) {
  ok <- is.finite(y)
  set.seed(SEED)
  res <- gsaot::ot_indices_1d(X[ok, ], y[ok], M, boot = TRUE, R = R_BOOT)
  message(sprintf("%-10s %-6s done (%d runs)", output, transform, sum(ok)))
  list(table = gsa_indices_table(res, output, transform, "sustained", M), object = res)
}
res <- list(p_share = run_1d(d$p_share, "p_share", "raw"),
            D_T = run_1d(asinh_scaled(d$D_T), "D_T", "asinh"),
            D_P = run_1d(asinh_scaled(d$D_P), "D_P", "asinh"))
set.seed(SEED)
wb <- gsaot::ot_indices_wb(X, cbind(asinh_scaled(d$D_T), asinh_scaled(d$D_P)), M, boot = TRUE, R = R_BOOT)
res$T_and_P <- list(table = gsa_indices_table(wb, "T_and_P", "asinh", "sustained", M), object = wb)
message("T_and_P    done")

tab <- gsa_mark_relevant(do.call(rbind, lapply(res, `[[`, "table")))
rownames(tab) <- NULL
utils::write.csv(tab, file.path(OUT, "pshare_indices.csv"), row.names = FALSE)
saveRDS(lapply(res, `[[`, "object"), file.path(OUT, "pshare_indices.rds"))

OUTPUT_LABELS <- c(p_share = "P share of the sustained impact", D_T = "T effect (sustained)",
                   D_P = "P effect (sustained)", T_and_P = "T and P effects together")
tab$panel <- factor(OUTPUT_LABELS[tab$output], OUTPUT_LABELS)
gsa_plot_indices(tab, file.path(OUT, "gsa_pshare.png"), "panel", 15, 4.8)
print(tab[tab$input %in% names(GSA_LABELS), c("output", "input", "index", "low", "high", "dummy_high", "relevant")],
      digits = 3, row.names = FALSE)
message("Wrote ", file.path(OUT, "pshare_indices.csv"), " and gsa_pshare.png")

# By income group --------------------------------------------------------------------
# The same for each World Bank income group (data/country_groups/wb_countries.json),
# from the country T / P split (runs_tp/, termination_gsa_run.R components): the
# group's sustained effect of T and of P (its countries' effects, % of GDP,
# weighted by their SSP GDP each year, back to log points), averaged over
# 2025-2100 with the run's discount rate; its P share. Indices: the P share of
# each group (ot_indices_1d), the T effects of the four groups together and the
# P effects of the four together (4-vectors, asinh scale, ot_indices_wb).
# Writes pshare_income.rds, pshare_income_indices.csv, gsa_pshare_income.png.
stopifnot(all(file.exists(gsa_tp_file(d$id))))
wb_c <- jsonlite::fromJSON(file.path("data", "country_groups", "wb_countries.json"))[[2]]
income_group <- stats::setNames(wb_c$incomeLevel$id, wb_c$id)
GROUPS <- c(low = "LIC", lower_middle = "LMC", upper_middle = "UMC", high = "HIC")
GROUP_LABELS <- c(low = "Low income", lower_middle = "Lower middle income", upper_middle = "Upper middle income",
                  high = "High income")
income_file <- file.path(OUT, "pshare_income.rds")
if (file.exists(income_file)) {
  gi <- readRDS(income_file)
} else {
  gi <- do.call(rbind, lapply(seq_len(nrow(d)), function(k) {
    tp <- readRDS(gsa_tp_file(d$id[k]))
    years <- as.integer(colnames(tp$T$sustained))
    disc <- unname(gsa_row_discount(d[k, ])[as.character(years)])  # Ramsey factors
    iso <- rownames(tp$T$sustained)
    G <- gsa_country_gdp(d[k, ])
    gdp <- matrix(NA_real_, length(iso), length(years))
    have <- iso %in% rownames(G)
    gdp[have, ] <- G[iso[have], as.character(years), drop = FALSE]
    avg <- function(x, g) {
      keep <- iso %in% names(income_group)[income_group == g] & stats::complete.cases(gdp)
      pct <- colSums(gdp[keep, , drop = FALSE] * x[keep, , drop = FALSE]) / colSums(gdp[keep, , drop = FALSE])
      100 * sum(disc * log1p(pct / 100)) / sum(disc)
    }
    data.frame(id = d$id[k], group = names(GROUPS),
               D_T = vapply(GROUPS, function(g) avg(tp$T$sustained, g), 0),
               D_P = vapply(GROUPS, function(g) avg(tp$P$sustained, g), 0))
  }))
  saveRDS(gi, income_file)
}
gi$p_share <- abs(gi$D_P) / (abs(gi$D_T) + abs(gi$D_P))
wide <- function(col) {
  m <- sapply(names(GROUPS), function(g) { x <- gi[gi$group == g, ]; x[[col]][match(d$id, x$id)] })
  colnames(m) <- names(GROUPS)
  m
}
share_w <- wide("p_share")
DT_w <- wide("D_T")
DP_w <- wide("D_P")
for (g in names(GROUPS)) {
  message(sprintf("%-20s P share %s; D_T %s; D_P %s", GROUP_LABELS[[g]], q(share_w[, g]), q(DT_w[, g]), q(DP_w[, g])))
}
res_g <- lapply(stats::setNames(names(GROUPS), names(GROUPS)), function(g) {
  r <- run_1d(share_w[, g], paste0("p_share_", g), "raw")
  r$table$output <- paste0("p_share_", g)
  r
})
wb_of <- function(Y, output) {
  Y <- apply(Y, 2, asinh_scaled)
  ok <- stats::complete.cases(Y)
  set.seed(SEED)
  w <- gsaot::ot_indices_wb(X[ok, ], Y[ok, ], M, boot = TRUE, R = R_BOOT)
  message(sprintf("%-10s done", output))
  list(table = gsa_indices_table(w, output, "asinh", "sustained", M), object = w)
}
res_g$T_by_income <- wb_of(DT_w, "T_by_income")
res_g$P_by_income <- wb_of(DP_w, "P_by_income")
tab_g <- gsa_mark_relevant(do.call(rbind, lapply(res_g, `[[`, "table")))
rownames(tab_g) <- NULL
utils::write.csv(tab_g, file.path(OUT, "pshare_income_indices.csv"), row.names = FALSE)
saveRDS(lapply(res_g, `[[`, "object"), file.path(OUT, "pshare_income_indices.rds"))
LABELS_G <- c(stats::setNames(paste("P share:", GROUP_LABELS), paste0("p_share_", names(GROUPS))),
              T_by_income = "T effect, the four groups together", P_by_income = "P effect, the four groups together")
tab_g$panel <- factor(LABELS_G[tab_g$output], LABELS_G)
gsa_plot_indices(tab_g, file.path(OUT, "gsa_pshare_income.png"), "panel", 14, 8.5, nrow = 2)
print(tab_g[tab_g$input %in% names(GSA_LABELS) & tab_g$relevant, c("output", "input", "index", "low", "high")],
      digits = 3, row.names = FALSE)
message("Wrote ", file.path(OUT, "pshare_income_indices.csv"), " and gsa_pshare_income.png")
