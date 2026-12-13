# termination_gsa_pshare.R for one country (PSHARE_ISO, default IND): what
# decides how much of the country's impact of SUSTAINED geoengineering comes
# from precipitation. From the country T / P split of the store (runs_tp/):
# the country's sustained effect of the T deviations and of the P deviations
# (% of its GDP, back to log points), averaged over 2025-H with the run's
# discount rate: D_T, D_P; p_share = |D_P| / (|D_T| + |D_P|). Indices as
# termination_gsa_pshare.R (ot_indices_1d / wb, M = 15, R = 200, dummies),
# the noise path described by the country's own mean T and P deviation over
# 2025-H (SD units). The same for the never-deployed path (shares, printed).
# Writes <store>/pshare_<ISO>.rds, pshare_<ISO>_indices.csv, gsa_pshare_<ISO>.png.
# From the project root, e.g.:
#   GSA_ECON=rff GSA_HORIZON=2300 PSHARE_ISO=IND Rscript termination_gsa_pshare_country.R

source("termination_gsa_setup.R")
ISO <- Sys.getenv("PSHARE_ISO", "IND")
M <- 15L
R_BOOT <- 200L
SEED <- 20261209L
OUT <- GSA_DIR
sample <- readRDS(file.path(GSA_DIR, "sample.rds"))
stopifnot(all(file.exists(gsa_tp_file(sample$id))))

file <- file.path(OUT, sprintf("pshare_%s.rds", ISO))
if (file.exists(file)) {
  ps <- readRDS(file)
} else {
  ps <- do.call(rbind, lapply(seq_len(nrow(sample)), function(k) {
    tp <- readRDS(gsa_tp_file(sample$id[k]))
    years <- as.integer(colnames(tp$T$sustained))
    disc <- unname(gsa_row_discount(sample[k, ])[as.character(years)])  # Ramsey factors
    avg <- function(x) 100 * sum(disc * log1p(x[ISO, ] / 100)) / sum(disc)
    data.frame(id = sample$id[k], D_T = avg(tp$T$sustained), D_P = avg(tp$P$sustained),
               never_T = avg(tp$T$never), never_P = avg(tp$P$never))
  }))
  saveRDS(ps, file)
}
ps$p_share <- abs(ps$D_P) / (abs(ps$D_T) + abs(ps$D_P))
ps$never_share <- abs(ps$never_P) / (abs(ps$never_T) + abs(ps$never_P))
d <- merge(sample, ps, by = "id")
if (GSA_ECON == "rff") d <- merge(d, gsa_rff_descriptors(), by = "id")
q <- function(x) paste(sprintf("%.3f", stats::quantile(x, c(0.05, 0.25, 0.5, 0.75, 0.95), na.rm = TRUE)), collapse = " / ")
message(ISO, " P share, 5/25/50/75/95%: sustained ", q(d$p_share), "; never deployed ", q(d$never_share))
message(ISO, " D_T sustained: ", q(d$D_T), "; D_P sustained: ", q(d$D_P))
message(ISO, " D_T never: ", q(d$never_T), "; D_P never: ", q(d$never_P))

# The country's own noise over 2025-H (SD units).
inputs <- gsa_inputs()
prep <- gsa_prepare(spec_of(1))
cn <- prep$countries[prep$countries$GID_0 == ISO, ]
stopifnot(nrow(cn) == 1L)
rows <- which(prep$history >= PROJECTION_FROM)
noise_mean <- function(v, sd) vapply(seq_len(ncol(inputs$noise)), function(k) {
  mean(prep$variability[[v]][ISO, inputs$noise[rows, k]]) / sd
}, 0)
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
tab <- gsa_mark_relevant(do.call(rbind, lapply(res, `[[`, "table")))
rownames(tab) <- NULL
utils::write.csv(tab, file.path(OUT, sprintf("pshare_%s_indices.csv", ISO)), row.names = FALSE)
saveRDS(lapply(res, `[[`, "object"), file.path(OUT, sprintf("pshare_%s_indices.rds", ISO)))
LABELS <- c(p_share = paste0("P share of the sustained impact (", ISO, ")"), D_T = "T effect (sustained)",
            D_P = "P effect (sustained)", T_and_P = "T and P effects together")
tab$panel <- factor(LABELS[tab$output], LABELS)
gsa_plot_indices(tab, file.path(OUT, sprintf("gsa_pshare_%s.png", ISO)), "panel", 15, 4.8)
print(tab[tab$input %in% names(GSA_LABELS), c("output", "input", "index", "low", "high", "dummy_high", "relevant")],
      digits = 3, row.names = FALSE)
