# Test of the RFF design of the termination GSA (termination_gsa_setup.R,
# GSA_ECON = "rff"), after `GSA_ECON=rff GSA_HORIZON=2300 Rscript
# termination_gsa_run.R 32`:
#   1. the FaIR path of each row: its member and RFF draw (the warming of the
#      draws against their cumulative CO2), the member's tau_eff;
#   2. the run's world totals are the RFF-GDP-weighted means of its stored
#      country paths, and the country paths do not depend on the economy (the
#      same rows projected with the SSP2 weights instead);
#   3. the outputs of the rows (gsa_outputs()) with their descriptors.
# From the project root: GSA_ECON=rff GSA_HORIZON=2300 Rscript termination_gsa_rff_test.R

source("termination_gsa_setup.R")
stopifnot(GSA_ECON == "rff")
inputs <- gsa_inputs()
sample <- readRDS(file.path(GSA_DIR, "sample.rds"))
sample <- sample[file.exists(gsa_row_file(sample$id)), ]
message(sprintf("%d rows in the store (%s)", nrow(sample), GSA_DIR))
rows <- lapply(sample$id, function(id) readRDS(gsa_row_file(id)))

# 1. FaIR paths and draws.
fair <- gsa_rff_fair_read()
info <- do.call(rbind, lapply(rows, function(r) as.data.frame(t(r$rff))))
d1 <- data.frame(id = sample$id, member = sample$member, sample = info$sample, cum_co2 = round(info$cum_co2),
                 proxy = round(vapply(rows, `[[`, 0, "member_proxy"), 2), tau = round(vapply(rows, `[[`, 0, "tau"), 2),
                 T2100 = round(fair[as.character(sample$id), "2100"], 2), T2300 = round(fair[as.character(sample$id), "2300"], 2),
                 g20_100 = round(100 * info$growth_2020_2100, 2), pop2100 = round(info$pop_2100, 1))
print(d1[order(d1$cum_co2), ], row.names = FALSE)
message(sprintf("Spearman(cum CO2, warming 2300) = %.2f; tau_eff of the rows %.1f-%.1f",
                stats::cor(d1$cum_co2, d1$T2300, method = "spearman"), min(d1$tau), max(d1$tau)))

# 2. Weights and independence from the economy.
worst_w <- 0
for (k in seq_along(rows)) {
  r <- rows[[k]]
  e <- gsa_rff_economy(r$rff[["sample"]])
  for (p in names(r$countries)) {
    C <- r$countries[[p]]
    W <- matrix(0, nrow(C), ncol(C), dimnames = dimnames(C))
    have <- rownames(C) %in% rownames(e$gdp)
    W[have, ] <- e$gdp[rownames(C)[have], colnames(C)]
    worst_w <- max(worst_w, max(abs(colSums(W * C) / colSums(W) - r$global[[p]][, "total"])))
  }
}
message(sprintf("2a. world total = RFF-weighted mean of the country paths: largest difference %.1e", worst_w))
check <- sample[seq_len(min(4, nrow(sample))), ]
worst_c <- 0
for (k in seq_len(nrow(check))) {
  s <- check$structure[k]
  prep <- gsa_prepare(spec_of(s))
  ranks <- gsa_draw_ranks(prep, inputs)
  r <- as.list(check[k, ])
  r$beta <- coefficient_draws(prep$model)[gsa_draw_index(ranks, r$u_beta), ]
  r <- gsa_augment(r, inputs)
  r$gdp <- NULL
  r$world_gdp <- NULL
  res <- gsa_project(prep, list(gsa_resolve(r, inputs)), inputs)
  stored <- readRDS(gsa_row_file(check$id[k]))
  for (p in names(stored$countries)) worst_c <- max(worst_c, max(abs(res$countries[[p]][, , 1] - stored$countries[[p]]), na.rm = TRUE))
}
message(sprintf("2b. country paths with the SSP2 weights instead of the RFF ones: largest difference %.1e", worst_c))

# 3. Outputs.
out <- do.call(rbind, lapply(rows, gsa_outputs))
out <- merge(sample[, c("id", "termination", "structure", "rate")], out, by = "id")
out <- merge(out, d1[, c("id", "cum_co2", "tau", "T2100")], by = "id")
print(transform(out, npv_present = signif(npv_present, 3), npv_at_T = signif(npv_at_T, 3),
                growth_fall = signif(growth_fall, 3), rebound = signif(rebound, 3), masked = round(masked, 2),
                injection = round(injection, 1), rate = round(rate, 3)), row.names = FALSE)
saveRDS(list(draws = d1, outputs = out, check = c(weights = worst_w, economy = worst_c)), file.path(GSA_DIR, "rff_test.rds"))
