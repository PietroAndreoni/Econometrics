# The P severity of each run's coefficient draw (2026-12-13): gsa_draw_ranks_P()
# (termination_gsa_setup.R) for every setting of the store, then each run's
# draw (as projected: gsa_draw_index() of its u_beta) mapped to its P-severity
# quantile among the setting's draws. Writes <store>/draw_ranks_P.rds and
# <store>/u_beta_P.rds (id, draw, u_beta_P, severity_P), the input u_beta_P of
# the analyses (compact, PRIM, P/T impacts). Check: three draws per setting
# projected in full at the reference, their P effect against the linear one.
# From the project root, with the store's environment variables, e.g.:
#   GSA_ECON=rff GSA_HORIZON=2300 GSA_TERM=hazard GSA_DEPLOY=fraction GSA_COUPLING=warming GSA_CAP=both \
#   Rscript termination_gsa_rank_p.R

source("termination_gsa_setup.R")
sample <- readRDS(file.path(GSA_DIR, "sample.rds"))
inputs <- gsa_inputs()
out <- NULL
for (s in GSA_SETTINGS) {
  t0 <- Sys.time()
  prep <- gsa_prepare(spec_of(s))
  rp <- gsa_draw_ranks_P(prep, inputs)
  draws <- coefficient_draws(prep$model)
  # Check: the full projection of three draws (low, middle, high P severity).
  pick <- order(rp$severity)[c(1L, length(rp$severity) %/% 2L, length(rp$severity))]
  runs <- lapply(pick, function(k) gsa_resolve(c(rp$base, list(background = apply(inputs$fair$temperature$ssp245, 2, stats::median),
                                                              beta = draws[k, ])), inputs))
  res <- gsa_project(prep, runs, inputs, keep_countries = FALSE)
  yrs <- as.character(PROJECTION_FROM:PROJECTION_TO)
  full <- -colMeans(res$global$sustained$P[yrs, , drop = FALSE] - res$global$never$P[yrs, , drop = FALSE])
  ranks <- gsa_draw_ranks(prep, inputs)
  rows <- sample[sample$structure == s, ]
  draw <- gsa_draw_index(ranks, rows$u_beta)
  out <- rbind(out, data.frame(id = rows$id, structure = s, draw = draw, u_beta_P = rp$quantile[draw],
                               severity_P = rp$severity[draw]))
  message(sprintf("%s: P coefficients %s; severity 5/50/95%%: %s; check (linear vs full) %s; Spearman with the T rank %.2f (%.0f s)",
                  prep$spec$label, paste(names(rp$effect), collapse = ", "),
                  paste(sprintf("%.4f", stats::quantile(rp$severity, c(0.05, 0.5, 0.95))), collapse = " / "),
                  paste(sprintf("%.4f/%.4f", rp$severity[pick], full), collapse = " "),
                  stats::cor(rp$severity, -draws[, ranks$by %||% 1L], method = "spearman"),
                  as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
out <- out[order(out$id), ]
saveRDS(out, file.path(GSA_DIR, "u_beta_P.rds"))
message("Wrote ", file.path(GSA_DIR, "u_beta_P.rds"), "; Spearman u_beta_P vs u_beta over the runs: ",
        sprintf("%.2f", stats::cor(out$u_beta_P, sample$u_beta[match(out$id, sample$id)], method = "spearman")))
