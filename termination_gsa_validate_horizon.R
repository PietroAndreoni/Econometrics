# Checks of a horizon after 2100 (termination_gsa_setup.R, GSA_HORIZON), before
# its batch:
#   1. inputs: the FaIR members and the noise indices to 2100 equal the 2100
#      analysis' (results/termination_gsa/inputs.rds);
#   2. the paths: rows of the 2100 sample (two per setting), projected to the
#      horizon with the draws they used, equal the 2100 store over 2025-2100
#      (global by path and component, and each country's total);
#   3. the economy: doubling every income path and halving every share path
#      leaves each country's effects unchanged (the models interact with
#      climate only), settings 3 and 4;
#   4. the draw ranking of setting 1 recomputed to the horizon equals the 2100
#      ranking (copied to the new directory: it depends only on 2025-2074).
# From the project root: GSA_HORIZON=2200 Rscript termination_gsa_validate_horizon.R

source("termination_gsa_setup.R")
stopifnot(GSA_HORIZON > 2100L)
OLD <- file.path("results", "termination_gsa")
dir.create(GSA_DIR, showWarnings = FALSE, recursive = TRUE)
if (!file.exists(file.path(GSA_DIR, "draw_ranks.rds"))) {
  file.copy(file.path(OLD, "draw_ranks.rds"), file.path(GSA_DIR, "draw_ranks.rds"))
}
inputs <- gsa_inputs()
old_inputs <- readRDS(file.path(OLD, "inputs.rds"))
y2100 <- colnames(old_inputs$fair$temperature$ssp245)
fair_same <- all(vapply(names(old_inputs$fair$temperature), function(s) {
  identical(old_inputs$fair$temperature[[s]], inputs$fair$temperature[[s]][, y2100])
}, TRUE))
noise_same <- identical(old_inputs$noise, inputs$noise[seq_len(nrow(old_inputs$noise)), ])
message(sprintf("1. FaIR to 2100 identical: %s; noise to 2100 identical: %s; noise rows %d; world growth after 2100: %s",
                fair_same, noise_same, nrow(inputs$noise),
                paste(sprintf("%s %.2f%%", names(SCEN$ssp$world_growth_after_2100), 100 * SCEN$ssp$world_growth_after_2100),
                      collapse = ", ")))

old_sample <- readRDS(file.path(OLD, "sample.rds"))
years <- as.character(2025:2100)
worst <- c(global = 0, countries = 0)
preps <- list()
for (s in GSA_SETTINGS) {
  rows <- head(old_sample[old_sample$structure == s, ], 2)
  prep <- gsa_prepare(spec_of(s))
  preps[[as.character(s)]] <- prep
  draws <- coefficient_draws(prep$model)
  old <- lapply(rows$id, function(id) readRDS(file.path(OLD, "runs", sprintf("row_%05d.rds", id))))
  runs <- lapply(seq_len(nrow(rows)), function(k) {
    r <- as.list(rows[k, ])
    r$beta <- draws[old[[k]]$draw, ]
    gsa_resolve(r, inputs)
  })
  res <- gsa_project(prep, runs, inputs)
  for (k in seq_along(runs)) for (p in names(res$global)) {
    for (z in c("total", "T", "P")) {
      worst[["global"]] <- max(worst[["global"]], abs(old[[k]]$global[[p]][, z] - res$global[[p]][[z]][years, k]))
    }
    oc <- old[[k]]$countries[[p]]
    worst[["countries"]] <- max(worst[["countries"]], abs(oc - res$countries[[p]][rownames(oc), years, k]), na.rm = TRUE)
  }
  message(sprintf("2. setting %d: rows %s projected to %d", s, paste(rows$id, collapse = ", "), GSA_HORIZON))
}
message(sprintf("2. largest difference from the 2100 store over 2025-2100: global %.1e, countries %.1e",
                worst[["global"]], worst[["countries"]]))

for (s in 3:4) {
  prep <- preps[[as.character(s)]]
  rows <- head(old_sample[old_sample$structure == s, ], 2)
  draws <- coefficient_draws(prep$model)
  runs <- lapply(seq_len(nrow(rows)), function(k) {
    r <- as.list(rows[k, ])
    r$beta <- draws[1, ]
    gsa_resolve(r, inputs)
  })
  base <- gsa_project(prep, runs, inputs)
  moved <- prep
  moved$econ <- lapply(prep$econ, function(cn) lapply(cn, function(e) list(income = 2 * e$income, share = e$share / 2)))
  alt <- gsa_project(moved, runs, inputs)
  d <- max(vapply(names(base$countries), function(p) max(abs(base$countries[[p]] - alt$countries[[p]]), na.rm = TRUE), 0))
  message(sprintf("3. setting %d: income doubled, share halved: largest change of a country's effect %.1e", s, d))
}

prep <- preps[["1"]]
tmp <- tempfile(fileext = ".rds")
fresh <- gsa_draw_ranks(prep, inputs, file = tmp)
copied <- readRDS(file.path(GSA_DIR, "draw_ranks.rds"))[[prep$spec$label]]
message(sprintf("4. setting 1 ranking recomputed to %d identical to the 2100 one: %s (largest severity difference %.1e)",
                GSA_HORIZON, identical(fresh$order, copied$order), max(abs(fresh$severity - copied$severity))))
