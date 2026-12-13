# Test of the GSA engine (termination_gsa_setup.R).
#   A. The engine against project_setting(): SSP2-4.5 FaIR median, the app's
#      CMIP6 pattern, CIDER mean (w = 0.5, uniform 30N/15N/15S/30S), warming
#      at most 0.1 C a decade, terminated in 2060 (tau 4); noise paths 1-3 of
#      the joint 5-year blocks paired with draws 1-3, as project_setting(noise
#      = "blocks", n_paths = 3, keep_draws = TRUE). Every setting, the three
#      paths, the total and the T and P parts.
#   B. Rows 1-3 of the Sobol sample through the store (with the ranking of the
#      coefficient draws of their settings), timed, and their outputs.
# From the project root: Rscript termination_gsa_test.R [A|B] (default both).

source("termination_gsa_setup.R")
stages <- commandArgs(TRUE)
if (!length(stages)) stages <- c("A", "B")
inputs <- gsa_inputs()
message(sprintf("Inputs: %d FaIR members (proxy %.2f-%.2f C), %d CMIP6 models, noise pool %d",
                inputs$fair$n_members, min(inputs$fair$proxy), max(inputs$fair$proxy),
                length(inputs$cmip6$models), ncol(inputs$noise)))

if ("A" %in% stages) {
  variability <- EXPLORER$variability[["PWT | ERA5 | population"]]
  h <- length(seq(PROJECTION_FROM - 31L, PROJECTION_TO))
  pool3 <- with_seed(VARIABILITY_SEED, noise_indices(3L, h, length(variability$years), VARIABILITY_BLOCK))
  stopifnot(identical(pool3, inputs$noise[, 1:3]))
  g <- SCEN$gmt[SCEN$gmt$scenario == "ssp245", ]
  B <- stats::setNames(g$median, g$year)
  RATE <- 0.1
  TT <- 2060L
  TAU <- 4
  cider <- cider_mix(CIDER, "mean", c("30N" = 0.25, "15N" = 0.25, "15S" = 0.25, "30S" = 0.25))
  paths <- list(never = B, sustained = termination_path(B, RATE, NULL, mode = "rate"),
                terminated = termination_path(B, RATE, TT, TAU, mode = "rate"))
  for (s in GSA_SETTINGS) {
    spec <- spec_of(s)
    prep <- gsa_prepare(spec)
    draws <- coefficient_draws(prep$model)
    t0 <- Sys.time()
    runs <- lapply(1:3, function(k) {
      gsa_resolve(list(scenario = "ssp245", background = B, tau = TAU, termination = TT, rate = RATE, cider_w = 0.5,
                       north = 0.5, cmip6 = "median", noise = k, beta = draws[k, ]), inputs)
    })
    res <- gsa_project(prep, runs, inputs)
    t_engine <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    t0 <- Sys.time()
    for (p in names(paths)) {
      ref <- project_setting(spec, SCEN, "ssp245", gmt = paths[[p]], variability = variability, noise = "blocks",
                             n_paths = 3L, keep_draws = TRUE,
                             sai = if (p != "never") list(pattern = cider$pattern, background = B))
      diffs <- vapply(c(total = "loss", T = "loss_T", P = "loss_P"), function(z) {
        max(abs(ref$draws[[z]] - res$global[[p]][[c(loss = "total", loss_T = "T", loss_P = "P")[[z]]]]))
      }, 0)
      message(sprintf("%-32s %-10s 2100 total: engine %7.3f %7.3f %7.3f | app %7.3f %7.3f %7.3f | max |diff| %.1e %.1e %.1e",
                      spec$label, p, res$global[[p]]$total["2100", 1], res$global[[p]]$total["2100", 2],
                      res$global[[p]]$total["2100", 3], ref$draws$loss[76, 1], ref$draws$loss[76, 2],
                      ref$draws$loss[76, 3], diffs[[1]], diffs[[2]], diffs[[3]]))
    }
    message(sprintf("  engine %.1f s for 3 runs x 3 paths; project_setting %.1f s for the 3 paths",
                    t_engine, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
}

if ("B" %in% stages) {
  sample <- gsa_sample(4096L, inputs)
  rows <- sample[1:3, ]
  print(rows)
  t0 <- Sys.time()
  gsa_run_rows(rows, inputs)
  message(sprintf("Rows 1-3: %.1f s (with the draw rankings of their settings)",
                  as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  out <- do.call(rbind, lapply(rows$id, function(id) gsa_outputs(readRDS(gsa_row_file(id)))))
  print(out)
}
