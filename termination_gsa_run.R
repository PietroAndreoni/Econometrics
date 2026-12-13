# Full run of the termination GSA (termination_gsa_setup.R): the Sobol sample of
# N rows, saved to results/termination_gsa/sample.rds and sample.csv; the draw
# rankings of every setting (first, in this process, so the workers only read
# draw_ranks.rds); then one worker per setting projects its rows into the
# store (runs/row_<id>.rds; rows already there are skipped, so the run can be
# stopped and restarted). Worker logs: results/termination_gsa/log_setting_<s>.txt.
#
# With the argument `components`, the same rows again, saving each country's
# T / P split by path (runs_tp/row_<id>.rds, gsa_run_components(); checked
# against the store's global totals). Logs: log_tp_setting_<s>.txt.
#
# From the project root: Rscript termination_gsa_run.R [N] [components] (N default 4096).
# Horizon: the environment variable GSA_HORIZON (termination_gsa_setup.R; the
# workers inherit it), e.g. GSA_HORIZON=2200 Rscript termination_gsa_run.R.

source("termination_gsa_setup.R")
args <- commandArgs(TRUE)
COMPONENTS <- "components" %in% args
args <- setdiff(args, "components")
N <- if (length(args)) as.integer(args[[1]]) else 4096L
inputs <- gsa_inputs()
sample <- gsa_sample(N, inputs)
dir.create(GSA_DIR, showWarnings = FALSE, recursive = TRUE)
if (file.exists(file.path(GSA_DIR, "sample.rds"))) {
  stopifnot(isTRUE(all.equal(readRDS(file.path(GSA_DIR, "sample.rds"))[seq_len(min(N, 4096L)), ], sample[seq_len(min(N, 4096L)), ])))
}
saveRDS(sample, file.path(GSA_DIR, "sample.rds"))
utils::write.csv(sample, file.path(GSA_DIR, "sample.csv"), row.names = FALSE)
file_of <- if (COMPONENTS) gsa_tp_file else gsa_row_file
message(sprintf("Sample: %d rows; %d already done (%s)", N, sum(file.exists(file_of(sample$id))),
                if (COMPONENTS) "T / P split" else "store"))
if (COMPONENTS) stopifnot(all(file.exists(gsa_row_file(sample$id))))

# RFF design: the FaIR path of every row first (one FaIR call, this process).
if (GSA_ECON == "rff" && !COMPONENTS) {
  t0 <- Sys.time()
  invisible(gsa_rff_fair(sample))
  message(sprintf("FaIR paths of the %d rows ready (%.0f s)", N, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
# Coupling (GSA_COUPLING = "warming"): the reference CDF of the annual warming
# first, in this process (the workers read coupling_ref.rds).
if (GSA_COUPLING == "warming" && !COMPONENTS) {
  ref <- gsa_coupling_ref(inputs, sample)
  message(sprintf("Coupling reference: %d annual increments, median %.4f C", ref$n, ref$q[[5001]]))
}

for (s in GSA_SETTINGS) {
  t0 <- Sys.time()
  gsa_draw_ranks(gsa_prepare(spec_of(s)), inputs)
  message(sprintf("Draw ranking of setting %d ready (%.0f s)", s, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}

todo <- unique(sample$structure[!file.exists(file_of(sample$id))])
if (length(todo)) {
  cl <- parallel::makeCluster(length(todo))
  on.exit(parallel::stopCluster(cl), add = TRUE)
  root <- getwd()
  GSA_DIR_RUN <- GSA_DIR
  parallel::clusterExport(cl, c("root", "COMPONENTS", "GSA_DIR_RUN"))
  t0 <- Sys.time()
  parallel::parLapply(cl, todo, function(s) {
    setwd(root)
    log <- file(file.path(GSA_DIR_RUN,
                          sprintf(if (COMPONENTS) "log_tp_setting_%d.txt" else "log_setting_%d.txt", s)), open = "a")
    sink(log, type = "message")
    on.exit({ sink(type = "message"); close(log) })
    source("termination_gsa_setup.R")
    inputs <- gsa_inputs()
    sample <- readRDS(file.path(GSA_DIR, "sample.rds"))
    if (COMPONENTS) gsa_run_components(sample[sample$structure == s, ], inputs, chunk = 64L)
    else gsa_run_rows(sample[sample$structure == s, ], inputs, chunk = 64L)
    message("Done ", Sys.time())
    s
  })
  message(sprintf("All settings done (%.1f h)", as.numeric(difftime(Sys.time(), t0, units = "hours"))))
}
message(sprintf("Done: %d of %d rows", sum(file.exists(file_of(sample$id))), N))
