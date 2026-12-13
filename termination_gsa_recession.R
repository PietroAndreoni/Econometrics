# "Causes a global recession" (2026-12-12, user definition (b)): world GDP per
# capita on the terminated path falls (negative annual growth) in at least
# one of the 10 years from the termination T (growth of T..T+9). World GDP of
# a path: the run's baseline world GDP times (1 + its global effect); world
# population: the baseline's (gsa_baseline_pop(): the RFF draw's or the
# SSP's), the same on every path. No termination by H - GSA_WINDOW: no
# recession (0).
# Also, as diagnostics: min_pc_growth (the lowest per-capita growth of the
# terminated path over those years, %), and sustained_recession (the same
# test on the sustained path: a fall there is not caused by the termination;
# definition (b) counts it anyway).
# Writes <store>/recession.rds (id, recession, min_pc_growth, sustained_recession).
# From the project root, with the store's environment, e.g.
#   GSA_ECON=rff GSA_HORIZON=2300 GSA_TERM=hazard GSA_DEPLOY=fraction Rscript termination_gsa_recession.R

source("termination_gsa_setup.R")
RECESSION_YEARS <- 10L
sample <- readRDS(file.path(GSA_DIR, "sample.rds"))
stopifnot(all(file.exists(gsa_row_file(sample$id))))
pop <- gsa_baseline_pop()
one <- function(k) {
  row <- sample[k, ]
  if (is.na(row$termination)) return(data.frame(id = row$id, recession = 0L, min_pc_growth = NA_real_, sustained_recession = NA))
  r <- readRDS(gsa_row_file(row$id))
  years <- as.integer(names(r$world_gdp))
  P <- pop[gsa_baseline_key(row), as.character(years)]
  pc_growth <- function(p) {
    x <- r$world_gdp * (1 + r$global[[p]][, "total"] / 100) / P
    c(NA, 100 * (x[-1] / x[-length(x)] - 1))
  }
  win <- years >= row$termination & years < row$termination + RECESSION_YEARS
  stopifnot(sum(win) == RECESSION_YEARS)
  g_ter <- pc_growth("terminated")[win]
  g_sus <- pc_growth("sustained")[win]
  data.frame(id = row$id, recession = as.integer(any(g_ter < 0)), min_pc_growth = min(g_ter),
             sustained_recession = any(g_sus < 0))
}
rec <- do.call(rbind, lapply(seq_len(nrow(sample)), one))
saveRDS(rec, file.path(GSA_DIR, "recession.rds"))
term <- !is.na(sample$termination)
message(sprintf("%s: recession in %d of %d runs with a termination (%.1f%%; %.1f%% of all runs); sustained path also falling in %d of them",
                GSA_DIR, sum(rec$recession[term]), sum(term), 100 * mean(rec$recession[term]), 100 * mean(rec$recession),
                sum(rec$recession == 1L & rec$sustained_recession %in% TRUE)))
