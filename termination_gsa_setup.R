# Global sensitivity analysis of the impacts of a termination shock: the
# factors and their priors, the Sobol sample, the inputs (FaIR members, CMIP6
# patterns by model, noise paths, ranked coefficient draws) and the engine that
# projects the sample's runs. The template is G-FAIR's Paper_SAI
# (all_parameters.R, Sampling/Generate_montecarlo.R): an Owen-scrambled Sobol
# sequence mapped through the inverse CDFs, then gsaot's optimal-transport
# indices (termination_gsa_analyze.R).
#
# A run (one row of the sample) is one world: forcing scenario (with its SSP
# economy), FaIR member, rebound time, termination year, impact-function
# structure and coefficient draw, CMIP6 model pattern, CIDER pattern (CESM /
# UKESM weight), north / south injection share, deployment target (largest
# warming rate, C per decade) and one natural-variability path. Each run
# projects three paths with the same draw and the same noise:
#   never       no geoengineering: the member's warming B(t);
#   sustained   geoengineering from 2025 on: S(t) = min(B(t), S(t-1) + rate / 10);
#   terminated  the same, stopped in year T: G(t) = B(t) - (B(T) - S(T)) exp(-(t - T) / tau).
# The losses are those of project_setting() with sai = (the hybrid of the app:
# the background with the CMIP6 pattern, the SAI change with the CIDER
# pattern), one coefficient draw paired with one noise path (as each column of
# project_setting(noise = "blocks", keep_draws = TRUE)). Everything else
# (discounting, windows, hazard weights) is post-processing.
#
# Choices (2026-12-04):
#   - the impact functions are the 4 settings of the app snapshot
#     "Comparison_arms_with_spells" as they are (climate interactions only,
#     standard income form, i.e. xi = 1);
#   - no extrapolation: SSP GDP ends in 2100, so T <= 2080 and the outputs use
#     the 20 years from T;
#   - the termination hazard enters by reweighting the uniform T (no runs);
#   - runs with nothing to mask (no deployment) are kept;
#   - one noise path per run, a factor of the analysis (described by its mean
#     deviations over the window after T);
#   - no FaIR runs: the 1,001 members of data/fair_ssp_zenodo7838148, the
#     member described by one sensitivity proxy.
#
# Horizon (2026-12-09): the environment variable GSA_HORIZON (default 2100)
# sets the last projected year (PROJECTION_TO). 2100 is the original analysis
# (results/termination_gsa/). A later horizon H writes everything to
# results/termination_gsa_<H>/ and:
#   - takes the FaIR members to H (the files run to 2301; after 2100 they
#     follow the ScenarioMIP extensions);
#   - extends the SSP economy after 2100 (gsa_extend_ssp(), saved to
#     ssp_extended.rds): the SSP's world GDP grows at a constant rate, its mean
#     annual growth over 2090-2100; each country keeps its 2100 share of the
#     SSP's world GDP; population is held at its 2100 value (GDP per capita
#     grows at the world rate); the agricultural share is held at its 2100
#     value. The snapshot models interact with climate only (standard income
#     form), so the extension only sets the GDP weights of countries and years;
#   - draws the termination year uniformly over 2030..(H - GSA_WINDOW);
#   - extends each noise path after 2100 with blocks of its own seed
#     (VARIABILITY_SEED + 1), so 1994-2100 is the 2100 analysis' noise.
# The Sobol sample is the same: only the mapping of the termination column
# changes. 2025-2100 of every path equals the 2100 analysis' (nothing after
# 2100 feeds back).
#
# Sourced by termination_gsa_run.R and termination_gsa_test.R (project root).

suppressPackageStartupMessages({
  library(fixest)
})
`%||%` <- function(a, b) if (is.null(a)) b else a
for (f in c("response.R", "projection.R", "fit.R", "exposure.R")) source(file.path("apps", "response_explorer", "R", f))

GSA_HORIZON <- as.integer(Sys.getenv("GSA_HORIZON", "2100"))
stopifnot(is.finite(GSA_HORIZON), GSA_HORIZON >= 2100L, GSA_HORIZON <= 2300L)
PROJECTION_TO <- GSA_HORIZON
# FaIR members: "deterministic" (default since 2026-12-09; internal variability
# switched off, python/fair_ssp_deterministic.py, so natural variability is the
# ERA5 noise path alone) or "stochastic" (the Zenodo 7838148 runs, which carry
# FaIR's own global noise on top of the ERA5 noise: the earlier stores).
GSA_FAIR <- Sys.getenv("GSA_FAIR", "deterministic")
stopifnot(GSA_FAIR %in% c("deterministic", "stochastic"))
# Support cap of the impact functions (GSA_CAP, default "1" since 2026-12-09
# for the deterministic stores; "0": uncapped, folder suffix "_nocap"). The
# stochastic stores (earlier) are uncapped. "1" is the tangent cap (the
# marginal effect held at the edge). Since 2026-12-12 also "both" (user
# decision): the structure factor has 8 equal-weight levels, settings 1-4
# uncapped (structure 1-4) and the same settings with the level cap (5-8: the
# effect held at its value at the 1st / 99th percentile of the deviations,
# arm_value() mode "level"); folder suffix "_cap8".
GSA_CAP_MODE <- Sys.getenv("GSA_CAP", if (GSA_FAIR == "deterministic") "1" else "0")
stopifnot(GSA_CAP_MODE %in% c("0", "1", "both"))
GSA_CAP <- GSA_CAP_MODE == "1"
# Ranking of the coefficient draws (gsa_draw_ranks()): "warm" (default for the
# deterministic stores since 2026-12-10) or "severity" (the reference-run
# ranking of the earlier stores; deterministic folders with it: suffix "_sev").
GSA_RANK <- Sys.getenv("GSA_RANK", if (GSA_FAIR == "deterministic") "warm" else "severity")
stopifnot(GSA_RANK %in% c("warm", "severity"))
# Economy and forcing (GSA_ECON): "ssp" (the 7 SSP-RCP scenarios, the local
# FaIR members) or "rff" (2026-12-10: one RFF-SP draw per run, picked by its
# cumulative CO2 quantile u_rff; FaIR run for each run with its member and the
# draw's emissions, python/fair_rff_runs.py; the draw's own GDP as country
# weights; the rebound time the member's own, tau_eff; folder prefix
# termination_gsa_rff). Deterministic FaIR only.
GSA_ECON <- Sys.getenv("GSA_ECON", "ssp")
stopifnot(GSA_ECON %in% c("ssp", "rff"), GSA_ECON == "ssp" || GSA_FAIR == "deterministic")
# Rebound time (GSA_TAU): "prior" (the sample's tau, U[2, 10]) or "member"
# (2026-12-10: the FaIR member's own tau_eff, fast + middle response; the
# sample's tau column unused, every other input the same; SSP folders with it:
# suffix "_mtau"). The RFF design always uses the member's.
GSA_TAU <- if (GSA_ECON == "rff") "member" else Sys.getenv("GSA_TAU", "prior")
stopifnot(GSA_TAU %in% c("prior", "member"))
# Termination year (GSA_TERM): "uniform" (the year a factor, uniform over
# 2030..(H - GSA_WINDOW): the earlier stores) or "hazard" (2026-12-10: the
# annual hazard h a factor, log-uniform 1e-3 - 1e-1, and the year drawn from
# it: with u_term, the sample's uniform in the termination column, T = 2030 + k,
# k = floor(log(1 - u_term) / log(1 - h)), i.e. P(T = 2030 + k) = h (1 - h)^k
# (geometric from 2030); T after H - GSA_WINDOW (no full window before the
# horizon) means no termination: the run is projected (never, sustained; the
# terminated path equals the sustained one), termination NA and terminated
# FALSE in the sample, zero cost. Folder suffix "_hz").
GSA_TERM <- Sys.getenv("GSA_TERM", "uniform")
stopifnot(GSA_TERM %in% c("uniform", "hazard"))
GSA_TERM_FIRST <- 2030L
# Deployment rule (GSA_DEPLOY): "rate" (the target caps the rate of global
# warming: S(t) = min(B(t), S(t-1) + rate / 10), rate U[0, 0.3] C a decade;
# the earlier stores) or "fraction" (2026-12-10: each year geoengineering
# removes the share x of the year's background warming: S(t) = min(B(t),
# S(t-1) + (1 - x) (B(t) - B(t-1))) from 2025, so the masked warming is
# x (B(t) - B(2024)) while positive; x U[0, 1] (0: none; 1: global
# temperature held at its 2024 level), in the sample's rate column; folder
# suffix "_frac").
GSA_DEPLOY <- Sys.getenv("GSA_DEPLOY", "rate")
stopifnot(GSA_DEPLOY %in% c("rate", "fraction"))
# Coupling of the share removed with warming (GSA_COUPLING, fraction design
# only): "none" (the share x constant in the run) or "warming" (2026-12-11:
# each year's share responds to that year's background warming dB(t) =
# B(t) - B(t-1) through a Gaussian copula,
#   x(t) = Phi(rho Phi^-1(F(dB(t))) + sqrt(1 - rho^2) Phi^-1(u_x)),
# u_x the sample's rate column (the run's disposition), rho a factor U[-1, 1]
# (-1: complementarity, faster warming less masking; +1: substitution), F the
# reference CDF of dB pooled over the design's background paths and the years
# PROJECTION_FROM..PROJECTION_TO (gsa_coupling_ref()). The increment rule as
# it is: S(t) = min(B(t), S(t-1) + (1 - x(t)) dB(t)), no floor (masking is
# path-dependent; with falling warming S can go below its 2024 level). The
# rho column comes after every other (only the Ramsey eta follows), so each
# other column equals the
# uncoupled store's. Folder suffix "_rho").
GSA_COUPLING <- Sys.getenv("GSA_COUPLING", "none")
stopifnot(GSA_COUPLING %in% c("none", "warming"), GSA_COUPLING == "none" || GSA_DEPLOY == "fraction")
GSA_DIR <- file.path("results", paste0(if (GSA_ECON == "rff") "termination_gsa_rff" else "termination_gsa",
                                       if (GSA_FAIR == "deterministic") "_det",
                                       if (GSA_FAIR == "deterministic" && GSA_CAP_MODE == "0") "_nocap",
                                       if (GSA_CAP_MODE == "both") "_cap8",
                                       if (GSA_FAIR == "stochastic" && GSA_CAP) "_cap",
                                       if (GSA_FAIR == "deterministic" && GSA_RANK == "severity") "_sev",
                                       if (GSA_FAIR == "stochastic" && GSA_RANK == "warm") "_warm",
                                       if (GSA_ECON == "ssp" && GSA_TAU == "member") "_mtau",
                                       if (GSA_TERM == "hazard") "_hz",
                                       if (GSA_DEPLOY == "fraction") "_frac",
                                       if (GSA_COUPLING == "warming") "_rho",
                                       if (GSA_HORIZON != 2100L) paste0("_", GSA_HORIZON)))
GSA_RUN_DIR <- file.path(GSA_DIR, "runs")
SNAPSHOT <- file.path("results", "response_explorer", "app_snapshots", "Comparison_arms_with_spells.rds")
# Structures: the snapshot's settings 1-4; with GSA_CAP = "both" also 5-8,
# settings 1-4 with the level cap (gsa_setting_of(), gsa_level_capped()).
GSA_SETTINGS <- if (GSA_CAP_MODE == "both") 1:8 else 1:4
gsa_setting_of <- function(s) (as.integer(s) - 1L) %% 4L + 1L
gsa_level_capped <- function(s) GSA_CAP_MODE == "both" && as.integer(s) > 4L
FAIR_DIR <- file.path("data", if (GSA_FAIR == "deterministic") "fair_ssp_deterministic" else "fair_ssp_zenodo7838148")
GSA_WINDOW <- 20L          # years from the termination in the outputs
GSA_NOISE_POOL <- 1000L    # noise paths to choose from (joint 5-year blocks)
GSA_SEED <- 123L           # Sobol scrambling, as in G-FAIR
# The reference run that ranks the coefficient draws by severity.
GSA_REFERENCE <- list(scenario = "ssp245", termination = 2055L, tau = 6, rate = 0.1, cider_w = 0.5, north = 0.5)

EXPLORER <- readRDS(file.path("results", "response_explorer", "panels.rds"))
SCEN <- readRDS(file.path("results", "response_explorer", "scenarios.rds"))
CIDER <- readRDS(file.path("results", "response_explorer", "cider.rds"))
snap <- readRDS(SNAPSHOT)

# The SSP economy after 2100 (see the header): `ssp` as SCEN$ssp (gdp,
# gdppc, share: ssp, iso3, year, value), continued to `horizon`.
gsa_extend_ssp <- function(ssp, horizon) {
  after <- seq(2101L, horizon)
  gdp <- ssp$gdp
  ext_gdp <- do.call(rbind, lapply(split(gdp, gdp$ssp), function(d) {
    world <- tapply(d$gdp, d$year, sum)
    g <- (world[["2100"]] / world[["2090"]])^(1 / 10) - 1
    last <- d[d$year == 2100L, ]
    data.frame(ssp = last$ssp[1], iso3 = rep(last$iso3, each = length(after)), year = rep(after, nrow(last)),
               gdp = rep(last$gdp, each = length(after)) * rep((1 + g)^(after - 2100L), nrow(last)))
  }))
  world_g <- vapply(split(gdp, gdp$ssp), function(d) {
    world <- tapply(d$gdp, d$year, sum)
    (world[["2100"]] / world[["2090"]])^(1 / 10) - 1
  }, 0)
  pc <- ssp$gdppc
  last <- pc[pc$year == 2100L, ]
  ext_pc <- data.frame(ssp = rep(last$ssp, each = length(after)), iso3 = rep(last$iso3, each = length(after)),
                       year = rep(after, nrow(last)),
                       gdppc = rep(last$gdppc, each = length(after)) *
                         (1 + world_g[rep(last$ssp, each = length(after))])^(rep(after, nrow(last)) - 2100L))
  sh <- ssp$share
  last <- sh[sh$year == 2100L, ]
  ext_sh <- data.frame(ssp = rep(last$ssp, each = length(after)), iso3 = rep(last$iso3, each = length(after)),
                       year = rep(after, nrow(last)), share = rep(last$share, each = length(after)))
  ssp$gdp <- rbind(gdp, ext_gdp[names(gdp)])
  ssp$gdppc <- rbind(pc, ext_pc[names(pc)])
  ssp$share <- rbind(sh, ext_sh[names(sh)])
  ssp$world_growth_after_2100 <- world_g
  ssp
}
if (GSA_HORIZON > 2100L) {
  ssp_file <- file.path(GSA_DIR, "ssp_extended.rds")
  if (file.exists(ssp_file)) {
    SCEN$ssp <- readRDS(ssp_file)
  } else {
    SCEN$ssp <- gsa_extend_ssp(SCEN$ssp, GSA_HORIZON)
    dir.create(GSA_DIR, showWarnings = FALSE, recursive = TRUE)
    saveRDS(SCEN$ssp, ssp_file)
  }
}

# A setting of the snapshot as the app builds it (as termination_growth_bubbles.R).
spec_of <- function(n) {
  level_cap <- gsa_level_capped(n)
  i <- snap$settings[[gsa_setting_of(n)]]$inputs
  moderators <- i$moderators
  o <- list(gdp = i$gdp, climate = i$climate, weight = i$weight, units = c(TM = i$units_T, RR = i$units_P),
            baseline = i$baseline, style = i$style, form = c(TM = i$form_T, RR = i$form_P),
            symmetric = c(TM = isTRUE(i$symmetric_T), RR = isTRUE(i$symmetric_P)),
            lags = if (isTRUE(i$use_lags)) i$lags else 0L,
            inter = list(TM = i$inter_T %||% character(0), RR = i$inter_P %||% character(0)),
            shape = c(TM = i$shape_T, RR = i$shape_P), fe = i$fe, effects = i$effects,
            convergence = i$convergence, convergence_iv = isTRUE(i$convergence_iv),
            quad = c(TM = i$quad_T, RR = i$quad_P), moderators = moderators,
            spell_rule = if (moderators == "spells") i$spell_rule, share_trailing = FALSE, dev_sd = i$dev_sd,
            outcome = i$outcome, income_form = c(TM = i$income_form_T, RR = i$income_form_P),
            xi = c(TM = i$xi_T, RR = i$xi_P), controls = i$controls %||% character(0),
            outliers = if (isTRUE(i$drop_outliers)) i$outlier_tail else "none")
  stopifnot(i$exposure_mode == "none", i$exposure_mode_P == "none", i$convergence == "none", !isTRUE(i$use_lags))
  trailing <- i$baseline %in% TRAILING_BASELINES
  dev_sd <- if (identical(i$dev_sd, "fixed") || moderators == "fixed") "fixed" else "trailing"
  model <- explorer_model(o, EXPLORER)
  # The marginal effect capped at the sample support (GSA_CAP, the app's
  # option, R/response.R arm_value()): beyond the 1st / 99th percentile of the
  # setting's own deviations each squared arm goes on along its tangent at the
  # edge (linear arms unchanged), as with_support_cap() of the app.
  if (GSA_CAP || level_cap) {
    sym <- c(TM = isTRUE(i$symmetric_T), RR = isTRUE(i$symmetric_P))
    model$support_edge <- lapply(c(TM = "TM", RR = "RR"), function(v) {
      key <- paste(i$gdp, i$climate, i$baseline, i$weight, o$units[[v]], deviation_fe(i$fe, sym[[v]], i$effects),
                   if (identical(i$style, "diff")) "diff", sep = " | ")
      s <- EXPLORER$support[[key]]
      stopifnot(!is.null(s), sum(s$variable == v) == 1L)
      e <- unname(unlist(s[s$variable == v, c("q01", "q99")]))
      if (level_cap) attr(e, "mode") <- "level"
      e
    })
  }
  list(label = paste0(snap$settings[[gsa_setting_of(n)]]$label, if (level_cap) ", capped at support"), n = n, model = model,
       units = EXPLORER$units[[paste(i$gdp, i$climate, i$baseline, i$weight, i$units_T, sep = " | ")]],
       sd_mode = if (trailing && dev_sd == "trailing") "moving" else "fixed",
       clim_mode = switch(moderators, fixed = "fixed", trailing = "baseline",
                          spells = if (trailing) paste0("spells_", i$spell_rule) else "baseline"),
       cap = c(TM = isTRUE(i$cap_T), RR = isTRUE(i$cap_P)))
}

# Factors and priors -------------------------------------------------------------
# Exploratory priors (the space of possibilities, not probabilities): uniform,
# equal weights on discrete options. `values` of a discrete factor are filled
# in gsa_parameters() from the inputs (members, CMIP6 models).
gsa_parameters <- function(inputs) {
  if (GSA_ECON == "rff") {
    # The RFF design: the draw (u_rff, a cumulative CO2 quantile) in place of
    # the scenario, the rebound time the member's own (no tau factor).
    return(gsa_add_rho(list(
      u_rff       = list(type = "uniform", min = 0, max = 1),
      member      = list(type = "discrete", values = seq_len(inputs$fair$n_members)),
      termination = gsa_termination_prior(),
      structure   = list(type = "discrete", values = GSA_SETTINGS),
      u_beta      = list(type = "uniform", min = 0, max = 1),
      cmip6       = list(type = "discrete", values = inputs$cmip6$models),
      cider_w     = list(type = "uniform", min = 0, max = 1),
      north       = list(type = "uniform", min = 0, max = 1),
      rate        = gsa_rate_prior(),
      noise       = list(type = "discrete", values = seq_len(GSA_NOISE_POOL)),
      ptp         = list(type = "uniform", min = 0, max = 0.03),
      hazard      = list(type = "loguniform", min = 1e-3, max = 1e-1)
    )))
  }
  gsa_add_rho(list(
    scenario    = list(type = "discrete", values = names(SCEN$scenarios)),
    member      = list(type = "discrete", values = seq_len(inputs$fair$n_members)),
    tau         = list(type = "uniform", min = 2, max = 10),
    termination = gsa_termination_prior(),
    structure   = list(type = "discrete", values = GSA_SETTINGS),
    u_beta      = list(type = "uniform", min = 0, max = 1),
    cmip6       = list(type = "discrete", values = inputs$cmip6$models),
    cider_w     = list(type = "uniform", min = 0, max = 1),
    north       = list(type = "uniform", min = 0, max = 1),
    rate        = gsa_rate_prior(),
    noise       = list(type = "discrete", values = seq_len(GSA_NOISE_POOL)),
    ptp         = list(type = "uniform", min = 0, max = 0.03),
    hazard      = list(type = "loguniform", min = 1e-3, max = 1e-1)
  ))
}
# The coupling factor rho (GSA_COUPLING = "warming") and the Ramsey eta, the
# sample's last columns (rho before eta).
gsa_add_rho <- function(par) {
  if (GSA_COUPLING == "warming") par$rho <- list(type = "uniform", min = -1, max = 1)
  # Ramsey elasticity (2026-12-12), always the last column.
  par$eta <- list(type = "uniform", min = 0.5, max = 3)
  par
}

# The deployment column: the target warming rate (C a decade) or the share x
# of the warming removed (GSA_DEPLOY; with the coupling, the disposition u_x).
gsa_rate_prior <- function() {
  if (GSA_DEPLOY == "fraction") list(type = "uniform", min = 0, max = 1) else list(type = "uniform", min = 0, max = 0.3)
}
# The reference CDF of the annual background warming dB (GSA_COUPLING):
# quantiles (probabilities 0, 1e-4, ..., 1) of dB pooled over the design's
# background paths (SSP: the 7 scenarios x members; RFF: the FaIR paths of the
# sample's rows) and the years PROJECTION_FROM..PROJECTION_TO. Built once,
# saved to coupling_ref.rds; gsa_coupling_cdf() evaluates it.
gsa_coupling_ref <- function(inputs = NULL, sample = NULL, file = file.path(GSA_DIR, "coupling_ref.rds")) {
  if (!is.null(.gsa_coupling$ref)) return(.gsa_coupling$ref)
  if (!file.exists(file)) {
    paths <- if (GSA_ECON == "rff") list(gsa_rff_fair(sample)) else inputs$fair$temperature
    cols <- as.character(seq(PROJECTION_FROM, PROJECTION_TO))
    prev <- as.character(seq(PROJECTION_FROM, PROJECTION_TO) - 1L)
    dB <- unlist(lapply(paths, function(m) as.vector(m[, cols, drop = FALSE] - m[, prev, drop = FALSE])))
    stopifnot(length(dB) > 0, all(is.finite(dB)))
    probs <- seq(0, 1, 1e-4)
    dir.create(GSA_DIR, showWarnings = FALSE, recursive = TRUE)
    saveRDS(list(probs = probs, q = unname(stats::quantile(dB, probs)), n = length(dB)), file)
  }
  .gsa_coupling$ref <- readRDS(file)
}
.gsa_coupling <- new.env()
gsa_coupling_cdf <- function(v, ref = gsa_coupling_ref()) {
  keep <- !duplicated(ref$q)
  stats::approx(ref$q[keep], ref$probs[keep], xout = v, rule = 2, ties = "ordered")$y
}
# The year's share removed under the coupling (dB the year's warming, u the
# disposition, rho the factor); clamped away from 0 / 1 before Phi^-1.
gsa_coupled_share <- function(dB, u, rho) {
  clamp <- function(p) pmin(pmax(p, 1e-6), 1 - 1e-6)
  stats::pnorm(rho * stats::qnorm(clamp(gsa_coupling_cdf(dB))) + sqrt(max(1 - rho^2, 0)) * stats::qnorm(clamp(u)))
}
# The sustained path under GSA_DEPLOY (B named by year), and the terminated
# one (as termination_path()). rho: the coupling factor (GSA_COUPLING).
gsa_sustained <- function(B, rate, rho = NULL) {
  if (GSA_DEPLOY == "rate") return(termination_path(B, rate, NULL, mode = "rate"))
  years <- as.integer(names(B))
  S <- B
  i <- which(years >= PROJECTION_FROM)
  dB <- B[i] - B[i - 1L]
  x <- if (GSA_COUPLING == "warming") gsa_coupled_share(dB, rate, rho %||% 0) else rep(rate, length(i))
  for (k in seq_along(i)) S[[i[k]]] <- min(B[[i[k]]], S[[i[k] - 1L]] + (1 - x[k]) * dB[[k]])
  S
}
gsa_terminated <- function(B, S, termination, tau) {
  years <- as.integer(names(B))
  gap <- max(B[[as.character(termination)]] - S[[as.character(termination)]], 0)
  after <- years >= termination
  S[after] <- B[after] - gap * exp(-(years[after] - termination) / tau)
  S
}
# The termination column: the year (uniform design) or its quantile u_term
# (hazard design; the year derived in gsa_sample()). The same Sobol column.
gsa_termination_prior <- function() {
  if (GSA_TERM == "hazard") list(type = "uniform", min = 0, max = 1)
  else list(type = "discrete", values = GSA_TERM_FIRST:(GSA_HORIZON - GSA_WINDOW))
}
# The termination year at quantile u of a hazard h (NA: none by H - GSA_WINDOW).
gsa_hazard_year <- function(u, h) {
  yr <- GSA_TERM_FIRST + as.integer(floor(log1p(-u) / log1p(-h)))
  ifelse(yr <= GSA_HORIZON - GSA_WINDOW, yr, NA_integer_)
}

# The Sobol sample (rows 1..n of the scrambled sequence; the same rows for any
# larger n with the same seed), mapped to the factors.
gsa_sample <- function(n, inputs, seed = GSA_SEED) {
  par <- gsa_parameters(inputs)
  U <- qrng::sobol(n, d = length(par), randomize = "Owen", seed = seed)
  U <- matrix(U, nrow = n)
  out <- data.frame(id = seq_len(n))
  for (j in seq_along(par)) {
    p <- par[[j]]
    u <- U[, j]
    out[[names(par)[j]]] <- switch(p$type,
      discrete = p$values[pmin(floor(u * length(p$values)) + 1L, length(p$values))],
      uniform = p$min + u * (p$max - p$min),
      loguniform = exp(log(p$min) + u * (log(p$max) - log(p$min))))
  }
  if (GSA_TERM == "hazard") {
    out$u_term <- out$termination
    out$termination <- gsa_hazard_year(out$u_term, out$hazard)
    out$terminated <- !is.na(out$termination)
  }
  out
}

# Inputs -------------------------------------------------------------------------
# FaIR members (temperature above 1850-1900, 1750-2100, each scenario), the
# member's sensitivity proxy, CMIP6 patterns by model, the noise pool, the
# population weights of the descriptors. Built once, saved to inputs.rds.
gsa_inputs <- function(file = file.path(GSA_DIR, "inputs.rds")) {
  if (file.exists(file)) return(readRDS(file))
  read_nc <- function(s, var) {
    nc <- ncdf4::nc_open(file.path(FAIR_DIR, paste0(s, ".nc")))
    on.exit(ncdf4::nc_close(nc))
    x <- ncdf4::ncvar_get(nc, var)
    year <- as.integer(ncdf4::ncvar_get(nc, "year"))
    if (nrow(x) != length(year)) x <- t(x)
    keep <- year <= PROJECTION_TO
    x <- t(x[keep, , drop = FALSE])  # members x years
    colnames(x) <- year[keep]
    x
  }
  temperature <- lapply(stats::setNames(names(SCEN$scenarios), names(SCEN$scenarios)), read_nc, var = "temperature")
  # Sensitivity proxy: transient warming per unit of forcing under SSP2-4.5,
  # 2081-2100 against 1995-2014, times the forcing of doubled CO2 (3.93 W/m2):
  # a TCR-like number (C) that orders the members as ECS and TCR do (correlated).
  erf <- read_nc("ssp245", "effective_radiative_forcing")
  t245 <- temperature$ssp245
  late <- as.character(2081:2100)
  early <- as.character(1995:2014)
  proxy <- 3.93 * (rowMeans(t245[, late]) - rowMeans(t245[, early])) / (rowMeans(erf[, late]) - rowMeans(erf[, early]))

  # CMIP6 country patterns by model (population weights, as the app's median
  # pattern): T slope; relative P slope (slope / intercept, intercept > 0).
  temp <- as.data.frame(arrow::read_parquet(data_file_path("cmip6_downscaling_temp.parq")))
  prec <- as.data.frame(arrow::read_parquet(data_file_path("cmip6_downscaling_prec.parq")))
  models <- sort(intersect(unique(temp$model), unique(prec$model)))
  iso <- sort(unique(c(temp$iso3, prec$iso3)))
  wide <- function(d, value) {
    m <- matrix(NA_real_, length(iso), length(models), dimnames = list(iso, models))
    keep <- d$model %in% models & is.finite(value)
    m[cbind(match(d$iso3[keep], iso), match(d$model[keep], models))] <- value[keep]
    m
  }
  t_slope <- wide(temp, temp$gmt_coef)
  p_ratio <- ifelse(prec$Intercept_coef > 0, prec$gmt_coef / prec$Intercept_coef, NA_real_)
  p_rel <- wide(prec, p_ratio)

  # Population (SSP2, 2025) for the descriptors (GDP / GDP per capita).
  g <- SCEN$ssp$gdp[SCEN$ssp$gdp$ssp == "SSP2" & SCEN$ssp$gdp$year == PROJECTION_FROM, ]
  pc <- SCEN$ssp$gdppc[SCEN$ssp$gdppc$ssp == "SSP2" & SCEN$ssp$gdppc$year == PROJECTION_FROM, ]
  pop <- stats::setNames(g$gdp / pc$gdppc[match(g$iso3, pc$iso3)], g$iso3)
  pop <- pop[is.finite(pop)]
  # The model's global descriptors: population-weighted mean T slope and
  # relative P slope over the countries it has.
  weighted <- function(m) apply(m, 2, function(x) {
    k <- intersect(names(pop), rownames(m)[is.finite(x)])
    sum(x[k] * pop[k]) / sum(pop[k])
  })

  # The noise pool: joint 5-year blocks of the years of the PWT | ERA5 |
  # population variability, as project_setting(noise = "blocks", n_paths =
  # GSA_NOISE_POOL) (its first k paths are those of n_paths = k).
  variability <- EXPLORER$variability[["PWT | ERA5 | population"]]
  h <- length(seq(PROJECTION_FROM - 31L, PROJECTION_TO))
  h_2100 <- length(seq(PROJECTION_FROM - 31L, 2100L))
  noise <- with_seed(VARIABILITY_SEED, noise_indices(GSA_NOISE_POOL, h_2100, length(variability$years), VARIABILITY_BLOCK))
  # After 2100: more blocks, with a seed of their own (1994-2100 unchanged).
  if (h > h_2100) {
    noise <- rbind(noise, with_seed(VARIABILITY_SEED + 1L, noise_indices(GSA_NOISE_POOL, h - h_2100,
                                                                         length(variability$years), VARIABILITY_BLOCK)))
  }

  out <- list(fair = list(temperature = temperature, proxy = proxy, n_members = nrow(t245)),
              cmip6 = list(models = models, t_slope = t_slope, p_rel = p_rel,
                           t_global = weighted(t_slope), p_global = weighted(p_rel)),
              noise = noise, pop = pop, built = Sys.time())
  dir.create(GSA_DIR, showWarnings = FALSE, recursive = TRUE)
  saveRDS(out, file)
  out
}
data_file_path <- function(name) {
  if (exists("data_file", mode = "function")) data_file(name) else file.path("data", name)
}

# The engine ---------------------------------------------------------------------
# What a setting needs once: its countries (with the whole historical climate
# and a pattern), their GDP by SSP (the weights; NA where the SSP lacks the
# country), and their income and share paths by SSP (as project_setting()).
gsa_prepare <- function(spec) {
  model <- spec$model
  stopifnot(spec$sd_mode == "fixed", !isTRUE(model$diff), !isTRUE(model$both), !identical(model$window, "nrk"),
            is.finite(EXPLORER_WINDOWS[[model$window]]), is.null(convergence_rho(model)))
  variability <- EXPLORER$variability[[paste(model$gdp, model$climate, model$weight %||% "population", sep = " | ")]]
  years <- seq(PROJECTION_FROM, PROJECTION_TO)
  ssps <- sort(unique(SCEN$ssp$of_scenario))
  gdp <- lapply(stats::setNames(ssps, ssps), function(s) {
    d <- SCEN$ssp$gdp[SCEN$ssp$gdp$ssp == s & SCEN$ssp$gdp$year %in% years, ]
    w <- tapply(d$gdp, list(d$iso3, d$year), sum)
    w[stats::complete.cases(w), as.character(years), drop = FALSE]
  })
  countries <- spec$units |>
    dplyr::inner_join(SCEN$pattern[[model$weight %||% "population"]], by = c("GID_0" = "iso3")) |>
    dplyr::filter(is.finite(t_slope), is.finite(p_rel_slope), GID_0 %in% rownames(variability$TM),
                  GID_0 %in% unique(unlist(lapply(gdp, rownames))))
  window <- EXPLORER_WINDOWS[[model$window]]
  inc_window <- model$inc_window %||% window
  share_window <- model$share_window %||% window
  follow_econ <- !isFALSE(spec$follow_econ)
  follow_inc <- follows_baseline(spec$clim_mode) && follow_econ && is.finite(inc_window)
  follow_share <- follows_baseline(spec$clim_mode) && follow_econ && is.finite(share_window)
  income_history <- SCEN$history$income[[model$gdp]]
  share_history <- SCEN$history$share
  # A country's path under SSP s (NULL where project_setting() keeps the
  # country's own value).
  econ_path <- function(iso, s, what) {
    if (what == "income") {
      if (!follow_inc) return(NULL)
      h <- income_history[income_history$iso3 == iso, ]
      p <- SCEN$ssp$gdppc[SCEN$ssp$gdppc$ssp == s & SCEN$ssp$gdppc$iso3 == iso, ]
      if (!nrow(h) || !nrow(p)) return(NULL)
      path <- trailing_mean(chained_series(data.frame(year = h$year, value = h$gdppc),
                                           data.frame(year = p$year, value = p$gdppc)), years, inc_window)
    } else {
      if (!follow_share) return(NULL)
      h <- share_history[share_history$iso3 == iso, ]
      p <- SCEN$ssp$share[SCEN$ssp$share$ssp == s & SCEN$ssp$share$iso3 == iso, ]
      if (!nrow(h) || !nrow(p)) return(NULL)
      path <- trailing_mean(chained_series(data.frame(year = h$year, value = h$share),
                                           data.frame(year = p$year, value = p$share)), years, share_window)
    }
    if (all(is.finite(path))) path else NULL
  }
  econ <- lapply(stats::setNames(countries$GID_0, countries$GID_0), function(iso) {
    cn <- countries[countries$GID_0 == iso, ]
    lapply(stats::setNames(ssps, ssps), function(s) {
      list(income = econ_path(iso, s, "income") %||% rep(cn$income, length(years)),
           share = econ_path(iso, s, "share") %||% rep(cn$share, length(years)))
    })
  })
  list(spec = spec, model = model, variability = variability, gdp = gdp, countries = countries, econ = econ,
       years = years, history = seq(PROJECTION_FROM - 31L, PROJECTION_TO), window = window,
       follow = c(income = follow_inc, share = follow_share))
}

# Effects on log GDP (years x columns) of one country: forced anomalies `F`
# (list TM, RR: history x columns) plus the noise `N` (the same shape) against
# the noise alone, column k at the coefficients beta[k, ] and with the income
# and share of column k (years x columns). As project_country_noise() with a
# forced signal, a draw and a noise path per column (fixed SD, trailing
# window, no differences, no convergence control). `alone_cols`: the column of
# the noise-alone runs each column uses (the three paths of a run share it).
gsa_country <- function(prep, country, F, N, beta, income, share, alone_cols) {
  model <- prep$model
  spec <- prep$spec
  window <- prep$window
  clim_mode <- spec$clim_mode
  rows <- which(prep$history >= PROJECTION_FROM)
  rule <- spell_rule_of(clim_mode)
  growth <- function(v, A, b, inc, sh) {
    n <- ncol(A)
    sd <- deviation_scale(model, country, v)
    M <- window_means(A, rows, window)
    X <- as.vector((A[rows, , drop = FALSE] - M) / sd)
    full <- seq(window + 1L, nrow(A))
    if (!is.null(rule)) {
      held_dev <- spell_deviations(A[full, , drop = FALSE], window_means(A, full, window), rep(sd, length(full)),
                                   rule, scaled = !identical(of_variable(model$units, v), "absolute"))
      X <- list(x = as.vector(held_dev$up[match(rows, full), , drop = FALSE]),
                x_neg = as.vector(held_dev$down[match(rows, full), , drop = FALSE]))
    }
    X <- plus_offset(X, deviation_offset(model, country, v))
    shift <- if (clim_mode == "baseline") as.vector(M)
             else if (follows_baseline(clim_mode)) {
               held <- spell_held_mean(A[full, , drop = FALSE], window_means(A, full, window), sd, rule)
               as.vector(held[match(rows, full), , drop = FALSE])
             } else rep(0, n_inputs(X))
    mods <- modifier_matrix(model, country, v, shift, as.vector(inc), as.vector(sh),
                            cur = as.vector(A[rows, , drop = FALSE]), lag = as.vector(A[rows - 1, , drop = FALSE]))
    paired <- b[rep(seq_len(n), each = length(rows)), , drop = FALSE]
    matrix(growth_matrix(paired, model, v, X, mods, spec$cap, paired = TRUE, years = length(rows)), length(rows))
  }
  alone_idx <- sort(unique(alone_cols))
  out <- list()
  for (v in c("TM", "RR")) {
    with_signal <- growth(v, F[[v]] + N[[v]][, alone_cols, drop = FALSE], beta, income, share)
    alone <- growth(v, N[[v]][, alone_idx, drop = FALSE], beta[match(alone_idx, alone_cols), , drop = FALSE],
                    income[, match(alone_idx, alone_cols), drop = FALSE],
                    share[, match(alone_idx, alone_cols), drop = FALSE])
    out[[v]] <- with_signal - alone[, match(alone_cols, alone_idx), drop = FALSE]
  }
  list(total = accumulated(model, out$TM + out$RR), T = accumulated(model, out$TM), P = accumulated(model, out$RR))
}

# The CIDER pattern of a run: the mix at injection fractions 30N = 15N =
# north / 2, 15S = 30S = (1 - north) / 2 of CESM and UKESM, weighted w and 1 - w
# (w = 0.5: cider_mix(model = "mean")); the countries in both models.
gsa_cider <- function(w, north) {
  f <- c("30N" = north / 2, "15N" = north / 2, "15S" = (1 - north) / 2, "30S" = (1 - north) / 2)
  a <- cider_mix(CIDER, "CESM", f)
  b <- cider_mix(CIDER, "UKESM", f)
  iso <- intersect(a$pattern$iso3, b$pattern$iso3)
  ma <- match(iso, a$pattern$iso3)
  mb <- match(iso, b$pattern$iso3)
  list(pattern = data.frame(iso3 = iso, t_sai = w * a$pattern$t_sai[ma] + (1 - w) * b$pattern$t_sai[mb],
                            p_sai = w * a$pattern$p_sai[ma] + (1 - w) * b$pattern$p_sai[mb]),
       tg_per_c = w * a$tg_per_c + (1 - w) * b$tg_per_c)
}

# A run resolved into what the engine projects: the warming paths, the
# patterns, the noise indices and the coefficients. `run`: a list with
#   scenario, background (named by year; NULL: FaIR member `member`), tau,
#   termination, rate, cider_w, north, cmip6 ("median": the app's pattern),
#   noise (index into the pool; 0: no noise), beta (coefficients).
gsa_resolve <- function(run, inputs) {
  B <- run$background %||% inputs$fair$temperature[[run$scenario]][run$member, ]
  horizon <- c(1970L, 2023L)
  reference <- mean(B[as.character(seq(horizon[[1]], horizon[[2]]))])
  history <- as.character(seq(PROJECTION_FROM - 31L, PROJECTION_TO))
  S <- gsa_sustained(B, run$rate, run$rho)
  # No termination (hazard design, termination NA): the terminated path is the
  # sustained one; masked and injection NA.
  none <- is.na(run$termination)
  G <- if (none) S else gsa_terminated(B, S, run$termination, run$tau)
  at <- as.character(run$termination)
  if (none) at <- names(B)[1]
  cider <- gsa_cider(run$cider_w, run$north)
  list(warming = B[history] - reference, sai_sustained = S[history] - B[history], sai_terminated = G[history] - B[history],
       cider = cider, cmip6 = run$cmip6, noise = run$noise, beta = run$beta,
       ssp = run$ssp %||% SCEN$ssp$of_scenario[[run$scenario]], gdp = run$gdp, world_gdp = run$world_gdp,
       rff_info = run$rff_info, tau = run$tau,
       masked = if (none) NA_real_ else unname(B[at] - S[at]),
       injection = if (none) NA_real_ else unname(B[at] - S[at]) * cider$tg_per_c,
       peak_masked = max(B[history] - S[history]), termination = run$termination)
}

# Projects runs (resolved, gsa_resolve()) of one setting (prep, gsa_prepare()):
# the global effect on GDP (%; 100 (exp(L) - 1), weighted by each run's SSP GDP)
# of each path (never, sustained, terminated) and component (total, T, P),
# years x runs; each country's total (countries x years x runs, by path), and
# the noise descriptors (mean population-weighted T and P noise in SD units
# over the GSA_WINDOW years from the termination).
gsa_project <- function(prep, runs, inputs, keep_countries = TRUE, keep_components = FALSE) {
  n <- length(runs)
  h <- length(prep$history)
  years <- prep$years
  PATHS <- c("never", "sustained", "terminated")
  model <- prep$model
  W <- sapply(runs, `[[`, "warming")
  S_sus <- sapply(runs, `[[`, "sai_sustained")
  S_ter <- sapply(runs, `[[`, "sai_terminated")
  if (n == 1) {
    W <- matrix(W, ncol = 1)
    S_sus <- matrix(S_sus, ncol = 1)
    S_ter <- matrix(S_ter, ncol = 1)
  }
  ssp <- vapply(runs, `[[`, "", "ssp")
  beta <- do.call(rbind, lapply(runs, `[[`, "beta"))
  colnames(beta) <- names(model$coef)
  cols <- rep(seq_len(n), times = 3)
  beta3 <- beta[cols, , drop = FALSE]
  countries <- prep$countries
  nc <- nrow(countries)
  global <- lapply(stats::setNames(PATHS, PATHS), function(p) {
    lapply(c(total = 0, T = 0, P = 0), function(z) matrix(0, length(years), n))
  })
  country_total <- if (keep_countries) lapply(stats::setNames(PATHS, PATHS), function(p) array(NA_real_, c(nc, length(years), n)))
  country_T <- if (keep_components) lapply(stats::setNames(PATHS, PATHS), function(p) array(NA_real_, c(nc, length(years), n)))
  country_P <- country_T
  weight_sum <- matrix(0, length(years), n)
  noise_T <- noise_P <- numeric(n)
  pop_sum <- numeric(n)
  # The noise window: the GSA_WINDOW years from T; without termination, the
  # last GSA_WINDOW years (only to keep the descriptor defined).
  window_rows <- lapply(runs, function(r) {
    T0 <- if (is.na(r$termination)) PROJECTION_TO - GSA_WINDOW + 1L else r$termination
    which(prep$history >= T0 & prep$history < T0 + GSA_WINDOW)
  })
  for (i in seq_len(nc)) {
    cn <- countries[i, ]
    iso <- cn$GID_0
    country <- list(GID_0 = iso, mean_T = cn$mean_T, sd_T = cn$sd_T, mean_P = cn$mean_P, sd_P = cn$sd_P,
                    income = cn$income, share = cn$share, capital = cn$capital)
    # Patterns of each run: the CMIP6 model's slopes (the median where the
    # model lacks the country) and the CIDER mix (the CMIP6 one where CIDER
    # lacks it, as project_setting()).
    slope <- function(r, what) {
      if (identical(r$cmip6, "median")) return(if (what == "t") cn$t_slope else cn$p_rel_slope)
      m <- if (what == "t") inputs$cmip6$t_slope else inputs$cmip6$p_rel
      x <- if (iso %in% rownames(m)) m[iso, r$cmip6] else NA_real_
      if (is.finite(x)) x else if (what == "t") cn$t_slope else cn$p_rel_slope
    }
    ts <- vapply(runs, slope, 0, what = "t")
    ps <- vapply(runs, slope, 0, what = "p")
    sai <- function(r, what) {
      k <- match(iso, r$cider$pattern$iso3)
      x <- if (is.na(k)) NA_real_ else r$cider$pattern[[if (what == "t") "t_sai" else "p_sai"]][k]
      if (is.finite(x)) x else NA_real_
    }
    tsai <- vapply(runs, sai, 0, what = "t")
    psai <- vapply(runs, sai, 0, what = "p")
    tsai[!is.finite(tsai)] <- ts[!is.finite(tsai)]
    psai[!is.finite(psai)] <- ps[!is.finite(psai)]
    bg_T <- sweep(W, 2, ts, "*")
    bg_P <- sweep(W, 2, ps, "*")
    F <- list(TM = cbind(bg_T, bg_T + sweep(S_sus, 2, tsai, "*"), bg_T + sweep(S_ter, 2, tsai, "*")),
              RR = cn$mean_P * cbind(bg_P, bg_P + sweep(S_sus, 2, psai, "*"), bg_P + sweep(S_ter, 2, psai, "*")))
    rownames(F$TM) <- rownames(F$RR) <- prep$history
    noise_of <- function(v) {
      sapply(runs, function(r) {
        if (identical(r$noise, 0L) || identical(r$noise, 0)) return(rep(0, h))
        prep$variability[[v]][iso, inputs$noise[, r$noise]]
      })
    }
    N <- list(TM = matrix(noise_of("TM"), h), RR = matrix(noise_of("RR"), h))
    income <- sapply(seq_len(n), function(k) prep$econ[[iso]][[ssp[k]]]$income)
    share <- sapply(seq_len(n), function(k) prep$econ[[iso]][[ssp[k]]]$share)
    income <- matrix(income, ncol = n)[, cols, drop = FALSE]
    share <- matrix(share, ncol = n)[, cols, drop = FALSE]
    r <- gsa_country(prep, country, F, N, beta3, income, share, alone_cols = cols)
    # Weights: the country's GDP in each run's SSP, or the run's own (RFF; 0
    # where it lacks the country).
    w <- sapply(seq_len(n), function(k) {
      g <- runs[[k]]$gdp %||% prep$gdp[[ssp[k]]]
      if (iso %in% rownames(g)) g[iso, as.character(years)] else rep(0, length(years))
    })
    w <- matrix(w, ncol = n)
    weight_sum <- weight_sum + w
    for (j in seq_along(PATHS)) {
      k <- (j - 1) * n + seq_len(n)
      for (z in c("total", "T", "P")) {
        global[[j]][[z]] <- global[[j]][[z]] + w * cumulative_pct(model, r[[z]][, k, drop = FALSE])
      }
      if (keep_countries) country_total[[j]][i, , ] <- cumulative_pct(model, r$total[, k, drop = FALSE])
      if (keep_components) {
        country_T[[j]][i, , ] <- cumulative_pct(model, r$T[, k, drop = FALSE])
        country_P[[j]][i, , ] <- cumulative_pct(model, r$P[, k, drop = FALSE])
      }
    }
    # Noise descriptors (population weights).
    if (!is.null(inputs$pop[iso]) && is.finite(inputs$pop[iso])) {
      p <- inputs$pop[[iso]]
      pop_sum <- pop_sum + p
      noise_T <- noise_T + p * vapply(seq_len(n), function(k) mean(N$TM[window_rows[[k]], k]) / cn$sd_T, 0)
      noise_P <- noise_P + p * vapply(seq_len(n), function(k) mean(N$RR[window_rows[[k]], k]) / cn$sd_P, 0)
    }
  }
  for (j in seq_along(PATHS)) for (z in c("total", "T", "P")) {
    global[[j]][[z]] <- global[[j]][[z]] / weight_sum
    dimnames(global[[j]][[z]]) <- list(years, NULL)
  }
  if (keep_countries) for (j in seq_along(PATHS)) dimnames(country_total[[j]]) <- list(countries$GID_0, years, NULL)
  if (keep_components) for (j in seq_along(PATHS)) {
    dimnames(country_T[[j]]) <- dimnames(country_P[[j]]) <- list(countries$GID_0, years, NULL)
  }
  list(global = global, countries = country_total, countries_T = country_T, countries_P = country_P, noise_T = noise_T / pop_sum, noise_P = noise_P / pop_sum,
       masked = vapply(runs, `[[`, 0, "masked"), peak_masked = vapply(runs, `[[`, 0, "peak_masked"),
       injection = vapply(runs, `[[`, 0, "injection"), ssp = ssp)
}

# Severity ranking of a setting's coefficient draws: at the reference run (FaIR
# median, the app's CMIP6 pattern, no noise), each draw's mean GDP shortfall of
# the terminated path against the sustained one over the GSA_WINDOW years from
# the termination (pp). u_beta = q picks the draw at quantile q (1: the most
# severe). Saved to draw_ranks.rds, one entry per setting.
#
# GSA_RANK = "warm" (default for the deterministic stores, 2026-12-10): the
# draws ordered by their own warm T coefficient alone (devTM_pos, devTM_pos2 or
# devTM_sym; more negative: more severe), no projection. It orders the draws
# as the severity does (Spearman -0.99 to -1.00 for the symmetric, linear and
# quadratic settings, -0.82 with spells).
gsa_draw_ranks <- function(prep, inputs, file = file.path(GSA_DIR, "draw_ranks.rds")) {
  ranks <- if (file.exists(file)) readRDS(file) else list()
  key <- prep$spec$label
  if (!is.null(ranks[[key]])) return(ranks[[key]])
  draws <- coefficient_draws(prep$model)
  if (GSA_RANK == "warm") {
    warm <- grep("^devTM_(pos|pos2|sym)$", colnames(draws), value = TRUE)
    stopifnot(length(warm) == 1L)
    severity <- -draws[, warm]
    out <- list(order = order(severity), severity = severity, by = warm)
    ranks[[key]] <- out
    dir.create(GSA_DIR, showWarnings = FALSE, recursive = TRUE)
    saveRDS(ranks, file)
    return(out)
  }
  ref <- GSA_REFERENCE
  # The FaIR median (SCEN$gmt's, to the horizon).
  background <- apply(inputs$fair$temperature[[ref$scenario]], 2, stats::median)
  base <- list(scenario = ref$scenario, background = background, tau = ref$tau,
               termination = ref$termination, rate = ref$rate, cider_w = ref$cider_w, north = ref$north,
               cmip6 = "median", noise = 0L)
  runs <- lapply(seq_len(nrow(draws)), function(k) gsa_resolve(c(base, list(beta = draws[k, ])), inputs))
  res <- gsa_project(prep, runs, inputs, keep_countries = FALSE)
  after <- as.character(seq(ref$termination, ref$termination + GSA_WINDOW - 1L))
  severity <- colMeans(res$global$sustained$total[after, , drop = FALSE] - res$global$terminated$total[after, , drop = FALSE])
  out <- list(order = order(severity), severity = severity)
  ranks[[key]] <- out
  dir.create(GSA_DIR, showWarnings = FALSE, recursive = TRUE)
  saveRDS(ranks, file)
  out
}
# The draw at severity quantile u (1..N_DRAWS).
gsa_draw_index <- function(ranks, u) ranks$order[pmin(floor(u * length(ranks$order)) + 1L, length(ranks$order))]

# P severity of a setting's draws (2026-12-13, a descriptor: the draw is set by
# u_beta, the warm-T rank, so this is what that draw's P coefficients imply):
# at a reference run (FaIR median of SSP2-4.5, the app's CMIP6 pattern, CIDER
# 50/50, north 0.5, disposition 0.5, rho 0, no noise, no termination), minus
# the world (SSP2 GDP-weighted) mean over 2025-H of the P effect of sustained
# deployment against never deploying (larger: more severe). The P effect is
# linear in the P coefficients (log points; the % is linear at a small scale),
# so it is built from one projection per P coefficient (that coefficient at
# EPS, all others 0) and applied to every draw. `quantile`: the draw's rank
# among the setting's draws in (0, 1) (1: most severe). Saved to
# draw_ranks_P.rds, one entry per setting label.
gsa_draw_ranks_P <- function(prep, inputs, file = file.path(GSA_DIR, "draw_ranks_P.rds")) {
  ranks <- if (file.exists(file)) readRDS(file) else list()
  key <- prep$spec$label
  if (!is.null(ranks[[key]])) return(ranks[[key]])
  draws <- coefficient_draws(prep$model)
  pcols <- grep("RR", colnames(draws), value = TRUE)
  stopifnot(length(pcols) > 0L)
  EPS <- 1e-4
  background <- apply(inputs$fair$temperature$ssp245, 2, stats::median)
  base <- list(scenario = "ssp245", background = background, tau = 6, termination = NA_integer_, rate = 0.5, rho = 0,
               cider_w = 0.5, north = 0.5, cmip6 = "median", noise = 0L)
  runs <- lapply(pcols, function(k) {
    b <- stats::setNames(rep(0, ncol(draws)), colnames(draws))
    b[[k]] <- EPS
    gsa_resolve(c(base, list(beta = b)), inputs)
  })
  res <- gsa_project(prep, runs, inputs, keep_countries = FALSE)
  yrs <- as.character(PROJECTION_FROM:PROJECTION_TO)
  effect <- colMeans(res$global$sustained$P[yrs, , drop = FALSE] - res$global$never$P[yrs, , drop = FALSE]) / EPS
  severity <- -drop(draws[, pcols, drop = FALSE] %*% effect)
  out <- list(severity = severity, quantile = (rank(severity, ties.method = "first") - 0.5) / length(severity),
              effect = stats::setNames(effect, pcols), base = base[setdiff(names(base), "background")])
  ranks[[key]] <- out
  saveRDS(ranks, file)
  out
}
# The P-severity quantile of each stored run's draw (u_beta_P.rds, written by
# termination_gsa_rank_p.R): ids in, quantiles out.
gsa_u_beta_P <- function(id, file = file.path(GSA_DIR, "u_beta_P.rds")) {
  u <- readRDS(file)
  out <- u$u_beta_P[match(id, u$id)]
  stopifnot(!anyNA(out))
  out
}

# The RFF-SP design (GSA_ECON = "rff") ----------------------------------------------
# Data: data/rff_sp (RFF-SPs, Rennert et al. 2022: emissions 2020-2300 by
# draw; population (thousands) and GDP (million 2011 USD PPP) by country, every
# 5 years 2020-2300). FaIR: python/fair_rff_runs.py in the conda environment
# rff-fair (FaIR 2.1.0), one config per run.
RFF_DIR <- file.path("data", "rff_sp")
GSA_RFF_FAIR_DIR <- file.path(GSA_DIR, "fair_rff")
GSA_CONDA <- file.path(Sys.getenv("USERPROFILE"), "miniforge3", "Scripts", "conda.exe")
.gsa_rff <- new.env()
# The 10,000 draws ordered by their cumulative CO2 emissions 2020-2300 (GtC):
# u_rff = q picks the draw at quantile q (as the coefficient draws).
gsa_rff_keys <- function(file = file.path(RFF_DIR, "rff_keys.rds")) {
  if (!is.null(.gsa_rff$keys)) return(.gsa_rff$keys)
  if (!file.exists(file)) {
    co2 <- utils::read.csv(file.path(RFF_DIR, "emissions", "rffsp_co2_emissions.csv"))
    cum <- tapply(co2$value, co2$sample, sum)
    keys <- data.frame(sample = as.integer(names(cum)), cum_co2 = as.numeric(cum))
    saveRDS(keys[order(keys$cum_co2), ], file)
  }
  .gsa_rff$keys <- readRDS(file)
}
gsa_rff_draw <- function(u, keys = gsa_rff_keys()) keys$sample[pmin(floor(u * nrow(keys)) + 1L, nrow(keys))]
# A draw's economy: GDP and population by country (countries x years
# PROJECTION_FROM..PROJECTION_TO), log-linear between the 5-year points
# (constant growth within each step); and its descriptors: world GDP per
# capita growth 2020-2100 and 2100-2300 (a year), population 2100 (billion),
# cumulative CO2 2020-2300 (GtC).
gsa_rff_economy <- function(sample) {
  d <- as.data.frame(arrow::read_feather(file.path(RFF_DIR, "pop_income",
                                                   sprintf("rffsp_pop_income_run_%d.feather", sample))))
  d$Country <- as.character(d$Country)
  stopifnot(all(d$GDP > 0), all(d$Pop > 0))
  years <- seq(PROJECTION_FROM, PROJECTION_TO)
  iso <- sort(unique(d$Country))
  d <- d[order(d$Country, d$Year), ]
  annual <- function(v) {
    m <- t(vapply(split(d, d$Country)[iso], function(x) exp(stats::approx(x$Year, log(x[[v]]), xout = years)$y),
                  numeric(length(years))))
    dimnames(m) <- list(iso, years)
    m
  }
  world <- function(v, y) sum(d[[v]][d$Year == y])
  pc <- function(y) world("GDP", y) / world("Pop", y)
  keys <- gsa_rff_keys()
  list(gdp = annual("GDP"), pop = annual("Pop"),
       info = c(sample = sample, cum_co2 = keys$cum_co2[match(sample, keys$sample)],
                growth_2020_2100 = (pc(2100) / pc(2020))^(1 / 80) - 1,
                growth_2100_2300 = (pc(2300) / pc(2100))^(1 / 200) - 1,
                pop_2100 = world("Pop", 2100) / 1e6))
}
# The country GDP of an RFF draw only (2026-12-13; the same matrix as
# gsa_rff_economy(sample)$gdp, without the population and the descriptors),
# remembered for the last draw: loop over runs ordered by draw to reuse it.
gsa_rff_gdp <- function(sample) {
  if (identical(.gsa_rff$gdp_memo$sample, sample)) return(.gsa_rff$gdp_memo$gdp)
  d <- as.data.frame(arrow::read_feather(file.path(RFF_DIR, "pop_income",
                                                   sprintf("rffsp_pop_income_run_%d.feather", sample)),
                                         col_select = c("Country", "Year", "GDP")))
  d$Country <- as.character(d$Country)
  stopifnot(all(d$GDP > 0))
  years <- seq(PROJECTION_FROM, PROJECTION_TO)
  iso <- sort(unique(d$Country))
  d <- d[order(d$Country, d$Year), ]
  gdp <- t(vapply(split(d, d$Country)[iso], function(x) exp(stats::approx(x$Year, log(x$GDP), xout = years)$y),
                  numeric(length(years))))
  dimnames(gdp) <- list(iso, years)
  .gsa_rff$gdp_memo <- list(sample = sample, gdp = gdp)
  gdp
}
# The FaIR paths of the runs (runs x years, named by id and year): read from
# fair_rff/*.nc; the rows of `sample` without one are run first (one call).
gsa_rff_fair_read <- function() {
  files <- list.files(GSA_RFF_FAIR_DIR, "\\.nc$", full.names = TRUE)
  if (!length(files)) return(matrix(numeric(0), 0, 0))
  do.call(rbind, lapply(files, function(f) {
    nc <- ncdf4::nc_open(f)
    on.exit(ncdf4::nc_close(nc))
    x <- ncdf4::ncvar_get(nc, "temperature")
    year <- as.integer(ncdf4::ncvar_get(nc, "year"))
    id <- as.integer(ncdf4::ncvar_get(nc, "id"))
    if (nrow(x) == length(year) && ncol(x) == length(id)) x <- t(x)
    x <- matrix(x, length(id), dimnames = list(id, year))
    x[, as.character(year[year <= PROJECTION_TO]), drop = FALSE]
  }))
}
gsa_rff_fair <- function(sample) {
  have <- gsa_rff_fair_read()
  todo <- sample[!sample$id %in% as.integer(rownames(have)), , drop = FALSE]
  if (nrow(todo)) {
    dir.create(GSA_RFF_FAIR_DIR, showWarnings = FALSE, recursive = TRUE)
    stem <- file.path(GSA_RFF_FAIR_DIR, sprintf("runs_%05d_%05d", min(todo$id), max(todo$id)))
    utils::write.csv(data.frame(id = todo$id, member = todo$member, rff = gsa_rff_draw(todo$u_rff)),
                     paste0(stem, ".csv"), row.names = FALSE)
    status <- system2(GSA_CONDA, c("run", "-n", "rff-fair", "--no-capture-output", "python", "-I",
                                   shQuote(normalizePath(file.path("python", "fair_rff_runs.py"))),
                                   shQuote(normalizePath(".")), shQuote(normalizePath(paste0(stem, ".csv"))),
                                   shQuote(file.path(normalizePath(GSA_RFF_FAIR_DIR), basename(paste0(stem, ".nc"))))))
    stopifnot(status == 0L)
    have <- gsa_rff_fair_read()
  }
  stopifnot(all(sample$id %in% as.integer(rownames(have))))
  have
}
# Each member's effective rebound time (fast + middle EBM response, years;
# data/fair_calibration/member_timescales.csv, python/fair_rff_runs.py).
gsa_member_tau <- function() {
  if (is.null(.gsa_rff$tau)) {
    m <- utils::read.csv(file.path("data", "fair_calibration", "member_timescales.csv"))
    .gsa_rff$tau <- m$tau_eff[order(m$member)]
  }
  .gsa_rff$tau
}
# A sample row completed before gsa_resolve(): nothing in the SSP design; in
# the RFF design its FaIR path, the member's rebound time, the draw's GDP
# weights and world GDP, and the draw's descriptors (rff_info). The SSP is a
# placeholder (SSP2): the snapshot models interact with climate only, so the
# country effects do not depend on it (only the weights do, the run's own).
gsa_augment <- function(r, inputs) {
  if (GSA_ECON != "rff") {
    if (GSA_TAU == "member") r$tau <- gsa_member_tau()[[r$member]]
    return(r)
  }
  if (is.null(.gsa_rff$fair) || !as.character(r$id) %in% rownames(.gsa_rff$fair)) .gsa_rff$fair <- gsa_rff_fair_read()
  r$background <- .gsa_rff$fair[as.character(r$id), ]
  r$tau <- gsa_member_tau()[[r$member]]
  e <- gsa_rff_economy(gsa_rff_draw(r$u_rff))
  r$ssp <- SCEN$ssp$of_scenario[["ssp245"]]
  r$gdp <- e$gdp
  r$world_gdp <- colSums(e$gdp)
  r$rff_info <- e$info
  r
}

# A run's country GDP (countries x years; the weights of the projection): its
# SSP's (`row`: a sample row with scenario) or its RFF draw's (u_rff).
gsa_country_gdp <- function(row) {
  if (GSA_ECON == "rff") return(gsa_rff_gdp(gsa_rff_draw(row$u_rff)))
  if (is.null(.gsa_rff$ssp_gdp)) {
    g <- SCEN$ssp$gdp
    .gsa_rff$ssp_gdp <- lapply(stats::setNames(unique(g$ssp), unique(g$ssp)), function(s) {
      x <- g[g$ssp == s, ]
      tapply(x$gdp, list(x$iso3, x$year), sum)
    })
  }
  .gsa_rff$ssp_gdp[[SCEN$ssp$of_scenario[[row$scenario]]]]
}
# The RFF descriptors of the runs (id, rff_sample, cum_co2, growth_early,
# growth_late, pop_2100), from the analysis' outputs.rds.
gsa_rff_descriptors <- function() {
  o <- readRDS(file.path(GSA_DIR, "outputs.rds"))
  o[c("id", "rff_sample", "cum_co2", "growth_early", "growth_late", "pop_2100")]
}
# Groups of runs for panels: the scenario (SSP) or the quintile of the RFF
# draw's cumulative CO2 (labels "CO2 Qk: a-b GtC").
gsa_run_groups <- function(d) {
  if (GSA_ECON != "rff") {
    return(factor(SCEN$scenarios[d$scenario], unname(SCEN$scenarios[GSA_SCENARIO_ORDER])))
  }
  q <- stats::quantile(d$cum_co2, seq(0, 1, 0.2))
  cut(d$cum_co2, q, include.lowest = TRUE, labels = sprintf("CO2 Q%d: %.0f-%.0f GtC", 1:5, q[-6], q[-1]))
}

# The store ------------------------------------------------------------------------
# One file per sample row (runs/row_<id>.rds): the row, the global paths
# (never, sustained, terminated x total, T, P; % of the SSP's GDP, 2025-2100),
# each country's total by path (countries x years), the descriptors and the
# world GDP of its SSP. Computed once, then read.
gsa_row_file <- function(id) file.path(GSA_RUN_DIR, sprintf("row_%05d.rds", id))
# The T / P split of each country (runs_tp/row_<id>.rds, added 2026-12-09): each
# country's effect of the T deviations and of the P deviations alone (% of its
# SSP GDP, countries x years) by path, from a rerun of the same rows; `check`:
# the largest difference of the rerun's global totals from the store's (0: the
# same run).
GSA_TP_DIR <- file.path(GSA_DIR, "runs_tp")
gsa_tp_file <- function(id) file.path(GSA_TP_DIR, sprintf("row_%05d.rds", id))
gsa_run_components <- function(sample, inputs, preps = list(), chunk = 64L, verbose = TRUE) {
  todo <- sample[!file.exists(gsa_tp_file(sample$id)), , drop = FALSE]
  for (s in unique(todo$structure)) {
    key <- as.character(s)
    if (is.null(preps[[key]])) preps[[key]] <- gsa_prepare(spec_of(s))
    prep <- preps[[key]]
    ranks <- gsa_draw_ranks(prep, inputs)
    draws <- coefficient_draws(prep$model)
    rows <- todo[todo$structure == s, , drop = FALSE]
    for (start in seq(1L, nrow(rows), by = chunk)) {
      part <- rows[start:min(start + chunk - 1L, nrow(rows)), , drop = FALSE]
      t0 <- Sys.time()
      runs <- lapply(seq_len(nrow(part)), function(k) {
        r <- as.list(part[k, ])
        r$beta <- draws[gsa_draw_index(ranks, r$u_beta), ]
        r <- gsa_augment(r, inputs)
        gsa_resolve(r, inputs)
      })
      res <- gsa_project(prep, runs, inputs, keep_countries = FALSE, keep_components = TRUE)
      dir.create(GSA_TP_DIR, showWarnings = FALSE, recursive = TRUE)
      worst <- 0
      for (k in seq_len(nrow(part))) {
        stored <- readRDS(gsa_row_file(part$id[k]))$global
        check <- max(vapply(names(stored), function(p) max(abs(stored[[p]][, "total"] - res$global[[p]]$total[, k])), 0))
        worst <- max(worst, check)
        saveRDS(list(id = part$id[k], check = check,
                     T = lapply(res$countries_T, function(p) p[, , k]),
                     P = lapply(res$countries_P, function(p) p[, , k])), gsa_tp_file(part$id[k]))
      }
      if (verbose) message(sprintf("%s: rows %d-%d of %d (%.1f s; largest difference from the store %.1e)",
                                   prep$spec$label, start, start + nrow(part) - 1L, nrow(rows),
                                   as.numeric(difftime(Sys.time(), t0, units = "secs")), worst))
    }
  }
}

# Projects the rows of `sample` not yet in the store, setting by setting, in
# chunks of `chunk` rows; returns the ids projected. `preps`: gsa_prepare() by
# setting (built when missing).
gsa_run_rows <- function(sample, inputs, preps = list(), chunk = 64L, verbose = TRUE) {
  todo <- sample[!file.exists(gsa_row_file(sample$id)), , drop = FALSE]
  done <- integer(0)
  for (s in unique(todo$structure)) {
    key <- as.character(s)
    if (is.null(preps[[key]])) preps[[key]] <- gsa_prepare(spec_of(s))
    prep <- preps[[key]]
    ranks <- gsa_draw_ranks(prep, inputs)
    draws <- coefficient_draws(prep$model)
    rows <- todo[todo$structure == s, , drop = FALSE]
    for (start in seq(1L, nrow(rows), by = chunk)) {
      part <- rows[start:min(start + chunk - 1L, nrow(rows)), , drop = FALSE]
      t0 <- Sys.time()
      runs <- lapply(seq_len(nrow(part)), function(k) {
        r <- as.list(part[k, ])
        r$beta <- draws[gsa_draw_index(ranks, r$u_beta), ]
        r <- gsa_augment(r, inputs)
        gsa_resolve(r, inputs)
      })
      res <- gsa_project(prep, runs, inputs, keep_components = TRUE)
      world <- lapply(prep$gdp, colSums)
      dir.create(GSA_RUN_DIR, showWarnings = FALSE, recursive = TRUE)
      for (k in seq_len(nrow(part))) {
        out <- list(row = part[k, ], setting = prep$spec$label,
                    draw = gsa_draw_index(ranks, part$u_beta[k]),
                    global = lapply(res$global, function(p) sapply(p, function(z) z[, k])),
                    countries = lapply(res$countries, function(p) p[, , k]),
                    masked = res$masked[k], peak_masked = res$peak_masked[k], injection = res$injection[k],
                    noise_T = res$noise_T[k], noise_P = res$noise_P[k],
                    member_proxy = inputs$fair$proxy[[part$member[k]]],
                    cmip6_T = inputs$cmip6$t_global[[part$cmip6[k]]], cmip6_P = inputs$cmip6$p_global[[part$cmip6[k]]],
                    world_gdp = runs[[k]]$world_gdp %||% world[[res$ssp[k]]],
                    rff = runs[[k]]$rff_info, tau = runs[[k]]$tau)
        saveRDS(out, gsa_row_file(part$id[k]))
        # The T / P split in the same pass (runs_tp/, as gsa_run_components(),
        # which is then not needed; check 0: the same run).
        dir.create(GSA_TP_DIR, showWarnings = FALSE, recursive = TRUE)
        saveRDS(list(id = part$id[k], check = 0,
                     T = lapply(res$countries_T, function(p) p[, , k]),
                     P = lapply(res$countries_P, function(p) p[, , k])), gsa_tp_file(part$id[k]))
      }
      done <- c(done, part$id)
      if (verbose) message(sprintf("%s: rows %d-%d of %d (%.1f s, %.2f s a run)", prep$spec$label, start,
                                   start + nrow(part) - 1L, nrow(rows),
                                   as.numeric(difftime(Sys.time(), t0, units = "secs")),
                                   as.numeric(difftime(Sys.time(), t0, units = "secs")) / nrow(part)))
    }
  }
  invisible(done)
}

# Ramsey discounting (2026-12-12, user decision; replaces the constant rate
# delta U[0.5%, 7.5%]): r_t = ptp + eta g_t, ptp (pure time preference)
# U[0, 3%] in delta's column of the sample, eta (elasticity of marginal
# utility) U[0.5, 3] appended last; independent (exploration space, pairs not
# constrained to observed rates). g_t: the log growth of the run's BASELINE
# world GDP per capita (before climate impacts; RFF: the draw's world GDP /
# population, log-linear between the 5-year points; SSP: the SSP's (extended
# after 2100), world GDP / world population with population = GDP / GDP per
# capita by country). Discount factor D(t) = exp(-sum_{s=2026..t} r_s),
# D(2025) = 1; to T: D(t) / D(T). No floor on r_t (low or negative growth
# gives rates near or below ptp).
.gsa_disc <- new.env()
gsa_baseline_key <- function(row) {
  if (GSA_ECON == "rff") paste0("rff_", gsa_rff_draw(row$u_rff)) else SCEN$ssp$of_scenario[[row$scenario]]
}
# World GDP per capita log growth by key (keys x years PROJECTION_FROM..
# PROJECTION_TO, first year NA), cached in baseline_growth.rds (the keys of
# the store's sample).
gsa_baseline_growth <- function(file = file.path(GSA_DIR, "baseline_growth.rds")) {
  if (!is.null(.gsa_disc$growth)) return(.gsa_disc$growth)
  if (!file.exists(file)) {
    years <- seq(PROJECTION_FROM, PROJECTION_TO)
    pc <- if (GSA_ECON == "rff") {
      draws <- sort(unique(gsa_rff_draw(readRDS(file.path(GSA_DIR, "sample.rds"))$u_rff)))
      m <- t(vapply(draws, function(s) {
        d <- as.data.frame(arrow::read_feather(file.path(RFF_DIR, "pop_income", sprintf("rffsp_pop_income_run_%d.feather", s))))
        w <- stats::aggregate(cbind(GDP, Pop) ~ Year, d, sum)
        exp(stats::approx(w$Year, log(w$GDP / w$Pop), xout = years)$y)
      }, numeric(length(years))))
      rownames(m) <- paste0("rff_", draws)
      m
    } else {
      g <- SCEN$ssp$gdp
      p <- SCEN$ssp$gdppc
      d <- merge(g, p, by = c("ssp", "iso3", "year"))
      d <- d[d$year %in% years & d$gdppc > 0, ]
      w <- stats::aggregate(cbind(gdp = gdp, pop = gdp / gdppc) ~ ssp + year, d, sum)
      m <- tapply(w$gdp / w$pop, list(w$ssp, w$year), sum)
      m[, as.character(years), drop = FALSE]
    }
    stopifnot(all(is.finite(pc)), all(pc > 0))
    colnames(pc) <- years
    g <- cbind(NA_real_, log(pc[, -1, drop = FALSE] / pc[, -ncol(pc), drop = FALSE]))
    dimnames(g) <- dimnames(pc)
    saveRDS(g, file)
  }
  .gsa_disc$growth <- readRDS(file)
}
# Baseline world population by key (keys x years PROJECTION_FROM..
# PROJECTION_TO; RFF: the draw's, log-linear between the 5-year points; SSP:
# sum of GDP / GDP per capita by country), cached in baseline_pop.rds. For
# per-capita outputs of the projected paths (termination_gsa_recession.R).
gsa_baseline_pop <- function(file = file.path(GSA_DIR, "baseline_pop.rds")) {
  if (!is.null(.gsa_disc$pop)) return(.gsa_disc$pop)
  if (!file.exists(file)) {
    years <- seq(PROJECTION_FROM, PROJECTION_TO)
    pop <- if (GSA_ECON == "rff") {
      draws <- sort(unique(gsa_rff_draw(readRDS(file.path(GSA_DIR, "sample.rds"))$u_rff)))
      m <- t(vapply(draws, function(s) {
        d <- as.data.frame(arrow::read_feather(file.path(RFF_DIR, "pop_income", sprintf("rffsp_pop_income_run_%d.feather", s))))
        w <- stats::aggregate(Pop ~ Year, d, sum)
        exp(stats::approx(w$Year, log(w$Pop), xout = years)$y)
      }, numeric(length(years))))
      rownames(m) <- paste0("rff_", draws)
      m
    } else {
      d <- merge(SCEN$ssp$gdp, SCEN$ssp$gdppc, by = c("ssp", "iso3", "year"))
      d <- d[d$year %in% years & d$gdppc > 0, ]
      w <- stats::aggregate(cbind(pop = gdp / gdppc) ~ ssp + year, d, sum)
      tapply(w$pop, list(w$ssp, w$year), sum)[, as.character(years), drop = FALSE]
    }
    stopifnot(all(is.finite(pop)), all(pop > 0))
    colnames(pop) <- years
    saveRDS(pop, file)
  }
  .gsa_disc$pop <- readRDS(file)
}
# The discount factors D(t) (named by year, PROJECTION_FROM..PROJECTION_TO) of
# a row (a sample row or a stored run's r$row); ptp and eta from the row or,
# for rows stored before the change, from the store's sample by id.
gsa_row_discount <- function(row) {
  if (is.null(row$ptp) || is.null(row$eta)) {
    if (is.null(.gsa_disc$sample)) .gsa_disc$sample <- readRDS(file.path(GSA_DIR, "sample.rds"))
    s <- .gsa_disc$sample[match(row$id, .gsa_disc$sample$id), ]
    stopifnot(nrow(s) == 1L, !is.null(s$ptp), !is.null(s$eta))
    row$ptp <- s$ptp
    row$eta <- s$eta
    row$u_rff <- row$u_rff %||% s$u_rff
    row$scenario <- row$scenario %||% s$scenario
  }
  g <- gsa_baseline_growth()[gsa_baseline_key(row), ]
  r <- row$ptp + row$eta * g
  r[1] <- 0
  stats::setNames(exp(-cumsum(r)), names(g))
}

# Per-run summary of the impacts by region and path (2026-12-13): everything
# the country / world impact figures need, so they read one file instead of
# every run's T / P split. run_summary.rds: an array runs x regions x
# quantities (dimnames: id, the countries of runs_tp + WLD, the quantities),
# with attribute "years" (2025-H). Regions: the countries (effects from
# runs_tp, GDP from the run's RFF draw or SSP, gsa_country_gdp()) and WLD
# (the run's global path and world GDP). With D(t) the run's Ramsey discount
# factors (gsa_row_discount()), w = D / sum(D), Y(t) the undamaged GDP and,
# on path p (never, sustained, terminated), e_p(t) the T, P or total effect
# (% of GDP; total = T + P in log points; WLD: the global path's columns):
#   gdp2025      Y(2025);
#   D_base       sum_t D(t) Y(t)   (million 2011 USD PPP, discounted to 2025);
#   D_<p>        sum_t D(t) Y(t) (1 + e_total,p(t) / 100): the path's own GDP;
#   mT_<p>, mP_<p>, mTot_<p>
#                100 sum_t w(t) log(1 + e(t) / 100): discounted mean, % (log
#                points), as pimpact_countries.rds / pimpact_term.rds.
# Built for the rows of the store's sample that it lacks (runs ordered by
# RFF draw, so each draw's GDP is built once in a row).
GSA_SUMMARY_PATHS <- c("never", "sustained", "terminated")
GSA_SUMMARY_Q <- c("gdp2025", "D_base", paste0("D_", GSA_SUMMARY_PATHS),
                   as.vector(outer(c("mT_", "mP_", "mTot_"), GSA_SUMMARY_PATHS, paste0)))
gsa_run_summary_one <- function(row) {
  tp <- readRDS(gsa_tp_file(row$id))
  r <- readRDS(gsa_row_file(row$id))
  years <- colnames(tp$P$never)
  disc <- unname(gsa_row_discount(row)[years])
  stopifnot(all(is.finite(disc)), identical(names(r$world_gdp), years))
  w <- disc / sum(disc)
  lg <- function(x) log1p(x / 100)
  gdp <- gsa_country_gdp(row)
  iso <- rownames(tp$P$never)
  G <- matrix(NA_real_, length(iso), length(years), dimnames = list(iso, years))
  have <- intersect(iso, rownames(gdp))
  G[have, ] <- gdp[have, years]
  out <- matrix(NA_real_, length(iso) + 1L, length(GSA_SUMMARY_Q), dimnames = list(c(iso, "WLD"), GSA_SUMMARY_Q))
  Y <- r$world_gdp
  out[, "gdp2025"] <- c(G[, "2025"], Y[["2025"]])
  out[, "D_base"] <- c(drop(G %*% disc), sum(disc * Y))
  for (p in GSA_SUMMARY_PATHS) {
    lT <- lg(tp$T[[p]]); lP <- lg(tp$P[[p]])
    g <- r$global[[p]][years, , drop = FALSE]
    out[, paste0("D_", p)] <- c(drop((G * exp(lT + lP)) %*% disc), sum(disc * Y * (1 + g[, "total"] / 100)))
    out[, paste0("mT_", p)] <- 100 * c(drop(lT %*% w), sum(w * lg(g[, "T"])))
    out[, paste0("mP_", p)] <- 100 * c(drop(lP %*% w), sum(w * lg(g[, "P"])))
    out[, paste0("mTot_", p)] <- 100 * c(drop((lT + lP) %*% w), sum(w * lg(g[, "total"])))
  }
  out
}
gsa_run_summary <- function(sample = readRDS(file.path(GSA_DIR, "sample.rds")),
                            file = file.path(GSA_DIR, "run_summary.rds"), verbose = TRUE) {
  old <- if (file.exists(file)) readRDS(file) else NULL
  ids <- as.character(sample$id)
  todo <- sample[!ids %in% dimnames(old)[[1]], , drop = FALSE]
  if (nrow(todo)) {
    stopifnot(all(file.exists(gsa_tp_file(todo$id))), all(file.exists(gsa_row_file(todo$id))))
    key <- if (GSA_ECON == "rff") gsa_rff_draw(todo$u_rff) else todo$scenario
    todo <- todo[order(key, todo$id), , drop = FALSE]
    t0 <- Sys.time()
    parts <- lapply(seq_len(nrow(todo)), function(k) {
      if (verbose && k %% 1000L == 0L)
        message(sprintf("run summary: %d / %d (%.1f min)", k, nrow(todo), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
      gsa_run_summary_one(todo[k, ])
    })
    regions <- rownames(parts[[1]])
    stopifnot(all(vapply(parts, function(m) identical(rownames(m), regions), TRUE)))
    new <- array(unlist(lapply(parts, as.vector)), c(length(regions), length(GSA_SUMMARY_Q), length(parts)))
    new <- aperm(new, c(3, 1, 2))
    dimnames(new) <- list(as.character(todo$id), regions, GSA_SUMMARY_Q)
    if (!is.null(old)) {
      stopifnot(identical(dimnames(old)[-1], dimnames(new)[-1]))
      all_ids <- c(dimnames(old)[[1]], dimnames(new)[[1]])
      comb <- array(NA_real_, c(length(all_ids), dim(new)[2:3]), list(all_ids, regions, GSA_SUMMARY_Q))
      comb[dimnames(old)[[1]], , ] <- old
      comb[dimnames(new)[[1]], , ] <- new
      new <- comb
    }
    attr(new, "years") <- c(PROJECTION_FROM, GSA_HORIZON)
    saveRDS(new, file)
    old <- new
  }
  old[ids, , , drop = FALSE]
}

# Outputs of a stored row (`r`: readRDS(gsa_row_file(id))), over the
# GSA_WINDOW years from the termination T, with the row's Ramsey discount
# factors (gsa_row_discount(); disc = 1: undiscounted):
#   npv_present   GDP lost to the termination (terminated vs sustained),
#                 discounted to 2025, % of the discounted world GDP 2025 to
#                 the horizon (zero without a termination);
#   npv_at_T      the same over the window discounted to T, % of the window's
#                 discounted GDP (the severity, given it happens);
#   growth_fall   largest fall of world GDP growth (pp a year);
#   rebound       terminated vs never deployed, as npv_at_T (positive: below
#                 never deploying).
gsa_outputs <- function(r, disc = NULL) {
  years <- as.integer(names(r$world_gdp))
  T0 <- r$row$termination
  # No termination (hazard design): zero present cost, the conditional
  # outputs undefined.
  if (is.na(T0)) {
    return(data.frame(id = r$row$id, npv_present = 0, npv_at_T = NA_real_, growth_fall = NA_real_,
                      rebound = NA_real_, masked = NA_real_, injection = NA_real_))
  }
  win <- years >= T0 & years < T0 + GSA_WINDOW
  gdp <- r$world_gdp
  level <- function(p) gdp * (1 + r$global[[p]][, "total"] / 100)
  sus <- level("sustained")
  ter <- level("terminated")
  nev <- level("never")
  disc <- disc %||% gsa_row_discount(r$row)
  d0 <- if (length(disc) == 1L) rep(disc, length(years)) else unname(disc[as.character(years)])
  stopifnot(length(d0) == length(years), all(is.finite(d0)))
  dT <- d0 / d0[years == T0]
  growth <- function(x) c(NA, 100 * (x[-1] / x[-length(x)] - 1))
  data.frame(id = r$row$id,
             npv_present = 100 * sum(((sus - ter) * d0)[win]) / sum(gdp * d0),
             npv_at_T = 100 * sum(((sus - ter) * dT)[win]) / sum((gdp * dT)[win]),
             growth_fall = max((growth(sus) - growth(ter))[win], na.rm = TRUE),
             rebound = 100 * sum(((nev - ter) * dT)[win]) / sum((gdp * dT)[win]),
             masked = r$masked, injection = r$injection)
}

# Shared pieces of the analyses (termination_gsa_analyze.R, termination_gsa_pshare.R)
# Dummy inputs, independent of the outputs: the estimator's noise floor for
# each kind of class gsaot builds (a double: M quantile classes; an integer or
# factor: a class per level).
gsa_dummies <- function(n, seed = 20261209L) {
  with_seed(seed, data.frame(dummy = stats::runif(n), dummy_4 = sample.int(4L, n, TRUE),
                             dummy_7 = sample.int(7L, n, TRUE), dummy_27 = sample.int(27L, n, TRUE), dummy_2 = sample.int(2L, n, TRUE),
                             dummy_8 = sample.int(8L, n, TRUE)))
}
GSA_DUMMY_OF <- c(scenario = "dummy_7", structure = if (length(GSA_SETTINGS) == 8L) "dummy_8" else "dummy_4", cmip6 = "dummy_27", terminated = "dummy_2")
gsa_dummy_of <- function(input) ifelse(input %in% names(GSA_DUMMY_OF), GSA_DUMMY_OF[input], "dummy")
GSA_SCENARIO_ORDER <- c("ssp119", "ssp126", "ssp434", "ssp245", "ssp460", "ssp370", "ssp585")
GSA_LABELS <- c(scenario = "Forcing scenario (SSP-RCP)", sensitivity = "Climate sensitivity (FaIR member)",
                tau = "Rebound time", termination = "Termination year", hazard = "Termination hazard", terminated = "Termination occurs (yes/no)", masked = "Warming masked at T (mediator)",
                structure = "Impact function: structure", u_beta = "Impact function: T severity (draw quantile)",
                u_beta_P = "Impact function: P severity (of the draw)",
                cmip6 = "Downscaling: CMIP6 model", cider_w = "SAI pattern: CESM vs UKESM",
                north = "Deployment: north share",
                rate = if (GSA_COUPLING == "warming") "Deployment: share disposition (u_x)" else if (GSA_DEPLOY == "fraction") "Deployment: share of warming removed" else "Deployment: target warming rate",
                rho = "Deployment: response to warming (rho)",
                noise_T = "Natural variability: T", noise_P = "Natural variability: P",
                ptp = "Discounting: pure time preference", eta = "Discounting: elasticity of marginal utility",
                # RFF design: descriptors of the run's RFF-SP draw (one draw,
                # so they are dependent: each index is what knowing it tells).
                cum_co2 = "RFF: cumulative CO2 2020-2300", growth_early = "RFF: GDP pc growth 2020-2100",
                growth_late = "RFF: GDP pc growth 2100-2300", pop_2100 = "RFF: population 2100")
# The table of a gsaot result with bootstrap intervals; `relevant`: the
# interval above its dummy's (gsa_mark_relevant()).
# The index is gsaot's bias-corrected one (res$indices), as the intervals;
# Wasserstein-Bures results keep the total (not its parts).
gsa_indices_table <- function(res, output, transform, subset, m) {
  ci <- res$indices_ci
  if (!is.null(ci$component)) ci <- ci[ci$component == "wass-bures", ]
  data.frame(output = output, transform = transform, subset = subset, M = m, n = NROW(res$y),
             input = ci$input, index = unname(res$indices[ci$input]), original = ci$original,
             low = ci$low.ci, high = ci$high.ci)
}
gsa_mark_relevant <- function(tab) {
  key <- paste(tab$output, tab$transform, tab$subset, tab$M)
  tab$dummy_high <- vapply(seq_len(nrow(tab)), function(i) {
    d <- tab$high[key == key[i] & tab$input == gsa_dummy_of(tab$input[i])]
    if (length(d)) d[1] else NA_real_
  }, 0)
  tab$relevant <- tab$low > tab$dummy_high
  tab
}
# Dot-and-interval chart of the indices (one ink; grey bar: the dummy's upper
# bound), one panel per value of column `facet` (a factor), inputs ordered by
# their largest index.
# `rows`: a column of d whose values make the rows of a facet grid (e.g. the
# raw and the asinh-scaled outputs), with `facet` as its columns.
gsa_plot_indices <- function(d, file, facet, width, height, nrow = 1, rows = NULL) {
  d <- d[d$input %in% names(GSA_LABELS), ]
  ord <- stats::aggregate(index ~ input, d, max)
  d$label <- factor(GSA_LABELS[d$input], GSA_LABELS[ord$input[order(ord$index)]])
  d$facet <- d[[facet]]
  ink <- "#2a5d8f"
  p <- ggplot2::ggplot(d, ggplot2::aes(y = label)) +
    ggplot2::geom_linerange(ggplot2::aes(xmin = 0, xmax = dummy_high), colour = "grey85", linewidth = 3) +
    ggplot2::geom_linerange(ggplot2::aes(xmin = low, xmax = high), colour = ink, linewidth = 0.6) +
    ggplot2::geom_point(ggplot2::aes(x = index, shape = relevant), colour = ink, size = 2) +
    ggplot2::scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), name = NULL,
                                labels = c(`TRUE` = "above its dummy", `FALSE` = "within the noise floor")) +
    (if (is.null(rows)) ggplot2::facet_wrap(~facet, nrow = nrow) else
      ggplot2::facet_grid(stats::as.formula(paste(rows, "~ facet")))) +
    ggplot2::labs(x = "Optimal-transport index (95% bootstrap interval); grey: the dummy's upper bound", y = NULL) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank(),
                   legend.position = "bottom", strip.text = ggplot2::element_text(face = "bold", hjust = 0))
  ggplot2::ggsave(file, p, width = width, height = height, dpi = 200, bg = "white")
  invisible(p)
}
# Compact chart of the asinh indices (from <store>/indices_compact.csv,
# termination_gsa_compact.R): a panel per output (orange: 20-year loss, blue:
# 20-year loss per C masked, as termination_gsa_combined_figures.R). Circles:
# all runs (subset "all"); squares: the runs with a termination (any other
# subset: "terminated", or "masked" for the loss per C, masking >= 0.1 C);
# filled: the interval above its dummy's, empty: within the noise floor.
# Inputs ranked by the mean over the outputs of their all-run index (the
# other subset's where an output has no all-run index). Returns the ggplot.
# (2026-12-11: the present cost and the peak rebound dropped, user decision.)
# `outputs`: the outputs drawn (a panel each); `input_cols`: colours by input
# id (markers and labels of those inputs; the others grey), as the curves of
# termination_gsa_combined_figures.R.
GSA_COMPACT_OUTPUTS <- c(loss20 = "20-year loss after termination\n(undiscounted, % of world GDP in the window)",
                         loss20_per_C = "20-year loss per C of warming masked at termination\n(% of world GDP in the window per C; runs masking >= 0.1 C)",
                         growth_fall10 = "Largest loss of world GDP growth in the 10 years after termination\n(pp a year, terminated vs sustained)",
                         npv_present = "Present cost: 20-year loss discounted to 2025 (Ramsey)\n(% of discounted world GDP 2025-horizon)")
# Categorical slots 2, 1 and 3 of the dataviz reference palette (light mode):
# the 20-year loss keeps its orange.
GSA_COMPACT_COLS <- stats::setNames(c("#f47230", "#257de0", "#00b894", "#6a4ce2"), names(GSA_COMPACT_OUTPUTS))
gsa_plot_compact <- function(tab, outputs = names(GSA_COMPACT_OUTPUTS), input_cols = NULL) {
  d <- tab[tab$input %in% names(GSA_LABELS) & tab$output %in% outputs, ]
  d$set <- ifelse(d$subset == "all", "all", "sub")
  has_all <- unique(d$output[d$set == "all"])
  primary <- d$set == "all" | !d$output %in% has_all
  rank <- stats::aggregate(index ~ input, d[primary, ], mean)
  lev <- GSA_LABELS[rank$input[order(rank$index)]]
  both <- d$output %in% intersect(has_all, unique(d$output[d$set == "sub"]))
  d$y <- match(GSA_LABELS[d$input], lev) + ifelse(both, ifelse(d$set == "all", 0.17, -0.17), 0)
  d$output <- factor(GSA_COMPACT_OUTPUTS[d$output], GSA_COMPACT_OUTPUTS)
  key <- c("all TRUE" = "All runs: above its dummy", "all FALSE" = "All runs: within the noise floor",
           "sub TRUE" = "Runs with a termination: above its dummy",
           "sub FALSE" = "Runs with a termination: within the noise floor")
  d$mark <- factor(key[paste(d$set, as.logical(d$relevant))], key)
  # Colour: the output's; with input_cols (named by input), the inputs' (other
  # inputs grey), their labels in the same colour.
  d$col_key <- if (is.null(input_cols)) as.character(d$output) else ifelse(d$input %in% names(input_cols), d$input, "other")
  cols <- if (is.null(input_cols)) stats::setNames(GSA_COMPACT_COLS[names(GSA_COMPACT_OUTPUTS)], GSA_COMPACT_OUTPUTS) else
    c(input_cols, other = "grey45")
  lab_cols <- if (is.null(input_cols)) "grey30" else
    ifelse(names(lev) %in% names(input_cols), input_cols[names(lev)], "grey30")
  ggplot2::ggplot(d, ggplot2::aes(y = y, colour = col_key)) +
    ggplot2::geom_linerange(ggplot2::aes(xmin = low, xmax = high), linewidth = 0.55) +
    ggplot2::geom_point(ggplot2::aes(x = index, shape = mark), size = 1.9, fill = "white", stroke = 0.8) +
    ggplot2::facet_wrap(~output, nrow = 1, scales = "free_x") +
    ggplot2::scale_colour_manual(values = cols, guide = "none") +
    ggplot2::scale_shape_manual(values = stats::setNames(c(16, 21, 15, 22), key), name = NULL, drop = TRUE) +
    ggplot2::guides(shape = ggplot2::guide_legend(nrow = 2, byrow = TRUE)) +
    ggplot2::scale_y_continuous(breaks = seq_along(lev), labels = lev, expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.02, 0.04))) +
    ggplot2::labs(x = "Optimal-transport index, asinh-scaled output (95% bootstrap interval; own scale per panel)",
                  y = NULL) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank(),
                   legend.position = "bottom", legend.justification = "left",
                   strip.text = ggplot2::element_text(face = "bold", hjust = 0),
                   plot.caption = ggplot2::element_text(hjust = 0, colour = "grey35"),
                   panel.spacing.x = ggplot2::unit(1.2, "lines"),
                   axis.text.y = ggplot2::element_text(colour = lab_cols, face = if (is.null(input_cols)) "plain" else
                     ifelse(names(lev) %in% names(input_cols), "bold", "plain")))
}
