# GDP losses of the climate-change scenarios of build_scenarios.R for every
# country of a setting's panel, under the setting's model (R/response.R).
#
# Each country's anomaly path is the forced signal only (no year-to-year
# variability): the global temperature path (median of the FaIR ensemble) less
# its mean over the panel's horizon, times the country's CMIP6 pattern (T: the
# median slope; P: the median relative slope times the country's long-run P).
# The deviations, their baselines (horizon or trailing 20 / 30 years, with the
# history of the global path before 2025) and the SD follow the setting's
# options, as in the GDP paths of a shift; with the NRK filter the deviation is
# the innovation the anomalies add (lags from the history before 2025). The long-run characteristics of the
# interactions are the country's (fixed) or, with a trailing baseline, follow
# it: the long-run climate shifts with the trailing mean of the anomalies, and
# income and the agricultural share are the trailing means of the country's
# own historical series continued with the SSP of the scenario (the SSP's
# relative change from the last historical year, chained onto it); for a model
# estimated with trailing income (and share), over the window it was estimated
# with, also with the horizon baseline.
# Losses accumulate from PROJECTION_FROM (the counterfactual: no deviation from
# then on), in % of the GDP without climate change; the global loss is the
# average of the countries' losses weighted by the SSP's GDP of each year. Its
# 95% CI comes from draws of the coefficients, the same draws for every country.
#
# Optionally the anomalies also carry natural variability: each country's
# detrended historical T and P (build_models.R), resampled by year, added to
# the forced signal from the first year of the history (PROJECTION_FROM - 31)
# and to the counterfactual (no warming: the noise alone), the same noise path
# in both; the loss is the difference. Years are resampled independently for
# each country, jointly for all countries (the same calendar year everywhere:
# the spatial correlation of T and P kept), or jointly in blocks of
# consecutive years (also their persistence). The estimate is the mean loss
# over the noise paths at the estimated coefficients; the 95% CI pairs each
# path with a draw of the coefficients (both uncertainties), and the
# variability range is that of the paths at the estimated coefficients.

PROJECTION_FROM <- 2025L
PROJECTION_TO <- 2100L
# Draws of the coefficients for the CI of the global loss (the first of the
# model's draws of coefficient_draws()).
N_PROJECTION_DRAWS <- 1000L

# Global warming with geoengineering: the background path `background` (named
# by year) until PROJECTION_FROM; from then on, with `mode`
#   "level"  held at `target` C (or the background where it is lower; 0 is the
#            preindustrial climate): S(t) = min(B(t), target);
#   "rate"   rising by at most `target` C per decade (or following the
#            background where it is lower; 0 stops warming at the level of the
#            year before PROJECTION_FROM): S(t) = min(B(t), S(t-1) + target / 10).
# From the termination year `termination` (NULL: never) the gap to the
# background closes with characteristic time `tau`:
#   G(t) = B(t) - max(B(T) - S(T), 0) exp(-(t - T) / tau).
termination_path <- function(background, target, termination = NULL, tau = 4, mode = "level") {
  stopifnot(mode %in% c("level", "rate"), is.finite(target), target >= 0)
  years <- as.integer(names(background))
  sustained <- background
  geo <- which(years >= PROJECTION_FROM)
  if (mode == "level") {
    sustained[geo] <- pmin(background[geo], target)
  } else {
    for (i in geo) sustained[[i]] <- min(background[[i]], sustained[[i - 1L]] + target / 10)
  }
  if (is.null(termination)) return(sustained)
  out <- sustained
  at <- as.character(termination)
  gap <- max(background[[at]] - sustained[[at]], 0)
  after <- years >= termination
  out[after] <- background[after] - gap * exp(-(years[after] - termination) / tau)
  out
}
# The limit of geoengineering in words: "held at 1.5 C", "warming at most 0.1 C
# per decade".
geo_target_text <- function(mode, target) {
  if (mode == "rate") sprintf("warming at most %g C per decade", target) else sprintf("held at %g C", target)
}

# Regional patterns of geoengineering by injection latitude (CIDER) -----------
# `cider`: build_cider.R. With injection fractions `fractions` (named by
# latitude, any non-negative numbers: scaled to sum to one) in model `model`,
# the cooling of each latitude per Tg SO2/yr e_l gives its share of the
# global cooling, s_l = f_l e_l / sum f e, and the injection a degree of
# global cooling takes (linear: no saturation of the aerosol), 1 / sum f e
# Tg SO2/yr. A country's change per C of global SAI T change:
#   t_sai = sum_l s_l t_l,   p_sai = sum_l s_l (dP/dT)_l p_rel_l
# (t_l: its T per C of global T; p_rel_l: its relative P per mm/d of global
# P; (dP/dT)_l: global mm/d per C of latitude l), under the pattern weight
# `weight` (population or area).
#
# `model` "mean": the mean over the models of their mixes (each with its own
# shares and patterns): the countries' t_sai and p_sai, the shares and the
# injection per C (countries in every model only).
cider_mix <- function(cider, model, fractions, weight = "population") {
  if (model == "mean") {
    mixes <- lapply(names(cider$models), function(m) cider_mix(cider, m, fractions, weight))
    iso <- Reduce(intersect, lapply(mixes, function(x) x$pattern$iso3))
    mean_of <- function(col) rowMeans(sapply(mixes, function(x) x$pattern[[col]][match(iso, x$pattern$iso3)]))
    return(list(pattern = data.frame(iso3 = iso, t_sai = mean_of("t_sai"), p_sai = mean_of("p_sai")),
                fractions = mixes[[1]]$fractions,
                shares = Reduce(`+`, lapply(mixes, `[[`, "shares")) / length(mixes),
                tg_per_c = mean(vapply(mixes, `[[`, 0, "tg_per_c"))))
  }
  e <- cider$efficiency[cider$efficiency$model == model, ]
  f <- fractions[e$lat]
  f[!is.finite(f) | f < 0] <- 0
  if (!(sum(f) > 0)) stop("The injection fractions must have a positive sum.")
  f <- stats::setNames(f / sum(f), e$lat)
  cooling <- f * e$cooling_per_tg
  share <- stats::setNames(cooling / sum(cooling), e$lat)
  dp <- stats::setNames(e$dp_per_dt, e$lat)
  p <- cider$pattern[[weight]]
  p <- p[p$model == model & p$source %in% e$lat, ]
  t_sai <- tapply(p$t * share[p$source], p$iso3, sum)
  p_sai <- tapply(p$p_rel * (share * dp)[p$source], p$iso3, sum)
  list(pattern = data.frame(iso3 = names(t_sai), t_sai = as.numeric(t_sai),
                            p_sai = as.numeric(p_sai[names(t_sai)])),
       fractions = f, shares = share, tg_per_c = 1 / sum(cooling))
}

# Efficacy of geoengineering in the residual vector model ----------------------
# Belaia, Moreno-Cruz and Keith (2021, Clim. Change Econ. 12, 2150008), after
# Moreno-Cruz, Ricke and Keith (2012): with climate linear in the forcings and
# damages quadratic in the climate, the damage with geoengineering over the
# damage without it is
#   E(g) = 1 + kappa^2 g^2 - 2 kappa g cos(theta),
# g the geoengineering relative to the warming, theta the angle between the
# climate responses to the two in the space of the impact-relevant variables
# and kappa the ratio of their lengths (1 in the paper). The minimum is
# sin^2(theta), at g* = cos(theta) / kappa.
#
# sai_efficacy() measures E(g) with the setting's own projection: with the
# CIDER mix `fractions` of `cider_model` (cider_mix(), pattern weight `weight`;
# NULL: the model's), the warming G = B - g (B - ref) from PROJECTION_FROM on
# (B: the scenario's median warming; ref: its mean over the model's horizon,
# the zero of the losses, so g = 1 restores the horizon climate, not the
# preindustrial one), each country's change (t_slope - g t_sai)(B - ref) in T
# and likewise in P (project_setting(sai =)). The damage D(g) (% of GDP,
# positive a loss) of each component (total, T only, P only) at each year of
# `at`: the global loss in that year (`metric` "level") or the discounted sum of
# the lost GDP from PROJECTION_FROM to it over that of the GDP (`metric` "npv",
# `rate` a year). E(g) = D(g) / D(0), at the estimate and at each coefficient
# draw (the same draws at every g; `draws`).
#
# The loss is not quadratic (linear T arms; moderators; growth effects), so
# theta and kappa are not constants. Returned:
#   curve        each g evaluated (the grid `g`, plus the points of the search
#                for g* when `refine`) x `at` x component: warming (B - ref in
#                that year, C), damage, E and its 2.5-97.5% over the draws,
#                theta_local: the angle the fitted kappa gives E(g) at that g,
#                acos((1 + kappa^2 g^2 - E) / (2 kappa g)), NA outside [-1, 1]
#                (constant if E is a parabola);
#   fit          by `at` x component: the RVM fitted to the grid by least
#                squares (E - 1 = b g^2 - 2 a g; kappa = sqrt(b), cos(theta) =
#                a / kappa; theta = 0 and kappa refitted when a / kappa > 1;
#                NA when b <= 0, E not convex), its rmse; the optimum over the
#                evaluated g: g_star, E_min, theta_eff = asin(sqrt(E_min)) (the
#                angle with the same minimum, whatever the shape), with their
#                2.5-97.5% over the draws; `flag`: why a value is missing;
#   homogeneity  sai_homogeneity() of the curve: does E depend on g only (as in
#                the paper), or on the warming level too (the years of `at`)?
#   belaia       the total component's angle and kappa, for E(kappa G / C) in
#                the paper's damage function (its impact term I is not here);
#   meta         the settings, the mix (shares, tg_per_c: Tg SO2/yr per C of
#                cooling), countries, coverage, countries without a CIDER
#                pattern (sai_fallback).
SAI_EFFICACY_COMPONENTS <- c(total = "loss", T = "loss_T", P = "loss_P")

sai_efficacy <- function(spec, scen_data, scenario, cider, cider_model = "mean",
                         fractions = c(`30N` = 0.25, `15N` = 0.25, `15S` = 0.25, `30S` = 0.25),
                         weight = NULL, g = seq(0, 1.5, by = 0.1), at = c(2050L, 2100L),
                         metric = "level", rate = 0.03, ssp = NULL, region = NULL, no_gains = FALSE,
                         draws = TRUE, refine = TRUE, tol = 0.01, verbose = TRUE) {
  stopifnot(metric %in% c("level", "npv"), all(is.finite(g)), all(g >= 0))
  grid <- sort(unique(c(0, g)))
  at <- as.integer(at)
  stopifnot(all(at >= PROJECTION_FROM & at <= PROJECTION_TO))
  model <- spec$model
  weight <- weight %||% model$weight %||% "population"
  mix <- cider_mix(cider, cider_model, fractions, weight)
  bg <- scen_data$gmt[scen_data$gmt$scenario == scenario, ]
  background <- stats::setNames(bg$median, bg$year)
  horizon <- model$horizon %||% c(1970L, 2023L)
  reference <- mean(background[as.character(seq(horizon[[1]], horizon[[2]]))])
  on <- as.integer(names(background)) >= PROJECTION_FROM
  years <- seq(PROJECTION_FROM, PROJECTION_TO)
  warming <- stats::setNames(unname(background[as.character(at)]) - reference, at)
  components <- names(SAI_EFFICACY_COMPONENTS)

  # The damage (% of GDP, positive a loss) at each year of `at` of global losses
  # `x` (by year; a vector, or years x draws).
  damage_at <- function(x, gdp) {
    x <- as.matrix(x)
    t(vapply(at, function(a) {
      if (metric == "level") return(-x[years == a, ])
      k <- years <= a
      d <- gdp[k] * (1 + rate)^-(years[k] - PROJECTION_FROM)
      -colSums(d * x[k, , drop = FALSE]) / sum(d)
    }, numeric(ncol(x))))
  }
  evaluated <- list()
  last <- NULL
  evaluate <- function(gi) {
    key <- sprintf("%.8f", gi)
    if (!is.null(evaluated[[key]])) return(invisible(evaluated[[key]]))
    if (verbose) message(sprintf("  g = %.3f", gi))
    gmt <- background
    gmt[on] <- background[on] - gi * (background[on] - reference)
    r <- project_setting(spec, scen_data, scenario, ssp, gmt = gmt, no_gains = no_gains, region = region,
                         sai = list(pattern = mix$pattern, background = background), keep_draws = draws)
    gdp <- unname(r$world_gdp)
    out <- list(g = gi,
                point = lapply(SAI_EFFICACY_COMPONENTS, function(k) drop(damage_at(r$global_by[[k]]$estimate, gdp))),
                draws = if (draws) lapply(SAI_EFFICACY_COMPONENTS, function(k) damage_at(r$draws[[k]], gdp)))
    evaluated[[key]] <<- out
    last <<- r
    invisible(out)
  }
  for (gi in grid) evaluate(gi)
  E_of <- function(e, comp, j) {
    d0 <- evaluated[[sprintf("%.8f", 0)]]$point[[comp]][[j]]
    if (!(d0 > 0)) NA_real_ else e$point[[comp]][[j]] / d0
  }
  # The search for g* of the total at each year: between the grid neighbours
  # of the grid minimum.
  if (refine) {
    for (j in seq_along(at)) {
      E_grid <- vapply(grid, function(gi) E_of(evaluated[[sprintf("%.8f", gi)]], "total", j), 0)
      if (!all(is.finite(E_grid))) next
      i <- which.min(E_grid)
      if (i == 1L || i == length(grid)) next
      stats::optimize(function(gi) E_of(evaluate(gi), "total", j),
                      c(grid[[i - 1L]], grid[[i + 1L]]), tol = tol)
    }
  }
  ev <- evaluated[order(vapply(evaluated, `[[`, 0, "g"))]
  gs <- vapply(ev, `[[`, 0, "g")
  on_grid <- gs %in% grid
  base <- evaluated[[sprintf("%.8f", 0)]]

  # E at each draw: g x draws, for year j and component comp.
  E_draws <- function(comp, j) {
    d0 <- base$draws[[comp]][j, ]
    d0[!(d0 > 0)] <- NA
    t(vapply(ev, function(e) e$draws[[comp]][j, ] / d0, numeric(length(d0))))
  }
  q <- function(x, p) if (all(!is.finite(x))) NA_real_ else stats::quantile(x, p, names = FALSE, na.rm = TRUE)
  angle <- function(E) ifelse(is.finite(E) & E >= 0, 180 / pi * asin(sqrt(pmin(E, 1))), NA_real_)
  # The RVM by least squares on the grid points.
  rvm_fit <- function(gg, E) {
    ok <- is.finite(E)
    gg <- gg[ok]; E <- E[ok]
    if (length(gg) < 3L) return(list(kappa = NA_real_, theta = NA_real_, rmse = NA_real_, flag = "too few points"))
    X <- cbind(gg^2, -2 * gg)
    co <- stats::lm.fit(X, E - 1)$coefficients
    b <- co[[1]]; a <- co[[2]]
    if (!is.finite(b) || b <= 0) {
      return(list(kappa = NA_real_, theta = NA_real_, rmse = NA_real_, flag = "E(g) not convex: no RVM parabola"))
    }
    kappa <- sqrt(b)
    cos_theta <- a / kappa
    flag <- NA_character_
    if (cos_theta > 1) {
      kappa <- stats::optimize(function(k) sum((E - (1 - k * gg)^2)^2), c(0, 10))$minimum
      cos_theta <- 1
      flag <- "theta at its bound 0 (E(g) reaches below a perfect parabola)"
    } else if (cos_theta < -1) {
      cos_theta <- -1
      flag <- "theta at its bound 180"
    }
    fitted <- 1 + kappa^2 * gg^2 - 2 * kappa * gg * cos_theta
    list(kappa = kappa, theta = 180 / pi * acos(cos_theta), rmse = sqrt(mean((E - fitted)^2)), flag = flag)
  }

  curve <- list()
  fit <- list()
  for (comp in components) for (j in seq_along(at)) {
    d0 <- base$point[[comp]][[j]]
    damage <- vapply(ev, function(e) e$point[[comp]][[j]], 0)
    E <- if (d0 > 0) damage / d0 else rep(NA_real_, length(ev))
    Ed <- if (draws) E_draws(comp, j)
    f <- if (d0 > 0) rvm_fit(gs[on_grid], E[on_grid]) else
      list(kappa = NA_real_, theta = NA_real_, rmse = NA_real_, flag = "no damage without geoengineering (D(0) <= 0)")
    cos_local <- (1 + f$kappa^2 * gs^2 - E) / (2 * f$kappa * gs)
    theta_local <- ifelse(gs > 0 & is.finite(cos_local) & abs(cos_local) <= 1, 180 / pi * acos(cos_local), NA_real_)
    curve[[length(curve) + 1L]] <- data.frame(
      component = comp, at = at[[j]], warming = warming[[j]], g = gs, on_grid = on_grid, damage = damage, E = E,
      E_low = if (draws) apply(Ed, 1, q, 0.025) else NA_real_,
      E_high = if (draws) apply(Ed, 1, q, 0.975) else NA_real_,
      theta_local = theta_local)
    # The optimum over the evaluated g (searched for the total only: for T and
    # P the best grid point or search point).
    i <- if (any(is.finite(E))) which.min(E) else NA_integer_
    flag <- f$flag
    E_min <- if (is.na(i)) NA_real_ else E[[i]]
    if (is.finite(E_min) && E_min < 0) flag <- paste(c(na.omit(flag), "E_min < 0: overcooling gains, no angle"), collapse = "; ")
    if (!is.na(i) && i == length(gs)) flag <- paste(c(na.omit(flag), "g* at the top of the grid"), collapse = "; ")
    d_min <- if (draws) apply(Ed, 2, function(x) if (all(!is.finite(x))) NA_real_ else min(x, na.rm = TRUE))
    d_g <- if (draws) apply(Ed, 2, function(x) if (all(!is.finite(x))) NA_real_ else gs[which.min(x)])
    fit[[length(fit) + 1L]] <- data.frame(
      component = comp, at = at[[j]], warming = warming[[j]], damage_0 = d0,
      kappa = f$kappa, theta = f$theta, rmse = f$rmse,
      g_star = if (is.na(i)) NA_real_ else gs[[i]],
      g_star_low = if (draws) q(d_g, 0.025) else NA_real_, g_star_high = if (draws) q(d_g, 0.975) else NA_real_,
      E_min = E_min, theta_eff = angle(E_min),
      # (A draw whose best g brings gains, E_min < 0, counts as angle 0.)
      theta_eff_low = if (draws) angle(pmax(q(d_min, 0.025), 0)) else NA_real_,
      theta_eff_high = if (draws) angle(q(d_min, 0.975)) else NA_real_,
      refined = comp == "total" && refine, flag = if (length(flag)) flag else NA_character_)
  }
  curve <- do.call(rbind, curve)
  fit <- do.call(rbind, fit)
  belaia <- fit[fit$component == "total", c("at", "warming", "theta_eff", "theta_eff_low", "theta_eff_high",
                                            "kappa", "theta", "rmse", "g_star")]
  list(curve = curve, fit = fit, homogeneity = sai_homogeneity(curve[curve$on_grid, ]), belaia = belaia,
       meta = list(scenario = scenario, ssp = last$ssp, cider_model = cider_model, fractions = mix$fractions,
                   shares = mix$shares, tg_per_c = mix$tg_per_c, weight = weight, metric = metric,
                   rate = if (metric == "npv") rate, reference = reference, horizon = horizon, at = at,
                   grid = grid, n_evaluations = length(ev), n = last$n, coverage = last$coverage,
                   sai_fallback = last$sai_fallback, no_gains = isTRUE(no_gains), region = region,
                   n_draws = if (draws) ncol(base$draws$total)))
}

# The efficacy angle year by year, as Moreno-Cruz, Ricke and Keith (2012): the
# angle between the climate response to greenhouse gases and to geoengineering,
# vectors over countries i and variables v, with the inner product
#   <S, K> = sum_i w_i(t) sum_v S_iv(t) K_iv(t),
#   cos theta(t) = <S, K> / sqrt(<S, S> <K, K>),  kappa(t) = sqrt(<K, K> / <S, S>).
# w_i(t): the country's share of the SSP GDP in year t. The coordinates are
# the change per C of global change (S: the CMIP6 pattern, t_slope and
# p_rel_slope; K: the CIDER mix of `fractions`, t_sai and p_sai; a country
# without a CIDER pattern keeps the CMIP6 one) in impact units: times the
# impact function's effect on growth of a one-year deviation of the variable
# (log points per C, or per m a year of P), at the country's state in year t:
# income and share as the projection (following the SSP from their trailing
# means), the long-run climate shifted as the projection shifts it under the
# background warming (`state_g`: under the warming with geoengineering g
# instead), the side of the arms of the background change (warm, and wet or
# dry), the effect of a deviation of `step` SD on that side over its size
# (with quadratic arms the secant: the marginal effect at zero is the linear
# arm's alone). The squared length is then the linearised damage, the sum of
# the squared impacts as in the paper's assumption (b).
# Returned: `path` by year: the background warming above the horizon climate,
# theta (T and P), its residual sin^2 theta, kappa, g* = cos theta / kappa,
# theta_T and theta_P (each variable alone, impact-weighted), theta_clim_T and
# theta_clim_P (the plain climate vectors, C and relative P per C of global
# change, GDP-weighted: Moreno-Cruz et al.'s measure), share_T (T's share of
# <S, S>); `countries`: the coordinates and effects by country and year;
# `meta`.
sai_angle_path <- function(spec, scen_data, scenario, cider, cider_model = "mean",
                           fractions = c(`30N` = 0.25, `15N` = 0.25, `15S` = 0.25, `30S` = 0.25),
                           weight = NULL, ssp = NULL, step = 1, state_g = 0) {
  model <- spec$model
  weight <- weight %||% model$weight %||% "population"
  ssp <- ssp %||% scen_data$ssp$of_scenario[[scenario]]
  mix <- cider_mix(cider, cider_model, fractions, weight)
  bg <- scen_data$gmt[scen_data$gmt$scenario == scenario, ]
  background <- stats::setNames(bg$median, bg$year)
  horizon <- model$horizon %||% c(1970L, 2023L)
  reference <- mean(background[as.character(seq(horizon[[1]], horizon[[2]]))])
  history <- seq(PROJECTION_FROM - 31L, PROJECTION_TO)
  years <- seq(PROJECTION_FROM, PROJECTION_TO)
  warming <- unname(background[as.character(history)]) - reference
  # The warming of the state: the background, or with geoengineering g.
  sai_change <- ifelse(history >= PROJECTION_FROM, -state_g * warming, 0)
  window <- EXPLORER_WINDOWS[[model$window]]
  inc_window <- model$inc_window %||% window
  share_window <- model$share_window %||% window
  follow_econ <- !isFALSE(spec$follow_econ)
  follow_inc <- follows_baseline(spec$clim_mode) && follow_econ && is.finite(inc_window)
  follow_share <- follows_baseline(spec$clim_mode) && follow_econ && is.finite(share_window)

  ssp_gdp <- scen_data$ssp$gdp[scen_data$ssp$gdp$ssp == ssp & scen_data$ssp$gdp$year %in% years, ]
  gdp_wide <- tapply(ssp_gdp$gdp, list(ssp_gdp$iso3, ssp_gdp$year), sum)
  countries <- spec$units |>
    dplyr::inner_join(scen_data$pattern[[model$weight %||% "population"]], by = c("GID_0" = "iso3")) |>
    dplyr::filter(is.finite(t_slope), is.finite(p_rel_slope),
                  GID_0 %in% rownames(gdp_wide)[stats::complete.cases(gdp_wide)])
  if (!is.null(model$kap_mean)) countries <- dplyr::filter(countries, is.finite(capital))
  m <- match(countries$GID_0, mix$pattern$iso3)
  countries$t_sai <- mix$pattern$t_sai[m]
  countries$p_sai <- mix$pattern$p_sai[m]
  missing <- !is.finite(countries$t_sai) | !is.finite(countries$p_sai)
  countries$t_sai[missing] <- countries$t_slope[missing]
  countries$p_sai[missing] <- countries$p_rel_slope[missing]
  gdp <- gdp_wide[countries$GID_0, as.character(years), drop = FALSE]
  w <- sweep(gdp, 2, colSums(gdp), "/")

  ssp_gdppc <- scen_data$ssp$gdppc[scen_data$ssp$gdppc$ssp == ssp, ]
  ssp_share <- scen_data$ssp$share[scen_data$ssp$share$ssp == ssp, ]
  income_history <- scen_data$history$income[[model$gdp]]
  share_history <- scen_data$history$share
  econ_path <- function(h, s, column, win) {
    if (!nrow(h) || !nrow(s)) return(NULL)
    p <- trailing_mean(chained_series(data.frame(year = h$year, value = h[[column]]),
                                      data.frame(year = s$year, value = s[[column]])), years, win)
    if (all(is.finite(p))) p
  }
  n_years <- length(years)
  rows <- which(history >= PROJECTION_FROM)
  # The effect on growth of a one-year deviation of `step` SD on side `side`
  # (+1 or -1) of v, per unit of v (C, or m a year), in each year.
  effect <- function(country, v, a, side, income, share) {
    sd <- deviation_scale(model, country, v)
    sd_mode_v <- if (identical(of_variable(model$units, v), "absolute")) "fixed" else spec$sd_mode
    shift <- if (spec$clim_mode == "baseline") baseline_shift(a, window, PROJECTION_FROM)
             else if (follows_baseline(spec$clim_mode)) {
               spell_shift(a, window, PROJECTION_FROM, spell_rule_of(spec$clim_mode), trailing_sd(a, sd, window, sd_mode_v))
             } else rep(0, n_years)
    mods <- modifier_matrix(model, country, v, shift, income, share, cur = a[rows], lag = a[rows - 1])
    x <- rep(side * step, n_years)
    inputs <- if (isTRUE(model$both)) list(x = x, d = x) else x
    off <- deviation_offset(model, country, v)
    g <- growth_matrix(point_beta(model), model, v, plus_offset(inputs, off), mods, spec$cap)
    if (off != 0) g <- g - growth_matrix(point_beta(model), model, v, offset_inputs(inputs, off), mods, spec$cap)
    drop(g) / (side * step * sd)
  }
  out <- vector("list", nrow(countries))
  for (i in seq_len(nrow(countries))) {
    cn <- countries[i, ]
    country <- list(GID_0 = cn$GID_0, mean_T = cn$mean_T, sd_T = cn$sd_T, mean_P = cn$mean_P, sd_P = cn$sd_P,
                    income = cn$income, share = cn$share, capital = cn$capital)
    a <- list(TM = stats::setNames(cn$t_slope * warming + cn$t_sai * sai_change, history),
              RR = stats::setNames(cn$mean_P * (cn$p_rel_slope * warming + cn$p_sai * sai_change), history))
    income <- if (follow_inc) {
      econ_path(income_history[income_history$iso3 == cn$GID_0, ], ssp_gdppc[ssp_gdppc$iso3 == cn$GID_0, ],
                "gdppc", inc_window)
    }
    share <- if (follow_share) {
      econ_path(share_history[share_history$iso3 == cn$GID_0, ], ssp_share[ssp_share$iso3 == cn$GID_0, ],
                "share", share_window)
    }
    side_T <- if (cn$t_slope >= 0) 1 else -1
    side_P <- if (cn$p_rel_slope >= 0) 1 else -1
    beta_T <- effect(country, "TM", a$TM, side_T, income, share)
    beta_P <- effect(country, "RR", a$RR, side_P, income, share)
    out[[i]] <- data.frame(iso3 = cn$GID_0, year = years, gdp_share = w[i, ],
                           beta_T = beta_T, beta_P = beta_P,
                           S_T = beta_T * cn$t_slope, K_T = beta_T * cn$t_sai,
                           S_P = beta_P * cn$mean_P * cn$p_rel_slope, K_P = beta_P * cn$mean_P * cn$p_sai,
                           clim_S_T = cn$t_slope, clim_K_T = cn$t_sai,
                           clim_S_P = cn$p_rel_slope, clim_K_P = cn$p_sai, cider = !missing[i])
  }
  cd <- do.call(rbind, out)
  angle <- function(s, k, wt) {
    180 / pi * acos(pmin(1, pmax(-1, sum(wt * s * k) / sqrt(sum(wt * s^2) * sum(wt * k^2)))))
  }
  path <- do.call(rbind, lapply(split(cd, cd$year), function(d) {
    ss <- sum(d$gdp_share * (d$S_T^2 + d$S_P^2))
    kk <- sum(d$gdp_share * (d$K_T^2 + d$K_P^2))
    sk <- sum(d$gdp_share * (d$S_T * d$K_T + d$S_P * d$K_P))
    cos_theta <- sk / sqrt(ss * kk)
    kappa <- sqrt(kk / ss)
    data.frame(year = d$year[1], warming = warming[history == d$year[1]],
               theta = 180 / pi * acos(min(1, max(-1, cos_theta))), residual = 1 - cos_theta^2,
               kappa = kappa, g_star = cos_theta / kappa,
               theta_T = angle(d$S_T, d$K_T, d$gdp_share), theta_P = angle(d$S_P, d$K_P, d$gdp_share),
               theta_clim_T = angle(d$clim_S_T, d$clim_K_T, d$gdp_share),
               theta_clim_P = angle(d$clim_S_P, d$clim_K_P, d$gdp_share),
               share_T = sum(d$gdp_share * d$S_T^2) / ss)
  }))
  rownames(path) <- NULL
  list(path = path, countries = cd,
       meta = list(scenario = scenario, ssp = ssp, cider_model = cider_model, fractions = mix$fractions,
                   shares = mix$shares, tg_per_c = mix$tg_per_c, weight = weight, step = step, state_g = state_g,
                   reference = reference, n = nrow(countries), sai_fallback = sum(missing),
                   followed = c(income = follow_inc, share = follow_share)))
}

# Does E depend on g only? For each g and component of `curve` (sai_efficacy()
# curves, possibly of several scenarios stacked; the rows at the same g and
# component compared): E at the lowest and the highest warming level, its
# range over the levels and the warming levels spanned. A range near zero
# supports one E(G/C) at every warming level, as in the paper.
sai_homogeneity <- function(curve) {
  keys <- unique(curve[, c("component", "g")])
  do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
    d <- curve[curve$component == keys$component[i] & abs(curve$g - keys$g[i]) < 1e-9 & is.finite(curve$E), ]
    if (!nrow(d)) return(NULL)
    d <- d[order(d$warming), ]
    data.frame(component = keys$component[i], g = keys$g[i], n_levels = nrow(d),
               warming_low = d$warming[1], warming_high = d$warming[nrow(d)],
               E_at_low = d$E[1], E_at_high = d$E[nrow(d)], E_range = max(d$E) - min(d$E))
  }))
}

# Cumulative sums down the rows of a matrix (each column a path).
cumsum_rows <- function(m) {
  if (nrow(m) > 1) for (i in 2:nrow(m)) m[i, ] <- m[i - 1, ] + m[i, ]
  m
}

# A country's series in the model's definition: the historical values `history`
# (year, value) to their last year, then that value times the SSP's relative
# change (`ssp`: year, value), named by year.
chained_series <- function(history, ssp) {
  history <- history[is.finite(history$value), ]
  base <- max(history$year)
  ssp_base <- ssp$value[ssp$year == base]
  future <- ssp[ssp$year > base, ]
  if (!length(ssp_base) || !is.finite(ssp_base) || ssp_base <= 0) future <- future[0, ]
  stats::setNames(c(history$value, history$value[history$year == base] * future$value / ssp_base),
                  c(history$year, future$year))
}

# Mean of `series` (named by year) over the `window` years before each year of
# `years` (the years with a value).
trailing_mean <- function(series, years, window) {
  y <- as.integer(names(series))
  vapply(years, function(t) {
    v <- series[y >= t - window & y <= t - 1]
    if (length(v)) mean(v) else NA_real_
  }, 0)
}

# Natural variability ----------------------------------------------------------
VARIABILITY_CHOICES <- c("None (forced signal only)" = "none", "Years independent across countries" = "iid",
                         "Joint years (spatial correlation)" = "joint",
                         "Joint 5-year blocks (also persistence)" = "blocks")
VARIABILITY_BLOCK <- 5L
VARIABILITY_SEED <- 20261102L

# `expr` evaluated with the random seed `seed`, leaving the session's random
# state as it was.
with_seed <- function(seed, expr) {
  old_seed <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv())
  on.exit(if (is.null(old_seed)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old_seed, envir = globalenv()))
  set.seed(seed)
  expr
}

# Indices into `n_pool` pool years of `n` noise paths of `h` years (h x n):
# single years, or blocks of `block` consecutive years.
noise_indices <- function(n, h, n_pool, block = 1L) {
  if (block == 1L) return(matrix(sample.int(n_pool, h * n, replace = TRUE), h, n))
  k <- ceiling(h / block)
  starts <- matrix(sample.int(n_pool - block + 1L, k * n, replace = TRUE), k, n)
  apply(starts, 2, function(s) as.vector(outer(seq_len(block) - 1L, s, "+"))[seq_len(h)])
}

# The noise of a country (list TM, RR: h x n matrices, C and m a year) of
# `variability` (from build_models.R): `joint`, the indices common to all
# countries (NULL: independent years, drawn with the country's own seed).
country_noise <- function(variability, iso3, h, n, joint = NULL) {
  idx <- joint %||% with_seed(VARIABILITY_SEED + sum(utf8ToInt(iso3) * c(1L, 128L, 16384L)),
                              noise_indices(n, h, length(variability$years)))
  list(TM = matrix(variability$TM[iso3, idx], h), RR = matrix(variability$RR[iso3, idx], h))
}

# Mean of the rows `window` before each row of `rows` of matrix A (columns:
# paths), by cumulative sums.
window_means <- function(A, rows, window) {
  cs <- rbind(0, cumsum_rows(A))
  (cs[rows, , drop = FALSE] - cs[rows - window, , drop = FALSE]) / window
}

# As project_country() with noise paths: the anomalies `anomalies` (forced
# signal, named by year) plus the noise (h x n matrices, the rows the years of
# the anomalies) against the noise alone. Effects on log GDP (years x paths) at
# the estimated coefficients (point, point_T, point_P) and with path k at draw
# k of `draws` (draws).
project_country_noise <- function(model, country, anomalies, noise, sd_mode, clim_mode, cap, draws,
                                  income = NULL, share = NULL) {
  window <- EXPLORER_WINDOWS[[model$window]]
  years <- as.integer(names(anomalies$TM))
  rows <- which(years >= PROJECTION_FROM)
  n <- ncol(noise$TM)
  # (Absolute deviations of a variable: no SD to move; see growth().)
  paired <- draws[rep(seq_len(n), each = length(rows)), , drop = FALSE]
  if (!is.null(income)) income <- rep(income, times = n)
  if (!is.null(share)) share <- rep(share, times = n)
  growth <- function(v, A) {
    sd <- deviation_scale(model, country, v)
    # Absolute deviations of v: no SD to move (local to this variable).
    if (identical(of_variable(model$units, v), "absolute")) sd_mode <- "fixed"
    # The baseline means M and deviations X of the rows r.
    deviations_at <- function(r) {
      if (identical(model$window, "nrk")) {
        # The innovations of the NRK filter (no baseline mean that moves).
        list(M = matrix(0, length(r), n), X = filtered_rows(A, r, filter_lags(model, country, v)) / sd)
      } else if (is.finite(window)) {
        M <- window_means(A, r, window)
        # The moving SD widens with the forced signal only: the noise is the
        # variability the country's SD already measures.
        s <- if (sd_mode == "moving") {
          a <- anomalies[[v]]
          vapply(r, function(k) sqrt(sd^2 + mean((a[k - window:1] - mean(a[k - window:1]))^2)), 0)
        } else sd
        list(M = M, X = (A[r, , drop = FALSE] - M) / s)
      } else {
        list(M = matrix(0, length(r), n), X = A[r, , drop = FALSE] / sd)
      }
    }
    at <- deviations_at(rows)
    M <- at$M
    # First differences: less the deviation of the year before (in the same
    # path, from the history before PROJECTION_FROM); the level as it is: plus
    # the country's own level (deviation_offset()), in both paths compared.
    # Style "both": the deviations and their first differences.
    X <- as.vector(at$X)
    if (isTRUE(model$diff) || isTRUE(model$both)) {
      D <- X - as.vector(deviations_at(rows - 1L)$X)
      X <- if (isTRUE(model$both)) list(x = X, d = D) else D
    }
    # Held through spells: the deviations of each side (warm or wet, cold or
    # dry) against the trailing moments held through the spells of each path
    # (noise included), found from the first year with a full window.
    spells <- !is.null(spell_rule_of(clim_mode)) && is.finite(window) && !identical(model$window, "nrk")
    if (spells) {
      full <- seq(window + 1L, nrow(A))
      a <- anomalies[[v]]
      s_full <- if (sd_mode == "moving") {
        vapply(full, function(k) sqrt(sd^2 + mean((a[k - window:1] - mean(a[k - window:1]))^2)), 0)
      } else rep(sd, length(full))
      if (identical(of_variable(model$units, v), "absolute")) s_full <- rep(sd, length(full))
      held_dev <- spell_deviations(A[full, , drop = FALSE], window_means(A, full, window), s_full,
                                   spell_rule_of(clim_mode), scaled = !identical(of_variable(model$units, v), "absolute"))
      side_at <- function(side, r) as.vector(held_dev[[side]][match(r, full), , drop = FALSE])
      up <- side_at("up", rows)
      down <- side_at("down", rows)
      X <- if (isTRUE(model$both)) {
        list(x = up, d = up - side_at("up", rows - 1L), x_neg = down, d_neg = down - side_at("down", rows - 1L))
      } else if (isTRUE(model$diff)) {
        list(x = up - side_at("up", rows - 1L), x_neg = down - side_at("down", rows - 1L))
      } else list(x = up, x_neg = down)
    }
    X <- plus_offset(X, deviation_offset(model, country, v))
    shift <- if (clim_mode == "baseline") as.vector(M)
             else if (follows_baseline(clim_mode) && is.finite(window) && !identical(model$window, "nrk")) {
               # The trailing mean held through the spells of each path (noise
               # included), found from the first year with a full window.
               full <- seq(window + 1L, nrow(A))
               s_full <- if (sd_mode == "moving") {
                 a <- anomalies[[v]]
                 vapply(full, function(k) sqrt(sd^2 + mean((a[k - window:1] - mean(a[k - window:1]))^2)), 0)
               } else sd
               held <- spell_held_mean(A[full, , drop = FALSE], window_means(A, full, window), s_full,
                                       spell_rule_of(clim_mode))
               as.vector(held[match(rows, full), , drop = FALSE])
             } else rep(0, n_inputs(X))
    # This year's and last year's value: the anomalies with the noise.
    mods <- modifier_matrix(model, country, v, shift, income, share,
                            cur = as.vector(A[rows, , drop = FALSE]), lag = as.vector(A[rows - 1, , drop = FALSE]))
    list(point = matrix(growth_matrix(point_beta(model), model, v, X, mods, cap, years = length(rows)), length(rows)),
         draws = matrix(growth_matrix(paired, model, v, X, mods, cap, paired = TRUE, years = length(rows)), length(rows)))
  }
  out <- list()
  for (v in c("TM", "RR")) {
    with_signal <- growth(v, anomalies[[v]] + noise[[v]])
    alone <- growth(v, noise[[v]])
    out[[v]] <- list(point = with_signal$point - alone$point, draws = with_signal$draws - alone$draws)
  }
  # (The convergence control: rho at the estimate, and the draw paired with
  # each path.)
  rho <- convergence_rho(model)
  rho_draws <- convergence_draws(model, n)
  list(point = accumulated(model, out$TM$point + out$RR$point, rho), point_T = accumulated(model, out$TM$point, rho),
       point_P = accumulated(model, out$RR$point, rho), draws = accumulated(model, out$TM$draws + out$RR$draws, rho_draws),
       draws_T = accumulated(model, out$TM$draws, rho_draws), draws_P = accumulated(model, out$RR$draws, rho_draws))
}

# Cumulative effect on log GDP of years PROJECTION_FROM..PROJECTION_TO of the
# anomaly paths `anomalies` (list TM, RR, named by year with the history the
# trailing baselines need), with the long-run income and share of each year
# (`income`, `share`; NULL: the country's), at the estimated coefficients
# (point, and its parts of T and of P) and at each draw (years x draws).
project_country <- function(model, country, anomalies, sd_mode, clim_mode, cap, draws,
                            income = NULL, share = NULL) {
  window <- EXPLORER_WINDOWS[[model$window]]
  growth_point <- list()
  growth_draws <- list()
  for (v in c("TM", "RR")) {
    a <- anomalies[[v]]
    sd <- deviation_scale(model, country, v)
    # Absolute deviations of v: no SD to move (this variable only).
    sd_mode_v <- if (identical(of_variable(model$units, v), "absolute")) "fixed" else sd_mode
    # First differences: from the year before PROJECTION_FROM (its deviation
    # from the history), each year less the year before.
    # (Style "both": the deviations and their first differences.)
    differenced <- isTRUE(model$diff) || isTRUE(model$both)
    from <- PROJECTION_FROM - differenced
    x <- if (identical(model$window, "nrk")) {
      innovation_path(a, filter_lags(model, country, v), sd, from = from)
    } else deviation_path(a, sd, window, sd_mode_v, from = from)
    if (isTRUE(model$both)) x <- list(x = x[-1], d = diff(x)) else if (differenced) x <- diff(x)
    # Held through spells: the warm (wet) and the cold (dry) side's deviations.
    if (!is.null(spell_rule_of(clim_mode)) && is.finite(window)) {
      dev <- spell_deviation_path(a, sd, window, spell_rule_of(clim_mode), from = from,
                                  scaled = !identical(of_variable(model$units, v), "absolute"), sd_mode = sd_mode_v)
      x <- if (isTRUE(model$both)) {
        list(x = dev$up[-1], d = diff(dev$up), x_neg = dev$down[-1], d_neg = diff(dev$down))
      } else if (differenced) list(x = diff(dev$up), x_neg = diff(dev$down)) else list(x = dev$up, x_neg = dev$down)
    }
    n <- n_inputs(x)
    shift <- if (clim_mode == "baseline") baseline_shift(a, window, PROJECTION_FROM)
             else if (follows_baseline(clim_mode)) {
               spell_shift(a, window, PROJECTION_FROM, spell_rule_of(clim_mode), trailing_sd(a, sd, window, sd_mode_v))
             } else rep(0, n)
    rows <- which(as.integer(names(a)) >= PROJECTION_FROM)
    mods <- modifier_matrix(model, country, v, shift, income, share, cur = a[rows], lag = a[rows - 1])
    # The level as it is: the effects of the country's level plus the
    # deviations less those of its level alone.
    off <- deviation_offset(model, country, v)
    at_offset <- offset_inputs(x, off)
    growth <- function(beta) {
      out <- growth_matrix(beta, model, v, plus_offset(x, off), mods, cap, years = n)
      if (off != 0) out <- out - growth_matrix(beta, model, v, at_offset, mods, cap, years = n)
      out
    }
    growth_point[[v]] <- drop(growth(point_beta(model)))
    growth_draws[[v]] <- growth(draws)
  }
  # (The convergence control: rho at the estimate, and at each draw.)
  rho <- convergence_rho(model)
  rho_draws <- convergence_draws(model, nrow(draws))
  list(point = accumulated(model, growth_point$TM + growth_point$RR, rho), point_T = accumulated(model, growth_point$TM, rho),
       point_P = accumulated(model, growth_point$RR, rho),
       draws = accumulated(model, growth_draws$TM + growth_draws$RR, rho_draws),
       draws_T = accumulated(model, growth_draws$TM, rho_draws), draws_P = accumulated(model, growth_draws$RR, rho_draws))
}

# Growth (% a year; NA in the first year) of world GDP `world_gdp` (by year)
# less the global loss `loss` (% of it, by year: a vector, or a matrix with a
# column per draw or path).
world_growth <- function(world_gdp, loss) {
  level <- world_gdp * (1 + as.matrix(loss) / 100)
  n <- nrow(level)
  out <- rbind(NA, 100 * (level[-1, , drop = FALSE] / level[-n, , drop = FALSE] - 1))
  if (is.matrix(loss)) out else drop(out)
}

# The losses of the warming of forcing scenario `scenario` with the economic
# development of `ssp` (NULL: the scenario's own SSP) under setting `spec`
# (from app.R): the global loss by year (estimate and 95% CI, % of GDP), each
# country's loss by year (% of GDP, at the estimated coefficients; also the
# losses of the T and of the P deviations, each on its own), the share of the
# SSP's world GDP the countries cover, and how many follow the SSP in income
# and share. `variability`: the natural variability of the setting's panel
# (build_models.R; NULL: none), resampled as `noise` (a value of
# VARIABILITY_CHOICES) in `n_paths` paths.
#
# `region`: iso3 codes of the countries to aggregate (NULL: every country, the
# world); the loss and growth are then those of the region's GDP, and the
# coverage is the share of the region's SSP GDP the projected countries cover.
#
# `no_gains`: in the global aggregation a country's gain counts as its baseline
# GDP (its effect capped at zero, year by year, at each draw and noise path);
# the countries keep their GDP weights, and the country results stay as they
# are.
#
# `sai`: geoengineering with its own regional pattern, list(pattern =
# cider_mix()$pattern, background = the warming without it, named by year).
# The forced anomaly is then the background's CMIP6 pattern plus the SAI
# pattern times the global SAI change (gmt - background, zero before 2025):
#   T: t_slope (B - ref) + t_sai (G - B),  P: mean_P (p_rel_slope (B - ref) + p_sai (G - B)).
# A country without a SAI pattern keeps the CMIP6 one (counted in `sai_fallback`).
#
# Also returns `world_gdp` (the countries' SSP GDP by year) and, with
# `keep_draws`, `draws`: the global loss of each component (loss, loss_T,
# loss_P; % of GDP) at each coefficient draw (years x draws; the draws are
# seeded, so they are the same in every call with the same model).
project_setting <- function(spec, scen_data, scenario, ssp = NULL, gmt = NULL,
                            variability = NULL, noise = "none", n_paths = 500L, no_gains = FALSE,
                            region = NULL, sai = NULL, keep_draws = FALSE) {
  agg <- function(x) if (isTRUE(no_gains)) pmin(x, 0) else x
  model <- spec$model
  ssp <- ssp %||% scen_data$ssp$of_scenario[[scenario]]
  # The global warming path: the scenario's median, or the path `gmt` (named by
  # year), e.g. one with geoengineering (termination_path()).
  if (is.null(gmt)) {
    g <- scen_data$gmt[scen_data$gmt$scenario == scenario, ]
    gmt <- stats::setNames(g$median, g$year)
  }
  horizon <- model$horizon %||% c(1970L, 2023L)
  history <- seq(PROJECTION_FROM - 31L, PROJECTION_TO)
  if (is.null(sai)) {
    reference <- mean(gmt[as.character(seq(horizon[[1]], horizon[[2]]))])
    warming <- gmt[as.character(history)] - reference
    sai_change <- 0 * warming
  } else {
    background <- sai$background
    reference <- mean(background[as.character(seq(horizon[[1]], horizon[[2]]))])
    warming <- background[as.character(history)] - reference
    sai_change <- gmt[as.character(history)] - background[as.character(history)]
    stopifnot(all(is.finite(sai_change)))
  }
  years <- seq(PROJECTION_FROM, PROJECTION_TO)
  window <- EXPLORER_WINDOWS[[model$window]]
  # Income and share follow the SSP as trailing means: over the windows they
  # were estimated with (trailing moderators), otherwise over the baseline's.
  inc_window <- model$inc_window %||% window
  share_window <- model$share_window %||% window
  # spec$follow_econ = FALSE: the climate follows the baseline, but income and
  # share stay at the country's values (default: they follow too).
  follow_econ <- !isFALSE(spec$follow_econ)
  follow_inc <- follows_baseline(spec$clim_mode) && follow_econ && is.finite(inc_window)
  follow_share <- follows_baseline(spec$clim_mode) && follow_econ && is.finite(share_window)
  follow <- follow_inc || follow_share

  ssp_gdp <- scen_data$ssp$gdp[scen_data$ssp$gdp$ssp == ssp & scen_data$ssp$gdp$year %in% years, ]
  gdp_wide <- tapply(ssp_gdp$gdp, list(ssp_gdp$iso3, ssp_gdp$year), sum)
  countries <- spec$units |>
    dplyr::inner_join(scen_data$pattern[[model$weight %||% "population"]], by = c("GID_0" = "iso3")) |>
    dplyr::filter(is.finite(t_slope), is.finite(p_rel_slope),
                  GID_0 %in% rownames(gdp_wide)[stats::complete.cases(gdp_wide)])
  # A model with capital needs the country's (PWT; held at its long-run value).
  if (!is.null(model$kap_mean)) countries <- dplyr::filter(countries, is.finite(capital))
  # With noise, the countries with the whole historical climate.
  with_noise <- noise != "none" && !is.null(variability)
  if (with_noise) countries <- dplyr::filter(countries, GID_0 %in% rownames(variability$TM))
  if (!is.null(region)) countries <- dplyr::filter(countries, GID_0 %in% region)
  if (!nrow(countries)) stop("None of the selected countries can be projected with this setting.")
  sai_fallback <- 0L
  if (is.null(sai)) {
    countries$t_sai <- countries$t_slope
    countries$p_sai <- countries$p_rel_slope
  } else {
    m <- match(countries$GID_0, sai$pattern$iso3)
    countries$t_sai <- sai$pattern$t_sai[m]
    countries$p_sai <- sai$pattern$p_sai[m]
    missing <- !is.finite(countries$t_sai) | !is.finite(countries$p_sai)
    countries$t_sai[missing] <- countries$t_slope[missing]
    countries$p_sai[missing] <- countries$p_rel_slope[missing]
    sai_fallback <- sum(missing)
  }
  weights <- gdp_wide[countries$GID_0, as.character(years), drop = FALSE]
  universe <- if (is.null(region)) rownames(gdp_wide) else intersect(region, rownames(gdp_wide))
  coverage <- sum(weights[, 1]) / sum(gdp_wide[universe, 1], na.rm = TRUE)
  # The SSP's GDP of the countries (no climate change), for the growth rates.
  world_gdp <- colSums(weights)
  weights <- sweep(weights, 2, colSums(weights), "/")

  n_draws <- if (with_noise) n_paths else N_PROJECTION_DRAWS
  draws <- coefficient_draws(model)[seq_len(n_draws), , drop = FALSE]
  # The global loss of each component (loss: T and P; loss_T: T only; loss_P:
  # P only): at the estimate, at each draw and, with noise, of each noise path
  # at the estimated coefficients.
  COMPONENTS <- c(loss = "", loss_T = "_T", loss_P = "_P")
  global_point <- lapply(COMPONENTS, function(k) numeric(length(years)))
  global_draws <- lapply(COMPONENTS, function(k) matrix(0, nrow = length(years), ncol = nrow(draws)))
  global_paths <- if (with_noise) lapply(COMPONENTS, function(k) matrix(0, nrow = length(years), ncol = n_paths))
  joint <- if (noise %in% c("joint", "blocks")) {
    with_seed(VARIABILITY_SEED, noise_indices(n_paths, length(history), length(variability$years),
                                              if (noise == "blocks") VARIABILITY_BLOCK else 1L))
  }
  country_loss <- matrix(NA_real_, nrow = nrow(countries), ncol = length(years))
  country_loss_T <- country_loss_P <- country_loss
  followed <- c(income = 0, share = 0)
  ssp_gdppc <- scen_data$ssp$gdppc[scen_data$ssp$gdppc$ssp == ssp, ]
  ssp_share <- scen_data$ssp$share[scen_data$ssp$share$ssp == ssp, ]
  income_history <- scen_data$history$income[[model$gdp]]
  share_history <- scen_data$history$share
  for (i in seq_len(nrow(countries))) {
    cn <- countries[i, ]
    country <- list(GID_0 = cn$GID_0, mean_T = cn$mean_T, sd_T = cn$sd_T, mean_P = cn$mean_P, sd_P = cn$sd_P,
                    income = cn$income, share = cn$share, capital = cn$capital)
    anomalies <- list(TM = cn$t_slope * warming + cn$t_sai * sai_change,
                      RR = cn$mean_P * (cn$p_rel_slope * warming + cn$p_sai * sai_change))
    income <- share <- NULL
    if (follow_inc) {
      h <- income_history[income_history$iso3 == cn$GID_0, ]
      s <- ssp_gdppc[ssp_gdppc$iso3 == cn$GID_0, ]
      if (nrow(h) && nrow(s)) {
        path <- trailing_mean(chained_series(data.frame(year = h$year, value = h$gdppc),
                                             data.frame(year = s$year, value = s$gdppc)), years, inc_window)
        if (all(is.finite(path))) {
          income <- path
          followed[["income"]] <- followed[["income"]] + 1
        }
      }
    }
    if (follow_share) {
      h <- share_history[share_history$iso3 == cn$GID_0, ]
      s <- ssp_share[ssp_share$iso3 == cn$GID_0, ]
      if (nrow(h) && nrow(s)) {
        path <- trailing_mean(chained_series(data.frame(year = h$year, value = h$share),
                                             data.frame(year = s$year, value = s$share)), years, share_window)
        if (all(is.finite(path))) {
          share <- path
          followed[["share"]] <- followed[["share"]] + 1
        }
      }
    }
    if (with_noise) {
      r <- project_country_noise(model, country, anomalies,
                                 country_noise(variability, cn$GID_0, length(history), n_paths, joint),
                                 spec$sd_mode, spec$clim_mode, spec$cap, draws, income, share)
      for (k in names(COMPONENTS)) {
        paths <- cumulative_pct(model, r[[paste0("point", COMPONENTS[[k]])]])
        global_paths[[k]] <- global_paths[[k]] + weights[i, ] * agg(paths)
        global_point[[k]] <- global_point[[k]] + weights[i, ] * rowMeans(agg(paths))
        if (k == "loss") country_loss[i, ] <- rowMeans(paths)
        if (k == "loss_T") country_loss_T[i, ] <- rowMeans(paths)
        if (k == "loss_P") country_loss_P[i, ] <- rowMeans(paths)
      }
    } else {
      r <- project_country(model, country, anomalies, spec$sd_mode, spec$clim_mode, spec$cap, draws,
                           income, share)
      country_loss[i, ] <- cumulative_pct(model, r$point)
      country_loss_T[i, ] <- cumulative_pct(model, r$point_T)
      country_loss_P[i, ] <- cumulative_pct(model, r$point_P)
      point <- list(loss = country_loss[i, ], loss_T = country_loss_T[i, ], loss_P = country_loss_P[i, ])
      for (k in names(COMPONENTS)) global_point[[k]] <- global_point[[k]] + weights[i, ] * agg(point[[k]])
    }
    for (k in names(COMPONENTS)) {
      global_draws[[k]] <- global_draws[[k]] + weights[i, ] * agg(cumulative_pct(model, r[[paste0("draws", COMPONENTS[[k]])]]))
    }
  }
  # Growth of the countries' GDP (% a year, from the second year): without
  # climate change (the SSP's), and with it, whose level is the SSP's times one
  # plus the global loss (the loss is the GDP-weighted mean of the countries'),
  # draw by draw for the CI.
  global_frame <- function(point, draws, paths) {
    q <- apply(draws, 1, stats::quantile, probs = c(0.025, 0.975), names = FALSE)
    out <- data.frame(year = years, estimate = point, low = q[1, ], high = q[2, ])
    out$baseline_growth <- c(NA, 100 * (world_gdp[-1] / world_gdp[-length(years)] - 1))
    out$growth <- world_growth(world_gdp, point)
    qg <- apply(world_growth(world_gdp, draws), 1, stats::quantile, probs = c(0.025, 0.975),
                names = FALSE, na.rm = TRUE)
    out$growth_low <- qg[1, ]
    out$growth_high <- qg[2, ]
    if (!is.null(paths)) {
      qv <- apply(paths, 1, stats::quantile, probs = c(0.025, 0.975), names = FALSE)
      out$noise_low <- qv[1, ]
      out$noise_high <- qv[2, ]
      qv <- apply(world_growth(world_gdp, paths), 1, stats::quantile, probs = c(0.025, 0.975),
                  names = FALSE, na.rm = TRUE)
      out$growth_noise_low <- qv[1, ]
      out$growth_noise_high <- qv[2, ]
    }
    out
  }
  # (`global`: T and P; `global_by`: each component, the same columns.)
  global_by <- lapply(stats::setNames(names(COMPONENTS), names(COMPONENTS)), function(k) {
    global_frame(global_point[[k]], global_draws[[k]], if (with_noise) global_paths[[k]])
  })
  list(
    global = global_by$loss, global_by = global_by, noise = if (with_noise) noise else "none",
    n_paths = if (with_noise) n_paths,
    countries = data.frame(iso3 = rep(countries$GID_0, times = length(years)),
                           country = rep(countries$country, times = length(years)),
                           year = rep(years, each = nrow(countries)),
                           loss = as.vector(country_loss), loss_T = as.vector(country_loss_T),
                           loss_P = as.vector(country_loss_P)),
    coverage = coverage, n = nrow(countries), follow = follow, followed = followed, ssp = ssp,
    no_gains = isTRUE(no_gains), sai_fallback = sai_fallback,
    world_gdp = stats::setNames(world_gdp, years),
    draws = if (isTRUE(keep_draws)) global_draws
  )
}

# Exceedances of natural variability -------------------------------------------
# How far a warming path takes each country's annual T beyond its natural
# variability: the forced deviation of the country (its CMIP6 slope times the
# deviation of global warming from a reference climate: the trailing mean of
# the years before, or the mean over the horizon) against the SD of its
# detrended historical T (build_models.R).

# The share of each country's area (`world`: sf borders with iso3) in latitude
# bands of `width` degrees: data.frame(iso3, lat (the band's centre), share).
# Areas in squared degrees times the cosine of the band's centre.
latitude_shares <- function(world, width = 5) {
  w <- sf::st_transform(world, 4326)
  w <- w[grepl("^[A-Z]{3}$", w$iso3), ]
  w <- sf::st_make_valid(sf::st_set_crs(w, NA))
  edges <- seq(-90, 90, by = width)
  out <- do.call(rbind, lapply(seq_len(length(edges) - 1), function(b) {
    band <- sf::st_as_sfc(sf::st_bbox(c(xmin = -180, ymin = edges[b], xmax = 180, ymax = edges[b + 1])))
    a <- suppressWarnings(sf::st_intersection(w, band))
    if (!nrow(a)) return(NULL)
    lat <- edges[b] + width / 2
    data.frame(iso3 = a$iso3, lat = lat, area = as.numeric(sf::st_area(a)) * cos(lat * pi / 180))
  }))
  out <- stats::aggregate(area ~ iso3 + lat, out, sum)
  out <- out[out$area > 0, ]
  out$share <- out$area / stats::ave(out$area, out$iso3, FUN = sum)
  out[, c("iso3", "lat", "share")]
}

# Global warming `gmt` (named by year) in `years`, its reference climate (the
# mean of the `window` years before each year, or with `window` NA the mean
# over the years `horizon`) and its deviation from it.
# With `rule` (SPELL_RULES) and a trailing window, the trailing mean is held
# through the spells of `gmt` (spell_held_mean(); `s` the SD of its natural
# variability, the threshold of the one-SD rule).
gmt_deviation <- function(gmt, years, window, horizon, rule = NULL, s = NULL) {
  reference <- if (is.na(window)) {
    rep(mean(gmt[as.character(seq(horizon[[1]], horizon[[2]]))]), length(years))
  } else if (!is.null(rule)) {
    y <- as.integer(names(gmt))
    # (Spells found from the projection's history on, as in the GDP projections.)
    gmt <- gmt[y >= PROJECTION_FROM - 31L]
    y <- as.integer(names(gmt))
    held <- spell_shift(gmt, window, years[[1]], rule, s)
    held[match(years, y[y >= years[[1]]])]
  } else {
    trailing_mean(gmt, years, window)
  }
  warming <- unname(gmt[as.character(years)])
  list(warming = warming, reference = reference, deviation = warming - reference)
}

# The natural variability of T of the countries of `variability` with a CMIP6
# pattern (`pattern`) and a population (`population`, named by iso3): each
# country's SD of detrended annual T (sd) and slope (slope), named by iso3, and
# the SD of the population-weighted mean of the countries' detrended T in
# degrees of global warming (gmt: the SD over the mean slope, so that global
# warming of gmt gives a population-weighted country warming of one SD).
natural_sigma <- function(variability, pattern, population) {
  slope <- stats::setNames(pattern$t_slope, pattern$iso3)
  iso <- rownames(variability$TM)
  iso <- iso[iso %in% names(slope)[is.finite(slope)] & iso %in% names(population)[is.finite(population) & population > 0]]
  w <- population[iso] / sum(population[iso])
  TM <- variability$TM[iso, , drop = FALSE]
  list(sd = apply(TM, 1, stats::sd), slope = slope[iso],
       gmt = stats::sd(colSums(w * TM)) / sum(w * slope[iso]))
}

# The share of the population (%) exposed to deviations of T beyond `k` SD by
# latitude band and year, for global warming path `gmt`: each country's
# probability of such a year, from a normal distribution with its natural SD
# around its forced deviation (`sign`: "warm", above +k SD, or "both", beyond
# +-k SD), weighted by its population (`population`: iso3 x years) spread over
# the latitude bands by area (`shares`: latitude_shares()).
# With `background` and `t_sai` (named by iso3; cider_mix()), geoengineering has
# its own pattern: the forced deviation is t_slope dev(B) + t_sai dev(G - B).
exposure_by_latitude <- function(gmt, years, window, horizon, sigma, population, shares, k = 2.5,
                                 sign = "warm", background = NULL, t_sai = NULL, rule = NULL,
                                 variability = NULL, noise = "none", n_paths = 200L) {
  iso <- intersect(intersect(names(sigma$sd), rownames(population)), shares$iso3)
  if (!is.null(rule) && is.finite(window)) {
    # Spells (`rule`): exceedance is a property of each noisy path, not of the
    # smooth forced signal (on which a one-SD spell would never end). Each
    # country's forced T (t_slope G, or t_slope B + t_sai (G - B)) plus noise
    # paths of its detrended historical T (`variability`; drawn as in
    # project_setting(): `noise`, `n_paths`, the same seeds; independent years
    # when the run has none), over the projection's history; the deviation of
    # each path against its trailing mean and SD held through its own spells
    # (spell_deviations(); the warm side for warm events, the cold side too
    # for "both"), in the country's natural SD; p: the share of the paths
    # beyond k.
    stopifnot(!is.null(variability))
    iso <- intersect(iso, rownames(variability$TM))
    history <- seq(PROJECTION_FROM - 31L, PROJECTION_TO)
    y <- as.character(history)
    X <- if (is.null(t_sai)) {
      outer(unname(gmt[y]), sigma$slope[iso])
    } else {
      t <- t_sai[iso]
      t[!is.finite(t)] <- sigma$slope[iso][!is.finite(t)]
      b <- unname(background[y])
      outer(b, sigma$slope[iso]) + outer(unname(gmt[y]) - b, t)
    }
    if (noise == "none") noise <- "iid"
    joint <- if (noise %in% c("joint", "blocks")) {
      with_seed(VARIABILITY_SEED, noise_indices(n_paths, length(history), length(variability$years),
                                                if (noise == "blocks") VARIABILITY_BLOCK else 1L))
    }
    full <- seq(window + 1L, length(history))
    r <- match(as.character(years), y[full])
    p <- t(vapply(seq_along(iso), function(i) {
      A <- X[, i] + country_noise(variability, iso[[i]], length(history), n_paths, joint)$TM
      dev <- spell_deviations(A[full, , drop = FALSE], window_means(A, full, window), sigma$sd[[iso[[i]]]], rule)
      out <- rowMeans(dev$up[r, , drop = FALSE] > k)
      if (sign == "both") out <- out + rowMeans(dev$down[r, , drop = FALSE] < -k)
      out
    }, numeric(length(years))))
    dimnames(p) <- list(iso, NULL)
  } else {
    if (is.null(t_sai)) {
      dev <- gmt_deviation(gmt, years, window, horizon)$deviation
      z <- outer(sigma$slope[iso] / sigma$sd[iso], dev)
    } else {
      sai <- gmt - background[names(gmt)]
      t <- t_sai[iso]
      t[!is.finite(t)] <- sigma$slope[iso][!is.finite(t)]
      z <- (outer(sigma$slope[iso], gmt_deviation(background, years, window, horizon)$deviation) +
              outer(t, gmt_deviation(sai, years, window, horizon)$deviation)) / sigma$sd[iso]
    }
    p <- 1 - stats::pnorm(k - z)
    if (sign == "both") p <- p + stats::pnorm(-k - z)
  }
  pop <- population[iso, as.character(years), drop = FALSE]
  s <- shares[shares$iso3 %in% iso, ]
  S <- stats::xtabs(share ~ iso3 + lat, s)[iso, , drop = FALSE]
  S <- matrix(S, nrow = length(iso), dimnames = list(iso, colnames(S)))
  exposed <- crossprod(S, pop * p)
  total <- crossprod(S, pop)
  data.frame(lat = rep(as.numeric(colnames(S)), times = length(years)), year = rep(years, each = ncol(S)),
             exposed = as.vector(100 * exposed / total), population = as.vector(total))
}

# The climate of a region under the global warming paths `paths` (list: name ->
# warming named by year, `background` the one without geoengineering): the
# population-weighted mean (`population`, named by iso3, fixed weights) of the
# countries' change of T (C) and P (mm a year) from the climate of the
# `horizon` years, as project_setting() builds it (T: t_slope (B - ref) + t_sai
# (G - B), P: mean_P (p_rel_slope (B - ref) + p_sai (G - B)); `sai_pattern`
# cider_mix()$pattern, NULL: uniform). With noise ("iid", "joint", "blocks"),
# every path adds the same `n_paths` noise paths of the region, the countries'
# detrended historical T and P drawn as in project_setting() (same seeds).
# `unit`: "level", the change; "sd", the deviation from the reference climate
# (the mean of the `window` years before, of the path itself, noise included;
# `window` NA: the horizon climate) over the region's natural SD (the SD of
# the weighted mean of the countries' noise).
# Returns data (path, variable T/P, year, estimate: mean over the noise paths,
# low/high: their 2.5-97.5%, example: the first noise path), the number of
# countries n and the natural SDs (C, mm a year).
regional_climate <- function(units, pattern, variability, population, paths, background, horizon,
                             sai_pattern = NULL, noise = "none", n_paths = 0L, unit = "level", window = NA, rule = NULL) {
  history <- seq(PROJECTION_FROM - 31L, PROJECTION_TO)
  years <- seq(PROJECTION_FROM, PROJECTION_TO)
  cn <- merge(units[, c("GID_0", "mean_P")], pattern, by.x = "GID_0", by.y = "iso3")
  keep <- is.finite(cn$t_slope) & is.finite(cn$p_rel_slope) & is.finite(cn$mean_P) &
    cn$GID_0 %in% rownames(variability$TM) & cn$GID_0 %in% names(population)[is.finite(population) & population > 0]
  cn <- cn[keep & !duplicated(cn$GID_0), ]
  if (!nrow(cn)) stop("None of the selected countries has the climate data.")
  w <- population[cn$GID_0] / sum(population[cn$GID_0])
  t_sai <- cn$t_slope
  p_sai <- cn$p_rel_slope
  if (!is.null(sai_pattern)) {
    m <- match(cn$GID_0, sai_pattern$iso3)
    ok <- is.finite(sai_pattern$t_sai[m]) & is.finite(sai_pattern$p_sai[m])
    t_sai[ok] <- sai_pattern$t_sai[m][ok]
    p_sai[ok] <- sai_pattern$p_sai[m][ok]
  }
  # (Linear in the countries: the region's own slopes.)
  slope <- list(T = c(sum(w * cn$t_slope), sum(w * t_sai)),
                P = 1000 * c(sum(w * cn$mean_P * cn$p_rel_slope), sum(w * cn$mean_P * p_sai)))
  reference <- mean(background[as.character(seq(horizon[[1]], horizon[[2]]))])
  warming <- unname(background[as.character(history)]) - reference
  sd <- c(T = stats::sd(colSums(w * variability$TM[cn$GID_0, , drop = FALSE])),
          P = 1000 * stats::sd(colSums(w * variability$RR[cn$GID_0, , drop = FALSE])))
  with_noise <- noise != "none" && isTRUE(n_paths > 0)
  if (with_noise) {
    joint <- if (noise %in% c("joint", "blocks")) {
      with_seed(VARIABILITY_SEED, noise_indices(n_paths, length(history), length(variability$years),
                                                if (noise == "blocks") VARIABILITY_BLOCK else 1L))
    }
    region_noise <- list(T = matrix(0, length(history), n_paths), P = matrix(0, length(history), n_paths))
    for (i in seq_len(nrow(cn))) {
      z <- country_noise(variability, cn$GID_0[[i]], length(history), n_paths, joint)
      region_noise$T <- region_noise$T + w[[i]] * z$TM
      region_noise$P <- region_noise$P + 1000 * w[[i]] * z$RR
    }
  }
  rows <- match(years, history)
  data <- do.call(rbind, lapply(names(paths), function(p) {
    sai <- unname(paths[[p]][as.character(history)] - background[as.character(history)])
    do.call(rbind, lapply(c("T", "P"), function(v) {
      x <- slope[[v]][[1]] * warming + slope[[v]][[2]] * sai
      X <- if (with_noise) x + region_noise[[v]] else matrix(x, ncol = 1)
      Y <- X[rows, , drop = FALSE]
      if (unit == "sd") {
        if (!is.na(window)) {
          # (With `rule`: the trailing mean held through the spells of each path.)
          M <- if (is.null(rule)) window_means(X, rows, window) else {
            full <- seq(window + 1L, nrow(X))
            spell_held_mean(X[full, , drop = FALSE], window_means(X, full, window), sd[[v]], rule)[match(rows, full), , drop = FALSE]
          }
          Y <- Y - M
        }
        Y <- Y / sd[[v]]
      }
      out <- data.frame(path = p, variable = v, year = years, estimate = rowMeans(Y), example = Y[, 1])
      if (with_noise) {
        q <- apply(Y, 1, stats::quantile, probs = c(0.025, 0.975), names = FALSE)
        out$low <- q[1, ]
        out$high <- q[2, ]
      }
      out
    }))
  }))
  list(data = data, n = nrow(cn), sd = sd)
}
