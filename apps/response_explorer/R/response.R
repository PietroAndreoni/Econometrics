# Responses and GDP paths of a fitted model of build_models.R for a country
# with given characteristics. Without the cap every quantity is a linear
# combination of the model's coefficients, so its standard error is exact
# (delta method with the clustered covariance) and its 95% CI normal. With the
# cap the response is not linear in the coefficients, so the CI comes from
# draws of the coefficients (percentiles), capped draw by draw.

# The years of the baselines (the level and the NRK filter have no baseline
# mean that moves: as the horizon's).
EXPLORER_WINDOWS <- c(level = Inf, all = Inf, lag_5 = 5, lag_10 = 10, lag_20 = 20, lag_30 = 30, nrk = Inf)

# The first differences of deviations x (series of `years` years stacked by
# path; NULL: one series), with no deviation before the first year of a path.
difference_path <- function(x, years = NULL) {
  at <- lag_rows(length(x), 1, years %||% length(x))
  x - ifelse(is.na(at), 0, x[at])
}
# The deviations a model enters for deviations x: their first differences
# with the style "first difference"; with "both", list(x = x, d = their first
# differences), x for the terms of the unit and d for those of its first
# difference (dev<v>_d_...); otherwise x.
model_deviations <- function(model, x, years = NULL) {
  if (isTRUE(model$both)) return(list(x = x, d = difference_path(x, years)))
  if (isTRUE(model$diff)) difference_path(x, years) else x
}
# The length of deviations x (a vector or such a list), the deviations of the
# terms of the first difference (`diff`) or of the unit, the deviations plus
# the offset `off` of the unit (not of its differences), and the offset alone.
n_inputs <- function(x) length(if (is.list(x)) x$x else x)
term_inputs <- function(x, diff) if (is.list(x)) x[[if (diff) "d" else "x"]] else x
plus_offset <- function(x, off) {
  if (!is.list(x)) return(x + off)
  x$x <- x$x + off
  x
}
offset_inputs <- function(x, off) {
  n <- n_inputs(x)
  if (is.list(x)) list(x = rep(off, n), d = rep(0, n)) else rep(off, n)
}
# The value of the regressor without any anomaly: zero, except for the level
# as it is (not demeaned or differenced: symmetric models and those without
# unit effects), the country's long-run climate over the deviation's scale.
# Effects are those of x + offset less those of the offset.
deviation_offset <- function(model, country, v) {
  if (!identical(model$window, "level") || isTRUE(model$diff) || !identical(of_variable(model$dev_fe, v), "none")) return(0)
  (if (v == "TM") country$mean_T else country$mean_P) / deviation_scale(model, country, v)
}
# The effects of the years so far on log GDP: the sum of the effects on growth
# (by column of a matrix), or with a level outcome the effects themselves.
#
# With a convergence control C_t (fit.R) and its coefficient `rho` (one value,
# or one per column: convergence_rho(), convergence_draws()), the outcome also
# responds to the change of C_t by the effects of the years before: year t
# adds rho times that change to the direct effect e_t, L_t the effect on log
# GDP so far (zero before the first year):
#   lag1     L_{t-1}
#   mean5    log of the mean of exp(L) over t-5..t-1 (the log mean GDP of the
#            5 years before, with a flat baseline)
#   growth1  L_{t-1} - L_{t-2}  (growth last year)
#   growth2  L_{t-2} - L_{t-3}  (growth from t-3 to t-2)
# so that L_t = L_{t-1} + e_t + rho C_t (growth outcomes) or e_t + rho C_t
# (a level outcome).
accumulated <- function(model, x, rho = NULL) {
  if (is.null(rho) || all(rho == 0)) {
    if (level_outcome(model)) return(x)
    return(if (is.matrix(x)) matrix(apply(x, 2, cumsum), nrow = nrow(x), dimnames = dimnames(x)) else cumsum(x))
  }
  X <- as.matrix(x)
  n <- nrow(X)
  m <- ncol(X)
  rho <- rep_len(rho, m)
  level <- level_outcome(model)
  L <- matrix(0, nrow = n, ncol = m)
  before <- function(t, k) if (t - k >= 1) L[t - k, ] else rep(0, m)
  for (t in seq_len(n)) {
    C <- switch(model$convergence,
                lag1 = before(t, 1),
                mean5 = log(rowMeans(exp(vapply(1:5, function(k) before(t, k), numeric(m))))),
                growth1 = before(t, 1) - before(t, 2),
                growth2 = before(t, 2) - before(t, 3),
                stop("Unknown convergence control ", model$convergence))
    L[t, ] <- X[t, ] + rho * C + if (level) 0 else before(t, 1)
  }
  if (is.matrix(x)) {
    dimnames(L) <- dimnames(x)
    L
  } else drop(L)
}

# The outcomes whose convergence control feeds back on them: GDP (per capita,
# its log level, or per worker, with the labour force unchanged). Capital's
# control is GDP's, whose path a capital model does not give: no feedback.
CONVERGENCE_FEEDBACK_OUTCOMES <- c("log", "lgdp", "worker")
# The estimated coefficient of the convergence control in the effects (NULL:
# none, or an outcome without the feedback).
convergence_rho <- function(model) {
  if (identical(model$convergence %||% "none", "none") || is.null(model$convergence_coef) ||
      !(model$outcome %||% "log") %in% CONVERGENCE_FEEDBACK_OUTCOMES) return(NULL)
  unname(model$convergence_coef[["estimate"]])
}
# Draws of it, one per draw of coefficient_draws() (the same rows): from its
# normal distribution given each draw of the other coefficients (their joint
# clustered covariance; without it, independent with its SE). NULL: none.
convergence_draws <- function(model, n = NULL) {
  rho <- convergence_rho(model)
  if (is.null(rho)) return(NULL)
  key <- paste(model$key %||% paste(names(model$coef), collapse = ","), "| convergence")
  if (is.null(draw_cache[[key]])) {
    B <- coefficient_draws(model)
    cv <- model$convergence_cov
    se <- unname(model$convergence_coef[["se"]])
    if (!is.null(cv) && all(c(names(model$coef), "conv_gdp") %in% names(cv))) {
      s <- cv[names(model$coef)]
      e <- eigen(model$vcov, symmetric = TRUE)
      pos <- e$values > max(e$values) * 1e-10
      w <- e$vectors[, pos, drop = FALSE] %*% ((t(e$vectors[, pos, drop = FALSE]) %*% s) / e$values[pos])
      centre <- rho + drop(sweep(B, 2, model$coef) %*% w)
      sd <- sqrt(max(cv[["conv_gdp"]] - sum(s * w), 0))
    } else {
      centre <- rep(rho, nrow(B))
      sd <- se
    }
    old_seed <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv())
    set.seed(20261111)
    z <- stats::rnorm(nrow(B))
    if (is.null(old_seed)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old_seed, envir = globalenv())
    draw_cache[[key]] <- centre + sd * z
  }
  out <- draw_cache[[key]]
  if (is.null(n)) out else out[seq_len(n)]
}
N_DRAWS <- 2000

# Value of an arm term (column suffix) at deviation x (SD); "_sym" and "_sym2"
# are the unsplit deviation and its square (symmetric models).
# `edge`: NULL, or the support of the deviations c(low, high) (projections
# with the marginal effect capped at the support): beyond an edge e each
# squared arm goes on along its tangent there, e^2 + 2 e (|x| - e), so the
# response goes on linearly with its slope at the edge (unchanged inside).
# With attr(edge, "mode") == "level" (termination GSA, 2026-12-12) the
# effect is instead held at its value at the edge: x is clamped to
# [edge[1], edge[2]] before every arm, linear and squared alike (6 SD beyond
# the edge has the effect of the edge).
arm_value <- function(suffix, x, edge = NULL) {
  if (identical(attr(edge, "mode"), "level")) {
    x <- pmin(pmax(x, edge[[1]]), edge[[2]])
    edge <- NULL
  }
  sq <-function(z, e) if (is.null(e)) z^2 else ifelse(z > e, e^2 + 2 * e * (z - e), z^2)
  hi <- if (!is.null(edge)) edge[[2]]
  lo <- if (!is.null(edge)) -edge[[1]]
  switch(suffix,
         "_pos" = pmax(x, 0), "_neg" = pmax(-x, 0),
         "_pos2" = sq(pmax(x, 0), hi), "_neg2" = sq(pmax(-x, 0), lo),
         "_sym" = x, "_sym2" = if (is.null(edge)) x^2 else ifelse(x >= 0, sq(pmax(x, 0), hi), sq(pmax(-x, 0), lo)),
         stop("Unknown arm ", suffix))
}
# The support edges c(low, high) of model's deviations of variable v for its
# terms of the unit (none for those of the first difference):
# model$support_edge[[v]], set only for projections capped at the support.
support_edge <- function(model, v, diff = FALSE) {
  if (isTRUE(diff)) NULL else model$support_edge[[v]]
}
# The arm term `suffix` of deviations x (a vector, or a list of them, see
# term_inputs()) for the terms of the unit or of its first difference (`diff`).
# Deviations held through spells come in pairs: x (d) for the warm or wet
# side, x_neg (d_neg) for the cold or dry side (spell_deviations()); the
# unsplit terms then join the two sides.
arm_of <- function(x, suffix, diff = FALSE, edge = NULL) {
  if (!is.list(x) || is.null(x$x_neg)) return(arm_value(suffix, term_inputs(x, diff), edge))
  up <- term_inputs(x, diff)
  down <- if (diff) x$d_neg else x$x_neg
  joined <- function() pmax(up, 0) - pmax(-down, 0)
  switch(suffix, "_pos" = , "_pos2" = arm_value(suffix, up, edge), "_neg" = , "_neg2" = arm_value(suffix, down, edge),
         "_sym" = arm_value("_sym", joined(), edge), "_sym2" = arm_value("_sym2", joined(), edge), stop("Unknown arm ", suffix))
}
# The deviations a model enters for the spell deviations `up` and `down` (as
# model_deviations(), for each side): list(x, x_neg) and with a first
# difference d, d_neg.
model_spell_deviations <- function(model, up, down, years = NULL) {
  if (isTRUE(model$both)) {
    return(list(x = up, d = difference_path(up, years), x_neg = down, d_neg = difference_path(down, years)))
  }
  if (isTRUE(model$diff)) {
    return(list(x = difference_path(up, years), x_neg = difference_path(down, years)))
  }
  list(x = up, x_neg = down)
}

# The weights of the lags of the NRK filter of variable v for a country:
# phi_j = g_j + h_j vbar, vbar its long-run climate (C, m a year).
filter_lags <- function(model, country, v) {
  f <- model$filter[[v]]
  f$g + f$h * (if (v == "TM") country$mean_T else country$mean_P)
}
# The innovation of the rows `rows` of anomaly matrix A (columns: paths) under
# a filter with lag weights phi: A_t - sum_j phi_j A_t-j, the rows before the
# first anomalies zero.
filtered_rows <- function(A, rows, phi) {
  A <- rbind(matrix(0, length(phi), ncol(A)), A)
  rows <- rows + length(phi)
  out <- A[rows, , drop = FALSE]
  for (j in seq_along(phi)) out <- out - phi[[j]] * A[rows - j, , drop = FALSE]
  out
}
# The deviations (SD, or C and m with sd = 1) of the years from `from` that an
# anomaly path `a` (named by year; nothing before its first year) adds to the
# innovation of the NRK filter with lag weights phi: (a_t - sum_j phi_j
# a_t-j) / sd. The country's own climate has no innovation of its own.
innovation_path <- function(a, phi, sd, from = 0) {
  years <- as.integer(names(a))
  drop(filtered_rows(matrix(a), which(years >= from), phi)) / sd
}

# Restricted cubic spline basis of x with `knots` (Harrell), as rcs_nonlinear()
# in weather_arms_robustness.Rmd: the K - 2 non-linear terms, scaled by the
# squared range of the knots; linear beyond the outer knots.
rcs_nonlinear <- function(x, knots) {
  K <- length(knots)
  cube <- function(z) pmax(z, 0)^3
  out <- vapply(seq_len(K - 2), function(j) {
    (cube(x - knots[[j]]) -
       cube(x - knots[[K - 1]]) * (knots[[K]] - knots[[j]]) / (knots[[K]] - knots[[K - 1]]) +
       cube(x - knots[[K]]) * (knots[[K - 1]] - knots[[j]]) / (knots[[K]] - knots[[K - 1]])) /
      (knots[[K]] - knots[[1]])^2
  }, numeric(length(x)))
  matrix(out, nrow = length(x))
}

# The country's values of the modifiers the deviation terms are interacted
# with, centred as in the estimation: long-run climate (C, m a year) less the
# median of the panel's units, log income, share and log capital per capita
# (PWT) less their means, and the low-income dummy (income below the model's
# threshold); `clim_shift` (C, m) is added to the long-run climate.
# For a spline model, also the non-linear terms <z>_nl<j>, less their value at
# zero (as build_models.R).
country_modifiers <- function(model, country, clim_shift = c(TM = 0, RR = 0)) {
  out <- modifier_columns(model, country, as.list(clim_shift))
  stats::setNames(out[1, ], colnames(out))
}
# The same as a matrix, one row per element of the shifts (list TM, RR) and of
# the country's income, share and capital (scalars or vectors of one length).
# This year's and last year's value of T and P are the country's long-run
# climate plus the anomalies `cur` and `lag` (list TM, RR; C, m), with none by
# default.
modifier_columns <- function(model, country, clim_shift = list(TM = 0, RR = 0),
                             cur = list(TM = 0, RR = 0), lag = list(TM = 0, RR = 0)) {
  median <- model$clim_median %||% c(TM = 0, RR = 0)
  # (A list, so that the climates can be vectors: one per row.)
  level <- list(TM = country$mean_T - median[["TM"]], RR = country$mean_P - median[["RR"]])
  out <- cbind(clim_TM = level[["TM"]] + clim_shift$TM, clim_RR = level[["RR"]] + clim_shift$RR,
               lag_TM = level[["TM"]] + (lag$TM %||% 0), lag_RR = level[["RR"]] + (lag$RR %||% 0),
               cur_TM = level[["TM"]] + (cur$TM %||% 0), cur_RR = level[["RR"]] + (cur$RR %||% 0),
               inc = log(country$income) - model$inc_mean, agr = country$share - model$agr_mean,
               kap = if (is.null(model$kap_mean)) 0 else log(country$capital) - model$kap_mean,
               low = if (is.null(model$low_threshold)) 0 else as.numeric(country$income < model$low_threshold))
  if (!is.null(model$knots)) {
    for (z in names(model$knots)) {
      nl <- sweep(rcs_nonlinear(out[, z], model$knots[[z]]), 2, rcs_nonlinear(0, model$knots[[z]]))
      colnames(nl) <- paste0(z, "_nl", seq_len(ncol(nl)))
      out <- cbind(out, nl)
    }
  }
  # (Ybar / Y)^(1 - xi) of the scaled terms of T and P (Ybar: the geometric
  # mean income of the rows, exp(inc_mean)).
  xi <- model$xi %||% c(TM = 0, RR = 0)
  out <- cbind(out, idol_TM = exp(-(1 - xi[["TM"]]) * out[, "inc"]), idol_RR = exp(-(1 - xi[["RR"]]) * out[, "inc"]))
  # The exposure of the terms (R/exposure.R): the country's slopes, or the
  # smooth at its long-run climate plus the shift (so that it follows the
  # climate in the paths and projections).
  for (v in c("TM", "RR")) {
    if (!exposure_on(model$exposure, v)) next
    clim <- (if (v == "TM") country$mean_T else country$mean_P) + clim_shift[[v]]
    out <- cbind(out, exposure_values(model$exposure[[v]], v, model$exposure_table[[v]], country$GID_0,
                                      rep_len(clim, nrow(out))))
  }
  out
}

# The cumulative effect `x` (sum of the growth effects of the years so far, as
# returned by the paths) as % of the level without the shock: growth effects
# compound in the log level.
cumulative_pct <- function(model, x) 100 * (exp(x) - 1)

# The terms of a model, parsed once: for each coefficient, its arm (devTM_pos,
# ...), variable, arm suffix, the modifier it is interacted with (NA for the
# arm's own term), whether that modifier is the climate (or its spline), and
# whether the term is times (Ybar / Y)^(1 - xi) (a scaled term, ending in :idol).
# With lags, a term of lag k has every part ending in .l<k> (lag: k; arm and
# modifier without it).
structure_cache <- new.env()
model_structure <- function(model) {
  key <- model$key %||% paste(names(model$coef), collapse = ",")
  if (is.null(structure_cache[[key]])) {
    parts <- strsplit(names(model$coef), ":", fixed = TRUE)
    arm <- vapply(parts, function(p) grep("^dev", p, value = TRUE), "")
    lag <- rep(0L, length(arm))
    lagged <- grepl("\\.l[0-9]+$", arm)
    lag[lagged] <- as.integer(sub(".*\\.l", "", arm[lagged]))
    parts <- lapply(parts, function(p) sub("\\.l[0-9]+$", "", p))
    arm <- sub("\\.l[0-9]+$", "", arm)
    # The exposure channel of a term ("exh", "exc", "exw", "exd"; R/exposure.R; NA:
    # none), a factor like the income scaling, not a modifier.
    expo <- vapply(parts, function(p) {
      e <- intersect(p, EXPOSURE_COLUMNS)
      if (length(e)) e else NA_character_
    }, "")
    modifier <- vapply(parts, function(p) {
      other <- p[!grepl("^dev", p) & !p %in% c("idol", EXPOSURE_COLUMNS)]
      if (length(other)) other else NA_character_
    }, "")
    # The first-difference terms of style "both" (dev<v>_d_<arm>).
    suffix <- substring(arm, 6)
    diff <- startsWith(suffix, "_d_")
    structure_cache[[key]] <- data.frame(
      term = names(model$coef), arm = arm, variable = substr(arm, 4, 5), suffix = sub("^_d_", "_", suffix),
      diff = diff, lag = lag,
      modifier = modifier, climate = !is.na(modifier) & grepl("^(clim|lag|cur)_", modifier),
      scaled = vapply(parts, function(p) "idol" %in% p, TRUE), expo = expo,
      stringsAsFactors = FALSE)
  }
  structure_cache[[key]]
}

# The rows of the values k years before in series of `years` years stacked by
# path (NA before the first year of each path); `years` NULL: not a series
# (every lag at the same values, e.g. the response to one year's anomaly).
lag_rows <- function(n, k, years = NULL) {
  if (is.null(years) || k == 0) return(seq_len(n))
  year <- rep(seq_len(years), length.out = n)
  ifelse(year > k, seq_len(n) - k, NA_integer_)
}
# The deviations x and the modifiers (a matrix, one row per element of x) k
# years before: no deviation before the first year (its modifiers: those of
# the year itself).
lagged_inputs <- function(x, mods, k, years = NULL) {
  n <- n_inputs(x)
  at <- lag_rows(n, k, years)
  of <- function(z) ifelse(is.na(at), 0, z[at])
  list(x = if (is.list(x)) lapply(x, of) else of(x), mods = mods[ifelse(is.na(at), seq_len(n), at), , drop = FALSE])
}

# The modifiers as a matrix with one row per element of x: a vector repeated,
# or already a matrix.
as_modifier_matrix <- function(modifiers, n) {
  if (is.matrix(modifiers)) return(modifiers)
  matrix(modifiers, nrow = n, ncol = length(modifiers), byrow = TRUE,
         dimnames = list(NULL, names(modifiers)))
}

# The country's modifiers in each year of a path whose long-run climate of v is
# shifted by `shift`, whose anomalies of v this year and last year are `cur`
# and `lag`, and whose long-run income and share are `income` and `share` (one
# value per year; NULL: none, the country's), one row per year (see
# country_modifiers()).
modifier_matrix <- function(model, country, v, shift, income = NULL, share = NULL, cur = NULL, lag = NULL) {
  if (all(shift == 0) && is.null(income) && is.null(share) && is.null(cur) && is.null(lag)) {
    return(as_modifier_matrix(country_modifiers(model, country), length(shift)))
  }
  clim_shift <- list(TM = 0, RR = 0)
  clim_shift[[v]] <- shift
  anomaly <- function(a) {
    out <- list(TM = 0, RR = 0)
    if (!is.null(a)) out[[v]] <- a
    out
  }
  if (!is.null(income)) country$income <- income
  if (!is.null(share)) country$share <- share
  out <- modifier_columns(model, country, clim_shift, anomaly(cur), anomaly(lag))
  # One row per year even when the shift is a single value.
  if (nrow(out) < length(shift)) out <- out[rep(1, length(shift)), , drop = FALSE]
  out
}

# Weights on the model's coefficients of deviations x (SD, a vector) of
# variable v ("TM" or "RR"): one row per element of x. `modifiers`: a named
# vector, or a matrix with one row per element of x.
# With lags, the terms of lag k take the deviations and modifiers k years
# before in a series of `years` years (stacked by path), or with `years` NULL
# the same ones (the sum over the lags: the cumulative effect of one year).
# `lags`: only the terms of these lags (NULL: all).
deviation_weights <- function(model, v, x, modifiers, years = NULL, lags = NULL) {
  st <- model_structure(model)
  mods <- as_modifier_matrix(modifiers, n_inputs(x))
  G <- matrix(0, nrow = n_inputs(x), ncol = nrow(st), dimnames = list(NULL, st$term))
  for (k in intersect(unique(st$lag[st$variable == v]), lags %||% st$lag)) {
    at <- lagged_inputs(x, mods, k, years)
    for (j in which(st$variable == v & st$lag == k)) {
      G[, j] <- arm_of(at$x, st$suffix[[j]], st$diff[[j]], support_edge(model, v, st$diff[[j]])) *
        (if (is.na(st$modifier[[j]])) 1 else at$mods[, st$modifier[[j]]]) *
        (if (st$scaled[[j]]) at$mods[, paste0("idol_", v)] else 1) *
        (if (is.na(st$expo[[j]])) 1 else at$mods[, st$expo[[j]]])
    }
  }
  G
}

# The scale of model's deviations of variable v for a country: its SD (C, or m)
# for a model in SD, 1 for a model in absolute units (the deviation is the
# anomaly itself).
deviation_scale <- function(model, country, v) {
  if (identical(of_variable(model$units, v), "absolute")) return(1)
  if (v == "TM") country$sd_T else country$sd_P
}

linear_combination <- function(model, G) {
  estimate <- drop(G %*% model$coef)
  se <- sqrt(pmax(rowSums((G %*% model$vcov) * G), 0))
  data.frame(estimate = estimate, se = se,
             low = estimate - stats::qnorm(0.975) * se, high = estimate + stats::qnorm(0.975) * se)
}

# The capped responses ------------------------------------------------------
# Each arm a of variable v responds with
#   c_a + f_a(clim) + g_a(inc) + s_a(agr)     (clim, inc, agr centred)
# (linear, or splines that vanish at zero), where c_a is the response at the
# mean income and share without the climate part. With the cap, the
# non-climate part c_a + g_a + s_a is at most max(c_a, 0), whatever the income
# and share: income and share can bring a damaging c_a to zero but not past it,
# and cannot raise a beneficial c_a. The climate part f_a, at the country's
# historical climate and any warming beyond it, is added unchanged. With
# linear and quadratic arms, the parts are those of the side (warm, cold, wet,
# dry) at the deviation: the linear and the squared arm's summed before the cap.

# Draws of the coefficients from their estimated distribution (normal, with
# the clustered covariance), the same for a model every time they are asked.
draw_cache <- new.env()
coefficient_draws <- function(model) {
  key <- model$key %||% paste(names(model$coef), collapse = ",")
  if (is.null(draw_cache[[key]])) {
    e <- eigen(model$vcov, symmetric = TRUE)
    A <- e$vectors %*% diag(sqrt(pmax(e$values, 0)), nrow = length(e$values))
    old_seed <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv())
    set.seed(20261023)
    Z <- matrix(stats::rnorm(N_DRAWS * length(model$coef)), nrow = N_DRAWS)
    if (is.null(old_seed)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old_seed, envir = globalenv())
    draws <- sweep(Z %*% t(A), 2, model$coef, "+")
    colnames(draws) <- names(model$coef)
    draw_cache[[key]] <- draws
  }
  draw_cache[[key]]
}

# Effect on growth of deviations x (SD) of variable v for each coefficient
# vector of `beta` (rows): a matrix with one row per element of x and one
# column per row of beta. `modifiers`: a named vector or one row per element of
# x. With `cap`, each arm's own and income and share part is capped at zero
# (see above), row by row. `paired`: beta has one row per element of x, each
# element at its own coefficients (a one-column matrix). With lags, as
# deviation_weights() (`years`, `lags`), each lag capped on its own.
growth_matrix <- function(beta, model, v, x, modifiers, cap, paired = FALSE, years = NULL, lags = NULL) {
  # The cap of variable v (one value, or c(TM, RR)).
  cap <- isTRUE(of_variable(cap, v))
  # Without the cap the effect is linear in the coefficients: the weights of
  # deviation_weights() times each coefficient vector, in one product (the
  # same values as the blocks below, much faster with many lags and draws).
  if (!cap) {
    G <- deviation_weights(model, v, x, modifiers, years = years, lags = lags)
    used <- colSums(G != 0) > 0
    if (!any(used)) return(matrix(0, nrow = nrow(G), ncol = if (paired) 1 else nrow(beta)))
    G <- G[, used, drop = FALSE]
    b <- beta[, colnames(G), drop = FALSE]
    return(if (paired) matrix(rowSums(G * b), ncol = 1) else G %*% t(b))
  }
  st <- model_structure(model)
  n <- n_inputs(x)
  all_mods <- as_modifier_matrix(modifiers, n)
  n_out <- if (paired) 1 else nrow(beta)
  out <- matrix(0, nrow = n, ncol = n_out)
  zero <- matrix(0, nrow = n, ncol = n_out)
  # The modifiers times the coefficients: every row of beta, or row by row.
  times <- function(m, b) if (paired) matrix(rowSums(m * b), ncol = 1) else m %*% t(b)
  # Each side's (warm/cold, wet/dry) plain terms and its terms times (Ybar /
  # Y)^(1 - xi) form a block each, capped on its own; the second block is then
  # times (Ybar / Y)^(1 - xi). With linear and quadratic arms, a block holds
  # both, and the cap applies to their sum at each x.
  # With style "both", the terms of the unit and those of its first difference
  # form blocks of their own.
  # With exposure (T), each channel's terms form blocks of their own too, then
  # times the channel's exposure.
  side <- paste0(sub("2$", "", st$suffix), ifelse(st$diff, "_d", ""), ifelse(is.na(st$expo), "", paste0(":", st$expo)))
  for (k in intersect(unique(st$lag[st$variable == v]), lags %||% st$lag)) {
    at <- lagged_inputs(x, all_mods, k, years)
    mods <- at$mods
    of_k <- st$variable == v & st$lag == k
    for (s in unique(side[of_k])) for (scaled in unique(st$scaled[of_k & side == s])) {
      own_total <- nonclim_total <- clim_total <- zero
      block <- st[of_k & side == s & st$scaled == scaled, ]
      x_k <- term_inputs(at$x, block$diff[[1]])
      for (suffix in unique(block$suffix)) {
        terms <- block[block$suffix == suffix, ]
        a <- arm_of(at$x, suffix, block$diff[[1]], support_edge(model, v, block$diff[[1]]))
        own_term <- terms$term[is.na(terms$modifier)]
        own <- if (!length(own_term)) zero else if (paired) beta[, own_term, drop = FALSE] else {
          matrix(beta[, own_term], nrow = n, ncol = nrow(beta), byrow = TRUE)
        }
        adjustment <- terms[!is.na(terms$modifier) & !terms$climate, ]
        nonclim <- own + if (nrow(adjustment)) {
          times(mods[, adjustment$modifier, drop = FALSE], beta[, adjustment$term, drop = FALSE])
        } else 0
        climate <- terms[terms$climate, ]
        clim <- if (nrow(climate)) times(mods[, climate$modifier, drop = FALSE], beta[, climate$term, drop = FALSE]) else zero
        own_total <- own_total + a * own
        nonclim_total <- nonclim_total + a * nonclim
        clim_total <- clim_total + a * clim
      }
      if (cap) nonclim_total <- pmin(nonclim_total, pmax(own_total, 0))
      total <- nonclim_total + clim_total
      if (scaled) total <- total * mods[, paste0("idol_", v)]
      if (!is.na(block$expo[[1]])) total <- total * mods[, block$expo[[1]]]
      out <- out + total
    }
  }
  out
}

# Estimate (at the estimated coefficients) and 95% CI from the draws (rows of
# `draws`: one per element of the estimate).
capped_summary <- function(estimate, draws) {
  q <- apply(draws, 1, stats::quantile, probs = c(0.025, 0.975), names = FALSE)
  data.frame(estimate = estimate, se = apply(draws, 1, stats::sd), low = q[1, ], high = q[2, ])
}

point_beta <- function(model) matrix(model$coef, nrow = 1, dimnames = list(NULL, names(model$coef)))

# Effect on growth (log points) of a year at each deviation x (SD) of variable v,
# whose value is the country's long-run climate plus the anomaly (x times the
# deviation's scale), last year's at the long-run climate. With distributed
# lags, the sum over the lags (the cumulative effect of the year), or with
# `first_lag` the year-0 coefficients only (the effect in the year itself).
response_curve <- function(model, v, x, country, cap = FALSE, first_lag = FALSE) {
  lags <- if (isTRUE(first_lag)) 0L
  cap <- isTRUE(of_variable(cap, v))
  modifiers <- modifier_matrix(model, country, v, rep(0, length(x)), cur = x * deviation_scale(model, country, v))
  off <- deviation_offset(model, country, v)
  # With style "both", a year at x after a year at zero: x is also its first
  # difference.
  inputs <- if (isTRUE(model$both)) list(x = x, d = x) else x
  at_offset <- offset_inputs(inputs, off)
  if (!cap) {
    G <- deviation_weights(model, v, plus_offset(inputs, off), modifiers, lags = lags)
    if (off != 0) G <- G - deviation_weights(model, v, at_offset, modifiers, lags = lags)
    return(cbind(x = x, linear_combination(model, G)))
  }
  growth <- function(beta) {
    out <- growth_matrix(beta, model, v, plus_offset(inputs, off), modifiers, TRUE, lags = lags)
    if (off != 0) out <- out - growth_matrix(beta, model, v, at_offset, modifiers, TRUE, lags = lags)
    out
  }
  cbind(x = x, capped_summary(drop(growth(point_beta(model))), growth(coefficient_draws(model))))
}

# The anomaly path (C or m, against the country's long-run climate) of a shock
# of size `delta`: "one-off" (year 0 only), "permanent" (every year from 0),
# "gradual" (rising linearly from 0 in year 0 to delta in year `ramp_years`,
# then permanent) or "delayed" (nothing before year `ramp_years`, delta from it
# on), for the years -window..horizon.
anomaly_path <- function(type, delta, horizon, window, ramp_years = NULL) {
  pre <- if (is.finite(window)) window else 0
  years <- seq(-pre, horizon)
  a <- switch(type, "one-off" = ifelse(years == 0, delta, 0),
              "permanent" = ifelse(years >= 0, delta, 0),
              "gradual" = delta * pmin(pmax(years, 0) / ramp_years, 1),
              "delayed" = ifelse(years >= ramp_years, delta, 0))
  stats::setNames(a, years)
}

# Shift of the baseline mean in the years from `from` given the anomaly path `a`
# (named by year): none with the horizon baseline; with a trailing baseline of
# `window` years, the mean of the anomalies of the `window` years before.
baseline_shift <- function(a, window, from = 0) {
  years <- as.integer(names(a))
  out <- years[years >= from]
  if (!is.finite(window)) return(rep(0, length(out)))
  vapply(out, function(t) mean(a[years >= t - window & years <= t - 1]), 0)
}

# Long-run climate of the interactions (clim_mode): "fixed" (the country's),
# "baseline" (plus the shift of the trailing mean) or "spells_<rule>" (the
# shift of the trailing mean, held through the local spells of `rule`).
# The rules, as in the fixed-baseline sections of weather_arms_robustness.Rmd:
#   sigma  one-SD spells (fix_sigma_spells(), functions/climate_runs.R): a warm
#          (wet) spell starts at the year before a rise and holds that year's
#          trailing mean; it ends with a fall larger than the SD or with the
#          third consecutive smaller fall (a rise resets the count);
#   runs   runs: held from the year before the first rise through the
#          consecutive rises, ending with the first year that does not rise;
#   side   spells above or below the baseline (fix_spells()): a warm (wet)
#          spell starts in a year above its trailing mean, holds it, and ends
#          with the first year at or below the held mean.
# Cold (dry) spells alike with the signs reversed.
SPELL_RULES <- c("One-SD spells (end with a fall beyond 1 SD or the 3rd fall in a row)" = "sigma",
                 "Runs (consecutive rises or falls)" = "runs",
                 "Spells above or below the held baseline" = "side")
SPELL_RULE_SHORT <- c(sigma = "one-SD spells", runs = "runs", side = "above/below spells")
SPELL_MAX_REVERSALS <- 3L
follows_baseline <- function(clim_mode) clim_mode == "baseline" || startsWith(clim_mode, "spells_")
spell_rule_of <- function(clim_mode) if (startsWith(clim_mode, "spells_")) sub("^spells_", "", clim_mode)

# The trailing mean `mu` of series `x` (years x paths, consecutive years;
# vectors: one path) held through the local spells of `rule` in either
# direction: in a spell, the trailing mean of its first year (the year before
# the first rise or fall for "sigma" and "runs"); where a warm and a cold
# spell overlap, the older one's. `s`: the SD of the deviations (scalar, or
# one per year), the threshold of the "sigma" rule.
spell_held_mean <- function(x, mu, s, rule = "sigma", max_reversals = SPELL_MAX_REVERSALS) {
  up <- spell_hold(x, mu, s, rule, 1, max_reversals)
  down <- spell_hold(x, mu, s, rule, -1, max_reversals)
  ifelse(up$position > 0L & up$position >= down$position, up$mean,
         ifelse(down$position > 0L, down$mean, as.matrix(mu)))
}
# The trailing moments (mean `mu`, SD `s`) of series `x` (years x paths,
# consecutive years) held through its spells of `rule` in direction `d` (1:
# warm or wet, -1: cold or dry), as fix_sigma_spells() and fix_spells(): in a
# spell, the moments of its first year (the year before the first rise or fall
# for "sigma" and "runs"); outside spells, the moving ones. Returns the held
# mean and SD and the position in the spell (0 outside), years x paths.
spell_hold <- function(x, mu, s, rule = "sigma", d = 1, max_reversals = SPELL_MAX_REVERSALS) {
  stopifnot(rule %in% SPELL_RULES)
  x <- as.matrix(x)
  mu <- as.matrix(mu)
  n <- nrow(x)
  k <- ncol(x)
  s <- matrix(s, n, k)
  out <- mu
  out_sd <- s
  position <- matrix(0L, n, k)
  p <- integer(k)
  held <- held_sd <- rep(NA_real_, k)
  reversals <- integer(k)
  if (rule == "side") {
    for (i in seq_len(n)) {
      on <- is.finite(x[i, ]) & is.finite(held) & d * (x[i, ] - held) > 0
      cont <- p > 0L & on
      fresh <- !cont
      held[fresh] <- mu[i, fresh]
      held_sd[fresh] <- s[i, fresh]
      starts <- fresh & is.finite(x[i, ]) & is.finite(held) & d * (x[i, ] - held) > 0
      p[cont] <- p[cont] + 1L
      p[fresh] <- 0L
      p[starts] <- 1L
      inside <- p > 0L
      out[i, inside] <- held[inside]
      out_sd[i, inside] <- held_sd[inside]
      position[i, ] <- p
    }
  } else {
    for (i in seq_len(n)[-1]) {
      change <- d * (x[i, ] - x[i - 1L, ])
      ok <- is.finite(change)
      if (rule == "runs") {
        cont <- p > 0L & ok & change > 0
      } else {
        r <- ifelse(ok & change < 0, reversals + 1L, 0L)
        cont <- p > 0L & ok & change >= -held_sd & r < max_reversals
        cont[is.na(cont)] <- FALSE
        reversals[cont] <- r[cont]
      }
      starts <- !cont & ok & change > 0 & is.finite(mu[i - 1L, ]) & is.finite(s[i - 1L, ])
      p[cont] <- p[cont] + 1L
      p[!cont] <- 0L
      held[starts] <- mu[i - 1L, starts]
      held_sd[starts] <- s[i - 1L, starts]
      reversals[starts] <- 0L
      p[starts] <- 2L
      inside <- p > 0L
      out[i, inside] <- held[inside]
      out_sd[i, inside] <- held_sd[inside]
      position[i, ] <- p
    }
  }
  list(mean = out, sd = out_sd, position = position)
}
# The deviations of series `x` (years x paths) from its trailing moments (`mu`,
# `s`) held through its spells of `rule`, in each direction: list(up, down),
# (x - held mean) / held SD (with `scaled` FALSE, absolute units: x - held
# mean; `s` then only the threshold of the one-SD rule). The warm (wet) arms
# take `up`, the cold (dry) arms `down`.
spell_deviations <- function(x, mu, s, rule, scaled = TRUE) {
  x <- as.matrix(x)
  lapply(c(up = 1, down = -1), function(d) {
    h <- spell_hold(x, mu, s, rule, d)
    if (scaled) (x - h$mean) / h$sd else x - h$mean
  })
}

# Shift of the long-run climate of the interactions in the years from `from`
# for anomaly path `a` (named by year, consecutive years) under clim_mode
# "spells_<rule>": the trailing mean of `a` held through its spells, found from
# `pre` years after the first year of `a` (by default a full window). `s`: the
# SD of the deviations, scalar or one per year of `a`.
spell_shift <- function(a, window, from, rule, s, pre = window) {
  years <- as.integer(names(a))
  if (!is.finite(window)) return(rep(0, sum(years >= from)))
  start <- min(years) + pre
  keep <- years >= start
  mu <- baseline_shift(a, window, start)
  if (length(s) > 1L) s <- s[keep]
  held <- drop(spell_held_mean(a[keep], mu, s, rule))
  held[years[keep] >= from]
}
# The deviations of the years from `from` of anomaly path `a` (named by year,
# consecutive) held through its spells of `rule` (spell_deviations()): against
# the trailing mean of the anomalies and the trailing SD widened by them
# (trailing_sd(), `sd_mode` "moving"; "fixed": `sd` itself), held through each spell, found from `pre` years
# after the first year of `a`; in absolute units (`scaled` FALSE) the
# anomalies less the held mean. list(up, down).
spell_deviation_path <- function(a, sd, window, rule, from = 0, pre = window, scaled = TRUE, sd_mode = "moving") {
  years <- as.integer(names(a))
  start <- min(years) + pre
  keep <- years >= start
  mu <- baseline_shift(a, window, start)
  s <- trailing_sd(a, sd, window, sd_mode)
  if (length(s) > 1L) s <- s[keep]
  dev <- spell_deviations(a[keep], mu, s, rule, scaled)
  lapply(dev, function(x) drop(x)[years[keep] >= from])
}
# The SD of the deviations of each year of anomaly path `a`: `sd`, or with
# sd_mode "moving" widened by the variance of the anomalies of the window
# before (as deviation_path()).
trailing_sd <- function(a, sd, window, sd_mode = "fixed") {
  if (sd_mode != "moving" || !is.finite(window)) return(sd)
  years <- as.integer(names(a))
  vapply(years, function(t) {
    past <- a[years >= t - window & years <= t - 1]
    if (length(past)) sqrt(sd^2 + mean((past - mean(past))^2)) else sd
  }, 0)
}

# Deviations (SD) of the years from `from` given the anomaly path `a` (named by
# year). Horizon baseline: against the long-run mean with the long-run SD.
# Trailing baseline of `window` years: against the mean of the anomalies of the
# `window` years before, divided by the SD `sd` ("fixed") or by the trailing SD
# that the anomalies add to it ("moving": sqrt(sd^2 + variance of the anomalies
# in the window)).
deviation_path <- function(a, sd, window, sd_mode = "fixed", from = 0) {
  years <- as.integer(names(a))
  out <- years[years >= from]
  if (!is.finite(window)) return(a[years >= from] / sd)
  vapply(out, function(t) {
    past <- a[years >= t - window & years <= t - 1]
    s <- if (sd_mode == "moving") sqrt(sd^2 + mean((past - mean(past))^2)) else sd
    (a[years == t] - mean(past)) / s
  }, 0)
}

# Effect on log GDP of years 0..horizon (the sum of the growth effects up to
# each year) of an anomaly path of variable v; with its 95% CI, as % of the
# GDP without the shock. The long-run climate of the interactions is the
# country's ("fixed") or follows the baseline of the deviation ("baseline":
# the country's plus the shift of the trailing mean; the same with the horizon
# baseline). `cap`: the income and share interactions capped (see above).
# `ramp_years`: the year a "gradual" shift reaches `delta` and a "delayed" one
# starts.
gdp_path <- function(model, v, country, type, delta, horizon, sd_mode = "fixed",
                     clim_mode = "fixed", cap = FALSE, ramp_years = NULL) {
  cap <- isTRUE(of_variable(cap, v))
  window <- EXPLORER_WINDOWS[[model$window]]
  sd <- deviation_scale(model, country, v)
  if (identical(of_variable(model$units, v), "absolute")) sd_mode <- "fixed"
  a <- anomaly_path(type, delta, horizon, window, ramp_years)
  spells <- !is.null(spell_rule_of(clim_mode)) && is.finite(window)
  x <- if (spells) {
    # Held through spells: a pair of deviations, the warm (wet) and the cold
    # (dry) side's (spells found from the year before the shift).
    dev <- spell_deviation_path(a, sd, window, spell_rule_of(clim_mode), 0, pre = window - 1,
                                scaled = !identical(of_variable(model$units, v), "absolute"), sd_mode = sd_mode)
    model_spell_deviations(model, dev$up, dev$down)
  } else {
    model_deviations(model, if (identical(model$window, "nrk")) innovation_path(a, filter_lags(model, country, v), sd)
                            else deviation_path(a, sd, window, sd_mode))
  }
  n <- n_inputs(x)
  # (Spells: found from the year before the shock, the first that can start one.)
  shift <- if (clim_mode == "baseline") baseline_shift(a, window)
           else if (follows_baseline(clim_mode)) {
             spell_shift(a, window, 0, spell_rule_of(clim_mode), trailing_sd(a, sd, window, sd_mode), pre = window - 1)
           } else rep(0, n)
  # The modifiers of each year: the long-run climate of v shifted with the
  # baseline, this year's and last year's value with the anomalies (and their
  # spline terms recomputed).
  years <- as.integer(names(a))
  from <- years >= 0
  mods <- modifier_matrix(model, country, v, shift, cur = a[from], lag = c(0, a)[which(from)])
  off <- deviation_offset(model, country, v)
  at_offset <- offset_inputs(x, off)
  # With a convergence control the effect is not linear in the coefficients
  # (rho times the effects): the CI from the draws, as with the cap.
  rho <- convergence_rho(model)
  if (cap) {
    growth <- function(beta) {
      out <- growth_matrix(beta, model, v, plus_offset(x, off), mods, TRUE, years = n)
      if (off != 0) out <- out - growth_matrix(beta, model, v, at_offset, mods, TRUE, years = n)
      out
    }
    log_point <- accumulated(model, drop(growth(point_beta(model))), rho)
    log_draws <- accumulated(model, matrix(growth(coefficient_draws(model)), nrow = n), convergence_draws(model))
    lc <- capped_summary(log_point, matrix(log_draws, nrow = n))
  } else {
    G <- deviation_weights(model, v, plus_offset(x, off), mods, years = n)
    if (off != 0) G <- G - deviation_weights(model, v, at_offset, mods, years = n)
    G <- matrix(G, nrow = n, dimnames = list(NULL, names(model$coef)))
    if (is.null(rho)) {
      lc <- linear_combination(model, accumulated(model, G))
    } else {
      log_point <- accumulated(model, drop(G %*% model$coef), rho)
      log_draws <- accumulated(model, G %*% t(coefficient_draws(model)), convergence_draws(model))
      lc <- capped_summary(log_point, log_draws)
    }
  }
  data.frame(year = seq(0, horizon), deviation = term_inputs(x, FALSE), log_effect = lc$estimate,
             pct = cumulative_pct(model, lc$estimate), pct_low = cumulative_pct(model, lc$low),
             pct_high = cumulative_pct(model, lc$high))
}
