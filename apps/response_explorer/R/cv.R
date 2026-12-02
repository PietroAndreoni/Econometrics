# Out-of-sample performance of the settings' models by cross-validation, after
# Newell, Prest and Sexton (2021, JEEM 108, 102445; §3.3-3.4):
#
#   forecast: train on a window of `train` years, test on the `test` years
#     right after it; `windows` such windows rolling back from the last year
#     (tests ending in the last year, 5 years before, ...);
#   backcast: the mirror image, testing on the `test` years before each
#     training window, rolling forward from the first year;
#   K-fold: K random folds of country-years (not blocks), each tested once.
#
# Fixed effects. A test year has no year effect of its own in the forecast and
# backcast, so there (as the paper) the outcome and every built term of the
# model are demeaned by its effects (unit and year, unit, or year) on all its
# rows first, then fitted without effects on the training rows; the unit
# trends (t, t^2 of fe_slopes) stay in as unit-specific regressors, also
# demeaned, estimated on the training window and extrapolated. The loss is that
# of the demeaned outcome. K-fold refits the model with its own effects and
# predicts with them (the raw outcome). In every scheme a unit with fewer than
# CV_MIN_YEARS training years is out of that split's training and test rows.
# Forecast and backcast: a term constant in a split's training rows (the
# Soviet and Yugoslav collapse-year dummies outside the window) is left out of
# that split, and so are the test rows of the event it marks; otherwise its
# demeaned column, near zero in the training rows, gets a wild coefficient.
#
# The models compared: those of the shown settings on the same GDP source and
# outcome, all on the country-years they share (refitted there: the CV rows
# can be fewer than the model's own), plus for each its no-weather benchmark
# (the same model without the deviation terms: effects, controls, level terms
# of the trailing characteristics, convergence and quadratic controls kept).
# Losses: squared errors of the test rows, pooled over the splits.
#   RMSE, with its SE clustered by country (delta method);
#   gain from the weather terms, 1 - MSE / MSE of the model's benchmark;
#   pairwise tests of equal MSE (the mean difference of the squared errors,
#   SE clustered by country, 5%): better, worse or indifferent;
#   the Model Confidence Set (Hansen, Lunde and Nason 2011, T_max statistic,
#   elimination of the worst standardised loss against the average) over the
#   settings and the benchmarks, the bootstrap resampling countries.
# Forecast and backcast compare only models with the same effects (their
# outcome is demeaned by them; the paper's separate confidence sets); K-fold
# compares all.
#
# A convergence control (lagged GDP per capita) predicts with the observed GDP
# of the year before, test years included: one-year-ahead forecasts, a piece of
# information the other models do not have.

CV_MIN_YEARS <- 10L
CV_SEED <- 20211L
CV_SCHEMES <- c(forecast = "Forecast", backcast = "Backcast", kfold = "K-fold")
CV_DEFAULTS <- list(train = 20L, test = 5L, windows = 5L, k = 5L, alpha = 0.05, boot = 1000L)

cv_key <- function(d) paste(d$GID_1, d$year)

# The splits of `rows` (GID_1, year): a list of list(train, test) of logical
# vectors. `folds`: the K-fold fold of each row.
cv_splits <- function(rows, scheme, opt, folds = NULL) {
  y <- rows$year
  out <- switch(scheme,
    forecast = lapply(seq_len(opt$windows), function(w) {
      test_to <- max(y) - opt$test * (w - 1)
      test_from <- test_to - opt$test + 1
      list(train = y >= test_from - opt$train & y < test_from, test = y >= test_from & y <= test_to)
    }),
    backcast = lapply(seq_len(opt$windows), function(w) {
      test_from <- min(y) + opt$test * (w - 1)
      test_to <- test_from + opt$test - 1
      list(train = y > test_to & y <= test_to + opt$train, test = y >= test_from & y <= test_to)
    }),
    kfold = lapply(seq_len(opt$k), function(k) list(train = folds != k, test = folds == k)))
  # Units with too few training years: out of both.
  lapply(out, function(s) {
    n <- tapply(s$train, rows$GID_1, sum)
    ok <- rows$GID_1 %in% names(n)[n >= CV_MIN_YEARS]
    list(train = s$train & ok, test = s$test & ok)
  })
}

# The K-fold folds of country-year keys: a seeded draw over the sorted keys, so
# that a country-year is in the same fold in every model.
cv_folds <- function(keys, k) {
  u <- sort(unique(keys))
  f <- with_seed(CV_SEED, sample(rep_len(seq_len(k), length(u))))
  f[match(keys, u)]
}

# The formula of a design with terms `terms`.
cv_formula <- function(des, terms) {
  rhs <- if (length(terms)) paste(terms, collapse = " + ") else "1"
  stats::as.formula(paste(".outcome ~", rhs, "|", des$fe, if (!is.null(des$iv)) paste("|", des$iv)))
}
weather_term <- function(x) startsWith(x, "dev")

# Squared errors of the model of design `des` on its rows `d` (restricted to
# the common ones), with and without its weather terms, by scheme: a list
# (scheme) of data.frame(key, country, se, se0).
cv_model_losses <- function(des, d, opt, folds) {
  terms0 <- des$terms[!weather_term(des$terms)]
  out <- list()
  # K-fold: refit with the model's effects and predict with them.
  sp <- cv_splits(d, "kfold", opt, folds)
  e <- e0 <- rep(NA_real_, nrow(d))
  for (s in sp) {
    for (b in c(FALSE, TRUE)) {
      f <- cv_formula(des, if (b) terms0 else des$terms)
      m <- tryCatch(fixest::feols(f, data = d[s$train, ], notes = FALSE, warn = FALSE), error = function(x) NULL)
      if (is.null(m)) next
      p <- tryCatch(stats::predict(m, newdata = d[s$test, ]), error = function(x) rep(NA_real_, sum(s$test)))
      r <- d$.outcome[s$test] - p
      if (b) e0[s$test] <- r else e[s$test] <- r
    }
  }
  out$kfold <- data.frame(key = cv_key(d), country = d$GID_0, se = e^2, se0 = e0^2)
  # Forecast and backcast: demean by the effects first (on all the rows), the
  # unit trends as regressors.
  full <- fixest::feols(cv_formula(des, des$terms), data = d, notes = FALSE, warn = FALSE)
  rows <- d[fixest::obs(full), ]
  iv <- !is.null(des$iv)
  X <- if (iv) stats::model.matrix(full, type = "iv.exo") else stats::model.matrix(full, type = "rhs")
  X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  if (iv) {
    Z <- stats::model.matrix(full, type = "iv.inst")
    X <- cbind(X, stats::model.matrix(full, type = "iv.endo"))
  }
  endo <- if (iv) ncol(X) else integer(0)
  trend <- NULL
  if (length(des$slopes)) {
    trend <- do.call(cbind, lapply(des$slopes, function(z) {
      u <- sort(unique(rows$GID_1))
      M <- outer(rows$GID_1, u, `==`) * rows[[z]]
      colnames(M) <- paste0("trend_", z, "_", u)
      M
    }))
  }
  groups <- switch(des$effects, both = rows[c("GID_1", "year")], unit = rows["GID_1"], year = rows["year"])
  all <- cbind(.y = rows$.outcome, X, if (iv) Z, trend)
  dm <- fixest::demean(all, f = groups)
  y <- dm[, 1]
  Xd <- dm[, colnames(X), drop = FALSE]
  Zd <- if (iv) dm[, colnames(Z), drop = FALSE]
  Td <- if (!is.null(trend)) dm[, colnames(trend), drop = FALSE]
  unit_of_trend <- if (!is.null(trend)) sub("^trend_[^_]+_", "", colnames(trend))
  weather <- weather_term(colnames(Xd))
  predict_split <- function(s, keep) {
    tr <- s$train
    te <- s$test
    trained <- unique(rows$GID_1[tr])
    te <- te & rows$GID_1 %in% trained
    # A term constant in the training rows (before the demeaning: an event
    # dummy such as a collapse year that falls outside them) is not identified
    # there: out, and so are the test rows where it differs (an event the
    # training rows never saw). The same test rows with and without weather.
    first_tr <- which(tr)[1]
    unseen <- vapply(seq_len(ncol(X)), function(j) all(X[tr, j] == X[first_tr, j]), TRUE)
    for (j in which(unseen)) te <- te & X[, j] == X[first_tr, j]
    keep <- keep & !unseen
    A <- cbind(Xd[, keep, drop = FALSE], if (!is.null(Td)) Td[, unit_of_trend %in% trained, drop = FALSE])
    if (iv) {
      # 2SLS: the fitted endogenous column from the instruments and the exogenous terms.
      exo <- A[, setdiff(colnames(A), colnames(X)[endo]), drop = FALSE]
      first <- stats::lm.fit(cbind(exo, Zd)[tr, , drop = FALSE], A[tr, colnames(X)[endo]])
      fc <- first$coefficients
      fc[is.na(fc)] <- 0
      A_tr <- A[tr, , drop = FALSE]
      A_tr[, colnames(X)[endo]] <- cbind(exo, Zd)[tr, , drop = FALSE] %*% fc
      b <- stats::lm.fit(A_tr, y[tr])$coefficients
    } else {
      b <- stats::lm.fit(A[tr, , drop = FALSE], y[tr])$coefficients
    }
    b[is.na(b)] <- 0
    r <- rep(NA_real_, nrow(rows))
    r[te] <- y[te] - drop(A[te, , drop = FALSE] %*% b)
    r
  }
  for (scheme in c("forecast", "backcast")) {
    e <- e0 <- rep(NA_real_, nrow(rows))
    for (s in cv_splits(rows, scheme, opt)) {
      if (!any(s$train) || !any(s$test)) next
      r <- predict_split(s, rep(TRUE, ncol(Xd)))
      r0 <- predict_split(s, !weather)
      e[is.finite(r)] <- r[is.finite(r)]
      e0[is.finite(r0)] <- r0[is.finite(r0)]
    }
    out[[scheme]] <- data.frame(key = cv_key(rows), country = rows$GID_0, se = e^2, se0 = e0^2)
  }
  out
}

# The clustered SE of the mean of x (cluster g).
cv_mean_se <- function(x, g) {
  N <- length(x)
  S <- tapply(x - mean(x), g, sum)
  G <- length(S)
  sqrt(G / (G - 1) * sum(S^2)) / N
}
# The test of equal MSE of the squared errors a and b (same rows): a verdict
# for a against b and its p-value.
cv_compare <- function(a, b, g, level = NOISE_LEVEL) {
  d <- a - b
  se <- cv_mean_se(d, g)
  z <- mean(d) / se
  p <- if (is.finite(z)) 2 * stats::pnorm(-abs(z)) else NA_real_
  verdict <- if (!is.finite(p) || p >= level) "indifferent" else if (mean(d) < 0) "better" else "worse"
  list(verdict = verdict, p = p)
}

# The Model Confidence Set of the losses L (rows x models; clusters g) at
# level alpha, the T_max rule, B country bootstraps: the MCS p-value of each
# model (in the set: p >= alpha).
cv_mcs <- function(L, g, alpha, B) {
  M <- ncol(L)
  p_mcs <- stats::setNames(rep(1, M), colnames(L))
  if (M < 2) return(p_mcs)
  S <- rowsum(L, g)
  n <- as.numeric(table(g)[rownames(S)])
  G <- nrow(S)
  W <- with_seed(CV_SEED, matrix(stats::rmultinom(B, G, rep(1, G)), nrow = B, byrow = TRUE))
  boot <- (W %*% S) / drop(W %*% n)
  mean_loss <- colSums(S) / sum(n)
  alive <- seq_len(M)
  running <- 0
  while (length(alive) > 1) {
    d <- mean_loss[alive] - mean(mean_loss[alive])
    db <- boot[, alive, drop = FALSE] - rowMeans(boot[, alive, drop = FALSE])
    db <- sweep(db, 2, d)
    v <- colMeans(db^2)
    v[v <= 0] <- .Machine$double.eps
    t <- d / sqrt(v)
    t_max <- max(t)
    t_boot <- apply(sweep(db, 2, sqrt(v), "/"), 1, max)
    p <- mean(t_boot >= t_max)
    running <- max(running, p)
    if (p >= alpha) {
      p_mcs[alive] <- pmax(running, p)
      break
    }
    worst <- alive[which.max(t)]
    p_mcs[worst] <- running
    alive <- setdiff(alive, worst)
  }
  if (length(alive) == 1) p_mcs[alive] <- 1
  p_mcs
}

# The cross-validation of models `models` (fitted explorer models, with
# cv_design), named by their labels. Returns, by comparison group (GDP source
# and outcome), the common rows and, by scheme, a per-model summary, the
# pairwise verdicts against the first model of the group and the MCS.
cv_run <- function(models, opt = CV_DEFAULTS) {
  opt <- utils::modifyList(CV_DEFAULTS, opt)
  group <- vapply(models, function(m) paste(m$gdp, m$outcome %||% "log", sep = " | "), "")
  lapply(split(seq_along(models), factor(group, unique(group))), function(idx) {
    ms <- models[idx]
    keys <- Reduce(intersect, lapply(ms, function(m) cv_key(m$cv_design$data)))
    folds_all <- cv_folds(keys, opt$k)
    losses <- lapply(ms, function(m) {
      d <- m$cv_design$data
      d <- d[cv_key(d) %in% keys, ]
      cv_model_losses(m$cv_design, d, opt, folds_all[match(cv_key(d), keys)])
    })
    effects <- vapply(ms, function(m) m$cv_design$effects, "")
    schemes <- lapply(stats::setNames(names(CV_SCHEMES), names(CV_SCHEMES)), function(scheme) {
      l <- lapply(losses, `[[`, scheme)
      # The test rows every model (and benchmark) predicts.
      ok <- Reduce(intersect, lapply(l, function(x) x$key[is.finite(x$se) & is.finite(x$se0)]))
      at <- lapply(l, function(x) x[match(ok, x$key), ])
      g <- at[[1]]$country
      per_model <- lapply(seq_along(at), function(i) {
        a <- at[[i]]
        mse <- mean(a$se)
        mse0 <- mean(a$se0)
        rmse <- sqrt(mse)
        # The gain's SE by the delta method (country clusters).
        r <- mse / mse0
        gain_se <- cv_mean_se((a$se - r * a$se0) / mse0, g)
        cmp0 <- cv_compare(a$se, a$se0, g)
        list(rmse = rmse, rmse_se = cv_mean_se(a$se, g) / (2 * rmse), rmse0 = sqrt(mse0),
             gain = 1 - r, gain_se = gain_se, gain_p = cmp0$p, gain_verdict = cmp0$verdict)
      })
      against_first <- lapply(seq_along(at), function(i) {
        if (i == 1) return(NULL)
        if (scheme != "kfold" && effects[[i]] != effects[[1]]) return(list(verdict = "other effects: not comparable", p = NA))
        cv_compare(at[[i]]$se, at[[1]]$se, g)
      })
      # MCS: the models and their (distinct) benchmarks, by effects in the
      # forecast and backcast.
      sets <- if (scheme == "kfold") list(seq_along(at)) else split(seq_along(at), effects)
      in_mcs <- rep(NA_real_, length(at))
      bench_mcs <- rep(NA_real_, length(at))
      for (s in sets) {
        L <- do.call(cbind, lapply(s, function(i) at[[i]]$se))
        colnames(L) <- paste0("m", s)
        b <- do.call(cbind, lapply(s, function(i) at[[i]]$se0))
        colnames(b) <- paste0("b", s)
        keep_b <- !duplicated(t(round(b, 14)))
        all_L <- cbind(L, b[, keep_b, drop = FALSE])
        p <- cv_mcs(all_L, g, opt$alpha, opt$boot)
        in_mcs[s] <- p[paste0("m", s)]
        # A benchmark identical to an earlier one: that one's p-value.
        first_b <- colnames(b)[keep_b][match(data.frame(round(b, 14)), data.frame(round(b[, keep_b, drop = FALSE], 14)))]
        bench_mcs[s] <- p[first_b]
      }
      list(n = length(ok), countries = length(unique(g)), per_model = per_model,
           against_first = against_first, mcs = in_mcs, bench_mcs = bench_mcs)
    })
    list(models = idx, rows = length(keys), countries = length(unique(sub(" .*", "", keys))), schemes = schemes)
  })
}
