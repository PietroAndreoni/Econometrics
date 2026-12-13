# Stylized comparison of two deployment rules when the share of warming
# removed responds to the warming rate (proposed GSA_COUPLING = "warming").
#
#   x(t) = Phi( rho Phi^-1(F(r(t))) + sqrt(1 - rho^2) Phi^-1(u_x) )
#   r(t): trailing 20-year background warming trend (C a decade);
#   F:    reference CDF of r pooled over the 7 SSP scenarios x 1,001 FaIR
#         members x years 2025-2280 (deterministic FaIR, horizon-2300 store);
#   u_x = 0.5 (the median disposition), rho in {-1, 0, +1}.
# Rules (identical at constant x, i.e. rho = 0):
#   increment  S(t) = min(B(t), S(t-1) + (1 - x(t)) (B(t) - B(t-1)))  (the current rule);
#   level      masked M(t) = x(t) max(B(t) - B(2024), 0), S(t) = B(t) - M(t).
# Representative pathway: the pointwise median FaIR member under SSP1-2.6.
# Output: results/termination_coupling/coupling_rules_<scenario>.png

suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

SCENARIO <- Sys.getenv("COUPLING_SCENARIO", "ssp126")
STORE <- file.path("results", "termination_gsa_det_mtau_hz_frac_2300")
OUT_DIR <- file.path("results", "termination_coupling")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
TRAIL <- 20L; U_X <- 0.5; FROM <- 2025L; F_TO <- 2280L; PLOT_TO <- 2200L
RHOS <- c(-1, 0, 1)
RHO_COLS <- c("-1" = "#257de0", "0" = "#7a7a7a", "1" = "#ec4647")
RHO_LABS <- c("-1" = "ρ = −1\ncomplementarity", "0" = "ρ = 0\ncurrent design", "1" = "ρ = +1\nsubstitution")
SCEN_LABS <- c(ssp119 = "SSP1-1.9", ssp126 = "SSP1-2.6", ssp434 = "SSP4-3.4", ssp245 = "SSP2-4.5",
               ssp460 = "SSP4-6.0", ssp370 = "SSP3-7.0", ssp585 = "SSP5-8.5")

temp <- readRDS(file.path(STORE, "inputs.rds"))$fair$temperature
years <- as.integer(colnames(temp[[1]]))

# Trailing OLS trend over the last TRAIL years (C a decade), rows = members.
trailing_rate <- function(m) {
  tt <- seq_len(TRAIL) - mean(seq_len(TRAIL)); w <- tt / sum(tt^2)
  out <- matrix(NA_real_, nrow(m), ncol(m), dimnames = dimnames(m))
  for (j in TRAIL:ncol(m)) out[, j] <- m[, (j - TRAIL + 1L):j, drop = FALSE] %*% w
  10 * out
}
rates <- lapply(temp, trailing_rate)
pool_cols <- as.character(FROM:F_TO)
F_ref <- stats::ecdf(unlist(lapply(rates, function(r) r[, pool_cols])))

B <- apply(temp[[SCENARIO]], 2, stats::median)
r <- trailing_rate(matrix(B, 1, dimnames = list(NULL, names(B))))[1, ]
yrs <- FROM:PLOT_TO; ch <- as.character(yrs); B0 <- B[["2024"]]

share_of <- function(rho) {
  q <- pmin(pmax(F_ref(r[ch]), 1e-4), 1 - 1e-4)
  stats::pnorm(rho * stats::qnorm(q) + sqrt(1 - rho^2) * stats::qnorm(U_X))
}
paths <- do.call(rbind, lapply(RHOS, function(rho) {
  x <- share_of(rho)
  S <- numeric(length(yrs)); prevS <- B0; prevB <- B0
  for (k in seq_along(yrs)) {
    S[k] <- min(B[[ch[k]]], prevS + (1 - x[k]) * (B[[ch[k]]] - prevB)); prevS <- S[k]; prevB <- B[[ch[k]]]
  }
  rbind(data.frame(year = yrs, rho = as.character(rho), rule = "Increment rule (current)", x = x, masked = B[ch] - S),
        data.frame(year = yrs, rho = as.character(rho), rule = "Level rule", x = x, masked = x * pmax(B[ch] - B0, 0)))
}))
paths$rho <- factor(paths$rho, names(RHO_COLS))

theme_c <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
        plot.title = element_text(face = "bold", size = 11), plot.subtitle = element_text(colour = "grey35", size = 9.5),
        axis.title = element_text(size = 9.5, colour = "grey25"), legend.position = "none")
xsc <- scale_x_continuous(breaks = seq(2025, PLOT_TO, 25), limits = c(FROM, PLOT_TO + 32), expand = c(0, 0))
# End labels at the last year, spread to a minimum gap (share of the y range).
end_lab <- function(d, y, gap = 0.11) {
  v <- rlang::as_name(rlang::ensym(y))
  e <- d[d$year == PLOT_TO, ]; e$lab <- RHO_LABS[as.character(e$rho)]
  g <- gap * diff(range(c(0, d[[v]]), na.rm = TRUE))
  o <- order(e[[v]]); ly <- e[[v]][o]
  for (k in seq_along(ly)[-1]) ly[k] <- max(ly[k], ly[k - 1] + g)
  ly <- ly - max(0, (ly[length(ly)] - e[[v]][o][length(ly)]) / 2)  # recentre on the lines
  e$ly[o] <- ly
  geom_text(data = e, aes(x = PLOT_TO + 2, y = ly, label = lab, colour = rho), hjust = 0, size = 3, lineheight = 0.85)
}

bg <- data.frame(year = yrs, warming = B[ch] - B0, rate = r[ch])
p_a <- ggplot(bg, aes(year, warming)) + geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_line(linewidth = 0.9, colour = "grey15") + xsc + theme_c +
  labs(title = "a. Background warming", subtitle = sprintf("%s, median FaIR member, above 2024", SCEN_LABS[[SCENARIO]]),
       x = NULL, y = "C above 2024")
q_marks <- stats::quantile(unlist(lapply(rates, function(m) m[, pool_cols])), c(0.1, 0.5, 0.9))
p_b <- ggplot(bg, aes(year, rate)) + geom_hline(yintercept = q_marks, colour = "grey75", linetype = "dotted", linewidth = 0.4) +
  annotate("text", x = PLOT_TO + 2, y = q_marks, label = c("10th pct", "median", "90th pct"),
           hjust = 0, size = 2.8, colour = "grey45", vjust = -0.3) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_line(linewidth = 0.9, colour = "grey15") + xsc + theme_c +
  labs(title = "b. What the planner sees: trailing 20-year warming rate",
       subtitle = "Ranked against all scenarios x members x years 2025-2280 (dotted)", x = NULL, y = "C per decade")
sh <- paths[paths$rule == "Level rule", ]
p_c <- ggplot(sh, aes(year, x, colour = rho)) + geom_line(linewidth = 0.9) + end_lab(sh, x) +
  scale_colour_manual(values = RHO_COLS) + scale_y_continuous(labels = scales::percent, limits = c(0, 1)) + xsc + theme_c +
  labs(title = "c. Share of warming removed, x(t)", subtitle = "Median disposition (u_x = 0.5); same share under both rules",
       x = NULL, y = "Share removed")
p_d <- ggplot(paths, aes(year, masked, colour = rho, linetype = rule)) + geom_line(linewidth = 0.85) +
  end_lab(paths[paths$rule == "Level rule", ], masked) +
  scale_colour_manual(values = RHO_COLS, guide = "none") +
  scale_linetype_manual(values = c("Increment rule (current)" = "22", "Level rule" = "solid"), name = NULL) + xsc + theme_c +
  theme(legend.position = "bottom", legend.justification = "left",
        legend.key.width = unit(1.6, "lines")) +
  labs(title = "d. Warming masked, M(t) = B(t) - S(t)",
       subtitle = "Increment rule: the share applies to each year's warming; level rule: to all warming since 2024",
       x = NULL, y = "C masked")

fig <- (p_a + p_b) / (p_c + p_d) +
  plot_annotation(
    title = "Deployment that responds to the warming rate: increment vs level rule",
    caption = paste0("x(t) = Phi(rho Phi^-1(F(r(t))) + sqrt(1 - rho^2) Phi^-1(u_x)); F: pooled CDF of the trailing rate. ",
                     "Increment: S(t) = min(B(t), S(t-1) + (1 - x(t)) dB(t)). Level: M(t) = x(t) max(B(t) - B(2024), 0).\n",
                     "At rho = 0 the share is constant and both rules coincide (the grey lines overlap). Stylized: one pathway, deterministic FaIR."),
    theme = theme(plot.title = element_text(face = "bold", size = 13), plot.caption = element_text(colour = "grey40", size = 8.5, hjust = 0)))
out_png <- file.path(OUT_DIR, sprintf("coupling_rules_%s.png", SCENARIO))
ggsave(out_png, fig, width = 14, height = 8.5, dpi = 200, bg = "white")
utils::write.csv(paths, file.path(OUT_DIR, sprintf("coupling_rules_%s.csv", SCENARIO)), row.names = FALSE)
cat("Wrote", out_png, "\n")
print(aggregate(masked ~ rho + rule, paths[paths$year %in% c(2060, 2100, 2150), ], function(v) round(v, 2)))
