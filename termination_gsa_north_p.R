# The northern share of the injection against the precipitation (P) part of
# the impact of SUSTAINED geoengineering, for the world and for countries,
# from the per-run T / P effects of termination_gsa_pshare.R (pshare.rds:
# world) and termination_gsa_pshare_country.R (pshare_<ISO>.rds): the P effect
# D_P (% log points of GDP a year, averaged over 2025-H with the run's discount
# rate; positive: a gain) and the P share |D_P| / (|D_T| + |D_P|). Binned by
# north share (NORTH_BINS bins), median and interquartile range, by third of
# the deployment (the share of warming removed x, GSA_DEPLOY = fraction; the
# target rate otherwise); dashed: the never-deployed median.
# Writes <store>/gsa_north_p.png. From the project root, e.g.:
#   GSA_ECON=rff GSA_HORIZON=2300 GSA_TERM=hazard GSA_DEPLOY=fraction NORTH_P_ISO=IND,BRA Rscript termination_gsa_north_p.R

source("termination_gsa_setup.R")
suppressPackageStartupMessages(library(ggplot2))
NORTH_BINS <- 10L
ISO <- strsplit(Sys.getenv("NORTH_P_ISO", "IND,BRA"), ",")[[1]]
NAMES <- c(IND = "India", BRA = "Brazil", USA = "United States", CHN = "China", NGA = "Nigeria")
sample <- readRDS(file.path(GSA_DIR, "sample.rds"))
read_p <- function(file, region) {
  p <- readRDS(file.path(GSA_DIR, file))
  d <- merge(sample[c("id", "north", "rate")], p[c("id", "D_T", "D_P", "never_T", "never_P")], by = "id")
  d$region <- region
  d
}
d <- do.call(rbind, c(list(read_p("pshare.rds", "World")),
                      lapply(ISO, function(i) read_p(sprintf("pshare_%s.rds", i), NAMES[[i]] %||% i))))
d$region <- factor(d$region, unique(d$region))
d$p_share <- abs(d$D_P) / (abs(d$D_T) + abs(d$D_P))
d$never_share <- abs(d$never_P) / (abs(d$never_T) + abs(d$never_P))
cuts <- if (GSA_DEPLOY == "fraction") c(0, 1/3, 2/3, 1) else c(0, 0.1, 0.2, 0.3)
DEP_LABELS <- if (GSA_DEPLOY == "fraction") c("x 0-1/3 (light deployment)", "x 1/3-2/3", "x 2/3-1 (strong deployment)") else
  c("rate 0-0.1 C/decade (strong deployment)", "rate 0.1-0.2", "rate 0.2-0.3 (light deployment)")
d$deploy <- cut(d$rate, cuts, include.lowest = TRUE, labels = DEP_LABELS)
if (GSA_DEPLOY != "fraction") d$deploy <- factor(d$deploy, rev(DEP_LABELS))
d$bin <- cut(d$north, seq(0, 1, length.out = NORTH_BINS + 1L), include.lowest = TRUE, labels = FALSE)
PANELS <- c(D_P = "P effect of sustained geoengineering (% of GDP a year)", p_share = "P share of the sustained impact")
summ <- do.call(rbind, lapply(names(PANELS), function(v) {
  a <- stats::aggregate(d[[v]], d[c("region", "deploy", "bin")], function(x) stats::quantile(x, c(0.25, 0.5, 0.75)))
  data.frame(a[c("region", "deploy", "bin")], p25 = a$x[, 1], median = a$x[, 2], p75 = a$x[, 3], panel = PANELS[[v]])
}))
summ$north <- (summ$bin - 0.5) / NORTH_BINS
summ$panel <- factor(summ$panel, PANELS)
never <- rbind(stats::aggregate(cbind(value = never_P) ~ region, d, stats::median) |> transform(panel = PANELS[["D_P"]]),
               stats::aggregate(cbind(value = never_share) ~ region, d, stats::median) |> transform(panel = PANELS[["p_share"]]))
never$panel <- factor(never$panel, PANELS)
utils::write.csv(summ, file.path(GSA_DIR, "north_p.csv"), row.names = FALSE)

# Ordinal: steps 250 / 450 / 650 of the reference palette's blue ramp.
RAMP <- stats::setNames(c("#84b9f3", "#257de0", "#0f4a96"), levels(d$deploy))
p <- ggplot(summ, aes(north, median, colour = deploy, fill = deploy)) +
  geom_hline(data = never, aes(yintercept = value), colour = "grey45", linetype = "22", linewidth = 0.5) +
  geom_ribbon(aes(ymin = p25, ymax = p75), alpha = 0.12, colour = NA) +
  geom_line(linewidth = 1) + geom_point(size = 1.3) +
  facet_wrap(~ panel + region, nrow = 2, scales = "free_y", labeller = labeller(.multi_line = FALSE)) +
  scale_colour_manual(values = RAMP, name = "Deployment") + scale_fill_manual(values = RAMP, name = "Deployment") +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), labels = c("0 (all south)", "0.25", "0.5", "0.75", "1 (all north)")) +
  labs(title = "Northern share of the injection against the precipitation part of the sustained-geoengineering impact",
       x = "Northern share of the injection", y = "Median and interquartile range",
       caption = paste0(nrow(sample), " runs, binned by north share (", NORTH_BINS, " bins) and by third of the deployment.",
                        " Effects: % log points of GDP a year, averaged over 2025-", GSA_HORIZON,
                        " with the run's discount rate (positive: a gain). Dashed: median without deployment.")) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 11),
        strip.text = element_text(face = "bold", hjust = 0), legend.position = "top", legend.justification = "left")
ggsave(file.path(GSA_DIR, "gsa_north_p.png"), p, width = 14, height = 8.5, dpi = 200, bg = "white")
ends <- summ[summ$bin %in% c(1L, NORTH_BINS) & summ$deploy == levels(d$deploy)[3], c("panel", "region", "bin", "median")]
print(reshape(ends, idvar = c("panel", "region"), timevar = "bin", direction = "wide"), row.names = FALSE, digits = 3)
