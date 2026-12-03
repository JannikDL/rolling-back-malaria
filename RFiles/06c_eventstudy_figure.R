# load data
es_tab <- read.csv(file.path(P$output, "06_eventstudy_coefficients.csv"))


################################################################################
# Figure 2
# page 1: levels, reference year 2002, as in the thesis
es_plot <- function(d, main, ylab) {
  d  <- d[order(d$year), ]
  yl <- range(c(d$ci95_low, d$ci95_high, 0)) * 10
  plot(d$year, 10 * d$coef_per_pp, type = "n", ylim = yl, las = 1, xlab = "Year", ylab = ylab, main = main, cex.main = 0.95)
  abline(h = 0, col = "grey50")
  abline(v = POST_YEAR - 0.5, col = "grey50", lwd = 2)
  segments(d$year, 10 * d$ci95_low, d$year, 10 * d$ci95_high, col = "steelblue", lwd = 1.5)
  points(d$year, 10 * d$coef_per_pp, pch = 19, col = ifelse(d$year == d$reference_year[1], "grey30", "firebrick"))
}

out_file <- file.path(P$output, "06c_eventstudy_nonotes.pdf")
pdf(out_file, width = 8, height = 5.5)
par(mar = c(4.5, 4.5, 3, 1))
es_plot(es_tab[es_tab$outcome == "TFR (levels)" & es_tab$reference_year == 2002, ],
        "Event study, eq. (2): regional TFR (ages 15-39), reference year 2002", "Children per woman, per 10 pp PfPR 2001")
es_plot(es_tab[es_tab$outcome == "log TFR" & es_tab$reference_year == 2002, ],
        "Event study, eq. (2): log regional TFR, reference year 2002", "log points (x 100 = percent), per 10 pp PfPR 2001")
es_plot(es_tab[es_tab$outcome == "TFR (levels)" & es_tab$reference_year == 2001, ],
        "Event study, reference year 2001 (PEDP check): regional TFR", "Children per woman, per 10 pp PfPR 2001")
es_plot(es_tab[es_tab$outcome == "log TFR" & es_tab$reference_year == 2001, ],
        "Event study, reference year 2001 (PEDP check): log regional TFR", "log points (x 100 = percent), per 10 pp PfPR 2001")
dev.off()
################################################################################
