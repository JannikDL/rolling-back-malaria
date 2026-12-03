# Parameters
AGE_LAB <- c("15-24", "25-34", "35-39")                    # age groups of 11

# load data
es_tab <- read.csv(file.path(P$output, "11_eventstudy_coefficients_agegroups.csv"))
d_all <- es_tab[es_tab$outcome == "TFR (levels)" & es_tab$reference_year == REF_YEAR, ]


################################################################################
# Figure 5
yl <- range(c(d_all$ci95_low, d_all$ci95_high, 0)) * 10    # common y-axis

es_panel <- function(d, main, first) {
  d <- d[order(d$year), ]
  plot(d$year, 10 * d$coef_per_pp, type = "n", ylim = yl, las = 1, xlab = "Year", ylab = "", yaxt = "n",
       main = main, font.main = 1, cex.main = 1)
  axis(2, las = 1, labels = first)
  if (first) mtext("Children per woman,\nper 10 pp PfPR 2001", side = 2, line = 3.25)
  abline(h = 0, col = "grey50")
  abline(v = POST_YEAR - 0.5, col = "grey50", lwd = 2)
  segments(d$year, 10 * d$ci95_low, d$year, 10 * d$ci95_high, col = "steelblue", lwd = 1.2)
  points(d$year, 10 * d$coef_per_pp, pch = 19, cex = 0.6, col = ifelse(d$year == d$reference_year[1], "grey30", "firebrick"))
}

out_file <- file.path(P$output, "11c_eventstudy_agegroups.pdf")
pdf(out_file, width = 8, height = 3.4)
par(mfrow = c(1, 3), oma = c(0, 5.6, 0, 0), mar = c(4.5, 0.4, 2, 0.8))
par(cex = 1)
for (a in AGE_LAB) es_panel(d_all[d_all$age_group == a, ], paste("Ages", a), a == AGE_LAB[1])
dev.off()
################################################################################
