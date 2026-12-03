# load data
panel <- readRDS(file.path(P$data, "panel_region_year.rds"))


################################################################################
# Figure 4
# change in mean TFR (2003-2021 minus 1990-2002) by unit
pre <- panel$year < POST_YEAR
u   <- panel[!duplicated(panel$region18), c("region18", "pfpr2001", "regweight")]
k   <- as.character(u$region18)
u$diff  <- as.numeric(tapply(panel$tfr[!pre], panel$region18[!pre], mean)[k]) -
           as.numeric(tapply(panel$tfr[pre],  panel$region18[pre],  mean)[k])
u$label <- sub(" \\(.*$", "", REGION18$region_name[match(u$region18, REGION18$region18)])

# weighted line, its slope equals the coefficient of equation (1)
fit <- lm(diff ~ pfpr2001, data = u, weights = regweight)

out_a <- file.path(P$output, "10_scatter_change_by_pfpr.pdf")
pdf(out_a, width = 7.5, height = 5)
par(mar = c(4.5, 4.5, 1, 1))
plot(u$pfpr2001, u$diff, type = "n", las = 1, xlim = c(0, 60), ylim = range(u$diff) + c(-0.15, 0.2),
     xlab = "PfPR 2001 (points)", ylab = "Change in TFR (children per woman)")
abline(h = 0, col = "grey50")
abline(fit, col = "firebrick", lwd = 2)
symbols(u$pfpr2001, u$diff, circles = sqrt(u$regweight), inches = 0.25, add = TRUE,
        fg = "steelblue", bg = adjustcolor("steelblue", alpha.f = 0.35))     # area = regression weight
dy    <- 0.25 * sqrt(u$regweight) / max(sqrt(u$regweight)) * diff(par("usr")[3:4]) / par("pin")[2]
below <- u$label %in% c("Iringa", "Morogoro", "Lindi")
text(u$pfpr2001, u$diff + ifelse(below, -dy, dy), u$label, pos = ifelse(below, 1, 3), offset = 0.25, cex = 0.7)
dev.off()
################################################################################
