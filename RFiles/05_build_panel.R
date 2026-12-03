# Parameters
WINDOW_VARIANT <- Sys.getenv("WINDOW_VARIANT", "wave")                        # as in 02
suffix         <- if (WINDOW_VARIANT == "woman") "_womanwindow" else ""

# load data
tfr <- readRDS(file.path(P$data, paste0("tfr_regional_pooled", suffix, ".rds")))
pf  <- readRDS(file.path(P$data, "pfpr2001_region18.rds"))
wt  <- read.csv(file.path(P$data, "region_weights.csv"))


################################################################################
################################################################################
# Panel of 18 units and 32 years
################################################################################
################################################################################

# merge TFR, PfPR 2001 and regression weight
panel <- merge(tfr[, c("region18", "region_name", "year", "tfr", "babies", "exposure")],
               pf[, c("region18", "pfpr2001")], by = "region18")
panel <- merge(panel, wt, by = "region18")
panel <- panel[order(panel$region18, panel$year), ]
rownames(panel) <- NULL

MEDIAN_PFPR     <- median(pf$pfpr2001)
panel$post      <- as.integer(panel$year >= POST_YEAR)
panel$pfpr_post <- panel$pfpr2001 * panel$post                                  # PfPR x post, equation (1)
panel$ln_tfr    <- log(panel$tfr)
panel$high_pfpr <- as.integer(panel$pfpr2001 > MEDIAN_PFPR)                     # above the median
panel <- panel[, c("region18", "region_name", "year", "post", "tfr", "ln_tfr", "pfpr2001", "pfpr_post",
                   "high_pfpr", "regweight", "babies", "exposure")]


################################################################################
# Statistics of the panel (Section 3.3)
n_years <- YEAR_MAX - YEAR_MIN + 1
checks <- data.frame(
  check = c("region-years", "regions", "years", "first year", "last year", "missing TFR",
            "years with post = 1", "median PfPR 2001 (pp)", "regions above median", "sum of regression weights"),
  value = c(nrow(panel), length(unique(panel$region18)), n_years, YEAR_MIN, YEAR_MAX, sum(is.na(panel$tfr)),
            length(unique(panel$year[panel$post == 1])), round(MEDIAN_PFPR, 2),
            sum(panel$high_pfpr[panel$year == YEAR_MIN]), round(sum(wt$regweight), 1)))
log_check(checks, paste0("05_panel_checks", suffix))
################################################################################

################################################################################
# Table A.2
pre  <- panel$year < POST_YEAR
tab1 <- data.frame(region18 = REGION18$region18, region_name = REGION18$region_name)
tab1$pfpr2001   <- pf$pfpr2001[match(tab1$region18, pf$region18)]
tab1$high_pfpr  <- as.integer(tab1$pfpr2001 > MEDIAN_PFPR)
tab1$tfr_pre    <- as.numeric(tapply(panel$tfr[pre],  panel$region18[pre],  mean)[as.character(tab1$region18)])
tab1$tfr_post   <- as.numeric(tapply(panel$tfr[!pre], panel$region18[!pre], mean)[as.character(tab1$region18)])
tab1$diff       <- tab1$tfr_post - tab1$tfr_pre
tab1$weight_pct <- 100 * wt$regweight[match(tab1$region18, wt$region18)] / sum(wt$regweight)
tab1 <- tab1[order(tab1$pfpr2001), ]
w1   <- tab1$weight_pct
rows <- data.frame(region18 = NA, region_name = c("All 18 units, unweighted mean", "All 18 units, weighted mean"),
                   pfpr2001 = c(mean(tab1$pfpr2001), weighted.mean(tab1$pfpr2001, w1)), high_pfpr = NA,
                   tfr_pre  = c(mean(tab1$tfr_pre),  weighted.mean(tab1$tfr_pre,  w1)),
                   tfr_post = c(mean(tab1$tfr_post), weighted.mean(tab1$tfr_post, w1)),
                   diff = NA, weight_pct = c(NA, 100))
rows$diff <- rows$tfr_post - rows$tfr_pre
tab1 <- rbind(tab1, rows)
num  <- c("pfpr2001", "tfr_pre", "tfr_post", "diff", "weight_pct")
tab1[num] <- lapply(tab1[num], round, 2)
rownames(tab1) <- NULL
write.csv(tab1, file.path(P$output, paste0("05_table1_regions", suffix, ".csv")), row.names = FALSE)
################################################################################

################################################################################
# Table 1
summ <- function(x) data.frame(mean = mean(x), sd = sd(x), min = min(x), median = median(x), max = max(x), n = length(x))
tab2 <- rbind(
  cbind(variable = "PfPR2-10 2001 (pp), 18 units",                  summ(pf$pfpr2001)),
  cbind(variable = "Regression weight (sum of v005/1e6), 18 units", summ(wt$regweight)),
  cbind(variable = "TFR 15-39, region-years 1990-2021",             summ(panel$tfr)),
  cbind(variable = "TFR 15-39, region-years 1990-2002",             summ(panel$tfr[pre])),
  cbind(variable = "TFR 15-39, region-years 2003-2021",             summ(panel$tfr[!pre])))
stat <- c("mean", "sd", "min", "median", "max")
tab2[stat] <- lapply(tab2[stat], round, 2)
write.csv(tab2, file.path(P$output, paste0("05_table2_panel_summary", suffix, ".csv")), row.names = FALSE)
################################################################################

################################################################################
# Figure 3
# mean TFR of the units above and below the median PfPR 2001
trend <- data.frame(year = YEAR_MIN:YEAR_MAX)
hi    <- panel$high_pfpr == 1
trend$tfr_above <- as.numeric(tapply(panel$tfr[hi],  panel$year[hi],  mean))
trend$tfr_below <- as.numeric(tapply(panel$tfr[!hi], panel$year[!hi], mean))
trend$gap       <- trend$tfr_above - trend$tfr_below
log_check(cbind(trend[1], round(trend[-1], 3)), paste0("05_rawtrend_data", suffix))

pdf(file.path(P$output, paste0("05_rawtrend_median_split", suffix, ".pdf")), width = 7.5, height = 5)
plot(trend$year, trend$tfr_above, type = "l", lwd = 2, col = "firebrick", las = 1,
     ylim = range(c(trend$tfr_above, trend$tfr_below)) + c(-0.25, 0.25),
     xlab = "Year", ylab = "Mean regional TFR, ages 15-39",
     main = "Regional fertility by baseline malaria exposure, Tanzania mainland 1990-2021")
lines(trend$year, trend$tfr_below, lwd = 2, col = "steelblue")
abline(v = POST_YEAR, lty = 2, col = "grey40")
legend("topright", bty = "n", lwd = 2, col = c("firebrick", "steelblue"),
       legend = c("PfPR 2001 above median (9 units)", "PfPR 2001 below median (9 units)"))
plot(trend$year, trend$gap, type = "l", lwd = 2, las = 1,
     xlab = "Year", ylab = "Above minus below median, children",
     main = "Gap between the two groups (dotted line: mean gap 1990-2002)")
abline(v = POST_YEAR, lty = 2, col = "grey40")
abline(h = mean(trend$gap[trend$year < POST_YEAR]), lty = 3, col = "grey60")
dev.off()
################################################################################

# save data
attr(panel, "yob_variant") <- "consistent"                                    # as in 02
saveRDS(panel,   file.path(P$data, paste0("panel_region_year", suffix, ".rds")))
