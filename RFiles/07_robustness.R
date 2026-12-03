library(fixest)

# Parameters
BOOT_B    <- 9999                           # as in 06
BOOT_SEED <- 2003                           # as in 06

# wild_boot() from 06
src06  <- parse(file.path(folder, "06_analysis.R"), keep.source = FALSE)
is_def <- vapply(src06, function(e) is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("wild_boot")), logical(1))
stopifnot(sum(is_def) == 1)
eval(src06[[which(is_def)]])
stopifnot(is.function(wild_boot))
rm(src06, is_def)

# load data
panel   <- readRDS(file.path(P$data, "panel_region_year.rds"))
panel <- panel[order(panel$region18, panel$year), ]
G      <- length(unique(panel$region18))                               # clusters
N      <- nrow(panel)
FE     <- model.matrix(~ factor(region18) + factor(year), panel)       # read by wild_boot()
crit_t <- qt(0.975, G - 1)                                             # 5 % two-sided, t(17)

t06  <- read.csv(file.path(P$output, "06_table3_baseline.csv"))        # results of 06

pre          <- panel$year < POST_YEAR
sd_pfpr      <- sd(panel$pfpr2001[panel$year == YEAR_MIN])                   # SD across the 18 units
tfr_pre_mean <- weighted.mean(panel$tfr[pre], panel$regweight[pre])          # weighted mean TFR 1990-2002
base06       <- setNames(t06$coef_per_pp, t06$outcome)
se06         <- setNames(t06$se_cluster,  t06$outcome)

# one row of the robustness table
rowC <- function(wb, check, outcome, ctrl_coef = NA_real_, ctrl_se = NA_real_) {
  lev   <- outcome == "TFR (levels)"
  pct10 <- if (lev) 100 * 10 * wb$beta / tfr_pre_mean else 100 * (exp(10 * wb$beta) - 1)
  data.frame(check = check, outcome = outcome,
             coef_per_pp = wb$beta, se_cluster = wb$se, t = wb$t, p_t17 = wb$p_t, p_wild_bootstrap = wb$p_boot,
             ci95_boot_low = wb$ci_boot[1], ci95_boot_high = wb$ci_boot[2], crit_bootstrap = wb$crit_boot,
             coef_per_10pp = 10 * wb$beta, se_per_10pp = 10 * wb$se,
             coef_per_sd_pfpr = sd_pfpr * wb$beta, se_per_sd_pfpr = sd_pfpr * wb$se, effect_per_10pp_pct = pct10,
             change_vs_06_per_10pp = 10 * (wb$beta - base06[[outcome]]),
             change_vs_06_in_se    = (wb$beta - base06[[outcome]]) / se06[[outcome]],
             ctrl_coef = ctrl_coef, ctrl_se = ctrl_se,
             n_obs = N, n_clusters = G, boot_draws_dropped = wb$n_fail)
}

rows <- list()
save_tableC <- function() {
  tabC <- do.call(rbind, rows)
  num  <- vapply(tabC, is.numeric, logical(1))
  tabC[num] <- lapply(tabC[num], signif, 4)
  rownames(tabC) <- NULL
  write.csv(tabC, file.path(P$output, "07_tableC_robustness.csv"), row.names = FALSE)
  invisible(tabC)
}


################################################################################
# Table D.5, panel A
# baseline fertility (TFR 1990) x post
base90 <- panel[panel$year == YEAR_MIN, c("region18", "tfr")]
panel$tfr_1990     <- base90$tfr[match(panel$region18, base90$region18)]
panel$tfr1990_post <- panel$tfr_1990 * panel$post

u <- base90
u$tfr_mean_1990_2002 <- as.numeric(tapply(panel$tfr[pre], panel$region18[pre], mean)[as.character(u$region18)])
u$pfpr2001           <- panel$pfpr2001[match(u$region18, panel$region18)]
log_check(data.frame(measure = c("TFR 1990", "mean TFR 1990-2002"),
                     cor_with_pfpr2001 = c(cor(u$tfr, u$pfpr2001), cor(u$tfr_mean_1990_2002, u$pfpr2001)),
                     n_units = nrow(u)), "07_convergence_overlap")

c1_lev <- feols(tfr    ~ pfpr_post + tfr1990_post | region18 + year, panel, weights = ~regweight, cluster = ~region18)
c1_log <- feols(ln_tfr ~ pfpr_post + tfr1990_post | region18 + year, panel, weights = ~regweight, cluster = ~region18)
wb1_lev <- wild_boot(c1_lev, "pfpr_post")
wb1_log <- wild_boot(c1_log, "pfpr_post")
rows$conv1990 <- rbind(
  rowC(wb1_lev, "baseline fertility (TFR 1990) x post", "TFR (levels)",
       ctrl_coef = coef(c1_lev)[["tfr1990_post"]], ctrl_se = se(c1_lev)[["tfr1990_post"]]),
  rowC(wb1_log, "baseline fertility (TFR 1990) x post", "log TFR",
       ctrl_coef = coef(c1_log)[["tfr1990_post"]], ctrl_se = se(c1_log)[["tfr1990_post"]]))
################################################################################

################################################################################
# Table D.5, panels B and C
# post = 1 from 2004 and from 2005
panel$post2004      <- as.integer(panel$year >= 2004)
panel$post2005      <- as.integer(panel$year >= 2005)
panel$pfpr_post2004 <- panel$pfpr2001 * panel$post2004
panel$pfpr_post2005 <- panel$pfpr2001 * panel$post2005

c2a_lev <- feols(tfr    ~ pfpr_post2004 | region18 + year, panel, weights = ~regweight, cluster = ~region18)
c2a_log <- feols(ln_tfr ~ pfpr_post2004 | region18 + year, panel, weights = ~regweight, cluster = ~region18)
c2b_lev <- feols(tfr    ~ pfpr_post2005 | region18 + year, panel, weights = ~regweight, cluster = ~region18)
c2b_log <- feols(ln_tfr ~ pfpr_post2005 | region18 + year, panel, weights = ~regweight, cluster = ~region18)

wb2a_lev <- wild_boot(c2a_lev, "pfpr_post2004")
wb2a_log <- wild_boot(c2a_log, "pfpr_post2004")
wb2b_lev <- wild_boot(c2b_lev, "pfpr_post2005")
wb2b_log <- wild_boot(c2b_log, "pfpr_post2005")

rows$post2004 <- rbind(rowC(wb2a_lev, "post = 1 from 2004", "TFR (levels)"),
                       rowC(wb2a_log, "post = 1 from 2004", "log TFR"))
rows$post2005 <- rbind(rowC(wb2b_lev, "post = 1 from 2005", "TFR (levels)"),
                       rowC(wb2b_log, "post = 1 from 2005", "log TFR"))
################################################################################

################################################################################
# Table D.2
# Kim's prevalence groups: below 20, 20 to 50, 50 to 75 percent
panel$pfpr_group <- cut(panel$pfpr2001, breaks = c(0, 20, 50, 75), right = FALSE,
                        labels = c("lt20", "20to50", "50to75"))
u3 <- panel[panel$year == YEAR_MIN, c("region18", "region_name", "pfpr2001", "pfpr_group")]
n_group <- table(u3$pfpr_group)                                        # units per group
panel$mid_post  <- as.integer(panel$pfpr_group == "20to50") * panel$post
panel$high_post <- as.integer(panel$pfpr_group == "50to75") * panel$post

c3_lev <- feols(tfr    ~ mid_post + high_post | region18 + year, panel, weights = ~regweight, cluster = ~region18)
c3_log <- feols(ln_tfr ~ mid_post + high_post | region18 + year, panel, weights = ~regweight, cluster = ~region18)

joint <- function(model) {                                             # both groups zero at once
  wj <- wild_boot(model, c("mid_post", "high_post"))
  wj
}
wj3_lev <- joint(c3_lev)
wj3_log <- joint(c3_log)

bin_row <- function(model, wj, outcome, param, group, n_units) {
  wb  <- wild_boot(model, param)
  lev <- outcome == "TFR (levels)"
  data.frame(outcome = outcome, group = group, n_units = n_units,
             coef = wb$beta, se_cluster = wb$se, t = wb$t, p_t17 = wb$p_t, p_wild_bootstrap = wb$p_boot,
             ci95_boot_low = wb$ci_boot[1], ci95_boot_high = wb$ci_boot[2], crit_bootstrap = wb$crit_boot,
             effect_pct = if (lev) 100 * wb$beta / tfr_pre_mean else 100 * (exp(wb$beta) - 1),
             joint_F = wj$F, joint_p_F = wj$p_F, joint_p_wild_bootstrap = wj$p_boot,
             n_obs = N, n_clusters = G, boot_draws_dropped = wb$n_fail + wj$n_fail)
}
bins <- rbind(bin_row(c3_lev, wj3_lev, "TFR (levels)", "mid_post",  "20-50 vs < 20", n_group[["20to50"]]),
              bin_row(c3_lev, wj3_lev, "TFR (levels)", "high_post", "50-75 vs < 20", n_group[["50to75"]]),
              bin_row(c3_log, wj3_log, "log TFR",      "mid_post",  "20-50 vs < 20", n_group[["20to50"]]),
              bin_row(c3_log, wj3_log, "log TFR",      "high_post", "50-75 vs < 20", n_group[["50to75"]]))
num <- vapply(bins, is.numeric, logical(1))
bins[num] <- lapply(bins[num], signif, 4)
write.csv(bins, file.path(P$output, "07_bins.csv"), row.names = FALSE)
################################################################################

################################################################################
# Table D.6, panel A
# window of ten years before each woman's interview (02 and 05 with WINDOW_VARIANT = "woman")
panel_main <- panel;  FE_main <- FE                                      # main panel, restored below
panel_w <- readRDS(file.path(P$data, "panel_region_year_womanwindow.rds"))
panel_w <- panel_w[order(panel_w$region18, panel_w$year), ]

# years in which the two series differ
d  <- abs(panel_w$tfr - panel_main$tfr)
dy <- data.frame(year = sort(unique(panel_main$year)))
dy$mean_abs_diff   <- as.numeric(tapply(d, panel_main$year, mean)[as.character(dy$year)])
dy$max_abs_diff    <- as.numeric(tapply(d, panel_main$year, max)[as.character(dy$year)])
dy$n_units_changed <- as.integer(tapply(d > 1e-10, panel_main$year, sum)[as.character(dy$year)])
dy[2:3] <- lapply(dy[2:3], round, 4)
log_check(dy[dy$n_units_changed > 0, ], "07_womanwindow_diff_by_year")

panel <- panel_w;  G <- length(unique(panel$region18));  N <- nrow(panel)
FE    <- model.matrix(~ factor(region18) + factor(year), panel)
c4_lev <- feols(tfr    ~ pfpr_post | region18 + year, panel, weights = ~regweight, cluster = ~region18)
c4_log <- feols(ln_tfr ~ pfpr_post | region18 + year, panel, weights = ~regweight, cluster = ~region18)
wb4_lev <- wild_boot(c4_lev, "pfpr_post")
wb4_log <- wild_boot(c4_log, "pfpr_post")
rows$womanwindow <- rbind(rowC(wb4_lev, "window per woman (ten years before own interview year)", "TFR (levels)"),
                          rowC(wb4_log, "window per woman (ten years before own interview year)", "log TFR"))
panel <- panel_main;  FE <- FE_main;  G <- length(unique(panel$region18));  N <- nrow(panel)
################################################################################

################################################################################
# Table D.5, panel D
# school enrolment gap of 1999 x post (08)
pedp <- readRDS(file.path(P$data, "pedp_region18.rds"))

u5 <- panel[panel$year == YEAR_MIN, c("region18", "pfpr2001")]
u5$gap_1999 <- pedp$gap_1999[match(u5$region18, pedp$region18)]
u5$gain     <- pedp$gain[match(u5$region18, pedp$region18)]
log_check(data.frame(measure = c("enrolment gap 1999", "enrolment gain 1999 to 2004-05"),
                     cor_with_pfpr2001 = c(cor(u5$gap_1999, u5$pfpr2001), cor(u5$gain, u5$pfpr2001)),
                     n_units = nrow(u5)), "07_pedp_overlap")

panel$gap_1999 <- pedp$gap_1999[match(panel$region18, pedp$region18)]
panel$gap_post <- panel$gap_1999 * panel$post
c5_lev <- feols(tfr    ~ pfpr_post + gap_post | region18 + year, panel, weights = ~regweight, cluster = ~region18)
c5_log <- feols(ln_tfr ~ pfpr_post + gap_post | region18 + year, panel, weights = ~regweight, cluster = ~region18)
wb5_lev <- wild_boot(c5_lev, "pfpr_post")
wb5_log <- wild_boot(c5_log, "pfpr_post")
rows$pedp <- rbind(
  rowC(wb5_lev, "PEDP: enrolment gap 1999 (share) x post", "TFR (levels)",
       ctrl_coef = coef(c5_lev)[["gap_post"]], ctrl_se = se(c5_lev)[["gap_post"]]),
  rowC(wb5_log, "PEDP: enrolment gap 1999 (share) x post", "log TFR",
       ctrl_coef = coef(c5_log)[["gap_post"]], ctrl_se = se(c5_log)[["gap_post"]]))
################################################################################

################################################################################
# Table D.5 and Table D.6, panel A
save_tableC()
################################################################################
