library(fixest)

# Parameters
BOOT_B    <- 9999                           # as in 06
BOOT_SEED <- 2003                           # as in 06
AGE_4049  <- 6:7                            # age groups 40-44 and 45-49 at birth
AGE_1549  <- 1:7                            # age groups 15-19 to 45-49 at birth

# wild_boot() from 06
src06  <- parse(file.path(folder, "06_analysis.R"), keep.source = FALSE)
is_def <- vapply(src06, function(e) is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("wild_boot")), logical(1))
stopifnot(sum(is_def) == 1)
eval(src06[[which(is_def)]])
stopifnot(is.function(wild_boot))
rm(src06, is_def)

EXPECTED <- data.frame(                     # counts in the raw files
  wave        = c("TZ1991", "TZ1996", "TZ1999", "TZ2004", "TZ2010", "TZ2015", "TZ2022"),
  survey_year = c(1991L, 1996L, 1999L, 2004L, 2009L, 2015L, 2022L),
  n_women     = c(8718L, 7479L, 3060L, 8117L, 7743L, 11127L, 12686L),     # mainland women
  n_4049      = c(619L, 481L, 173L, 457L, 415L, 632L, 702L),              # births at ages 40-49
  n_1549      = c(26887L, 22173L, 8649L, 23642L, 22679L, 31414L, 33707L)  # births at ages 15-49
)

# load data, mainland only
women  <- readRDS(file.path(P$data, "dhs_women.rds"))
births <- readRDS(file.path(P$data, "dhs_births_long.rds"))
women  <- women[!women$zanzibar, ]
births <- births[!births$zanzibar, ]


################################################################################
################################################################################
# Births to women aged 40 to 49 by survey and unit
################################################################################
################################################################################

# all births in the birth histories, no ten-year window
births$is_4049 <- as.numeric(births$agegroupatbirth %in% AGE_4049)
births$is_1549 <- as.numeric(births$agegroupatbirth %in% AGE_1549)
women$one      <- 1
n49 <- sum_by(births, "is_4049",   c("wave", "region18"), as = "n_4049")
n15 <- sum_by(births, "is_1549",   c("wave", "region18"), as = "n_1549")
cw  <- sum_by(women,  "indweight", c("wave", "region18"), as = "regweight")   # weight by survey and unit
nw  <- sum_by(women,  "one",       c("wave", "region18"), as = "n_women")
cells <- merge(merge(merge(n49, n15, by = c("wave", "region18")), cw, by = c("wave", "region18")), nw, by = c("wave", "region18"))
cells$share_4049  <- cells$n_4049 / cells$n_1549
cells$survey_year <- women$survey_year[match(cells$wave, women$wave)]          # first year of fieldwork
cells$post        <- as.integer(cells$survey_year >= POST_YEAR)
pf <- readRDS(file.path(P$data, "pfpr2001_region18.rds"))
cells$pfpr2001    <- pf$pfpr2001[match(cells$region18, pf$region18)]
cells$region_name <- REGION18$region_name[match(cells$region18, REGION18$region18)]
cells$pfpr_post   <- cells$pfpr2001 * cells$post
cells <- cells[order(cells$region18, cells$survey_year), ]
rownames(cells) <- NULL


################################################################################
# Share of births to women aged 40 to 49 (Section 5.4 and Table D.7 notes)
shares <- data.frame(wave = c(EXPECTED$wave, "all waves"))
grp <- lapply(shares$wave, function(w) if (w == "all waves") seq_len(nrow(cells)) else which(cells$wave == w))
shares$survey_year  <- sapply(grp, function(j) if (length(unique(cells$survey_year[j])) == 1) cells$survey_year[j][1] else NA)
shares$n_women      <- sapply(grp, function(j) sum(cells$n_women[j]))
shares$n_4049       <- sapply(grp, function(j) sum(cells$n_4049[j]))
shares$n_1549       <- sapply(grp, function(j) sum(cells$n_1549[j]))
shares$share_pooled <- shares$n_4049 / shares$n_1549                           # births pooled over the units
shares$share_wmean  <- sapply(grp, function(j) weighted.mean(cells$share_4049[j], cells$regweight[j]))
shares$share_max    <- sapply(grp, function(j) max(cells$share_4049[j]))      # largest unit share
shares$ok <- c(shares$n_women[1:7] == EXPECTED$n_women & shares$n_4049[1:7] == EXPECTED$n_4049 &
               shares$n_1549[1:7] == EXPECTED$n_1549 & shares$survey_year[1:7] == EXPECTED$survey_year, NA)
shares[c("share_pooled", "share_wmean", "share_max")] <- lapply(shares[c("share_pooled", "share_wmean", "share_max")], round, 4)
log_check(shares, "09_older_women_shares")
################################################################################

################################################################################
# Table D.7
# change in the share with PfPR 2001 x post, unit effects only
panel  <- cells
G      <- length(unique(panel$region18))                               # clusters
N      <- nrow(panel)
FE     <- model.matrix(~ factor(region18), panel)                      # read by wild_boot()
crit_t <- qt(0.975, G - 1)
m49  <- feols(share_4049 ~ pfpr_post + post | region18, panel, weights = ~regweight, cluster = ~region18)
wb49 <- wild_boot(m49, "pfpr_post")

sd_pfpr    <- sd(pf$pfpr2001)                                                   # SD across the 18 units
mean_share <- weighted.mean(panel$share_4049, panel$regweight)
row49 <- data.frame(
  check = "share of births to women aged 40-49, all births, by wave x unit", outcome = "share (0-1)",
  coef_per_pp = wb49$beta, se_cluster = wb49$se, t = wb49$t, p_t17 = wb49$p_t, p_wild_bootstrap = wb49$p_boot,
  ci95_boot_low = wb49$ci_boot[1], ci95_boot_high = wb49$ci_boot[2], crit_bootstrap = wb49$crit_boot,
  coef_per_10pp = 10 * wb49$beta, se_per_10pp = 10 * wb49$se,
  coef_per_sd_pfpr = sd_pfpr * wb49$beta, se_per_sd_pfpr = sd_pfpr * wb49$se,
  effect_per_10pp_pctpoints   = 100 * 10 * wb49$beta,                           # percentage points per 10 points of PfPR
  effect_per_10pp_pct_of_mean = 100 * 10 * wb49$beta / mean_share,              # percent of the weighted mean share
  post_coef = coef(m49)[["post"]], post_se = se(m49)[["post"]],
  mean_share_weighted = mean_share, n_obs = N, n_clusters = G, n_waves = length(unique(panel$wave)),
  unit_fe = "yes", wave_fe = "no (post indicator, as Fortson)", weights = "sum of v005/1e6 by wave x unit",
  bootstrap = sprintf("wild cluster, null imposed, Rademacher, B = %d", wb49$B), boot_draws_dropped = wb49$n_fail)
num <- vapply(row49, is.numeric, logical(1))
row49[num] <- lapply(row49[num], signif, 4)
write.csv(row49, file.path(P$output, "09_older_women.csv"), row.names = FALSE)
################################################################################
