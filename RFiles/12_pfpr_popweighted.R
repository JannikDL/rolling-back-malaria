library(fixest)

# Parameters
BOOT_B    <- 9999                           # as in 06
BOOT_SEED <- 2003                           # as in 06
PRE_BINS  <- list("1990-1993" = 1990:1993, "1994-1997" = 1994:1997, "1998-2001" = 1998:2001)   # as in 06
BIN_LAB   <- names(PRE_BINS)
bin_vars  <- paste0("bin_", gsub("-", "_", BIN_LAB))
CHECK_LAB <- "PfPR 2001, population-weighted (district values from Kim, weights: district population 2001)"

ZANZIBAR <- c("Kaskazini Pemba", "Kaskazini Unguja", "Kusini Pemba", "Kusini Unguja", "Mjini Magharibi")
CW12 <- data.frame(                                                               # regions of the district file -> 18 units
  Name_1   = c("Dodoma", "Arusha", "Manyara", "Kilimanjaro", "Tanga", "Morogoro", "Pwani", "Dar-es-salaam", "Lindi",
               "Mtwara", "Ruvuma", "Iringa", "Njombe", "Mbeya", "Singida", "Tabora", "Rukwa", "Katavi", "Kigoma",
               "Shinyanga", "Kagera", "Mwanza", "Simiyu", "Geita", "Mara"),
  region18 = c(1L, 2L, 2L, 3L, 4L, 5L, 6L, 7L, 8L,
               9L, 10L, 11L, 11L, 12L, 13L, 14L, 15L, 15L, 16L,
               17L, 17L, 17L, 17L, 17L, 20L))

f_kim <- file.path(raw, "Tanzania_pfpr_2001.xlsx")
f_pan <- file.path(P$data, "panel_region_year.rds")
f_pf  <- file.path(P$data, "pfpr2001_region18.rds")
f_t06 <- file.path(P$output, "06_table3_baseline.csv")

# wild_boot() from 06
src06  <- parse(file.path(folder, "06_analysis.R"), keep.source = FALSE)
is_def <- vapply(src06, function(e) is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("wild_boot")), logical(1))
stopifnot(sum(is_def) == 1)
eval(src06[[which(is_def)]])
stopifnot(is.function(wild_boot))
rm(src06, is_def)


################################################################################
################################################################################
# PfPR 2001 as the population-weighted mean of the district values
################################################################################
################################################################################

warn_log <- character(0)                    # warnings, counted in the checks
withCallingHandlers({

# district file, mainland districts, mean by unit weighted by population
kim <- as.data.frame(readxl::read_excel(f_kim, sheet = 1))
kim$mainland <- !(kim$Name_1 %in% ZANZIBAR)
n_hit        <- vapply(kim$Name_1, function(x) sum(CW12$Name_1 == x), integer(1))
kim$region18 <- CW12$region18[match(kim$Name_1, CW12$Name_1)]
check1 <- all(n_hit[kim$mainland] == 1) && all(n_hit[!kim$mainland] == 0) && sum(kim$mainland) == 159 &&
          !anyNA(kim$region18[kim$mainland]) && setequal(kim$region18[kim$mainland], REGION18$region18)

ml  <- kim[kim$mainland, ]
key <- as.character(REGION18$region18)
pf04 <- readRDS(f_pf)
u18 <- data.frame(region18 = REGION18$region18, region_name = REGION18$region_name)
u18$pfpr2001_area        <- pf04$pfpr2001[match(u18$region18, pf04$region18)]
u18$pfpr2001_popweighted <- 100 * as.numeric((tapply(ml$Pop * ml$PfPR_rmean, ml$region18, sum) /
                                              tapply(ml$Pop, ml$region18, sum))[key])
u18$n_districts          <- as.integer(tapply(ml$Pop, ml$region18, length)[key])
u18$pop                  <- as.numeric(tapply(ml$Pop, ml$region18, sum)[key])
d_min  <- 100 * as.numeric(tapply(ml$PfPR_rmean, ml$region18, min)[key])
d_max  <- 100 * as.numeric(tapply(ml$PfPR_rmean, ml$region18, max)[key])
check2 <- all(u18$pfpr2001_popweighted >= d_min - 1e-9 & u18$pfpr2001_popweighted <= d_max + 1e-9)

# districts with their unit (never uploaded, see the README)
cw_log <- data.frame(ID_2 = kim$ID_2, Name_1 = kim$Name_1, Name_2 = kim$Name_2, region18 = kim$region18,
                     region_name = REGION18$region_name[match(kim$region18, REGION18$region18)],
                     mainland = kim$mainland, Pop = round(kim$Pop), pfpr2001_pp = round(100 * kim$PfPR_rmean, 2))

# both measures by unit (Table C.2)
expo <- u18[, c("region18", "region_name", "pfpr2001_area", "pfpr2001_popweighted")]
expo$diff                 <- expo$pfpr2001_popweighted - expo$pfpr2001_area
expo$rank_area            <- as.integer(rank(-expo$pfpr2001_area))
expo$rank_popweighted     <- as.integer(rank(-expo$pfpr2001_popweighted))
expo$cor_area_popweighted <- cor(expo$pfpr2001_area, expo$pfpr2001_popweighted)
num <- c("pfpr2001_area", "pfpr2001_popweighted", "diff", "cor_area_popweighted")
expo_out <- expo
expo_out[num] <- lapply(expo_out[num], signif, 4)

# panel of 05 with the new measure
panel   <- readRDS(f_pan)
t06     <- read.csv(f_t06)
panel$pfpr_pw      <- u18$pfpr2001_popweighted[match(panel$region18, u18$region18)]
panel$pfpr_pw_post <- panel$pfpr_pw * panel$post
panel <- panel[order(panel$region18, panel$year), ]
G <- length(unique(panel$region18));  N <- nrow(panel)

pre          <- panel$year < POST_YEAR
sd_area      <- sd(panel$pfpr2001[panel$year == YEAR_MIN])
sd_pw        <- sd(panel$pfpr_pw[panel$year == YEAR_MIN])
tfr_pre_mean <- weighted.mean(panel$tfr[pre], panel$regweight[pre])
crit_t       <- qt(0.975, G - 1)
FE <- model.matrix(~ factor(region18) + factor(year), panel)

# equation (1): control with the area mean (as in 06), then the new measure
fit_fe <- function(y, rhs) feols(as.formula(paste(y, "~", rhs, "| region18 + year")), panel,
                                 weights = ~regweight, cluster = ~region18)
eq1 <- function(v) {
  m_lev  <- fit_fe("tfr", v);  m_log <- fit_fe("ln_tfr", v)
  wb_lev <- wild_boot(m_lev, v);  wb_lev$outcome <- "TFR (levels)"
  wb_log <- wild_boot(m_log, v);  wb_log$outcome <- "log TFR"
  list(m_lev = m_lev, m_log = m_log, wb_lev = wb_lev, wb_log = wb_log)
}

est_area <- eq1("pfpr_post")
ctrl <- data.frame(outcome   = c("TFR (levels)", "log TFR"),
                   coef_12   = c(est_area$wb_lev$beta,   est_area$wb_log$beta),   coef_06   = t06$coef_per_pp,
                   se_12     = c(est_area$wb_lev$se,     est_area$wb_log$se),     se_06     = t06$se_cluster,
                   p_boot_12 = c(est_area$wb_lev$p_boot, est_area$wb_log$p_boot), p_boot_06 = t06$p_wild_bootstrap)
check3 <- isTRUE(all.equal(signif(ctrl$coef_12, 4),   ctrl$coef_06)) &&
          isTRUE(all.equal(signif(ctrl$se_12, 4),     ctrl$se_06)) &&
          isTRUE(all.equal(signif(ctrl$p_boot_12, 4), ctrl$p_boot_06))

est_pw <- eq1("pfpr_pw_post")

# row of the robustness table, as in 07
base06 <- setNames(t06$coef_per_pp, t06$outcome)
se06   <- setNames(t06$se_cluster,  t06$outcome)
rowC <- function(wb) {
  lev   <- wb$outcome == "TFR (levels)"
  pct10 <- if (lev) 100 * 10 * wb$beta / tfr_pre_mean else 100 * (exp(10 * wb$beta) - 1)
  data.frame(check = CHECK_LAB, outcome = wb$outcome,
             coef_per_pp = wb$beta, se_cluster = wb$se, t = wb$t, p_t17 = wb$p_t, p_wild_bootstrap = wb$p_boot,
             ci95_boot_low = wb$ci_boot[1], ci95_boot_high = wb$ci_boot[2], crit_bootstrap = wb$crit_boot,
             coef_per_10pp = 10 * wb$beta, se_per_10pp = 10 * wb$se,
             coef_per_sd_pfpr = sd_pw * wb$beta, se_per_sd_pfpr = sd_pw * wb$se, effect_per_10pp_pct = pct10,
             change_vs_06_per_10pp = 10 * (wb$beta - base06[[wb$outcome]]),
             change_vs_06_in_se    = (wb$beta - base06[[wb$outcome]]) / se06[[wb$outcome]],
             ctrl_coef = NA_real_, ctrl_se = NA_real_,
             n_obs = N, n_clusters = G, boot_draws_dropped = wb$n_fail, sd_exposure_pp = sd_pw)
}
tabC <- rbind(rowC(est_pw$wb_lev), rowC(est_pw$wb_log))
num  <- vapply(tabC, is.numeric, logical(1))
tabC[num] <- lapply(tabC[num], signif, 4)
rownames(tabC) <- NULL

# equation (2) and the pre-period tests with the new measure, as in 06
es_fit <- function(y, ref) fit_fe(y, sprintf("i(year, pfpr_pw, ref = %d)", ref))
es <- list(lev_2002 = es_fit("tfr", 2002), log_2002 = es_fit("ln_tfr", 2002),
           lev_2001 = es_fit("tfr", 2001), log_2001 = es_fit("ln_tfr", 2001))

panel$trend_pre <- panel$pfpr_pw * (panel$year - REF_YEAR) * as.integer(pre)
for (k in seq_along(PRE_BINS)) panel[[bin_vars[k]]] <- panel$pfpr_pw * as.integer(panel$year %in% PRE_BINS[[k]])
lags_only <- sprintf("i(year, pfpr_pw, ref = %d:%d)", YEAR_MIN, REF_YEAR)

test_row <- function(model, outcome, ref, params, what) {
  wb <- wild_boot(model, params)
  data.frame(outcome = outcome, reference_year = ref, test = what,
             coef_per_pp = if (wb$q == 1) wb$beta else NA, se_cluster = if (wb$q == 1) wb$se else NA,
             stat = if (wb$q == 1) wb$t else wb$F, df1 = wb$q, df2 = G - 1,
             p_cluster = if (wb$q == 1) wb$p_t else wb$p_F, p_wild_bootstrap = wb$p_boot, boot_draws_dropped = wb$n_fail)
}
lead_names <- function(m, ref) grep(paste0("year::(", paste(setdiff(YEAR_MIN:2002, ref), collapse = "|"), "):"),
                                    names(coef(m)), value = TRUE)
pretrend <- NULL
for (o in c("TFR (levels)", "log TFR")) {
  yname   <- if (o == "TFR (levels)") "tfr" else "ln_tfr"
  m2002   <- if (o == "TFR (levels)") es$lev_2002 else es$log_2002
  m2001   <- if (o == "TFR (levels)") es$lev_2001 else es$log_2001
  m_bin   <- fit_fe(yname, paste(c(bin_vars, lags_only), collapse = " + "))
  m_trend <- fit_fe(yname, paste("trend_pre", lags_only, sep = " + "))
  pretrend <- rbind(pretrend,
    test_row(m2002, o, 2002, lead_names(m2002, 2002), "joint: 12 leads 1990-2001 = 0 (ref. 2002)"),
    test_row(m2001, o, 2001, lead_names(m2001, 2001), "joint: 12 leads 1990-2000, 2002 = 0 (ref. 2001)"),
    do.call(rbind, lapply(seq_along(PRE_BINS), function(k)
      test_row(m_bin, o, 2002, bin_vars[k], paste0("binned lead: PfPR (pop.-weighted) x 1[", BIN_LAB[k], "]")))),
    test_row(m_bin, o, 2002, bin_vars, "joint: 3 binned leads = 0"),
    test_row(m_trend, o, 2002, "trend_pre", "linear pre-trend: PfPR (pop.-weighted) x (year - 2002), 1990-2002 (per year and pp)"))
}
n_boot_calls <- 4 + nrow(pretrend)
n_fail_all   <- sum(est_area$wb_lev$n_fail, est_area$wb_log$n_fail, est_pw$wb_lev$n_fail, est_pw$wb_log$n_fail,
                    pretrend$boot_draws_dropped)

}, warning = function(w) warn_log <<- c(warn_log, conditionMessage(w)))


################################################################################
# Table C.2, columns (4) and (5)
write.csv(expo_out, file.path(P$output, "12_exposure_by_unit.csv"),                    row.names = FALSE)
################################################################################

################################################################################
# Table D.6, panel B
write.csv(tabC,     file.path(P$output, "12_tableC_popweighted.csv"),                  row.names = FALSE)
################################################################################

################################################################################
# Districts above 75 (Sections 4.4 and 6, Appendix C), Kim's district values
write.csv(cw_log,   file.path(P$data,   "12_district_crosswalk.csv"),                  row.names = FALSE)
################################################################################

################################################################################
# Checks (Section 5.4 and Table C.2 notes)
check4 <- n_fail_all == 0 && length(warn_log) == 0
checks <- data.frame(
  check = c("districts in the file", "mainland districts", "Zanzibar districts dropped", "units", "fewest districts in a unit",
            "population, all districts", "population, mainland districts",
            "check 1: crosswalk complete and unique", "check 2: unit values within the range of their districts",
            "check 2: smallest distance to the district range (pp)",
            "new measure: min (pp)", "new measure: max (pp)", "new measure: mean (pp)", "new measure: SD across units (pp)",
            "area mean: SD across units (pp)", "correlation of the two measures", "largest absolute difference (pp)",
            "control, levels: coef (12)", "control, levels: coef (06)", "control, levels: SE (12)", "control, levels: SE (06)",
            "control, levels: bootstrap p (12)", "control, levels: bootstrap p (06)",
            "control, logs: coef (12)", "control, logs: coef (06)", "control, logs: SE (12)", "control, logs: SE (06)",
            "control, logs: bootstrap p (12)", "control, logs: bootstrap p (06)",
            "check 3: control reproduces 06_table3_baseline.csv", "bootstrap calls", "bootstrap draws dropped, all calls",
            "warnings in sections 1-7", "check 4: no draw dropped, no warning",
            "region-years", "clusters (regions)", "weighted mean TFR 1990-2002", "bootstrap replications", "bootstrap seed",
            "critical value t(17), 5 % two-sided", "bootstrap critical value |t*|, levels", "bootstrap critical value |t*|, logs",
            "hand-rolled vs fixest: beta ratio (levels)", "hand-rolled vs fixest: SE ratio (levels)"),
  value = c(nrow(kim), sum(kim$mainland), sum(!kim$mainland), length(unique(ml$region18)), min(u18$n_districts),
            round(sum(kim$Pop)), round(sum(ml$Pop)), as.character(check1), as.character(check2),
            round(min(u18$pfpr2001_popweighted - d_min, d_max - u18$pfpr2001_popweighted), 2),
            round(min(u18$pfpr2001_popweighted), 2), round(max(u18$pfpr2001_popweighted), 2),
            round(mean(u18$pfpr2001_popweighted), 2), round(sd_pw, 2), round(sd_area, 2),
            signif(expo$cor_area_popweighted[1], 4), round(max(abs(expo$diff)), 2),
            signif(ctrl$coef_12[1], 4), ctrl$coef_06[1], signif(ctrl$se_12[1], 4), ctrl$se_06[1],
            signif(ctrl$p_boot_12[1], 4), ctrl$p_boot_06[1],
            signif(ctrl$coef_12[2], 4), ctrl$coef_06[2], signif(ctrl$se_12[2], 4), ctrl$se_06[2],
            signif(ctrl$p_boot_12[2], 4), ctrl$p_boot_06[2],
            as.character(check3), n_boot_calls, n_fail_all, length(warn_log), as.character(check4),
            N, G, round(tfr_pre_mean, 3), BOOT_B, BOOT_SEED, round(crit_t, 3),
            round(est_pw$wb_lev$crit_boot, 3), round(est_pw$wb_log$crit_boot, 3),
            signif(est_pw$wb_lev$beta / coef(est_pw$m_lev)[["pfpr_pw_post"]], 10),
            signif(est_pw$wb_lev$se / se(est_pw$m_lev)[["pfpr_pw_post"]], 10)))
log_check(checks, "12_checks_popweighted")
################################################################################
