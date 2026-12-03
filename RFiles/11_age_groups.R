library(fixest)

# Parameters
BOOT_B    <- 9999                                                              # as in 06
BOOT_SEED <- 2003                                                              # as in 06
PRE_BINS  <- list("1990-1993" = 1990:1993, "1994-1997" = 1994:1997, "1998-2001" = 1998:2001)   # as in 06
BIN_LAB   <- names(PRE_BINS)
bin_vars  <- paste0("bin_", gsub("-", "_", BIN_LAB))
AGE_SPLIT <- list("15-24" = 1:2, "25-34" = 3:4, "35-39" = 5L)                  # five-year groups in each age group
AGE_LAB   <- names(AGE_SPLIT)
age_vars  <- paste0("tfr_", gsub("-", "", AGE_LAB))
log_vars  <- paste0("ln_", age_vars)
TOL       <- 1e-10                                                             # tolerance of the checks

# wild_boot() from 06
src06  <- parse(file.path(folder, "06_analysis.R"), keep.source = FALSE)
is_def <- vapply(src06, function(e) is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("wild_boot")), logical(1))
stopifnot(sum(is_def) == 1)
eval(src06[[which(is_def)]])
stopifnot(is.function(wild_boot))
rm(src06, is_def)


################################################################################
################################################################################
# Results by age group: partial TFR for ages 15-24, 25-34 and 35-39
################################################################################
################################################################################

warn_log <- character(0)                                                       # warnings, counted in the checks

withCallingHandlers({

  # ASFR by unit, year and five-year group, as in 02
  women  <- readRDS(file.path(P$data, "dhs_women.rds"))
  births <- readRDS(file.path(P$data, "dhs_births_long.rds"))
  women  <- women[!women$zanzibar, ]
  births <- births[!births$zanzibar, ]

  births$year <- births$yob
  births <- births[births$survey_year - births$year <= WINDOW & births$survey_year - births$year > 0, ]
  births <- births[births$agegroupatbirth %in% AGEGROUPS, ]
  names(births)[names(births) == "agegroupatbirth"] <- "agegroup"
  babies_pooled <- sum_by(births, "indweight", c("region18", "year", "agegroup"), as = "babies")

  women$year_cmc     <- cmc_year(women$v011)
  women$month_cmc    <- cmc_month(women$v011)
  women$percent_pre  <- women$month_cmc / 12
  women$percent_post <- 1 - women$percent_pre

  n  <- nrow(women)
  ex <- women[rep(seq_len(n), each = WINDOW),
              c("wave", "region18", "survey_year", "indweight", "year_cmc", "percent_pre", "percent_post")]
  ex$year          <- ex$survey_year - rep(1:WINDOW, times = n)
  ex$agegroup_pre  <- floor((ex$year - ex$year_cmc - 1) / 5) - 2
  ex$agegroup_post <- floor((ex$year - ex$year_cmc) / 5) - 2

  one <- ex[ex$agegroup_pre == ex$agegroup_post, ]
  two <- ex[ex$agegroup_pre != ex$agegroup_post, ]
  pieces <- rbind(
    data.frame(wave = one$wave, region18 = one$region18, year = one$year,
               agegroup = one$agegroup_pre,  exposure = 1 * one$indweight),
    data.frame(wave = two$wave, region18 = two$region18, year = two$year,
               agegroup = two$agegroup_pre,  exposure = two$percent_pre  * two$indweight),
    data.frame(wave = two$wave, region18 = two$region18, year = two$year,
               agegroup = two$agegroup_post, exposure = two$percent_post * two$indweight)
  )
  pieces <- pieces[pieces$agegroup %in% AGEGROUPS, ]
  exposure_pooled <- sum_by(pieces, "exposure", c("region18", "year", "agegroup"))

  by   <- c("region18", "year")
  keys <- unique(exposure_pooled[by])
  grid <- keys[rep(seq_len(nrow(keys)), each = length(AGEGROUPS)), , drop = FALSE]
  grid$agegroup <- rep(AGEGROUPS, times = nrow(keys))
  grid <- merge(grid, exposure_pooled, by = c(by, "agegroup"), all.x = TRUE)
  grid <- merge(grid, babies_pooled,   by = c(by, "agegroup"), all.x = TRUE)
  grid$babies[is.na(grid$babies)]     <- 0
  grid$exposure[is.na(grid$exposure)] <- 0
  grid$asfr <- ifelse(grid$exposure > 0, grid$babies / grid$exposure, NA_real_)

  cells <- grid[grid$year >= YEAR_MIN & grid$year <= YEAR_MAX, ]
  cells <- cells[order(cells$region18, cells$year, cells$agegroup), ]
  rownames(cells) <- NULL

  # panel of 05, series of 02, partial TFR
  panel   <- readRDS(file.path(P$data, "panel_region_year.rds"))
  panel <- panel[order(panel$region18, panel$year), ]
  G <- length(unique(panel$region18))
  N <- nrow(panel)

  tfr02 <- readRDS(file.path(P$data, "tfr_regional_pooled.rds"))
  tfr02 <- tfr02[order(tfr02$region18, tfr02$year), ]

  asfr_m <- matrix(cells$asfr,     nrow = N, byrow = TRUE)
  bab_m  <- matrix(cells$babies,   nrow = N, byrow = TRUE)
  exp_m  <- matrix(cells$exposure, nrow = N, byrow = TRUE)
  for (k in seq_along(AGE_SPLIT)) panel[[age_vars[k]]] <- 5 * rowSums(asfr_m[, AGE_SPLIT[[k]], drop = FALSE])

  # checks 1 and 2: the parts add up
  chk_tfr02    <- max(abs(5 * rowSums(asfr_m) - tfr02$tfr))
  chk_panel    <- max(abs(5 * rowSums(asfr_m) - panel$tfr))
  chk_babies   <- max(abs(rowSums(bab_m) - tfr02$babies))
  chk_exposure <- max(abs(rowSums(exp_m) - tfr02$exposure))
  chk_parts    <- max(abs(rowSums(panel[age_vars]) - panel$tfr))

  # logs only where all 576 partial TFR are positive
  min_part <- vapply(age_vars, function(v) min(panel[[v]]), numeric(1))
  n_zero   <- vapply(age_vars, function(v) sum(panel[[v]] <= 0), numeric(1))
  log_ok   <- n_zero == 0
  for (k in seq_along(AGE_SPLIT)) panel[[log_vars[k]]] <- if (log_ok[k]) log(panel[[age_vars[k]]]) else NA_real_

  # reporting units and functions, as in 06
  pre           <- panel$year < POST_YEAR
  sd_pfpr       <- sd(panel$pfpr2001[panel$year == YEAR_MIN])
  tfr_pre_mean  <- weighted.mean(panel$tfr[pre],  panel$regweight[pre])
  tfr_post_mean <- weighted.mean(panel$tfr[!pre], panel$regweight[!pre])
  crit_t        <- qt(0.975, G - 1)
  FE            <- model.matrix(~ factor(region18) + factor(year), panel)

  panel$trend_pre <- panel$pfpr2001 * (panel$year - REF_YEAR) * as.integer(pre)
  for (k in seq_along(PRE_BINS)) panel[[bin_vars[k]]] <- panel$pfpr2001 * as.integer(panel$year %in% PRE_BINS[[k]])
  lags_only <- sprintf("i(year, pfpr2001, ref = %d:%d)", YEAR_MIN, REF_YEAR)

  fit_fe <- function(y, rhs) feols(as.formula(paste(y, "~", rhs, "| region18 + year")), panel,
                                   weights = ~regweight, cluster = ~region18)
  es_fit <- function(y, ref) fit_fe(y, sprintf("i(year, pfpr2001, ref = %d)", ref))

  row3 <- function(wb, age_group, pre_mean) {
    lev   <- wb$outcome == "TFR (levels)"
    pct10 <- if (lev) 100 * 10 * wb$beta / pre_mean else 100 * (exp(10 * wb$beta) - 1)
    data.frame(
      age_group          = age_group,
      outcome            = wb$outcome,
      coef_per_pp        = wb$beta,
      se_cluster         = wb$se,
      t                  = wb$t,
      p_t17              = wb$p_t,
      p_wild_bootstrap   = wb$p_boot,
      ci95_t17_low       = wb$ci_t[1],    ci95_t17_high  = wb$ci_t[2],
      ci95_boot_low      = wb$ci_boot[1], ci95_boot_high = wb$ci_boot[2],
      crit_t17           = crit_t,
      crit_bootstrap     = wb$crit_boot,
      coef_per_10pp      = 10 * wb$beta,
      se_per_10pp        = 10 * wb$se,
      coef_per_sd_pfpr   = sd_pfpr * wb$beta,
      se_per_sd_pfpr     = sd_pfpr * wb$se,
      effect_per_10pp_pct = pct10,
      group_pre_mean     = pre_mean,
      n_obs = N, n_clusters = G, region_fe = "yes", year_fe = "yes", weights = "regional sample size (sum of v005/1e6)",
      bootstrap = sprintf("wild cluster, null imposed, Rademacher, B = %d", wb$B))
  }

  es_table <- function(m, age_group, outcome, ref) {
    ct  <- coeftable(m)
    yr  <- as.integer(sub("year::([0-9]+):pfpr2001", "\\1", rownames(ct)))
    out <- data.frame(outcome = outcome, reference_year = ref, year = yr, coef_per_pp = ct[, "Estimate"],
                      se_cluster = ct[, "Std. Error"], t = ct[, "t value"], p_t17 = ct[, "Pr(>|t|)"])
    out <- rbind(out, data.frame(outcome = outcome, reference_year = ref, year = ref, coef_per_pp = 0,
                                 se_cluster = 0, t = NA, p_t17 = NA))
    out <- out[order(out$year), ]
    out$ci95_low  <- out$coef_per_pp - crit_t * out$se_cluster
    out$ci95_high <- out$coef_per_pp + crit_t * out$se_cluster
    out$coef_per_10pp <- 10 * out$coef_per_pp
    out$period <- ifelse(out$year < POST_YEAR, "lead (pre-2003)", "lag (2003 and later)")
    rownames(out) <- NULL
    cbind(age_group = age_group, out)
  }

  test_row <- function(model, age_group, outcome, ref, params, what) {
    wb <- wild_boot(model, params)
    data.frame(age_group = age_group, outcome = outcome, reference_year = ref, test = what,
               coef_per_pp = if (wb$q == 1) wb$beta else NA, se_cluster = if (wb$q == 1) wb$se else NA,
               stat = if (wb$q == 1) wb$t else wb$F, df1 = wb$q, df2 = G - 1,
               p_cluster = if (wb$q == 1) wb$p_t else wb$p_F, p_wild_bootstrap = wb$p_boot, boot_draws_dropped = wb$n_fail)
  }
  lead_names <- function(m, ref) grep(paste0("year::(", paste(setdiff(YEAR_MIN:2002, ref), collapse = "|"), "):"),
                                      names(coef(m)), value = TRUE)

  # TFR 15-39 as in 06 (check 3)
  tab <- NULL;  es_tab <- NULL;  pretrend <- NULL
  beta1 <- list();  es_coef <- list("2002" = list(), "2001" = list())
  n_fail <- integer(0)

  m_lev  <- fit_fe("tfr",    "pfpr_post")
  m_log  <- fit_fe("ln_tfr", "pfpr_post")
  wb_lev <- wild_boot(m_lev, "pfpr_post");  wb_lev$outcome <- "TFR (levels)"
  wb_log <- wild_boot(m_log, "pfpr_post");  wb_log$outcome <- "log TFR"
  n_fail <- c(n_fail, wb_lev$n_fail, wb_log$n_fail)
  tab_main <- rbind(row3(wb_lev, "15-39", tfr_pre_mean), row3(wb_log, "15-39", tfr_pre_mean))

  t06  <- read.csv(file.path(P$output, "06_table3_baseline.csv"))
  ctrl <- data.frame(outcome   = c("TFR (levels)", "log TFR"),
                     coef_11   = c(wb_lev$beta,   wb_log$beta),   coef_06   = t06$coef_per_pp,
                     se_11     = c(wb_lev$se,     wb_log$se),     se_06     = t06$se_cluster,
                     p_boot_11 = c(wb_lev$p_boot, wb_log$p_boot), p_boot_06 = t06$p_wild_bootstrap)
  ok_ctrl <- identical(t06$outcome, ctrl$outcome) &&
             isTRUE(all.equal(signif(ctrl$coef_11, 4),   ctrl$coef_06)) &&
             isTRUE(all.equal(signif(ctrl$se_11, 4),     ctrl$se_06)) &&
             isTRUE(all.equal(signif(ctrl$p_boot_11, 4), ctrl$p_boot_06))

  beta1[["15-39"]] <- coef(m_lev)[["pfpr_post"]]
  for (ref in c(2002, 2001)) es_coef[[as.character(ref)]][["15-39"]] <- coef(es_fit("tfr", ref))

  # each age group: equation (1), equation (2) and the pre-period tests
  for (k in seq_along(AGE_SPLIT)) {
    a        <- AGE_LAB[k]
    pre_mean <- weighted.mean(panel[[age_vars[k]]][pre], panel$regweight[pre])
    for (o in c("TFR (levels)", "log TFR")) {
      if (o == "log TFR" && !log_ok[k]) next
      yname <- if (o == "TFR (levels)") age_vars[k] else log_vars[k]
      m     <- fit_fe(yname, "pfpr_post")
      wb    <- wild_boot(m, "pfpr_post");  wb$outcome <- o
      tab   <- rbind(tab, row3(wb, a, pre_mean))

      m2002  <- es_fit(yname, 2002)
      m2001  <- es_fit(yname, 2001)
      es_tab <- rbind(es_tab, es_table(m2002, a, o, 2002), es_table(m2001, a, o, 2001))

      m_bin   <- fit_fe(yname, paste(c(bin_vars, lags_only), collapse = " + "))
      m_trend <- fit_fe(yname, paste("trend_pre", lags_only, sep = " + "))
      pre_rows <- rbind(
        test_row(m2002, a, o, 2002, lead_names(m2002, 2002), "joint: 12 leads 1990-2001 = 0 (ref. 2002)"),
        test_row(m2001, a, o, 2001, lead_names(m2001, 2001), "joint: 12 leads 1990-2000, 2002 = 0 (ref. 2001)"),
        do.call(rbind, lapply(seq_along(PRE_BINS), function(j)
          test_row(m_bin, a, o, 2002, bin_vars[j], paste0("binned lead: PfPR x 1[", BIN_LAB[j], "]")))),
        test_row(m_bin, a, o, 2002, bin_vars, "joint: 3 binned leads = 0"),
        test_row(m_trend, a, o, 2002, "trend_pre", "linear pre-trend: PfPR x (year - 2002), 1990-2002 (per year and pp)"))
      pretrend <- rbind(pretrend, pre_rows)
      n_fail   <- c(n_fail, wb$n_fail, pre_rows$boot_draws_dropped)

      if (o == "TFR (levels)") {
        beta1[[a]]             <- coef(m)[["pfpr_post"]]
        es_coef[["2002"]][[a]] <- coef(m2002)
        es_coef[["2001"]][[a]] <- coef(m2001)
      }
    }
  }

  tab    <- rbind(tab, tab_main)
  es_tab <- es_tab[order(match(es_tab$age_group, AGE_LAB), -es_tab$reference_year,
                         match(es_tab$outcome, c("TFR (levels)", "log TFR")), es_tab$year), ]
  rownames(tab) <- NULL;  rownames(es_tab) <- NULL;  rownames(pretrend) <- NULL

  # check 4: the three group coefficients add up to the coefficient for 15-39
  chk_dec1   <- abs(sum(unlist(beta1[AGE_LAB])) - beta1[["15-39"]])
  chk_dec_es <- vapply(es_coef, function(e) {
    max(abs(Reduce(`+`, e[AGE_LAB]) - e[["15-39"]]))
  }, numeric(1))

  # means by age group
  summ <- data.frame(age_group = AGE_LAB)
  summ$mean_1990_2002      <- vapply(age_vars, function(v) weighted.mean(panel[[v]][pre],  panel$regweight[pre]),  numeric(1))
  summ$mean_2003_2021      <- vapply(age_vars, function(v) weighted.mean(panel[[v]][!pre], panel$regweight[!pre]), numeric(1))
  summ$change              <- summ$mean_2003_2021 - summ$mean_1990_2002
  summ$share_1990_2002_pct <- 100 * summ$mean_1990_2002 / tfr_pre_mean
  summ$share_2003_2021_pct <- 100 * summ$mean_2003_2021 / tfr_post_mean
  summ$min_region_year     <- min_part
  rownames(summ) <- NULL

  # rounding as in 06
  tab_out <- tab
  num     <- vapply(tab_out, is.numeric, logical(1))
  tab_out[num] <- lapply(tab_out[num], signif, 4)

  es_out <- es_tab
  es_out[sapply(es_out, is.numeric) & names(es_out) != "year"] <-
    lapply(es_out[sapply(es_out, is.numeric) & names(es_out) != "year"], signif, 4)

  pre_out <- pretrend[names(pretrend) != "boot_draws_dropped"]
  pre_out[sapply(pre_out, is.numeric)] <- lapply(pre_out[sapply(pre_out, is.numeric)], signif, 4)

  summ_out <- summ
  summ_out[-1] <- lapply(summ_out[-1], signif, 4)

  cells_out <- data.frame(region18    = cells$region18,
                          region_name = REGION18$region_name[match(cells$region18, REGION18$region18)],
                          year        = cells$year,
                          agegroup    = cells$agegroup,
                          ages        = paste0(10 + 5 * cells$agegroup, "-", 14 + 5 * cells$agegroup),
                          age_group   = rep(AGE_LAB, lengths(AGE_SPLIT))[match(cells$agegroup, unlist(AGE_SPLIT))],
                          babies      = cells$babies,
                          exposure    = cells$exposure,
                          asfr        = cells$asfr)

}, warning = function(w) warn_log <<- c(warn_log, conditionMessage(w)))


################################################################################
# Table 3 and Table D.3
write.csv(tab_out,    file.path(P$output, "11_table_agegroups.csv"), row.names = FALSE)
################################################################################

################################################################################
# Figure 5, coefficients of equation (2) (drawn by 11c)
write.csv(es_out,     file.path(P$output, "11_eventstudy_coefficients_agegroups.csv"), row.names = FALSE)
################################################################################

################################################################################
# Table D.4
write.csv(pre_out,    file.path(P$output, "11_pretrend_tests_agegroups.csv"), row.names = FALSE)
################################################################################

################################################################################
# Means by age group (Section 4.5 and Table D.3 notes)
write.csv(summ_out,   file.path(P$output, "11_agegroup_summary.csv"), row.names = FALSE)
################################################################################

################################################################################
# Births and woman-years by unit, year and age group (Section 4.5)
write.csv(cells_out,  file.path(P$output, "11_asfr_region_year_agegroup.csv"), row.names = FALSE)
################################################################################

################################################################################
# Checks 1 to 5 (Section 4.5 and Appendix E)
num3 <- function(x) paste(signif(x, 4), collapse = " / ")
checks <- data.frame(
  check = c("region-years", "clusters (regions)", "cells (region-years x five-year groups)",
            "check 1: max |5 x sum of the five ASFR - TFR in tfr_regional_pooled.rds|",
            "check 1: max |5 x sum of the five ASFR - TFR in panel_region_year.rds|",
            "check 1: max |sum of births over the five groups - births in tfr_regional_pooled.rds|",
            "check 1: max |sum of woman-years over the five groups - woman-years in tfr_regional_pooled.rds|",
            "check 2: max |sum of the three partial TFR - TFR in panel_region_year.rds|",
            paste0("smallest partial TFR over all region-years, ages ", AGE_LAB),
            paste0("region-years with partial TFR = 0, ages ", AGE_LAB),
            paste0("log variant estimated, ages ", AGE_LAB),
            "check 3: eq. (1) 15-39 equals 06_table3_baseline.csv on four digits",
            "check 3: levels, coefficient / SE / bootstrap p, this script",
            "check 3: levels, coefficient / SE / bootstrap p, 06_table3_baseline.csv",
            "check 3: logs, coefficient / SE / bootstrap p, this script",
            "check 3: logs, coefficient / SE / bootstrap p, 06_table3_baseline.csv",
            "check 4: eq. (1) levels, sum of the three group coefficients (per pp)",
            "check 4: eq. (1) levels, coefficient 15-39 (per pp)",
            "check 4: eq. (1) levels, |sum - coefficient 15-39|",
            "check 4: event study ref. 2002, max |sum - coefficient 15-39| over 31 coefficients",
            "check 4: event study ref. 2001, max |sum - coefficient 15-39| over 31 coefficients",
            "check 5: wild bootstrap calls", "check 5: bootstrap draws dropped, all calls", "check 5: warnings in sections 1 to 8",
            "tolerance for checks 1, 2 and 4", "bootstrap replications", "bootstrap seed",
            "K in the small-sample factor G/(G-1) x (N-1)/(N-K), eq. (1)", "yob variant / window variant"),
  value = c(N, G, nrow(cells),
            signif(chk_tfr02, 4), signif(chk_panel, 4), signif(chk_babies, 4), signif(chk_exposure, 4), signif(chk_parts, 4),
            signif(min_part, 4), n_zero, ifelse(log_ok, "yes", "no"),
            if (ok_ctrl) "yes" else "no",
            num3(unlist(ctrl[1, c("coef_11", "se_11", "p_boot_11")])), num3(unlist(ctrl[1, c("coef_06", "se_06", "p_boot_06")])),
            num3(unlist(ctrl[2, c("coef_11", "se_11", "p_boot_11")])), num3(unlist(ctrl[2, c("coef_06", "se_06", "p_boot_06")])),
            signif(sum(unlist(beta1[AGE_LAB])), 10), signif(beta1[["15-39"]], 10), signif(chk_dec1, 4),
            signif(chk_dec_es[["2002"]], 4), signif(chk_dec_es[["2001"]], 4),
            length(n_fail), sum(n_fail), length(warn_log),
            TOL, BOOT_B, BOOT_SEED, wb_lev$K, "consistent / wave"))
log_check(checks, "11_checks_agegroups")
################################################################################
