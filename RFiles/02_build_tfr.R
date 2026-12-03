# Parameters
WINDOW_VARIANT <- Sys.getenv("WINDOW_VARIANT", "wave")    # "wave" or "woman" (ten years before each woman's interview)
suffix <- if (WINDOW_VARIANT == "woman") "_womanwindow" else ""

# load data, mainland only
women  <- readRDS(file.path(P$data, "dhs_women.rds"))
births <- readRDS(file.path(P$data, "dhs_births_long.rds"))
women  <- women[!women$zanzibar, ]
births <- births[!births$zanzibar, ]
if (WINDOW_VARIANT == "woman") {
  women$survey_year  <- as.integer(women$v007)
  births$survey_year <- women$survey_year[match(births$id, women$id)]
}


################################################################################
################################################################################
# Fertility rates by unit, year and age group
################################################################################
################################################################################

# births in the ten years before the survey
births$year <- births$yob
births <- births[births$survey_year - births$year <= WINDOW & births$survey_year - births$year > 0, ]
births <- births[births$agegroupatbirth %in% AGEGROUPS, ]
names(births)[names(births) == "agegroupatbirth"] <- "agegroup"
babies_pooled <- sum_by(births, "indweight", c("region18", "year", "agegroup"),         as = "babies")
babies_bywave <- sum_by(births, "indweight", c("wave", "region18", "year", "agegroup"), as = "babies")

# woman-years of exposure
women$year_cmc     <- cmc_year(women$v011)
women$month_cmc    <- cmc_month(women$v011)
women$percent_pre  <- women$month_cmc / 12                                     # share of the year before the birthday
women$percent_post <- 1 - women$percent_pre

n  <- nrow(women)
ex <- women[rep(seq_len(n), each = WINDOW),
            c("wave", "region18", "survey_year", "indweight", "year_cmc", "percent_pre", "percent_post")]
ex$year          <- ex$survey_year - rep(1:WINDOW, times = n)
ex$agegroup_pre  <- floor((ex$year - ex$year_cmc - 1) / 5) - 2
ex$agegroup_post <- floor((ex$year - ex$year_cmc) / 5) - 2

# split a year when the woman changes age group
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
exposure_bywave <- sum_by(pieces, "exposure", c("wave", "region18", "year", "agegroup"))

# ASFR and TFR
make_rates <- function(babies, exposure, by) {
  keys <- unique(exposure[by])
  grid <- keys[rep(seq_len(nrow(keys)), each = length(AGEGROUPS)), , drop = FALSE]
  grid$agegroup <- rep(AGEGROUPS, times = nrow(keys))
  grid <- merge(grid, exposure, by = c(by, "agegroup"), all.x = TRUE)
  grid <- merge(grid, babies,   by = c(by, "agegroup"), all.x = TRUE)
  grid$babies[is.na(grid$babies)]     <- 0
  grid$exposure[is.na(grid$exposure)] <- 0
  grid$asfr <- ifelse(grid$exposure > 0, grid$babies / grid$exposure, NA_real_)
  g   <- do.call(paste, c(grid[by], sep = "|"))
  g   <- factor(g, levels = unique(g))
  out <- grid[!duplicated(g), by, drop = FALSE]
  out$tfr            <- as.numeric(tapply(grid$asfr, g, function(x) if (anyNA(x)) NA_real_ else 5 * sum(x)))
  out$babies         <- as.numeric(tapply(grid$babies,   g, sum))
  out$exposure       <- as.numeric(tapply(grid$exposure, g, sum))
  out$n_missing_asfr <- as.integer(tapply(is.na(grid$asfr), g, sum))
  rownames(out) <- NULL
  out
}

tfr_pooled <- make_rates(babies_pooled, exposure_pooled, by = c("region18", "year"))
tfr_pooled <- tfr_pooled[tfr_pooled$year >= YEAR_MIN & tfr_pooled$year <= YEAR_MAX, ]
tfr_pooled$region_name <- REGION18$region_name[match(tfr_pooled$region18, REGION18$region18)]
tfr_pooled <- tfr_pooled[order(tfr_pooled$region18, tfr_pooled$year), ]
rownames(tfr_pooled) <- NULL

# national ASFR by survey, read by 03
asfr_national_bywave <- merge(sum_by(babies_bywave,   "babies",   c("wave", "year", "agegroup")),
                              sum_by(exposure_bywave, "exposure", c("wave", "year", "agegroup")),
                              by = c("wave", "year", "agegroup"), all = TRUE)
asfr_national_bywave$babies[is.na(asfr_national_bywave$babies)] <- 0
asfr_national_bywave$asfr <- ifelse(asfr_national_bywave$exposure > 0,
                                    asfr_national_bywave$babies / asfr_national_bywave$exposure, NA_real_)
asfr_national_bywave <- asfr_national_bywave[order(asfr_national_bywave$wave, asfr_national_bywave$year,
                                                   asfr_national_bywave$agegroup), ]
rownames(asfr_national_bywave) <- NULL


################################################################################
# National TFR and number of surveys per year (Section 3.1 and Appendix A)
nat <- merge(sum_by(babies_pooled,   "babies",   c("year", "agegroup")),
             sum_by(exposure_pooled, "exposure", c("year", "agegroup")), by = c("year", "agegroup"), all = TRUE)
nat$babies[is.na(nat$babies)] <- 0
nat$asfr <- nat$babies / nat$exposure
tfr_national_pooled <- sum_by(nat, "asfr", "year", as = "tfr_national")
tfr_national_pooled$tfr_national <- 5 * tfr_national_pooled$tfr_national
tfr_national_pooled <- tfr_national_pooled[tfr_national_pooled$year >= YEAR_MIN & tfr_national_pooled$year <= YEAR_MAX, ]
tfr_national_pooled <- tfr_national_pooled[order(tfr_national_pooled$year), ]

ws  <- unique(women[, c("wave", "survey_year")])
cov <- data.frame(wave = rep(ws$wave, each = WINDOW),
                  year = rep(ws$survey_year, each = WINDOW) - rep(1:WINDOW, times = nrow(ws)))
cov <- cov[cov$year >= YEAR_MIN & cov$year <= YEAR_MAX, ]
cov <- unique(cov)                                                             # each survey once per year
coverage <- data.frame(year = sort(unique(cov$year)))
coverage$n_waves <- as.integer(table(cov$year)[as.character(coverage$year)])
coverage$waves   <- unname(tapply(cov$wave, cov$year, paste, collapse = "+")[as.character(coverage$year)])
nat_tab <- merge(tfr_national_pooled, coverage, by = "year", all.x = TRUE)
nat_tab$tfr_national <- round(nat_tab$tfr_national, 2)
log_check(nat_tab[order(nat_tab$year), ], paste0("02_national_tfr_by_year", suffix))
################################################################################

# save data
attr(tfr_pooled, "yob_variant") <- "consistent"                               # year of birth from cmc_year()
saveRDS(tfr_pooled,           file.path(P$data, paste0("tfr_regional_pooled",  suffix, ".rds")))
saveRDS(asfr_national_bywave, file.path(P$data, paste0("asfr_national_bywave", suffix, ".rds")))
