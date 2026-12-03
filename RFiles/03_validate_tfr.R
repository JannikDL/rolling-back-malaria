# published rates of the DHS Program, downloaded once from the DHS API
cache <- file.path(raw, "dhs_api_fertility_rates_TZ.csv")

if (!file.exists(cache)) {
  api <- function(url) jsonlite::fromJSON(url, flatten = TRUE)
  ind <- api("https://api.dhsprogram.com/rest/dhs/indicators?f=json&perpage=5000")$Data
  ind <- ind[grepl("^FE_FRTR", ind$IndicatorId) &
             grepl("^(Age specific fertility rate: (15-19|20-24|25-29|30-34|35-39|40-44|45-49)|Total fertility rate 15-49)$", ind$Label), ]
  stopifnot(nrow(ind) == 8)                 # seven ASFR and the TFR
  dat <- api(sprintf(
    "https://api.dhsprogram.com/rest/dhs/data?countryIds=TZ&indicatorIds=%s&breakdown=national&f=json&perpage=2000",
    paste(ind$IndicatorId, collapse = ",")))$Data
  dat <- dat[dat$CharacteristicLabel == "Total", ]
  official <- data.frame(
    survey_id    = dat$SurveyId, survey_year = dat$SurveyYear, survey_type = dat$SurveyType,
    indicator_id = dat$IndicatorId, indicator = dat$Indicator, value = as.numeric(dat$Value),
    downloaded   = as.character(Sys.Date()), source = "api.dhsprogram.com")
  write.csv(official, cache, row.names = FALSE)
}

official <- read.csv(cache)
official <- official[official$survey_type == "DHS", ]
official$wave <- paste0("TZ", substr(official$survey_id, 3, 6))
official$wave[official$wave == "TZ1992"] <- "TZ1991"                         # 1991-92 survey
is_asfr <- grepl("^Age specific", official$indicator)
official$age_start <- as.integer(ifelse(is_asfr, sub("^.*: ([0-9]{2})-[0-9]{2}$", "\\1", official$indicator), NA_character_))
official$agegroup  <- ifelse(grepl("^Total fertility", official$indicator), NA_integer_, official$age_start %/% 5 - 2)

off_asfr <- official[!is.na(official$agegroup), c("wave", "agegroup", "value")]
names(off_asfr)[3] <- "asfr_official"
off_tfr  <- official[ is.na(official$agegroup), c("wave", "value")]
names(off_tfr)[2]  <- "tfr_official"

# load data
women  <- readRDS(file.path(P$data, "dhs_women.rds"))
births <- readRDS(file.path(P$data, "dhs_births_long.rds"))
births$v008 <- women$v008[match(births$id, women$id)]


################################################################################
# Table B.1, column (4)
# rates as published: 36 months before the interview, ages 15-49, Zanzibar included
n  <- nrow(women)
ex <- women[rep(seq_len(n), each = 36), c("wave", "indweight", "v008", "v011")]
ex$month    <- ex$v008 - rep(1:36, times = n)
ex$agegroup <- ((ex$month - ex$v011) %/% 12) %/% 5 - 2
ex <- ex[ex$agegroup %in% 1:7, ]
exp_dhs <- sum_by(ex, "indweight", c("wave", "agegroup"), as = "exposure")
exp_dhs$exposure <- exp_dhs$exposure / 12                                     # woman-years

births$k        <- births$v008 - births$childdob                              # months before the interview
births$agegroup <- ((births$childdob - births$v011) %/% 12) %/% 5 - 2
bir     <- births[births$k >= 1 & births$k <= 36 & births$agegroup %in% 1:7, ]
bir_dhs <- sum_by(bir, "indweight", c("wave", "agegroup"), as = "births")

ours_dhs <- merge(exp_dhs, bir_dhs, by = c("wave", "agegroup"), all.x = TRUE)
ours_dhs$births[is.na(ours_dhs$births)] <- 0
ours_dhs$asfr_ours <- 1000 * ours_dhs$births / ours_dhs$exposure              # per 1,000 women
ours_dhs <- ours_dhs[order(ours_dhs$wave, ours_dhs$agegroup), ]

ac <- merge(ours_dhs, off_asfr, by = c("wave", "agegroup"), all.x = TRUE)
ac$age       <- paste0(15 + 5 * (ac$agegroup - 1), "-", 19 + 5 * (ac$agegroup - 1))
ac$asfr_ours <- round(ac$asfr_ours, 1)
ac$diff      <- round(ac$asfr_ours - ac$asfr_official, 1)
ac <- ac[order(ac$wave, ac$agegroup), c("wave", "age", "asfr_official", "asfr_ours", "diff")]
rownames(ac) <- NULL
log_check(ac, "03_validation_asfr")
################################################################################

################################################################################
# Table B.1, columns (1) to (3)
# rates of 02 in the last three window years, ages 15-39
f  <- readRDS(file.path(P$data, "asfr_national_bywave.rds"))
sy <- unique(women[, c("wave", "survey_year")])
f$survey_year <- sy$survey_year[match(f$wave, sy$wave)]
f  <- f[f$year >= f$survey_year - 3 & f$year <= f$survey_year - 1, ]
fb <- sum_by(f, "babies",   c("wave", "agegroup"))
fe <- sum_by(f, "exposure", c("wave", "agegroup"))
fb$asfr <- fb$babies / fe$exposure
fortson <- sum_by(fb, "asfr", "wave", as = "tfr_15_39_fortson")
fortson$tfr_15_39_fortson <- 5 * fortson$tfr_15_39_fortson

tc   <- data.frame(wave = unique(ours_dhs$wave))
sub5 <- ours_dhs[ours_dhs$agegroup %in% 1:5, ]
o5   <- off_asfr[off_asfr$agegroup %in% 1:5, ]
tc$tfr_official       <- off_tfr$tfr_official[match(tc$wave, off_tfr$wave)]
tc$tfr_15_49_ours     <- as.numeric(5 * tapply(ours_dhs$asfr_ours, ours_dhs$wave, sum)[tc$wave] / 1000)
tc$tfr_15_39_official <- as.numeric(5 * tapply(o5$asfr_official,   o5$wave,       sum)[tc$wave] / 1000)
tc$tfr_15_39_ours     <- as.numeric(5 * tapply(sub5$asfr_ours,     sub5$wave,     sum)[tc$wave] / 1000)
tc$tfr_15_39_fortson  <- fortson$tfr_15_39_fortson[match(tc$wave, fortson$wave)]
num <- vapply(tc, is.numeric, logical(1))
tc[num] <- lapply(tc[num], round, 2)
tc$diff_15_49 <- tc$tfr_15_49_ours - tc$tfr_official
tc <- tc[order(tc$wave), c("wave", "tfr_official", "tfr_15_49_ours", "diff_15_49",
                           "tfr_15_39_official", "tfr_15_39_ours", "tfr_15_39_fortson")]
rownames(tc) <- NULL
log_check(tc, "03_validation_tfr")
################################################################################
