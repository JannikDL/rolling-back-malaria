# Parameters
WAVES <- data.frame(                        # the seven DHS surveys
  wave   = c("TZ1991", "TZ1996", "TZ1999", "TZ2004", "TZ2010", "TZ2015", "TZ2022"),
  file   = c("1991-1992_StandardDHS_IR/TZIR21FL.DTA", "1996_StandardDHS_IR/TZIR3AFL.DTA",
             "1999_StandardDHS_IR/TZIR41FL.DTA",      "2004-05_StandardDHS_IR/TZIR4IFL.DTA",
             "2010_StandardDHS_IR/TZIR63FL.DTA",      "2015-16_StandardDHS_IR/TZIR7BFL.DTA",
             "2022_StandardDHS_IR/TZIR82FL.DTA"),
  regvar = c("sreg", "v024", "v024", "v024", "v024", "v024", "v024")
)
EXPECTED <- data.frame(                     # counts in the raw files
  wave        = WAVES$wave,
  n_raw       = c(9238L, 8120L, 4029L, 10329L, 10139L, 13266L, 15254L),
  n_zanzibar  = c( 520L,  641L,  969L,  2212L,  2396L,  2139L,  2568L),
  survey_year = c(1991L, 1996L, 1999L, 2004L, 2009L, 2015L, 2022L)
)


################################################################################
################################################################################
# DHS women and births
################################################################################
################################################################################

# read the seven surveys
b3 <- sprintf("b3_%02d", 1:20)              # date of birth of each child
read_wave <- function(wave, file, regvar) {
  path <- file.path(P$raw_dhs, file)
  cols <- c("v000", "v005", "v007", "v008", "v011", "v012", regvar, b3)
  d <- haven::read_dta(path, col_select = tidyselect::all_of(cols))
  d <- as.data.frame(haven::zap_labels(d))
  for (v in setdiff(names(d), "v000")) d[[v]] <- as.numeric(d[[v]])
  d$v000       <- as.character(d$v000)
  d$wave       <- wave
  d$region_raw <- as.integer(d[[regvar]])
  d[, c("wave", "v000", "region_raw", "v005", "v007", "v008", "v011", "v012", b3)]
}
women <- do.call(rbind, lapply(seq_len(nrow(WAVES)), function(i)
  read_wave(WAVES$wave[i], WAVES$file[i], WAVES$regvar[i])))

# Zanzibar
women$zanzibar <- ifelse(women$wave %in% c("TZ1996", "TZ1999"),
                         women$region_raw %in% c(21L, 22L),
                         women$region_raw >= 51L)
main <- !women$zanzibar

# 18 mainland units
women$region18 <- CW_TO[match(women$region_raw, CW_FROM)]
women$region18[women$zanzibar] <- NA_integer_

# survey year and weights
women$v007        <- ifelse(women$v007 < 100, 1900 + women$v007, women$v007)   # four-digit year
sy                <- tapply(women$v007[main], women$wave[main], min)
women$survey_year <- as.integer(sy[women$wave])                                 # first year of fieldwork
women$indweight   <- women$v005 / 1e6                                           # sample weight
rsum              <- tapply(women$indweight[main], women$region18[main], sum)
women$regweight   <- as.numeric(rsum[as.character(women$region18)])            # weight of the unit
women$id          <- seq_len(nrow(women))

# one row per birth
births <- data.frame(id          = rep(women$id, times = 20L),
                     childnumber = rep(1:20, each = nrow(women)),
                     childdob    = unlist(women[b3], use.names = FALSE))
births <- births[!is.na(births$childdob), ]
births <- births[order(births$id, births$childnumber), ]
i <- match(births$id, women$id)
births$wave        <- women$wave[i]
births$region18    <- women$region18[i]
births$zanzibar    <- women$zanzibar[i]
births$survey_year <- women$survey_year[i]
births$indweight   <- women$indweight[i]
births$v011        <- women$v011[i]
births$ageatbirth      <- (births$childdob - births$v011) / 12
births$agegroupatbirth <- floor(births$ageatbirth / 5) - 2                     # 1 = 15-19, ..., 7 = 45-49
births$yob_fortson     <- cmc_year_fortson(births$childdob)                    # year of birth as in Fortson's code
births$yob             <- cmc_year(births$childdob)                            # year of birth used for the rates
births <- births[, c("id", "wave", "region18", "zanzibar", "survey_year", "indweight", "v011", "childnumber",
                     "childdob", "ageatbirth", "agegroupatbirth", "yob_fortson", "yob")]
rownames(births) <- NULL
women <- women[, c("id", "wave", "region18", "region_raw", "survey_year", "v007", "v008", "v011",
                   "v012", "indweight", "regweight", "v000", "v005", "zanzibar")]


################################################################################
# Table A.1
ws <- EXPECTED[, c("wave", "n_raw")]
ws$n_zanzibar  <- as.integer(table(women$wave[women$zanzibar])[ws$wave])
ws$n_mainland  <- as.integer(table(women$wave[main])[ws$wave])
ws$survey_year <- women$survey_year[match(ws$wave, women$wave)]
ws$ok          <- ws$n_zanzibar + ws$n_mainland == ws$n_raw & ws$n_zanzibar == EXPECTED$n_zanzibar &
                  ws$survey_year == EXPECTED$survey_year
ws$n_births    <- as.integer(table(births$wave[!births$zanzibar])[ws$wave])   # mainland births
ws <- ws[, c("wave", "n_raw", "n_zanzibar", "n_mainland", "ok", "survey_year", "n_births")]
log_check(ws, "01_wave_summary")
################################################################################

# weights of the 18 units
rw <- unique(women[main, c("region18", "regweight")])
rw <- rw[order(rw$region18), ]
rownames(rw) <- NULL
write.csv(rw, file.path(P$data, "region_weights.csv"), row.names = FALSE)

# save data
saveRDS(women,  file.path(P$data, "dhs_women.rds"))
saveRDS(births, file.path(P$data, "dhs_births_long.rds"))
