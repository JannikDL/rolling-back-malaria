# Parameters
AGE_MIN <- 7L                               # primary school ages
AGE_MAX <- 13L

PR <- data.frame(                           # DHS household member files
  wave = c("TZ1999", "TZ2004"),
  file = c("TZPR41DT/TZPR41FL.DTA", "TZPR4IDT/TZPR4IFL.DTA"),
  year = c(1999L, 2004L)
)
EXPECTED <- data.frame(                     # counts in the raw files
  wave       = PR$wave,
  n_raw      = c(19255L, 49921L),           # household members
  n_children = c( 2778L,  7397L)            # mainland, de facto, aged 7-13, hv110 in {0, 1}
)


################################################################################
################################################################################
# School attendance of children aged 7 to 13 by unit, 1999 and 2004-05
################################################################################
################################################################################

# read the two household member files
read_pr <- function(wave, file) {
  path <- file.path(P$raw_dhs, file)
  cols <- c("hv000", "hv005", "hv007", "hv024", "hv103", "hv105", "hv110")
  d <- haven::read_dta(path, col_select = tidyselect::all_of(cols))
  d <- as.data.frame(haven::zap_labels(d))
  for (v in setdiff(names(d), "hv000")) d[[v]] <- as.numeric(d[[v]])
  d$hv000 <- as.character(d$hv000)
  d$wave  <- wave
  d
}
members <- do.call(rbind, lapply(seq_len(nrow(PR)), function(i) read_pr(PR$wave[i], PR$file[i])))

# Zanzibar and the 18 units, as in 01
members$zanzibar <- ifelse(members$wave == "TZ1999",
                           members$hv024 %in% c(21, 22), members$hv024 >= 51)
members$region18 <- CW_TO[match(members$hv024, CW_FROM)]
members$region18[members$zanzibar] <- NA_integer_

# children aged 7-13, de facto members
kids <- members[which(!members$zanzibar & members$hv103 == 1 &
                      members$hv105 >= AGE_MIN & members$hv105 <= AGE_MAX), ]
kids <- kids[kids$hv110 %in% c(0, 1), ]                                      # drops don't know and missing
kids$attend <- as.numeric(kids$hv110 == 1)
kids$w      <- kids$hv005 / 1e6                                              # sample weight
kids$w_att  <- kids$w * kids$attend
kids$one    <- 1

# weighted share attending school by survey and unit
num <- sum_by(kids, "w_att", c("wave", "region18"), as = "w_attend")
den <- sum_by(kids, "w",     c("wave", "region18"), as = "w_all")
cnt <- sum_by(kids, "one",   c("wave", "region18"), as = "n_children")
sh  <- merge(merge(num, den, by = c("wave", "region18")), cnt, by = c("wave", "region18"))
sh$share <- sh$w_attend / sh$w_all
s99 <- sh[sh$wave == "TZ1999", ]
s04 <- sh[sh$wave == "TZ2004", ]

pedp <- data.frame(region18 = REGION18$region18, region_name = REGION18$region_name)
i99 <- match(pedp$region18, s99$region18)
i04 <- match(pedp$region18, s04$region18)
pedp$n_1999      <- as.integer(s99$n_children[i99])
pedp$attend_1999 <- s99$share[i99]
pedp$n_2004      <- as.integer(s04$n_children[i04])
pedp$attend_2004 <- s04$share[i04]
pedp$gap_1999    <- 1 - pedp$attend_1999                                     # enrolment gap before the reform
pedp$gain        <- pedp$attend_2004 - pedp$attend_1999                      # enrolment gain


################################################################################
# Table A.3, row Mainland
nat <- data.frame(wave = PR$wave, year = PR$year)
nat$n_raw           <- as.integer(table(members$wave)[nat$wave])
nat$n_children      <- as.integer(tapply(kids$one, kids$wave, sum)[nat$wave])
nat$attend_national <- as.numeric(tapply(kids$w_att, kids$wave, sum)[nat$wave] / tapply(kids$w, kids$wave, sum)[nat$wave])
nat$ok              <- nat$n_raw == EXPECTED$n_raw & nat$n_children == EXPECTED$n_children
nat$attend_national <- round(nat$attend_national, 4)
log_check(nat, "08_pedp_national")
################################################################################

################################################################################
# Table A.3
out <- pedp
num <- c("attend_1999", "attend_2004", "gap_1999", "gain")
out[num] <- lapply(out[num], round, 4)
log_check(out, "08_pedp_region18")
################################################################################

# save data
saveRDS(pedp, file.path(P$data, "pedp_region18.rds"))
