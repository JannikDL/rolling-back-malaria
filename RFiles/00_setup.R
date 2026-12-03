# install necessary packages for replication
if (!requireNamespace("haven", quietly = TRUE)) install.packages("haven")
if (!requireNamespace("tidyselect", quietly = TRUE)) install.packages("tidyselect")
if (!requireNamespace("jsonlite", quietly = TRUE)) install.packages("jsonlite")
if (!requireNamespace("terra", quietly = TRUE)) install.packages("terra")
if (!requireNamespace("sf", quietly = TRUE)) install.packages("sf")
if (!requireNamespace("fixest", quietly = TRUE)) install.packages("fixest")
if (!requireNamespace("readxl", quietly = TRUE)) install.packages("readxl")


# location of data
P <- list(
  raw_dhs = file.path(raw, "dhs"),
  raw_map = file.path(raw, "map"),
  raw_bnd = file.path(raw, "boundaries"),
  data    = file.path(folder, "data"),
  output  = file.path(folder, "output")
)
for (d in P[c("data", "output")])
  dir.create(d, recursive = TRUE, showWarnings = FALSE)


# Parameters
YEAR_MIN   <- 1990                          # first year of the panel
YEAR_MAX   <- 2021                          # last year of the panel
POST_YEAR  <- 2003                          # first year of the campaign
REF_YEAR   <- 2002                          # reference year of the event study
WINDOW     <- 10                            # years before the survey
AGEGROUPS  <- 1:5                           # 15-19, 20-24, ..., 35-39
LAKE_BLOCK <- 17L
CW_FROM    <- c(1:16, 17L, 18L, 19L, 20L, 21L, 22L, 23L, 24L, 25L, 26L)      # DHS region codes
CW_TO      <- c(1:16, LAKE_BLOCK, LAKE_BLOCK, LAKE_BLOCK, 20L,
                2L, 11L, 15L, LAKE_BLOCK, LAKE_BLOCK, 12L)                     # the 18 units

# the 18 mainland units
REGION18 <- data.frame(
  region18    = c(1:17, 20L),
  region_name = c("Dodoma", "Arusha (incl. Manyara)", "Kilimanjaro", "Tanga", "Morogoro", "Pwani",
                  "Dar es Salaam", "Lindi", "Mtwara", "Ruvuma", "Iringa (incl. Njombe)",
                  "Mbeya (incl. Songwe)", "Singida", "Tabora", "Rukwa (incl. Katavi)", "Kigoma",
                  "Lake block (Shinyanga, Kagera, Mwanza, Simiyu, Geita)", "Mara")
)

# century month code to year and month
cmc_year         <- function(cmc) 1900L + (as.integer(cmc) - 1L) %/% 12L
cmc_month        <- function(cmc) (as.integer(cmc) - 1L) %% 12L + 1L
cmc_year_fortson <- function(cmc) 1900L + as.integer(cmc) %/% 12L           # year as in Fortson's code

# sum of a variable by groups, groups in order of first appearance
sum_by <- function(df, value, by, as = value) {
  g   <- do.call(paste, c(df[by], sep = "|"))
  g   <- factor(g, levels = unique(g))
  out <- df[!duplicated(g), by, drop = FALSE]
  out[[as]] <- as.numeric(tapply(df[[value]], g, sum))
  rownames(out) <- NULL
  out
}

# write a table to the output folder
log_check <- function(df, name) {
  path <- file.path(P$output, paste0(name, ".csv"))
  write.csv(df, path, row.names = FALSE)
  invisible(df)
}
