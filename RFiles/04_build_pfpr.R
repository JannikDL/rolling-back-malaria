library(terra); library(sf)
sf::sf_use_s2(FALSE)

# Parameters
UNCHANGED_2010 <- c(1:10, 13L, 14L, 16L, 20L, 21L)     # 2010 regions whose boundaries did not change later

norm <- function(x) gsub("[^a-z]", "", tolower(x))      # name key across sources

dissolve <- function(s, by) {                           # union of polygons with the same code
  codes <- sort(unique(by))
  geoms <- lapply(codes, function(k) sf::st_union(sf::st_geometry(s)[by == k]))
  sf::st_sf(region18 = codes, geometry = do.call(c, geoms))
}

zonal <- function(r, polys, id) {                       # mean of all pixels per polygon
  v   <- terra::vect(polys)
  aw  <- terra::extract(r, v, fun = mean, na.rm = TRUE, exact = TRUE)   # edge cells by covered share
  cel <- terra::extract(r, v)
  data.frame(id          = id,
             pfpr2001    = 100 * aw[[2]],
             pfpr_centre = 100 * as.numeric(tapply(cel[[2]], cel$ID, mean, na.rm = TRUE)),
             n_cells     = as.integer(tapply(!is.na(cel[[2]]), cel$ID, sum)))
}


################################################################################
################################################################################
# PfPR 2001 by unit
################################################################################
################################################################################

# MAP raster 2001
r <- terra::rast(file.path(P$raw_map, "202508_Global_Pf_Parasite_Rate_TZA_2001.tiff"), lyrs = 1)
terra::NAflag(r) <- -9999

# DHS boundaries of 2010, mainland, 18 units
sdr  <- file.path(P$raw_bnd, "dhs_sdr_tz2010", "shps")
cand <- lapply(c("sdr_subnational_boundaries.shp", "sdr_subnational_boundaries2.shp"),
               function(f) sf::st_read(file.path(sdr, f), quiet = TRUE))
ok   <- vapply(cand, function(s) all(c(1:21, 51:55) %in% as.integer(s$REGCODE)), logical(1))   # region codes of the 2010 DHS
dhs  <- sf::st_make_valid(sf::st_transform(cand[[which(ok)[1]]], terra::crs(r)))
dhs$regcode <- as.integer(dhs$REGCODE)
dhs <- dhs[dhs$regcode < 51, ]
dhs$region18 <- CW_TO[match(dhs$regcode, CW_FROM)]

geo18 <- dissolve(dhs, dhs$region18)

# area-weighted mean, percentage points
z18 <- zonal(r, geo18, geo18$region18)
pf  <- data.frame(region18        = z18$id,
                  region_name     = REGION18$region_name[match(z18$id, REGION18$region18)],
                  pfpr2001        = z18$pfpr2001,
                  pfpr2001_centre = z18$pfpr_centre,
                  n_cells         = z18$n_cells)


################################################################################
# Table C.1
map <- read.csv(file.path(P$raw_map, "Subnational Unit-data.csv"), fileEncoding = "UTF-8-BOM", check.names = FALSE)
map <- map[map$Metric == "Infection Prevalence" & map$Year == 2001, ]
if (max(map$Value, na.rm = TRUE) <= 1) map$Value <- 100 * map$Value

z21 <- zonal(r, dhs, dhs$regcode)
ccA <- data.frame(regcode = z21$id, name = dhs$DHSREGEN, ours = round(z21$pfpr2001, 1))
ccA$map        <- round(map$Value[match(norm(ccA$name), norm(map$Name))], 1)
ccA$diff       <- round(ccA$ours - ccA$map, 1)
ccA$comparable <- ccA$regcode %in% UNCHANGED_2010
ccA <- ccA[order(ccA$regcode), ]
log_check(ccA, "04_crosscheck_map_table")
################################################################################

################################################################################
# Table C.2, columns (1) to (3)
gb <- sf::st_read(file.path(P$raw_bnd, "geoBoundaries-TZA-ADM1.shp"), quiet = TRUE)
gb <- sf::st_make_valid(sf::st_transform(gb, terra::crs(r)))
GB18 <- c(dodoma = 1, arusha = 2, manyara = 2, kilimanjaro = 3, tanga = 4, morogoro = 5, pwani = 6, coast = 6,
          daressalaam = 7, lindi = 8, mtwara = 9, ruvuma = 10, iringa = 11, njombe = 11, mbeya = 12, songwe = 12,
          singida = 13, tabora = 14, rukwa = 15, katavi = 15, kigoma = 16, shinyanga = 17, kagera = 17,
          mwanza = 17, simiyu = 17, geita = 17, mara = 20)
gb$region18 <- as.integer(GB18[norm(gb$shapeName)])
zanz <- grepl("pemba|unguja|zanzibar|kaskazini|kusini|mjini", norm(gb$shapeName))
gb <- gb[!zanz, ]
gb18 <- dissolve(gb, gb$region18)
zg   <- zonal(r, gb18, gb18$region18)

ccB <- data.frame(region18 = pf$region18, region_name = pf$region_name,
                  dhs2010 = round(pf$pfpr2001, 2), geoboundaries = round(zg$pfpr2001[match(pf$region18, zg$id)], 2))
ccB$diff <- round(ccB$dhs2010 - ccB$geoboundaries, 2)
log_check(ccB, "04_crosscheck_geoboundaries")
################################################################################

################################################################################
# Figure 1
r10 <- terra::rast(file.path(P$raw_map, "202508_Global_Pf_Parasite_Rate_TZA_2010.tiff"), lyrs = 1)
terra::NAflag(r10) <- -9999
z10  <- zonal(r10, geo18, geo18$region18)
pf10 <- data.frame(region18 = pf$region18, region_name = pf$region_name, pfpr2001 = pf$pfpr2001,
                   pfpr2010 = z10$pfpr2001[match(pf$region18, z10$id)])
pf10$change <- pf10$pfpr2010 - pf10$pfpr2001
out10 <- pf10
out10[c("pfpr2001", "pfpr2010", "change")] <- lapply(out10[c("pfpr2001", "pfpr2010", "change")], round, 2)
log_check(out10, "04_pfpr2010_region18")

geo18$pfpr2001    <- pf$pfpr2001[match(geo18$region18, pf$region18)]
brk  <- seq(0, 60, 10)                                                           # classes of 10 points
cols <- colorRampPalette(c("#FEE5D9", "#A50F15"))(length(brk) - 1)
p10  <- pf10$pfpr2010[match(geo18$region18, pf10$region18)]
pdf(file.path(P$output, "04_pfpr2001_map.pdf"), width = 9, height = 4.8)
par(mfrow = c(1, 2), mar = c(0, 0, 2, 0))
plot(sf::st_geometry(geo18), col = cols[as.integer(cut(geo18$pfpr2001, brk))], border = "grey30", lwd = 0.5)
title("2001", font.main = 1, cex.main = 1)
legend("bottomleft", legend = paste(brk[-length(brk)], "to", brk[-1]), fill = cols, bty = "n", cex = 0.75, title = "PfPR (points)")
plot(sf::st_geometry(geo18), col = cols[as.integer(cut(p10, brk))], border = "grey30", lwd = 0.5)
title("2010", font.main = 1, cex.main = 1)
dev.off()
################################################################################

# save data
saveRDS(pf,    file.path(P$data, "pfpr2001_region18.rds"))
