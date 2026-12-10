# ============================================================
# Rock exposure covariate from Sentinel-2.
#
# Main source: annual 90th percentile of Sentinel-2 NDVI (2021),
# ESA WorldCover composite at ~20 m (scripts 02b and 02c_conteos_mosaico).
# A pixel with NDVI p90 < 0.20 never reaches appreciable vegetation cover
# at any time of the year: it is persistently bare surface
# (rock, regolith or loose sediment). Unlike the WorldCover class
# "bare / sparse vegetation", the criterion separates the
# Andean outcrop surrounded by seasonal grassland, which does green up
# in the rainy season, and at 20 m it resolves outcrops tens of
# metres wide that are diluted in mixed pixels at 74 m.
#
# Water (80), snow and ice (70), urban areas (50) and mangrove (95)
# are excluded from the denominator, following WorldCover 2021.
#
# Output layers (fraction 0-1 per 2 km cell):
#   exposicion      NDVI p90 < 0.20   (model covariate)
#   exposicion_015  NDVI p90 < 0.15   (threshold sensitivity)
#   exposicion_025  NDVI p90 < 0.25   (threshold sensitivity)
#   desnudo_wc      WorldCover class 60 (classification-based alternative)
# ============================================================
suppressPackageStartupMessages(library(terra))
source(file.path(if (dir.exists("R")) "R" else ".", "00_config.R"))   # defines RUTA
g    <- rast(file.path(RUTA, "datos/procesados/grilla_2km.tif"))

# ---- Sentinel-2: sum of counts over all tiles -------------------
f <- list.files(file.path(RUTA, "datos/crudos/sentinel2_conteos"), "^conteos_.*\\.tif$", full.names = TRUE)
cat("mosaicos con conteos:", length(f), "\n")
tot <- NULL
for (x in f) {
  y <- extend(rast(x), g$tierra)
  y <- resample(y, g$tierra, method = "near")        # same grid: only aligns extents
  y <- subst(y, NA, 0)
  tot <- if (is.null(tot)) y else tot + y
}
fr <- function(n) ifel(tot$validos > 0, tot[[n]] / tot$validos, 0)
expo <- c(fr("d020"), fr("d015"), fr("d025"))
names(expo) <- c("exposicion", "exposicion_015", "exposicion_025")
cat("celdas sin ningún píxel válido (lagos, glaciares):",
    global(tot$validos == 0 & !is.na(g$tierra), "sum", na.rm = TRUE)[[1]], "\n")

# ---- WorldCover class 60, as an alternative ---------------------
tmp <- file.path(tempdir(), "wc_bin"); dir.create(tmp, showWarnings = FALSE)
bins <- vapply(list.files(file.path(RUTA, "datos/crudos/worldcover"), "_74m\\.tif$", full.names = TRUE),
  function(f) {
    out <- file.path(tmp, sub("_74m", "_bare", basename(f)))
    r <- rast(f); b <- ifel(r == 60, 1, ifel(r %in% c(0, 50, 70, 80, 95), NA, 0))
    writeRaster(b, out, overwrite = TRUE, datatype = "INT1U"); out
  }, "")
wc <- project(vrt(bins, file.path(tmp, "bare.vrt"), overwrite = TRUE), g$tierra, method = "average")
wc <- ifel(is.na(wc), 0, wc)
names(wc) <- "desnudo_wc"

expo <- mask(c(expo, wc), g$tierra)
writeRaster(expo, file.path(RUTA, "datos/procesados/covar_exposicion_2km.tif"), overwrite = TRUE)
for (n in names(expo))
  cat(sprintf("%-15s celdas %d | media %.3f\n", n,
              global(!is.na(expo[[n]]), "sum")[[1]], global(expo[[n]], "mean", na.rm = TRUE)[[1]]))
