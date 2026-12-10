# ============================================================
# Reduces a ~20 m Sentinel-2 NDVI p90 tile (script 02b) to
# counts per cell of the national 2 km grid:
#   validos  pixels with data that are not water, snow, urban or mangrove
#   d015, d020, d025  valid pixels with NDVI p90 < 0.15 / 0.20 / 0.25
# Counts (rather than fractions) allow neighbouring tiles to be summed
# in cells that straddle the edge between two tiles.
# Usage: Rscript R/02c_conteos_mosaico.R input.tif output.tif
# ============================================================
suppressPackageStartupMessages(library(terra))
terraOptions(progress = 0)
arg  <- commandArgs(trailingOnly = TRUE)
source(file.path(if (dir.exists("R")) "R" else ".", "00_config.R"))   # defines RUTA
g    <- rast(file.path(RUTA, "datos/procesados/grilla_2km.tif"))

ndvi <- rast(arg[1]); NAflag(ndvi) <- 255
wc <- vrt(list.files(file.path(RUTA, "datos/crudos/worldcover"), "_74m\\.tif$", full.names = TRUE),
          file.path(tempdir(), "wc.vrt"), overwrite = TRUE)
wc <- crop(wc, ndvi)
wc <- resample(disagg(wc, 4), ndvi, method = "near")   # 74 m grid -> 20 m (exact factor of 4)

dn <- function(u) round((u + 1) / 0.008)              # NDVI = DN * 0,008 - 1
valido <- !is.na(ndvi) & !(wc %in% c(0, 50, 70, 80, 95))
x <- c(valido,
       valido & ndvi < dn(0.15),
       valido & ndvi < dn(0.20),
       valido & ndvi < dn(0.25))
names(x) <- c("validos", "d015", "d020", "d025")
x <- aggregate(x, 10, fun = "sum", na.rm = TRUE)    # ~185 m before projecting
y <- project(x, g$tierra, method = "sum")
y <- trim(y)
writeRaster(y, arg[2], overwrite = TRUE, datatype = "FLT4S")
