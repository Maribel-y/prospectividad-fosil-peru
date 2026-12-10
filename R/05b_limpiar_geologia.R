# ============================================================
# Cleaning of the combined geological layer.
#
# When a multilayer GeoTIFF with categorical layers was written, cells without
# data kept the GDAL integer sentinel (-2147483648) instead of
# NoData, and R read them as one more category (inflating coverage to
# 99.8 %). Here they are converted to true missing values and the result is saved
# in terra's native format (.grd), which keeps categories and NA.
# ============================================================
suppressPackageStartupMessages({library(data.table); library(terra)})
source(file.path(if (dir.exists("R")) "R" else ".", "00_config.R"))   # defines RUTA
CENTINELA <- -2147483648

r <- rast(file.path(RUTA,"datos/procesados/covar_geologia_2km.tif"))
names(r) <- c("edad_media","era_geol","ambiente","unidad","fuente_geol")
g <- rast(file.path(RUTA,"datos/procesados/grilla_2km.tif"))

for (n in names(r)) {
  v <- values(r[[n]])
  v[v == CENTINELA] <- NA
  values(r[[n]]) <- v
}
r <- mask(r, g$tierra)

sal <- file.path(RUTA,"datos/procesados/covar_geologia_2km.grd")
writeRaster(r, sal, overwrite = TRUE)

ter <- sum(!is.na(values(g$tierra)))
cuenta <- function(n) sum(!is.na(values(r[[n]])))
tab <- data.table(
  variable = c("Unidad geológica","Era geológica","Edad numérica (Ma)",
               "Ambiente sedimentario","  fuente 1:50 000","  fuente 1:100 000"),
  celdas = c(cuenta("unidad"), cuenta("era_geol"), cuenta("edad_media"), cuenta("ambiente"),
             sum(values(r$fuente_geol) == 1, na.rm = TRUE),
             sum(values(r$fuente_geol) == 2, na.rm = TRUE)))
tab[, pct := round(100*celdas/ter, 1)]
cat("===== COBERTURA GEOLÓGICA REAL (", format(ter, big.mark=" "), "celdas ) =====\n")
print(tab)
cat("\n-- ambiente --\n"); print(freq(r$ambiente))
cat("\n-- era --\n");      print(freq(r$era_geol))
fwrite(tab, file.path(RUTA,"salidas/tablas/tabla_cobertura_geologica.csv"))
