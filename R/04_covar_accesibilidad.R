# ============================================================
# Phase 2 (part C) — Accessibility covariates
# They model the sampling bias: where it has been possible to look for fossils.
# Sources: OSM (roads, settlements) and HydroRIVERS (rivers).
# ============================================================
suppressPackageStartupMessages({library(terra); library(geodata)})
source(file.path(if (dir.exists("R")) "R" else ".", "00_config.R"))   # defines RUTA
g <- rast(file.path(RUTA,"datos/procesados/grilla_2km.tif"))
tierra <- g$tierra

dist_a <- function(v, nombre) {
  v <- project(v, crs(g))
  r <- rasterize(v, tierra, field = 1)
  d <- distance(r)                    # metres to the nearest feature
  d <- mask(d, tierra) / 1000         # in km
  names(d) <- nombre
  d
}

cat("Descargando red vial OSM...\n")
vias <- osm("PER", "highways", path = file.path(RUTA,"datos/crudos"))
cat("  segmentos:", nrow(vias), "\n")
d_via <- dist_a(vias, "dist_vias_km")

cat("Descargando centros poblados OSM...\n")
pobl <- osm("PER", "places", path = file.path(RUTA,"datos/crudos"))
cat("  lugares:", nrow(pobl), "\n")
d_pob <- dist_a(pobl, "dist_poblados_km")

# Rivers: in Amazonia they are the main access route, so they weigh
# as much as roads in the bias.
f_rios <- file.path(RUTA,"datos/crudos/HydroRIVERS_v10_sa.gdb.zip")
if (!file.exists(f_rios)) {
  download.file("https://data.hydrosheds.org/file/HydroRIVERS/HydroRIVERS_v10_sa.gdb.zip",
                f_rios, mode = "wb", quiet = TRUE)
}
rios <- tryCatch({
  v <- vect(paste0("/vsizip/", f_rios))
  v[v$ORD_FLOW <= 5]     # only higher-order (navigable) rivers
}, error = function(e) { cat("  ríos no disponibles:", conditionMessage(e), "\n"); NULL })

capas <- c(d_via, d_pob)
if (!is.null(rios)) {
  cat("  tramos de río:", nrow(rios), "\n")
  capas <- c(capas, dist_a(rios, "dist_rios_km"))
}

writeRaster(capas, file.path(RUTA,"datos/procesados/covar_acceso_2km.tif"), overwrite = TRUE)
print(summary(values(capas), digits = 3))
cat("\nCovariables de accesibilidad escritas.\n")
