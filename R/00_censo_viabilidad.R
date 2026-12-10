# ============================================================
# Phase 0 — Feasibility census and inventory
# Project: Paleontological prospectivity of Peru
# Output: effective N of independent localities
# ============================================================

suppressPackageStartupMessages({
  library(data.table); library(terra); library(rgbif)
})

source(file.path(if (dir.exists("R")) "R" else ".", "00_config.R"))   # defines RUTA
source(file.path(RUTA, "R", "funciones_era.R"))                          # era and Quaternary
CORTE <- Sys.Date()
PROJ  <- "+proj=laea +lat_0=-10 +lon_0=-75 +datum=WGS84 +units=m"

# ---- 1. PBDB ------------------------------------------------
f_pbdb <- file.path(RUTA, "datos/crudos", "pbdb_peru_2026-08-18.csv")
pbdb <- fread(f_pbdb)
pbdb_std <- data.table(
  fuente    = "PBDB",
  id        = as.character(pbdb$occurrence_no),
  lon       = as.numeric(pbdb$lng),
  lat       = as.numeric(pbdb$lat),
  taxon     = as.character(pbdb$accepted_name),
  clase     = as.character(pbdb[["class"]]),
  max_ma    = as.numeric(pbdb$max_ma),
  formacion = as.character(pbdb$formation)
)
pbdb_std <- cbind(pbdb_std, asignar_era_pbdb(pbdb_std$max_ma))[!is.na(lon) & !is.na(lat)]
message("PBDB con coordenadas: ", nrow(pbdb_std))

# ---- 2. GBIF ------------------------------------------------
f_gbif <- file.path(RUTA, "datos/crudos", "gbif_peru.csv")
if (!file.exists(f_gbif)) {
  n <- occ_search(country = "PE", basisOfRecord = "FOSSIL_SPECIMEN",
                  hasCoordinate = TRUE, limit = 1)$meta$count
  message("GBIF anuncia ", n, " registros con coordenadas; descargando...")
  pags <- lapply(seq(0, n, by = 300), function(off) {
    d <- occ_search(country = "PE", basisOfRecord = "FOSSIL_SPECIMEN",
                    hasCoordinate = TRUE, limit = 300, start = off)$data
    if (is.null(d)) NULL else as.data.table(d)
  })
  gbif <- rbindlist(pags, fill = TRUE)
  fwrite(gbif, f_gbif)
} else gbif <- fread(f_gbif, integer64 = "character")   # the GBIF key does not fit in 32 bits
message("GBIF descargado: ", nrow(gbif))

col <- function(dt, nm) if (nm %in% names(dt)) as.character(dt[[nm]]) else NA_character_
gbif_std <- data.table(
  fuente    = "GBIF",
  id        = col(gbif, "key"),
  lon       = as.numeric(gbif$decimalLongitude),
  lat       = as.numeric(gbif$decimalLatitude),
  taxon     = col(gbif, "scientificName"),
  clase     = col(gbif, "class"),
  max_ma    = NA_real_,
  formacion = col(gbif, "formation")
)
# GBIF does carry age in Darwin Core stratigraphic fields (previously ignored)
era_gbif <- asignar_era_gbif(gbif)
gbif_std <- cbind(gbif_std, era_gbif[, .(era, es_cuaternario, motivo_era)])

# Record-by-record audit (all GBIF records, before filtering)
aud <- cbind(data.table(id = gbif_std$id, lon = gbif_std$lon, lat = gbif_std$lat,
                        formacion = gbif_std$formacion), era_gbif)
fwrite(aud, file.path(RUTA, "salidas/tablas", "auditoria_eras_gbif.csv"))
aud_res <- aud[, .(registros = .N), by = .(motivo_era, era, es_cuaternario)][order(-registros)]
fwrite(aud_res, file.path(RUTA, "salidas/tablas", "auditoria_eras_gbif_resumen.csv"))
cat("\n===== ERA EN GBIF (auditoría) =====\n"); print(aud_res)
gbif_std <- gbif_std[!is.na(lon) & !is.na(lat)]

# ---- 3. Merging ---------------------------------------------
occ <- rbindlist(list(pbdb_std, gbif_std), fill = TRUE)
message("Ocurrencias unificadas: ", nrow(occ))

# ---- 4. Filter to the national territory ---------------------
peru <- geodata::gadm("PER", level = 0, path = file.path(RUTA, "datos/crudos"))
pts  <- vect(occ, geom = c("lon", "lat"), crs = "EPSG:4326")
dentro <- is.related(pts, peru, "intersects")
occ <- occ[dentro]
message("Dentro del Perú: ", nrow(occ), "  (descartadas: ", sum(!dentro), ")")

# ---- 5. Spatial deduplication --------------------------------
# The effective N counts independent localities, not occurrences:
# many fossils share the same collecting site.
dedup <- function(dt, dist_m) {
  u <- unique(dt[, .(lon, lat)])
  if (nrow(u) < 2) return(nrow(u))
  xy <- crds(project(vect(u, geom = c("lon","lat"), crs = "EPSG:4326"), PROJ))
  length(unique(cutree(hclust(dist(xy), method = "complete"), h = dist_m)))
}

message("Deduplicando...")
N1 <- dedup(occ, 1000); N2 <- dedup(occ, 2000)

censo <- data.table(
  etapa = c("Ocurrencias brutas (PBDB+GBIF)", "Con coordenadas", "Dentro del Perú",
            "Coordenadas únicas", "N efectivo (1 km)", "N efectivo (2 km)"),
  n = c(nrow(pbdb) + nrow(gbif), nrow(pbdb_std) + nrow(gbif_std), nrow(occ),
        nrow(unique(occ[, .(lon, lat)])), N1, N2)
)
cat("\n===== CENSO DE VIABILIDAD  (corte:", format(CORTE), ") =====\n"); print(censo)

# ---- 6. Effective N per stratum ------------------------------
occ[, estrato := fifelse(is.na(era), "Sin era", fifelse(es_cuaternario, "Cuaternario", era))]
por_era <- occ[, .(ocurrencias = .N), by = .(estrato, fuente)]
por_era <- dcast(por_era, estrato ~ fuente, value.var = "ocurrencias", fill = 0)
por_era[, ocurrencias := PBDB + GBIF]
por_era[, N_2km := sapply(estrato, function(e) dedup(occ[estrato == e], 2000))]
setorder(por_era, -ocurrencias)
cat("\n===== POR ERA (Cuaternario aparte; PBDB y GBIF) =====\n"); print(por_era)

por_fuente <- occ[, .(ocurrencias = .N, N_2km = dedup(.SD, 2000)), by = fuente]
cat("\n===== POR FUENTE =====\n"); print(por_fuente)

# ---- 7. Guardar ----------------------------------------------
fwrite(occ,        file.path(RUTA, "datos/procesados", "ocurrencias_unificadas.csv"))
fwrite(censo,      file.path(RUTA, "salidas/tablas", "tabla_censo_viabilidad.csv"))
fwrite(por_era,    file.path(RUTA, "salidas/tablas", "tabla_censo_por_era.csv"))
fwrite(por_fuente, file.path(RUTA, "salidas/tablas", "tabla_censo_por_fuente.csv"))
cat("\nCenso cerrado con fecha de corte:", format(CORTE), "\n")
