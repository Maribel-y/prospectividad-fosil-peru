# Recovers coastal localities by applying a marine buffer to the national boundary
# and recomputes the final effective N.
# v5: the era of recovered records is assigned with the same function as the census
# (funciones_era.R) and two sets are saved:
#   ocurrencias_final.csv                   without Quaternary (main model)
#   ocurrencias_final_con_cuaternario.csv   with Quaternary (sensitivity)
suppressPackageStartupMessages({library(data.table); library(terra)})
source(file.path(if (dir.exists("R")) "R" else ".", "00_config.R"))   # defines RUTA
source(file.path(RUTA, "R", "funciones_era.R"))
PROJ <- "+proj=laea +lat_0=-10 +lon_0=-75 +datum=WGS84 +units=m"

occ <- fread(file.path(RUTA,"datos/procesados/ocurrencias_unificadas.csv"),
             colClasses = list(character = "id"))
fuera <- fread(file.path(RUTA,"salidas/tablas/tabla_descartadas_diagnostico.csv"),
               colClasses = list(character = "id"))

# Criterion: recover records within <= 5 km of the territory (coast + border),
# discard deep ocean cores and georeferencing errors.
rec <- fuera[dist_km <= 5, .(fuente, id=as.character(id), lon, lat,
                            taxon=NA_character_, clase=NA_character_,
                            max_ma, formacion)]
# Era of recovered records: PBDB from max_ma; GBIF from its stratigraphic fields
gbif <- fread(file.path(RUTA,"datos/crudos/gbif_peru.csv"), integer64 = "character")
gbif <- gbif[match(rec[fuente == "GBIF", id], as.character(key))]
rec_era <- rbind(cbind(rec[fuente == "PBDB", .(fuente, id)], asignar_era_pbdb(rec[fuente == "PBDB", max_ma])),
                 cbind(rec[fuente == "GBIF", .(fuente, id)], asignar_era_gbif(gbif)[, .(era, es_cuaternario, motivo_era)]))
rec <- merge(rec, rec_era, by = c("fuente","id"), sort = FALSE)
cat("Recuperadas (<= 5 km):", nrow(rec), "ocurrencias\n")
cat("Descartadas definitivamente (> 5 km):", nrow(fuera[dist_km > 5]), "\n\n")

occ2 <- rbindlist(list(occ, rec), fill=TRUE)
occ2[era == "", era := NA_character_]   # fread reads empty values as ""
stopifnot(!anyNA(occ2$es_cuaternario), !anyNA(occ2$motivo_era))

# Coordinates with degree precision (~111 km): integer lon and lat. They are
# one-degree centroids, not localities, and cannot be assigned to a
# 2 km cell. Includes the 224 PBDB records with latlng_precision = "degrees"
# and the equivalent GBIF records.
grado <- occ2[lon == round(lon) & lat == round(lat)]
cat("Excluidas por precisión de grado:", nrow(grado), "ocurrencias en",
    nrow(unique(grado[, .(lon, lat)])), "coordenadas\n\n")
occ  <- occ[!(lon == round(lon) & lat == round(lat))]
occ2 <- occ2[!(lon == round(lon) & lat == round(lat))]

dedup <- function(dt, d) {
  u <- unique(dt[, .(lon, lat)])
  if (nrow(u) < 2) return(nrow(u))
  xy <- crds(project(vect(u, geom=c("lon","lat"), crs="EPSG:4326"), PROJ))
  length(unique(cutree(hclust(dist(xy), method="complete"), h=d)))
}

# Main set: without Quaternary
occ_pr <- occ2[es_cuaternario == FALSE]
cat("Cuaternario excluido del modelo principal:", nrow(occ2) - nrow(occ_pr), "ocurrencias\n\n")

cat("===== N EFECTIVO DEFINITIVO (buffer costero 5 km) =====\n")
comp <- data.table(
  version = c("Solo territorio estricto", "Con costeras recuperadas (con Cuaternario)",
              "Con costeras recuperadas, sin Cuaternario (principal)"),
  ocurrencias = c(nrow(occ), nrow(occ2), nrow(occ_pr)),
  N_1km = c(dedup(occ,1000), dedup(occ2,1000), dedup(occ_pr,1000)),
  N_2km = c(dedup(occ,2000), dedup(occ2,2000), dedup(occ_pr,2000))
)
print(comp)

cat("\n===== POR ERA, VERSIÓN DEFINITIVA (Cuaternario aparte) =====\n")
occ2[, estrato := fifelse(is.na(era), "Sin era", fifelse(es_cuaternario, "Cuaternario", era))]
pe <- occ2[, .(ocurrencias=.N, localidades=uniqueN(paste(lon, lat))), by=estrato]
pe[, N_2km := sapply(estrato, function(e) dedup(occ2[estrato==e], 2000))]
print(pe[order(-ocurrencias)])
cat("\n===== MOTIVO DE LA ERA =====\n")
mot <- occ2[, .N, by = .(fuente, motivo_era)][order(fuente, -N)]; print(mot)
occ2[, estrato := NULL]

fwrite(occ_pr, file.path(RUTA,"datos/procesados/ocurrencias_final.csv"))
fwrite(occ2,   file.path(RUTA,"datos/procesados/ocurrencias_final_con_cuaternario.csv"))
fwrite(comp,   file.path(RUTA,"salidas/tablas/tabla_censo_definitivo.csv"))
fwrite(pe,     file.path(RUTA,"salidas/tablas/tabla_censo_por_era_definitivo.csv"))
fwrite(mot,    file.path(RUTA,"salidas/tablas/tabla_motivo_era_definitivo.csv"))
