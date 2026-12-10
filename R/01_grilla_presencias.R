# ============================================================
# Phase 1 — Unit of analysis: national 2 km grid
# Assigns the response variable and snaps coastal records.
# ============================================================
suppressPackageStartupMessages({library(data.table); library(terra)})

source(file.path(if (dir.exists("R")) "R" else ".", "00_config.R"))   # defines RUTA
PROJ <- "+proj=laea +lat_0=-10 +lon_0=-75 +datum=WGS84 +units=m"
RES  <- 2000   # 2 km, justified by the positional precision of the inventory

# ---- Territory and grid -------------------------------------
peru  <- geodata::gadm("PER", level = 0, path = file.path(RUTA, "datos/crudos"))
peru_p <- project(peru, PROJ)
plantilla <- rast(ext(peru_p), resolution = RES, crs = PROJ)
mascara <- rasterize(peru_p, plantilla, field = 1)
names(mascara) <- "tierra"

n_tot <- ncell(mascara); n_ter <- sum(!is.na(values(mascara)))
cat("Grilla:", nrow(mascara), "x", ncol(mascara), "celdas de", RES/1000, "km\n")
cat("Celdas terrestres:", n_ter, "(", round(n_ter*RES^2/1e6), "km2 )\n\n")

# ---- Presences ----------------------------------------------
# v5: two sets are processed on the same grid.
#   main            ocurrencias_final.csv (without Quaternary)
#   sensibilidad    ocurrencias_final_con_cuaternario.csv
# The era travels to the cell: number of occurrences per era and a flag for
# cells in which no occurrence has an era (they must not be treated as
# safe "non-Mesozoic" cells in the target-group background).
ids_tierra <- which(!is.na(values(mascara)))
tierra_xy  <- xyFromCell(mascara, ids_tierra)

asignar_celdas <- function(occ, etiqueta) {
  pts <- project(vect(occ, geom = c("lon","lat"), crs = "EPSG:4326"), PROJ)
  xy  <- crds(pts)
  celda <- cellFromXY(mascara, xy)
  en_tierra <- !is.na(celda) & !is.na(values(mascara)[celda])
  # Snap: coastal records fall in a marine cell or outside; they are reassigned to the
  # nearest land cell within 2 km. If there is none, they are excluded.
  for (i in which(!en_tierra)) {
    d <- sqrt((tierra_xy[,1]-xy[i,1])^2 + (tierra_xy[,2]-xy[i,2])^2)
    j <- which.min(d)
    celda[i] <- if (d[j] <= RES) ids_tierra[j] else NA
  }
  cat("[", etiqueta, "] ocurrencias:", nrow(occ), "| en celda terrestre directa:", sum(en_tierra),
      "| recuperadas por snap (<= 2 km):", sum(!is.na(celda)) - sum(en_tierra),
      "| excluidas:", sum(is.na(celda)), "\n")
  occ[, celda := celda]
  occ[era == "", era := NA_character_]
  occ[!is.na(celda)]
}

resumir_celdas <- function(occ_val) {
  occ_val[, .(ocurrencias = .N,
              n_mesozoico  = sum(era == "Mesozoico", na.rm = TRUE),
              n_cenozoico  = sum(era == "Cenozoico" & !es_cuaternario, na.rm = TRUE),
              n_cuaternario = sum(es_cuaternario),
              n_paleozoico = sum(era %in% c("Paleozoico","Precambrico"), na.rm = TRUE),
              n_sin_era    = sum(is.na(era)),
              eras = paste(sort(unique(na.omit(era))), collapse = "|")),
          by = celda][, sin_era := n_sin_era == ocurrencias][order(celda)]
}

unidad_analisis <- function(resp) data.table(
  concepto = c("Celdas terrestres (fondo potencial)", "Celdas con presencia",
               "Prevalencia (%)", "Celdas con presencia mesozoica",
               "Celdas con presencia sin ninguna era", "Celdas con alguna ocurrencia cuaternaria"),
  valor = c(n_ter, nrow(resp), round(100*nrow(resp)/n_ter, 3), sum(resp$n_mesozoico > 0),
            sum(resp$sin_era), sum(resp$n_cuaternario > 0)))

occ_pr  <- fread(file.path(RUTA, "datos/procesados/ocurrencias_final.csv"),
                 colClasses = list(character = "id"))
occ_sen <- fread(file.path(RUTA, "datos/procesados/ocurrencias_final_con_cuaternario.csv"),
                 colClasses = list(character = "id"))
stopifnot(!any(occ_pr$es_cuaternario))

occ_val <- asignar_celdas(occ_pr,  "principal, sin Cuaternario")
occ_sen <- asignar_celdas(occ_sen, "sensibilidad, con Cuaternario")
resp     <- resumir_celdas(occ_val)
resp_sen <- resumir_celdas(occ_sen)
res     <- unidad_analisis(resp)
res_sen <- unidad_analisis(resp_sen)
cat("\n===== UNIDAD DE ANÁLISIS (principal) =====\n"); print(res)
cat("\n===== UNIDAD DE ANÁLISIS (sensibilidad, con Cuaternario) =====\n"); print(res_sen)

capa_pres <- function(r) { p <- rast(mascara); values(p) <- NA; p[r$celda] <- 1; names(p) <- "presencia"; p }
pres <- capa_pres(resp)

writeRaster(c(mascara, pres), file.path(RUTA, "datos/procesados/grilla_2km.tif"), overwrite = TRUE)
writeRaster(c(mascara, capa_pres(resp_sen)),
            file.path(RUTA, "datos/procesados/grilla_2km_con_cuaternario.tif"), overwrite = TRUE)
fwrite(occ_val,  file.path(RUTA, "datos/procesados/ocurrencias_con_celda.csv"))
fwrite(resp,     file.path(RUTA, "datos/procesados/celdas_presencia.csv"))
fwrite(res,      file.path(RUTA, "salidas/tablas/tabla_unidad_analisis.csv"))
fwrite(occ_sen,  file.path(RUTA, "datos/procesados/ocurrencias_con_celda_con_cuaternario.csv"))
fwrite(resp_sen, file.path(RUTA, "datos/procesados/celdas_presencia_con_cuaternario.csv"))
fwrite(res_sen,  file.path(RUTA, "salidas/tablas/tabla_unidad_analisis_con_cuaternario.csv"))

# ---- Figure 1: inventory ------------------------------------
png(file.path(RUTA, "salidas/figuras/fig01_inventario.png"), width = 1600, height = 2000, res = 200)
plot(peru_p, col = "grey94", border = "grey60", axes = FALSE,
     main = "Localidades fósiles del Perú\n(inventario PBDB + GBIF, corte 18-ago-2026)")
xy <- xyFromCell(mascara, resp$celda)
mes <- occ_val[era == "Mesozoico", unique(celda)]
points(xy, pch = 16, cex = 0.35, col = "#4A6FA5")
points(xyFromCell(mascara, mes), pch = 16, cex = 0.5, col = "#C1440E")
legend("bottomleft", bty = "n", pch = 16, col = c("#4A6FA5", "#C1440E"),
       legend = c(paste0("Todas las localidades (n = ", nrow(resp), ")"),
                  paste0("Mesozoico (n = ", length(mes), ")")), cex = 0.8)
dev.off()
cat("\nFigura 1 escrita.\n")
