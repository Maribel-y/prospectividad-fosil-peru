# ============================================================
# Table of the 12 covariates: name, conceptual block, source,
# original resolution, transformation, % missing over the
# 323 084 cells (before imputation) and summary (median and range, or
# categories) after the preparation of script 07.
# ============================================================
suppressPackageStartupMessages({library(data.table); library(terra)})
source(file.path(if (dir.exists("R")) "R" else ".", "00_config.R"))
source(file.path(RUTA, "R", "funciones_woe.R"))
D <- fread(file.path(RUTA, "datos/procesados/tabla_modelado.csv"))
geo  <- rast(file.path(RUTA, "datos/procesados/covar_geologia_2km.grd"))
topo <- rast(file.path(RUTA, "datos/procesados/covar_topo_2km.tif"))
acc  <- rast(file.path(RUTA, "datos/procesados/covar_acceso_2km.tif"))
expo <- rast(file.path(RUTA, "datos/procesados/covar_exposicion_2km.tif"))
falta <- function(r, capa) 100 * mean(is.na(values(r[[capa]])[D$celda]))
N <- nrow(D)
# WoE with all training cells (only to describe its range)
tr <- D[!(pres == 1 & unidad_no_fosilifera)]; D[, woe_uni := aplicar_woe(woe_map(tr), uni)]
num <- function(x) sprintf("mediana %s; rango %s a %s", signif(median(x), 4), signif(min(x), 4), signif(max(x), 4))
cat_ <- function(x) { t <- sort(table(x), decreasing = TRUE); paste(sprintf("%s %.1f %%", names(t), 100*t/length(x)), collapse = "; ") }
GEO50 <- "INGEMMET, Mapa Geológico Integrado 1:50 000 (2025), con relleno de la Carta Geológica Nacional 1:100 000"
tab <- data.table(
  covariable = c("era","amb","log_edad","edad_na","woe_uni","elevacion","pendiente","rugosidad","exposicion",
                 "dist_vias_km","dist_poblados_km","dist_rios_km"),
  descripcion = c("Era de la unidad geológica dominante en la celda", "Ambiente sedimentario de la unidad",
                  "Edad media de la unidad (Ma), log10(edad + 1)", "Indicador de edad faltante",
                  "Peso de evidencia (W+) de la unidad geológica", "Elevación media", "Pendiente media",
                  "Índice de rugosidad del terreno (TRI)", "Fracción de roca expuesta (NDVI p90 < 0,20)",
                  "Distancia a la vía más próxima", "Distancia al centro poblado más próximo", "Distancia al río navegable más próximo"),
  bloque = c(rep("Conservación", 5), rep("Exposición", 4), rep("Observación (acceso)", 3)),
  fuente = c(GEO50, GEO50, GEO50, GEO50, paste(GEO50, "+ presencias de PBDB y GBIF"),
             rep("SRTM 30'' (geodata::elevation_30s)", 3),
             "Sentinel-2 NDVI p90 anual 2021 (20 m) y ESA WorldCover 2021 para excluir agua, nieve, urbano y manglar",
             "OpenStreetMap (geodata::osm, vías primarias, secundarias y terciarias), descarga 2026",
             "OpenStreetMap (geodata::osm, lugares poblados), descarga 2026",
             "HydroRIVERS v1.0 (ORD_FLOW <= 5)"),
  resolucion_origen = c("vector 1:50 000 / 1:100 000", "vector 1:50 000 / 1:100 000", "vector 1:50 000 / 1:100 000",
                        "vector 1:50 000 / 1:100 000", "vector 1:50 000 / 1:100 000", rep("30'' (~0,9 km)", 3), "20 m",
                        "vector", "vector", "vector (15'')"),
  transformacion = c("Categórica, codificación indicadora (one-hot); faltante = 'Sin dato'",
                     "Categórica, codificación indicadora; faltante = 'Sin dato'",
                     "Faltante imputado con la mediana antes del logaritmo",
                     "0/1", "W+ con corrección 0,5; en el ajuste, fuera del bloque de 100 km; unidad no vista = 0",
                     "Bilineal a 2 km; faltante = mediana", "Grados, bilineal a 2 km; faltante = mediana",
                     "Bilineal a 2 km; faltante = mediana", "Fracción 0-1 por celda de 2 km; faltante = mediana",
                     "km, distancia euclídea a la celda rasterizada; faltante = mediana",
                     "km, distancia euclídea; faltante = mediana", "km, distancia euclídea; faltante = mediana"),
  pct_faltante = c(100*mean(D$era == "Sin dato"), 100*mean(D$amb == "Sin dato"), 100*mean(D$edad_na == 1), 0, 0,
                   falta(topo, "elevacion"), falta(topo, "pendiente"), falta(topo, "rugosidad"), falta(expo, "exposicion"),
                   falta(acc, "dist_vias_km"), falta(acc, "dist_poblados_km"), falta(acc, "dist_rios_km")),
  resumen = c(cat_(D$era), cat_(D$amb), num(D$log_edad), sprintf("%.1f %% con valor 1", 100*mean(D$edad_na)), num(D$woe_uni),
              num(D$elevacion), num(D$pendiente), num(D$rugosidad), num(D$exposicion),
              num(D$dist_vias_km), num(D$dist_poblados_km), num(D$dist_rios_km)))
tab[, pct_faltante := round(pct_faltante, 2)]
cat("Celdas:", N, "\n"); print(tab[, .(covariable, bloque, pct_faltante, resumen)])
fwrite(tab, file.path(RUTA, "salidas/tablas/tabla_12_covariables.csv"))
