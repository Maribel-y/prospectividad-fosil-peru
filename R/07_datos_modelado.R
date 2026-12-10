# ============================================================
# Phase 4 (part A) — Modelling table and quality control
# Joins geology, topography and accessibility per cell, and flags the
# geologically impossible presences detected in Phase 3.
# ============================================================
suppressPackageStartupMessages({library(data.table); library(terra)})
source(file.path(if (dir.exists("R")) "R" else ".", "00_config.R"))   # defines RUTA

D    <- fread(file.path(RUTA,"datos/procesados/tabla_analisis.csv"))
topo <- rast(file.path(RUTA,"datos/procesados/covar_topo_2km.tif"))
acc  <- rast(file.path(RUTA,"datos/procesados/covar_acceso_2km.tif"))
expo <- rast(file.path(RUTA,"datos/procesados/covar_exposicion_2km.tif"))   # script 02c

for (n in names(topo)) D[[n]] <- values(topo[[n]])[D$celda]
for (n in names(acc))  D[[n]] <- values(acc[[n]])[D$celda]
D[["exposicion"]] <- values(expo)[D$celda]

# ---- Quality control: units without fossil potential ----------
# Rule fixed a priori in PROTOCOLO_v5.md (R/regla_litologia.R): intrusive,
# anthropogenic and metamorphic basement units. A presence in these
# units reveals a georeferencing or unit-assignment error; it is
# kept in the inventory and excluded from fitting (scripts 08 onwards).
source(file.path(RUTA, "R", "regla_litologia.R"))
regla <- clasificar_unidades(D$uni, file.path(RUTA, "datos/procesados/geologia_50k.gpkg"))
D <- merge(D, regla[, .(uni, unidad_no_fosilifera = no_fosilifera, motivo_no_fosilifera)],
           by = "uni", all.x = TRUE, sort = FALSE)
setorder(D, celda)
D[is.na(unidad_no_fosilifera), unidad_no_fosilifera := FALSE]
regla <- merge(regla, D[, .(celdas = .N), by = uni], by = "uni")
fwrite(regla[order(-no_fosilifera, motivo_no_fosilifera, -celdas)],
       file.path(RUTA, "salidas/tablas/regla_no_fosilifera_unidades.csv"))

sosp <- D[pres == 1 & unidad_no_fosilifera]
cat("===== CONTROL DE CALIDAD (regla a priori) =====\n")
cat("Unidades marcadas:", sum(regla$no_fosilifera), "de", nrow(regla),
    "| celdas terrestres marcadas:", sum(D$unidad_no_fosilifera), "de", nrow(D), "\n")
print(D[unidad_no_fosilifera == TRUE, .(celdas = .N), by = motivo_no_fosilifera])
cat("Presencias en unidades no fosilíferas:", nrow(sosp), "de", sum(D$pres),
    sprintf("(%.1f %%)\n", 100*nrow(sosp)/sum(D$pres)))
print(sosp[, .N, by = motivo_no_fosilifera])
print(head(sosp[, .N, by = uni][order(-N)], 10))

# Exact N of each set, so that all tables cite the same figure
n_tab <- data.table(
  concepto = c("Celdas con presencia (inventario)", "Presencias en unidad no fosilífera",
               "Presencias para ajuste (modelo nacional)",
               "Celdas con presencia mesozoica (inventario)", "Mesozoicas en unidad no fosilífera",
               "Presencias mesozoicas para ajuste",
               "Celdas con presencia sin ninguna era", "Celdas terrestres en unidad no fosilífera"),
  n = c(sum(D$pres), nrow(sosp), sum(D$pres == 1 & !D$unidad_no_fosilifera),
        sum(D$pres_mes), sum(D$pres_mes == 1 & D$unidad_no_fosilifera),
        sum(D$pres_mes == 1 & !D$unidad_no_fosilifera),
        sum(D$pres_sin_era), sum(D$unidad_no_fosilifera)))
print(n_tab)
fwrite(n_tab, file.path(RUTA, "salidas/tablas/tabla_n_presencias.csv"))

# ---- Covariate preparation -------------------------------------
D[, era := factor(fifelse(is.na(era) | era == "", "Sin dato", era))]
D[, amb := factor(fifelse(is.na(amb) | amb == "", "Sin dato", amb))]
D[, edad_na := as.integer(is.na(edad))]
D[, edad_imp := fifelse(is.na(edad), median(edad, na.rm = TRUE), edad)]
D[, log_edad := log10(edad_imp + 1)]

num <- c("elevacion","pendiente","rugosidad","exposicion","dist_vias_km","dist_poblados_km","dist_rios_km")
for (n in num) D[[n]][is.na(D[[n]])] <- median(D[[n]], na.rm = TRUE)

cat("\nCovariables por celda:", paste(c("era","amb","log_edad","edad_na", num), collapse=", "), "\n")
cat("Celdas completas:", sum(complete.cases(D[, c("era","amb","log_edad", num), with = FALSE])),
    "de", nrow(D), "\n")

fwrite(D, file.path(RUTA,"datos/procesados/tabla_modelado.csv"))
fwrite(sosp[, .(celda, x, y, uni, motivo_no_fosilifera, era, amb)],
       file.path(RUTA,"salidas/tablas/tabla_presencias_sospechosas.csv"))
cat("\nTabla de modelado escrita:", nrow(D), "celdas x", ncol(D), "columnas\n")
