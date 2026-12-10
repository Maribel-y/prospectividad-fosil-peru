# ============================================================
# Check: 61.4 % or 58.7 % coverage of the 1:50 000 map?
# Compares three denominators without changing any data:
#   a) area of the 1:50 000 polygons inside the national boundary,
#   b) 2 km cells whose centre falls in a 1:50 000 polygon,
#   c) 2 km cells whose final source is 1:50 000 (05b, Table 2).
# ============================================================
suppressPackageStartupMessages({library(data.table); library(terra)})
source(file.path(if (dir.exists("R")) "R" else ".", "00_config.R"))
terraOptions(progress = 0)

peru <- limite_nacional(proyectar = TRUE)
area_peru <- sum(expanse(peru, unit = "km"))
g   <- rast(file.path(RUTA, "datos/procesados/grilla_2km.tif"))
geo <- rast(file.path(RUTA, "datos/procesados/covar_geologia_2km.grd"))
g50 <- vect(file.path(RUTA, "datos/procesados/geologia_50k.gpkg"))

# a) Area. Simple sum of polygons and area of the union (rasterised at 100 m,
#    which avoids double-counting overlaps between download batches).
suma_pol <- sum(expanse(g50, unit = "km"))
fina <- rast(ext(peru), resolution = 100, crs = crs(peru))
m_peru <- rasterize(peru, fina, field = 1)
m_50   <- rasterize(g50, fina, field = 1)
celdas_peru_100 <- global(m_peru, "notNA")[[1]]
union_dentro_100 <- global(mask(m_50, m_peru), "notNA")[[1]]
union_total_100  <- global(m_50, "notNA")[[1]]

# b) and c) 2 km cells
ter <- which(!is.na(values(g$tierra)))
r50 <- rasterize(g50, g$tierra, field = 1)
centro_50_todas  <- sum(!is.na(values(r50)))
centro_50_tierra <- sum(!is.na(values(r50)[ter]))
fuente_50 <- sum(values(geo$fuente_geol)[ter] == 1, na.rm = TRUE)

tab <- data.table(
  medida = c("Área del límite nacional (km2)",
             "Suma de áreas de polígonos 1:50 000 (km2)",
             "Unión de polígonos 1:50 000 dentro del límite, rejilla de 100 m (km2)",
             "Unión de polígonos 1:50 000 total, rejilla de 100 m (km2)",
             "Celdas terrestres de 2 km",
             "Celdas de 2 km con centro en 1:50 000 (todas)",
             "Celdas terrestres de 2 km con centro en 1:50 000",
             "Celdas terrestres de 2 km con fuente final 1:50 000 (05b)"),
  valor = c(area_peru, suma_pol, union_dentro_100 * 0.01, union_total_100 * 0.01,
            length(ter), centro_50_todas, centro_50_tierra, fuente_50))
tab[, pct := round(100 * valor / c(area_peru, area_peru, area_peru, area_peru,
                                  length(ter), length(ter), length(ter), length(ter)), 2)]
tab[1, pct := 100]; tab[5, pct := 100]
tab[, valor := round(valor, 1)]
print(tab)
cat("Área del límite en rejilla de 100 m (km2):", celdas_peru_100 * 0.01, "\n")
fwrite(tab, file.path(RUTA, "salidas/tablas/tabla_cobertura_50k_area_vs_celdas.csv"))
