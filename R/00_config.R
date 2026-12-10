# ============================================================
# Common project configuration
#
# The national boundary is defined here and not in each script, so that
# changing the cartographic source only requires editing this file.
# ============================================================

# Project root. Looks for the folder that contains R/00_config.R and datos/,
# starting with the environment variable DINOS_RUTA (if set), the working
# directory, its parent folder and the folder of the script run with Rscript.
# This lets scripts run from the root (sh reproducir.sh) or from R/.
obtener_ruta_proyecto <- function() {
  es_raiz <- function(d) !is.na(d) && nzchar(d) &&
    file.exists(file.path(d, "R", "00_config.R")) && dir.exists(file.path(d, "datos"))
  arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  guion <- if (length(arg)) dirname(normalizePath(sub("^--file=", "", arg[1]), mustWork = FALSE)) else NA
  cand <- c(Sys.getenv("DINOS_RUTA", NA), getwd(), dirname(getwd()),
            if (!is.na(guion)) c(dirname(guion), guion))
  for (d in cand) if (es_raiz(d)) return(normalizePath(d, mustWork = TRUE))
  stop("No se encuentra la raíz del proyecto (carpeta con R/00_config.R y datos/). ",
       "Ejecute desde la raíz o defina DINOS_RUTA.")
}
RUTA <- obtener_ruta_proyecto()
PROJ <- "+proj=laea +lat_0=-10 +lon_0=-75 +datum=WGS84 +units=m"
RES  <- 2000        # cell side in metres

# National boundary source: "IGN" (official Peruvian) or "GADM" (global alternative).
# To use the IGN boundary, place the file in datos/crudos/limite_ign/ and
# set FUENTE_LIMITE. The other scripts need no changes.
FUENTE_LIMITE <- "GADM"
RUTA_IGN      <- file.path(RUTA, "datos/crudos/limite_ign/limite_nacional_ign.shp")

limite_nacional <- function(proyectar = TRUE) {
  if (FUENTE_LIMITE == "IGN") {
    if (!file.exists(RUTA_IGN))
      stop("No se encuentra el límite del IGN en: ", RUTA_IGN,
           "\nDescárguelo del portal IDEP (https://portalgeo.idep.gob.pe) ",
           "o cambie FUENTE_LIMITE a \"GADM\".")
    v <- terra::vect(RUTA_IGN)
    v <- terra::aggregate(v)          # disolver divisiones internas
  } else {
    v <- geodata::gadm("PER", level = 0, path = file.path(RUTA, "datos/crudos"))
  }
  if (proyectar) v <- terra::project(v, PROJ)
  v
}

# Records in the outputs which source was used, so that figures are traceable
cita_limite <- function() {
  if (FUENTE_LIMITE == "IGN")
    "Instituto Geográfico Nacional del Perú (IGN)"
  else
    "Global Administrative Areas (GADM), versión 4.1"
}
