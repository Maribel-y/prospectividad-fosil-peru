# ============================================================
# A priori rule for units without fossil potential (PROTOCOLO_v5.md, §2).
# Fixed on 1 December 2026 looking only at unit names and the unit type
# of the 1:50 000 map, without looking at presences.
#
# A unit is "non-fossiliferous" if it meets one of three conditions:
#  1. anthropogenic: the name contains RX_ANTROPICO;
#  2. intrusive: the name contains RX_INTRUSIVO, or its dominant TIPO_UNIDAD
#     in the 1:50 000 map is plutonic, subvolcanic, hypabyssal, intrusive or dyke;
#  3. metamorphic basement: the name contains RX_BASAMENTO, or its dominant
#     TIPO_UNIDAD is "Metamórfica"; in both cases only if the name does not start
#     with Grupo, Formación or Miembro (stratigraphic units that can
#     preserve fossils even when metamorphosed).
# Generic labels ("Sin denominación", "NN") do not use the dominant type.
# Not included: volcanic and volcano-sedimentary units (tuffs and volcaniclastics
# can contain fossils), metasedimentary units, residual deposits, alteration
# zones and units without data.
# ============================================================

RX_ANTROPICO <- "antropog|antropic|relleno artificial|relave|desmonte"
RX_INTRUSIVO <- paste0("batolito|granit|granodiorit|tonalit|trondhjemit|diorit|monzonit|sienit|gabro|",
                       "norita|peridotit|piroxenit|dunita|hornblendit|anortosit|aplita|pegmatit|porfido|",
                       "lamprofid|intrusiv|intrusion|pluton|\\bstock\\b|\\bdique|super ?unidad|hipabisal|subvolcanic")
RX_BASAMENTO <- "gneis|migmatit|anfibolit|granulit|eclogit|esquisto|complejo metamorfico|complejo basal"
RX_ESTRATIGRAFICA <- "^(grupo|formacion|miembro)\\b"
# Generic labels that group unnamed polygons: they are not a unit and their
# dominant type says nothing about a particular cell. They are judged by name only.
RX_GENERICO <- "^(sin denominacion|nn|sin nombre|s/n|sin dato)$"
TIPO_INTRUSIVO <- c("plutonica","plutonico","subvolcanica","subvolcanico","hipabisal","intrusivo","dique")
TIPO_SIN_DATO  <- c("", "sin denominacion", "sin categoria", "nan", "<null>")

normalizar_unidad <- function(x) {
  x <- tolower(trimws(as.character(x))); x[is.na(x)] <- ""
  x <- chartr("áàäâéèëêíìïîóòöôúùüûñ", "aaaaeeeeiiiioooouuuun", x)
  gsub("\\s+", " ", x)
}

# Dominant type (by number of polygons, excluding empty values) of each
# unit name in the 1:50 000 map.
tipo_dominante_50k <- function(f_gpkg) {
  a <- data.table::as.data.table(terra::vect(f_gpkg, what = "attributes"))
  a <- a[, .(u = normalizar_unidad(UNIDAD), tipo = normalizar_unidad(TIPO_UNIDAD))][!tipo %in% TIPO_SIN_DATO]
  a[, .N, by = .(u, tipo)][order(u, -N)][, .(tipo50k = tipo[1], frac_tipo = N[1] / sum(N)), by = u]
}

clasificar_unidades <- function(uni, f_gpkg) {
  t50 <- tipo_dominante_50k(f_gpkg)
  x <- data.table::data.table(uni = sort(unique(as.character(uni))))
  x[, u := normalizar_unidad(uni)]
  x <- merge(x, t50, by = "u", all.x = TRUE, sort = FALSE)
  estratig <- grepl(RX_ESTRATIGRAFICA, x$u, perl = TRUE)
  x[grepl(RX_GENERICO, u, perl = TRUE), tipo50k := NA_character_]
  x[, antropico := grepl(RX_ANTROPICO, u, perl = TRUE)]
  x[, intrusivo := grepl(RX_INTRUSIVO, u, perl = TRUE) | (!is.na(tipo50k) & tipo50k %in% TIPO_INTRUSIVO)]
  x[, basamento := !estratig & (grepl(RX_BASAMENTO, u, perl = TRUE) | (!is.na(tipo50k) & tipo50k == "metamorfica"))]
  x[, motivo_no_fosilifera := data.table::fifelse(antropico, "antropogenico",
                              data.table::fifelse(intrusivo, "intrusivo",
                              data.table::fifelse(basamento, "basamento_metamorfico", NA_character_)))]
  x[, no_fosilifera := !is.na(motivo_no_fosilifera)]
  x[uni %in% c("Sin dato", ""), `:=`(no_fosilifera = FALSE, motivo_no_fosilifera = NA_character_)]
  x[, .(uni, tipo50k, frac_tipo = round(frac_tipo, 3), no_fosilifera, motivo_no_fosilifera)]
}
