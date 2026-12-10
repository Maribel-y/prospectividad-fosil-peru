# ============================================================
# Era assignment and Quaternary flag, record by record.
# Used by 00_censo_viabilidad.R and 00c_recuperar_costeras.R.
#
# Common criterion: the era is that of the oldest bound of the interval.
#   PBDB: max_ma (as in the published version). Quaternary if max_ma <= 2.58.
#   GBIF: Darwin Core "earliest…" fields, in this fixed order:
#         era > period > epoch > stage. If two fields give different eras,
#         or if a "latest…" field is older than its "earliest…", the era
#         is left empty with reason "contradiccion_campos".
#         Quaternary if the oldest bound is Quaternary, Pleistocene,
#         Holocene or a stage of those series.
# Motivos: pbdb_max_ma, gbif_era, gbif_periodo, gbif_epoca, gbif_piso,
#          campo_ausente, texto_no_interpretable, contradiccion_campos.
# ============================================================

LIM_CUATERNARIO <- 2.58

era_desde_ma <- function(ma) {
  fifelse(is.na(ma), NA_character_,
  fifelse(ma <= 66,    "Cenozoico",
  fifelse(ma <= 251.9, "Mesozoico",
  fifelse(ma <= 538.8, "Paleozoico", "Precambrico"))))
}

# Translation tables. Key: lower-case text, without spaces or subdivision
# prefixes (Upper/Lower/Middle/Early/Late).
.ERA_TXT <- c(cenozoic = "Cenozoico", mesozoic = "Mesozoico", paleozoic = "Paleozoico",
              precambrian = "Precambrico", proterozoic = "Precambrico", neoproterozoic = "Precambrico",
              mesoproterozoic = "Precambrico", paleoproterozoic = "Precambrico", archean = "Precambrico")
.PER_TXT <- c(quaternary = "Cenozoico", neogene = "Cenozoico", paleogene = "Cenozoico", tertiary = "Cenozoico",
              cretaceous = "Mesozoico", jurassic = "Mesozoico", triassic = "Mesozoico",
              permian = "Paleozoico", carboniferous = "Paleozoico", pennsylvanian = "Paleozoico",
              mississippian = "Paleozoico", devonian = "Paleozoico", silurian = "Paleozoico",
              ordovician = "Paleozoico", cambrian = "Paleozoico",
              ediacaran = "Precambrico", cryogenian = "Precambrico", tonian = "Precambrico")
.EPO_TXT <- c(holocene = "Cenozoico", pleistocene = "Cenozoico", pliocene = "Cenozoico",
              miocene = "Cenozoico", oligocene = "Cenozoico", eocene = "Cenozoico", paleocene = "Cenozoico",
              cretaceous = "Mesozoico", jurassic = "Mesozoico", triassic = "Mesozoico",
              permian = "Paleozoico", cisuralian = "Paleozoico", guadalupian = "Paleozoico", lopingian = "Paleozoico",
              carboniferous = "Paleozoico", pennsylvanian = "Paleozoico", mississippian = "Paleozoico",
              devonian = "Paleozoico", silurian = "Paleozoico", llandovery = "Paleozoico", wenlock = "Paleozoico",
              ludlow = "Paleozoico", pridoli = "Paleozoico", ordovician = "Paleozoico", cambrian = "Paleozoico")
.PISO_CEN <- c("meghalayan","northgrippian","greenlandian","tarantian","chibanian","ionian","calabrian","gelasian",
               "pleistocene","holocene",
               "piacenzian","zanclean","messinian","tortonian","serravallian","langhian","burdigalian","aquitanian",
               "chattian","rupelian","priabonian","bartonian","lutetian","ypresian","thanetian","selandian","danian")
.PISO_MES <- c("maastrichtian","campanian","santonian","coniacian","turonian","cenomanian","albian","aptian",
               "barremian","hauterivian","valanginian","berriasian","tithonian","kimmeridgian","oxfordian",
               "callovian","bathonian","bajocian","aalenian","toarcian","pliensbachian","sinemurian","hettangian",
               "rhaetian","norian","carnian","ladinian","anisian","olenekian","induan")
.PISO_PAL <- c("changhsingian","wuchiapingian","capitanian","wordian","roadian","kungurian","artinskian",
               "sakmarian","asselian","gzhelian","kasimovian","moscovian","bashkirian","serpukhovian","visean",
               "tournaisian","famennian","frasnian","givetian","eifelian","emsian","pragian","lochkovian",
               "hirnantian","katian","sandbian","darriwilian","dapingian","floian","tremadocian")
.PISO_TXT <- c(setNames(rep("Cenozoico", length(.PISO_CEN)), .PISO_CEN),
               setNames(rep("Mesozoico", length(.PISO_MES)), .PISO_MES),
               setNames(rep("Paleozoico", length(.PISO_PAL)), .PISO_PAL))
.CUAT_PER  <- "quaternary"
.CUAT_EPO  <- c("holocene", "pleistocene")
.CUAT_PISO <- c("meghalayan","northgrippian","greenlandian","tarantian","chibanian","ionian","calabrian",
                "gelasian","pleistocene","holocene")
.ORDEN_ERA <- c(Cenozoico = 1, Mesozoico = 2, Paleozoico = 3, Precambrico = 4)

.limpiar <- function(x) {
  x <- tolower(trimws(as.character(x))); x[is.na(x)] <- ""
  x <- gsub("[^a-z]", "", x)
  sub("^(upper|lower|middle|early|late)", "", x)
}

# Translates a text vector. Returns the era, or "?" if there is text that is not
# recognised, or NA if the field is empty.
.traducir <- function(x, tabla) {
  k <- .limpiar(x)
  v <- unname(tabla[k])
  v[k == ""] <- NA_character_
  v[k != "" & is.na(v)] <- "?"
  v
}

# gbif: data.table with the Darwin Core columns (missing ones are treated as empty).
asignar_era_gbif <- function(gbif) {
  campo <- function(nm) if (nm %in% names(gbif)) as.character(gbif[[nm]]) else rep(NA_character_, nrow(gbif))
  e_era <- .traducir(campo("earliestEraOrLowestErathem"),   .ERA_TXT)
  e_per <- .traducir(campo("earliestPeriodOrLowestSystem"), .PER_TXT)
  e_epo <- .traducir(campo("earliestEpochOrLowestSeries"),  .EPO_TXT)
  e_pis <- .traducir(campo("earliestAgeOrLowestStage"),     .PISO_TXT)
  l_era <- .traducir(campo("latestEraOrHighestErathem"),    .ERA_TXT)
  l_per <- .traducir(campo("latestPeriodOrHighestSystem"),  .PER_TXT)
  l_epo <- .traducir(campo("latestEpochOrHighestSeries"),   .EPO_TXT)
  l_pis <- .traducir(campo("latestAgeOrHighestStage"),      .PISO_TXT)

  M <- cbind(gbif_era = e_era, gbif_periodo = e_per, gbif_epoca = e_epo, gbif_piso = e_pis)
  n <- nrow(gbif)
  era <- rep(NA_character_, n); motivo <- rep(NA_character_, n)
  for (i in seq_len(n)) {
    v <- M[i, ]; ok <- v[!is.na(v) & v != "?"]
    if (length(ok) == 0) {
      motivo[i] <- if (any(!is.na(v))) "texto_no_interpretable" else "campo_ausente"
      next
    }
    if (length(unique(ok)) > 1) { motivo[i] <- "contradiccion_campos"; next }
    era[i] <- ok[1]; motivo[i] <- names(ok)[1]
  }
  # A "latest" bound older than the "earliest" bound is a contradiction
  lat <- ifelse(!is.na(l_era) & l_era != "?", l_era,
         ifelse(!is.na(l_per) & l_per != "?", l_per,
         ifelse(!is.na(l_epo) & l_epo != "?", l_epo,
         ifelse(!is.na(l_pis) & l_pis != "?", l_pis, NA_character_))))
  inv <- !is.na(era) & !is.na(lat) & .ORDEN_ERA[lat] > .ORDEN_ERA[era]
  era[inv] <- NA_character_; motivo[inv] <- "contradiccion_campos"

  k_per <- .limpiar(campo("earliestPeriodOrLowestSystem"))
  k_epo <- .limpiar(campo("earliestEpochOrLowestSeries"))
  k_pis <- .limpiar(campo("earliestAgeOrLowestStage"))
  es_cuat <- !is.na(era) & era == "Cenozoico" &
    (k_per %in% .CUAT_PER | k_epo %in% .CUAT_EPO | k_pis %in% .CUAT_PISO)
  # If the period says Quaternary and the epoch says something older, it is not flagged
  epo_ant <- k_epo != "" & !(k_epo %in% .CUAT_EPO)
  es_cuat[k_per %in% .CUAT_PER & epo_ant] <- FALSE

  data.table(era = era, es_cuaternario = es_cuat, motivo_era = motivo,
             gbif_era_txt = campo("earliestEraOrLowestErathem"),
             gbif_periodo_txt = campo("earliestPeriodOrLowestSystem"),
             gbif_epoca_txt = campo("earliestEpochOrLowestSeries"),
             gbif_piso_txt = campo("earliestAgeOrLowestStage"),
             gbif_periodo_ultimo_txt = campo("latestPeriodOrHighestSystem"))
}

asignar_era_pbdb <- function(max_ma) {
  data.table(era = era_desde_ma(max_ma),
             es_cuaternario = !is.na(max_ma) & max_ma <= LIM_CUATERNARIO,
             motivo_era = fifelse(is.na(max_ma), "campo_ausente", "pbdb_max_ma"))
}
