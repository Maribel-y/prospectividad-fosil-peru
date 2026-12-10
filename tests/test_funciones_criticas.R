# ============================================================
# Unit tests for the three critical helper modules.
#   R/regla_litologia.R   a-priori non-fossiliferous lithology rule
#   R/funciones_woe.R     weights of evidence, out-of-block
#   R/funciones_era.R     era and Quaternary assignment
# Base-R assertions only (no testthat), so it runs with:
#   Rscript tests/test_funciones_criticas.R      (from the project root)
# Needs data.table and terra (both pinned in renv.lock). The tests build
# their own tiny synthetic inputs; no project data are read.
# Exit status 0 = all tests passed, 1 = at least one failure.
# ============================================================
suppressPackageStartupMessages({ library(data.table); library(terra) })

args <- commandArgs(trailingOnly = FALSE)
f    <- sub("^--file=", "", grep("^--file=", args, value = TRUE)[1])
raiz <- if (!is.na(f)) normalizePath(file.path(dirname(f), "..")) else getwd()
if (!file.exists(file.path(raiz, "R", "funciones_woe.R"))) raiz <- getwd()
for (m in c("regla_litologia.R", "funciones_woe.R", "funciones_era.R"))
  source(file.path(raiz, "R", m))

n_ok <- 0L; n_fail <- 0L
check <- function(nombre, cond) {
  ok <- isTRUE(cond)
  if (ok) n_ok <<- n_ok + 1L else n_fail <<- n_fail + 1L
  cat(sprintf("[%s] %s\n", if (ok) "PASS" else "FAIL", nombre))
}
seccion <- function(x) cat("\n--", x, "--\n")

# ------------------------------------------------------------
seccion("regla_litologia.R")
# Tiny 1:50 000-like layer: only UNIDAD and TIPO_UNIDAD are used.
capa <- data.frame(
  UNIDAD = c("Batolito de la Costa", "Granodiorita Tonalitica", "Complejo Marañón", "Complejo Marañón",
             "Gneis de Paracas", "Formación Chicama", "Formación Chicama", "Formación Chicama",
             "Grupo Mitu", "Miembro Superior Cabanillas", "Depósito antropogénico", "Relleno artificial Lima",
             "Sin denominación", "Sin denominación", "NN", "NN",
             "Formación Pariatambo", "Formación Pariatambo", "Formación Pariatambo",
             "Unidad Alfa", "Unidad Alfa", "Unidad Alfa", "Unidad Alfa",
             "Volcánico Calipuy", "Unidad Beta"),
  TIPO_UNIDAD = c("Plutónica", "Plutónica", "Metamórfica", "Metamórfica",
                  "Metamórfica", "Metamórfica", "Metamórfica", "Sedimentaria",
                  "Metamórfica", "Metamórfica", "Sedimentaria", "Sedimentaria",
                  "Plutónica", "Plutónica", "Metamórfica", "Metamórfica",
                  "Sedimentaria", "Sedimentaria", "Sedimentaria",
                  "Plutónica", "Plutónica", "Plutónica", "Sedimentaria",
                  "Volcánica", "Metasedimentaria"),
  stringsAsFactors = FALSE)
capa$x <- seq_len(nrow(capa)); capa$y <- 0
gpkg <- tempfile(fileext = ".gpkg")
writeVector(vect(as.matrix(capa[, c("x", "y")]), type = "points", atts = capa[, c("UNIDAD", "TIPO_UNIDAD")],
                 crs = "EPSG:4326"), gpkg, overwrite = TRUE)

unis <- c(unique(capa$UNIDAD), "Sin dato", "Unidad Gamma")   # last two: absent from the layer
cl <- clasificar_unidades(unis, gpkg)
nf <- function(u) cl[uni == u, no_fosilifera]
mt <- function(u) cl[uni == u, motivo_no_fosilifera]

check("one row per unit", nrow(cl) == length(unique(unis)))
check("intrusive by name (Batolito)", nf("Batolito de la Costa") && mt("Batolito de la Costa") == "intrusivo")
check("intrusive by name, accents/case ignored (Granodiorita)", nf("Granodiorita Tonalitica") && mt("Granodiorita Tonalitica") == "intrusivo")
check("intrusive by dominant 1:50 000 type (3 of 4 polygons plutonic)", nf("Unidad Alfa") && mt("Unidad Alfa") == "intrusivo")
check("metamorphic basement by dominant type (Complejo, unnamed stratigraphically)", nf("Complejo Marañón") && mt("Complejo Marañón") == "basamento_metamorfico")
check("metamorphic basement by name (Gneis)", nf("Gneis de Paracas") && mt("Gneis de Paracas") == "basamento_metamorfico")
check("metamorphic Formación is kept", !nf("Formación Chicama"))
check("metamorphic Grupo is kept", !nf("Grupo Mitu"))
check("metamorphic Miembro is kept", !nf("Miembro Superior Cabanillas"))
check("anthropogenic deposit excluded", nf("Depósito antropogénico") && mt("Depósito antropogénico") == "antropogenico")
check("anthropogenic fill excluded (relleno artificial)", nf("Relleno artificial Lima") && mt("Relleno artificial Lima") == "antropogenico")
check("'Sin denominación' ignores dominant plutonic type", !nf("Sin denominación"))
check("'NN' ignores dominant metamorphic type", !nf("NN"))
check("sedimentary formation accepted", !nf("Formación Pariatambo") && is.na(mt("Formación Pariatambo")))
check("volcanic unit accepted (tuffs may hold fossils)", !nf("Volcánico Calipuy"))
check("metasedimentary unit accepted", !nf("Unidad Beta"))
check("'Sin dato' never excluded", !nf("Sin dato"))
check("unit absent from the layer accepted", !nf("Unidad Gamma"))
check("normalizar_unidad strips accents, case and spaces", normalizar_unidad("  Formación   MARAÑÓN ") == "formacion maranon")
check("normalizar_unidad handles NA", normalizar_unidad(NA) == "")
check("no_fosilifera never NA", !anyNA(cl$no_fosilifera))

# ------------------------------------------------------------
seccion("funciones_woe.R")
set.seed(1)
n  <- 600
tr <- data.frame(uni = sample(c("A", "B", "C", "D", "E"), n, TRUE),
                 bloque = sample(paste0("b", 1:6), n, TRUE), stringsAsFactors = FALSE)
tr$pres <- rbinom(n, 1, ifelse(tr$uni %in% c("A", "B"), 0.25, 0.05))
tr <- rbind(tr, data.frame(uni = "SOLO", bloque = "b1", pres = 0))   # unit that exists only in block b1
tr <- rbind(tr, data.frame(uni = "SINPRES", bloque = c("b2", "b3"), pres = 0))   # unit with no presences at all
tr$uni <- as.character(tr$uni)

w <- woe_oof(tr)
check("woe_oof returns one value per cell", length(w) == nrow(tr))
check("woe_oof has no NA/NaN/Inf", all(is.finite(w)))
check("unit present in a single block gets weight 0", all(w[tr$uni == "SOLO"] == 0))
check("unit with zero presences gets a finite weight (continuity correction)", all(is.finite(w[tr$uni == "SINPRES"])))

# Exact leave-one-block-out: recompute with woe_map on the cells outside each block.
ref <- numeric(nrow(tr))
for (b in unique(tr$bloque)) {
  i   <- tr$bloque == b
  fuera <- tr[!i, ]
  ref[i] <- aplicar_woe(woe_map(fuera), tr$uni[i])
}
chk <- tr$uni != "SOLO"      # SOLO: leave-block-out map has no entry (0) -> same as the rule above
check("woe_oof equals leave-one-block-out woe_map (all cells)", isTRUE(all.equal(w[chk], ref[chk], tolerance = 1e-12)))
check("woe_oof equals leave-one-block-out woe_map (unit only in one block)", all(w[!chk] == ref[!chk]))

# A cell's weight must not depend on labels inside its own block.
tr2 <- tr; en_b1 <- tr2$bloque == "b1"
tr2$pres[en_b1] <- 1L - tr2$pres[en_b1]       # flip every label of block b1
w2 <- woe_oof(tr2)
check("weights of block-b1 cells unchanged when b1 labels are flipped", isTRUE(all.equal(w[en_b1], w2[en_b1], tolerance = 1e-12)))
check("weights of cells in other blocks do change", any(abs(w[!en_b1] - w2[!en_b1]) > 1e-9))

# woe_map and aplicar_woe
mp <- woe_map(tr)
check("woe_map is finite and named by unit", all(is.finite(mp)) && setequal(names(mp), unique(tr$uni)))
check("woe_map matches the closed form for unit A",
      isTRUE(all.equal(unname(mp["A"]),
        log(((sum(tr$pres[tr$uni == "A"]) + 0.5) / sum(tr$pres)) /
            ((sum(tr$uni == "A") - sum(tr$pres[tr$uni == "A"]) + 0.5) / (nrow(tr) - sum(tr$pres)))))))
check("aplicar_woe gives 0 to an unseen unit", aplicar_woe(mp, c("A", "NUEVA"))[2] == 0)
check("aplicar_woe keeps order and length", length(aplicar_woe(mp, c("B", "A", "B"))) == 3 &&
      aplicar_woe(mp, c("B", "A", "B"))[1] == aplicar_woe(mp, "B"))

# Degenerate input: one block holds every presence -> must stop, not return NaN.
td <- tr; td$pres <- 0L; td$pres[td$bloque == "b1"][1:5] <- 1L
err <- tryCatch({ suppressWarnings(woe_oof(td)); FALSE }, error = function(e) TRUE)
check("woe_oof stops when one block holds all presences", err)
check("woe_oof requires the block column", tryCatch({ woe_oof(tr[, c("uni", "pres")]); FALSE }, error = function(e) TRUE))

# ------------------------------------------------------------
seccion("funciones_era.R")
check("era_desde_ma boundaries",
      identical(era_desde_ma(c(1, 66, 66.1, 251.9, 252, 538.8, 539)),
                c("Cenozoico", "Cenozoico", "Mesozoico", "Mesozoico", "Paleozoico", "Paleozoico", "Precambrico")))
check("era_desde_ma keeps NA", is.na(era_desde_ma(NA_real_)))

p <- asignar_era_pbdb(c(1.0, 2.58, 2.59, 100, 300, 800, NA))
check("PBDB era", identical(p$era, c("Cenozoico", "Cenozoico", "Cenozoico", "Mesozoico", "Paleozoico", "Precambrico", NA)))
check("PBDB Quaternary flag at max_ma <= 2.58", identical(p$es_cuaternario, c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE)))
check("PBDB missing max_ma -> campo_ausente", p$motivo_era[7] == "campo_ausente" && all(p$motivo_era[1:6] == "pbdb_max_ma"))

g <- data.table(
  earliestEraOrLowestErathem   = c("Mesozoic", NA, NA, NA, NA, "Mesozoic", NA, NA, NA, NA, "Neoproterozoic", NA, NA),
  earliestPeriodOrLowestSystem = c(NA, "Upper Cretaceous", NA, NA, NA, "Permian", "Quaternary", "Jurassic", "Foobar", NA, NA, "Quaternary", "Cambrian"),
  earliestEpochOrLowestSeries  = c(NA, NA, "Pleistocene", NA, NA, NA, NA, NA, NA, "Holocene", NA, "Miocene", NA),
  earliestAgeOrLowestStage     = c(NA, NA, NA, "Albian", NA, NA, NA, NA, NA, NA, NA, NA, NA),
  latestPeriodOrHighestSystem  = c(NA, NA, NA, NA, NA, NA, NA, "Permian", NA, NA, NA, NA, NA))
r <- asignar_era_gbif(g)
check("GBIF era field -> Mesozoico", r$era[1] == "Mesozoico" && r$motivo_era[1] == "gbif_era")
check("GBIF period 'Upper Cretaceous' -> Mesozoico", r$era[2] == "Mesozoico" && r$motivo_era[2] == "gbif_periodo")
check("GBIF epoch Pleistocene -> Cenozoico + Quaternary", r$era[3] == "Cenozoico" && r$es_cuaternario[3])
check("GBIF stage Albian -> Mesozoico, not Quaternary", r$era[4] == "Mesozoico" && !r$es_cuaternario[4] && r$motivo_era[4] == "gbif_piso")
check("GBIF empty record -> no era (campo_ausente)", is.na(r$era[5]) && r$motivo_era[5] == "campo_ausente")
check("GBIF era vs period disagree -> contradiccion_campos", is.na(r$era[6]) && r$motivo_era[6] == "contradiccion_campos")
check("GBIF period Quaternary -> Cenozoico + Quaternary", r$era[7] == "Cenozoico" && r$es_cuaternario[7])
check("GBIF latest older than earliest -> contradiccion_campos", is.na(r$era[8]) && r$motivo_era[8] == "contradiccion_campos")
check("GBIF unreadable text -> texto_no_interpretable", is.na(r$era[9]) && r$motivo_era[9] == "texto_no_interpretable")
check("GBIF epoch Holocene -> Quaternary", r$era[10] == "Cenozoico" && r$es_cuaternario[10])
check("GBIF Neoproterozoic -> Precambrico", r$era[11] == "Precambrico")
check("GBIF period Quaternary with epoch Miocene -> not Quaternary", r$era[12] == "Cenozoico" && !r$es_cuaternario[12])
check("GBIF Cambrian -> Paleozoico", r$era[13] == "Paleozoico")
check("GBIF missing columns are treated as empty", {
  z <- asignar_era_gbif(data.table(earliestPeriodOrLowestSystem = "Triassic")); z$era == "Mesozoico" })

# ------------------------------------------------------------
cat(sprintf("\n%d passed, %d failed\n", n_ok, n_fail))
if (n_fail > 0) quit(status = 1)
