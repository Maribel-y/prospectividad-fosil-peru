# ============================================================
# Controls with real data (block 2). Usage:
#   Rscript R/32_controles_datos_reales.R [precision|vias|cuaternario|mesozoico|todo]
# (a) precision   : precise coordinates only. PBDB: latlng_precision
#                   "seconds" or >= 3 decimals, and latlng_basis other than
#                   "based on nearby landmark" or "based on political unit".
#                   GBIF: coordinateUncertaintyInMeters <= 1000. A cell
#                   is precise if it has at least one precise occurrence;
#                   cells with only imprecise occurrences leave the analysis
#                   (neither presence nor background). Control: random subsample of the
#                   same size.
# (b) vias        : distance only to OSM primary and secondary roads (instead
#                   of primary, secondary and tertiary). Recent
#                   collections: PBDB has no collection year; GBIF does (year),
#                   and it is described.
# (c) cuaternario : national comparison with and without the Quaternary
#                   records (699 versus 623 cells).
# (d) mesozoico   : uncertainty per fold and per allocation (5 x 5) of AUC,
#                   TSS, PR-AUC and Boyce; neutralisation with 5 constants and
#                   access averaging; bootstrap of out-of-fold predictions
#                   of allocation 1.
# ============================================================
source(file.path(if (dir.exists("R")) "R" else ".", "comun_bloque2.R"))
suppressPackageStartupMessages(library(terra))
arg <- commandArgs(TRUE); PARTE <- if (length(arg)) arg[1] else "todo"
pref <- if (HUMO) "humo_" else ""
TAB <- function(n) file.path(RUTA, "salidas/tablas", paste0(pref, n))
t0 <- Sys.time(); AS <- asignaciones(D)
reloj <- function(txt) cat(sprintf("%s (%.1f min)\n", txt, as.numeric(difftime(Sys.time(), t0, units = "mins"))))

# Observational versus neutralised XGBoost on a data set
obs_neu <- function(dt, etiqueta, n_pres_fija = NULL) {
  rbindlist(lapply(seq_len(ncol(AS)), function(a) {
    d2 <- dt
    if (!is.null(n_pres_fija)) {            # random subsample of presence cells
      set.seed(500 + a); pc <- d2[pres == 1, celda]; quedan <- pc[sample.int(length(pc), n_pres_fija)]
      d2 <- d2[pres == 0 | celda %in% quedan]
    }
    fa <- AS[match(d2$celda, D$celda), a]
    rbindlist(lapply(PLIEGUES, function(k) {
      set.seed(100*a + k); s <- preparar(d2, fa == k); y <- s$y
      if (sum(y) < 3) return(NULL)
      g <- ajustar_xgb(s$ent); pp <- preparar_pred(g, s$te)
      po <- predecir(pp); pn <- predecir(pp, constantes(s$tr)$p50); dv <- s$te$dist_vias_km
      data.table(conjunto = etiqueta, reparto = a, pliegue = k, n_pres_prueba = sum(y),
                 AUC_obs = auc(y, po), AUC_neu = auc(y, pn), PR_obs = pr_auc(y, po), PR_neu = pr_auc(y, pn),
                 AUC_solo_vias = auc(y, -dv), rho_vias_obs = cor(po, dv, method = "spearman"),
                 rho_vias_neu = cor(pn, dv, method = "spearman"), desplaz_decil = desplazamiento(po, pn),
                 ganancia_vias = { im <- xgb.importance(model = g$m); v <- im[Feature == "dist_vias_km", Gain]
                                   if (length(v)) v else 0 })
    }))
  }))
}
resumen_on <- function(R) R[, .(pliegues = .N, AUC_obs = mean(AUC_obs), AUC_neu = mean(AUC_neu),
  dAUC = mean(AUC_neu - AUC_obs), dAUC_sd = sd(AUC_neu - AUC_obs), PR_obs = mean(PR_obs), PR_neu = mean(PR_neu),
  AUC_solo_vias = mean(AUC_solo_vias), rho_vias_obs = mean(rho_vias_obs), rho_vias_neu = mean(rho_vias_neu),
  desplaz_decil = mean(desplaz_decil), ganancia_vias = mean(ganancia_vias)), by = conjunto]

# ---------------- (a) Coordinate precision ----------------
if (PARTE %in% c("precision", "todo")) {
  occ <- fread(file.path(RUTA, "datos/procesados/ocurrencias_con_celda.csv"), colClasses = list(character = "id"))
  pb <- fread(file.path(RUTA, "datos/crudos/pbdb_peru_2026-08-18.csv"), skip = "occurrence_no",
              select = c("occurrence_no","latlng_precision","latlng_basis"), colClasses = list(character = "occurrence_no"))
  gb <- fread(file.path(RUTA, "datos/crudos/gbif_peru.csv"), select = c("gbifID","coordinateUncertaintyInMeters"),
              colClasses = list(character = "gbifID"))
  occ <- merge(occ, unique(pb, by = "occurrence_no"), by.x = "id", by.y = "occurrence_no", all.x = TRUE)
  occ <- merge(occ, unique(gb, by = "gbifID"), by.x = "id", by.y = "gbifID", all.x = TRUE)
  occ[, precisa := fifelse(fuente == "PBDB",
        latlng_precision %in% c("seconds","3","4","5","6","7") &
          !latlng_basis %in% c("based on nearby landmark","based on political unit"),
        !is.na(coordinateUncertaintyInMeters) & coordinateUncertaintyInMeters <= 1000)]
  occ[is.na(precisa), precisa := FALSE]
  cp <- occ[, .(precisa = any(precisa)), by = celda]
  desc <- rbind(occ[, .(nivel = "ocurrencias", n = .N, precisas = sum(precisa)), by = fuente],
                data.table(fuente = "todas", nivel = "celdas con presencia", n = nrow(cp), precisas = sum(cp$precisa)))
  print(desc)
  Dm <- merge(D, cp, by = "celda", all.x = TRUE, sort = FALSE); setorder(Dm, celda)
  dist_desc <- rbind(
    data.table(grupo = "Territorio", celdas = nrow(D), med_dist_vias_km = median(D$dist_vias_km), med_dist_poblados_km = median(D$dist_poblados_km)),
    Dm[pres == 1, .(celdas = .N, med_dist_vias_km = median(dist_vias_km), med_dist_poblados_km = median(dist_poblados_km)),
       by = .(grupo = fifelse(precisa %in% TRUE, "Presencia precisa", "Presencia solo imprecisa"))])
  print(dist_desc)
  Dp <- D[!(pres == 1 & !(celda %in% cp[precisa == TRUE, celda]))]
  n_prec <- sum(Dp$pres)
  R <- rbindlist(list(obs_neu(D, "Todas las presencias"), obs_neu(Dp, "Solo coordenadas precisas"),
                      obs_neu(D, "Submuestra al azar del mismo tamaño", n_prec)))
  fwrite(R, TAB("tabla_32a_precision_pliegues.csv"))
  res <- resumen_on(R)
  res <- merge(res, data.table(conjunto = c("Todas las presencias","Solo coordenadas precisas","Submuestra al azar del mismo tamaño"),
                               celdas_presencia = c(sum(D$pres), n_prec, n_prec)), by = "conjunto")
  print(res[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
  fwrite(res, TAB("tabla_32a_precision_resumen.csv"))
  fwrite(rbind(desc[, .(fuente, nivel, n, precisas)], dist_desc[, .(fuente = grupo, nivel = "mediana dist. vías (km)", n = celdas, precisas = round(med_dist_vias_km, 2))]),
         TAB("tabla_32a_precision_descriptiva.csv"))
  reloj("precisión lista")
}

# ---------------- (b) Main roads and recent collections ----------------
if (PARTE %in% c("vias", "todo")) {
  f_vp <- file.path(RUTA, "datos/procesados/covar_vias_principales_2km.tif")
  g <- rast(file.path(RUTA, "datos/procesados/grilla_2km.tif"))
  if (!file.exists(f_vp)) {
    v <- vect(file.path(RUTA, "datos/crudos/osm/PER_highways.gpkg"))
    cat("Clases de vía en OSM:", paste(names(table(v$highway)), collapse = ", "), "\n")
    v <- project(v[v$highway %in% c("motorway","trunk","primary","secondary")], crs(g))
    r <- rasterize(v, g$tierra, field = 1); dd <- mask(distance(r), g$tierra)/1000
    names(dd) <- "dist_vias_principales_km"; writeRaster(dd, f_vp, overwrite = TRUE)
  }
  vp <- values(rast(f_vp))[D$celda]
  vp[is.na(vp)] <- median(vp, na.rm = TRUE)
  Dv <- copy(D); Dv[, dist_vias_km := vp]
  cat("Spearman entre distancia a todas las vías y a principales:", round(cor(D$dist_vias_km, vp, method = "spearman"), 3), "\n")
  R <- rbindlist(list(obs_neu(D, "Vías primarias, secundarias y terciarias (principal)"),
                      obs_neu(Dv, "Solo vías primarias y secundarias")))
  fwrite(R, TAB("tabla_32b_vias_pliegues.csv"))
  res <- resumen_on(R); print(res[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
  fwrite(res, TAB("tabla_32b_vias_resumen.csv"))
  # Collections per year (only GBIF has a year)
  occ <- fread(file.path(RUTA, "datos/procesados/ocurrencias_con_celda.csv"), colClasses = list(character = "id"))
  gb <- fread(file.path(RUTA, "datos/crudos/gbif_peru.csv"), select = c("gbifID","year"), colClasses = list(character = "gbifID"))
  occ <- merge(occ, unique(gb, by = "gbifID"), by.x = "id", by.y = "gbifID", all.x = TRUE)
  occ[, periodo := fifelse(fuente == "PBDB", "PBDB (sin año de colecta)",
                  fifelse(is.na(year), "GBIF sin año", fifelse(year < 1950, "GBIF antes de 1950",
                  fifelse(year < 2000, "GBIF 1950-1999", "GBIF 2000 o después"))))]
  occ[, `:=`(dv = D$dist_vias_km[match(celda, D$celda)], dvp = vp[match(celda, D$celda)])]
  anio <- occ[, .(ocurrencias = .N, celdas = uniqueN(celda), med_dist_vias_km = median(dv), med_dist_vias_principales_km = median(dvp)), by = periodo]
  anio <- rbind(anio, data.table(periodo = "Territorio", ocurrencias = NA, celdas = nrow(D),
                                 med_dist_vias_km = median(D$dist_vias_km), med_dist_vias_principales_km = median(vp)))
  print(anio); fwrite(anio, TAB("tabla_32b_colectas_por_anio.csv"))
  reloj("vías listas")
}

# ---------------- (c) Sensitivity to the Quaternary ----------------
if (PARTE %in% c("cuaternario", "todo")) {
  cq <- fread(file.path(RUTA, "datos/procesados/celdas_presencia_con_cuaternario.csv"))
  D[, pres_q := as.integer(celda %in% cq$celda)]
  cat("Celdas con presencia: sin Cuaternario", sum(D$pres), "| con Cuaternario", sum(D$pres_q), "\n")
  filas <- list(); P_terr <- list()
  for (resp in c("pres", "pres_q")) {
    et <- if (resp == "pres") "Sin Cuaternario (principal)" else "Con Cuaternario"
    for (a in seq_len(ncol(AS))) for (k in PLIEGUES) {
      set.seed(100*a + k); s <- preparar(D, AS[, a] == k, resp); y <- s$y
      if (sum(y) < 3) next
      dv <- s$te$dist_vias_km
      gx <- ajustar_xgb(s$ent); pp <- preparar_pred(gx, s$te); po <- predecir(pp); pn <- predecir(pp, constantes(s$tr, resp)$p50)
      P <- list("Base geológico" = base_y(s$tr, s$te, resp), "MaxEnt" = predecir(preparar_pred(ajustar_mx(s$ent), s$te)),
                "Random forest" = predecir(preparar_pred(ajustar_rf(s$ent), s$te)),
                "XGBoost observacional" = po, "XGBoost neutralizado" = pn)
      for (mn in names(P)) { m <- met4(y, P[[mn]])
        filas[[length(filas)+1]] <- data.table(conjunto = et, reparto = a, pliegue = k, modelo = mn, n_pres = sum(y),
          AUC = m[["AUC"]], TSS = m[["TSS"]], PR_AUC = m[["PR"]], Boyce = m[["Boyce"]],
          rho_vias = cor(P[[mn]], dv, method = "spearman"),
          desplaz_decil = if (mn == "XGBoost neutralizado") desplazamiento(po, pn) else NA_real_) }
      reloj(paste(et, "reparto", a, "pliegue", k))
    }
    # National map with all data
    set.seed(1); tr <- D[!(get(resp) == 1 & unidad_no_fosilifera)]; wm <- woe_map(tr, resp); tr[, woe_uni := woe_oof(tr, resp)]
    Df <- copy(D)[, woe_uni := aplicar_woe(wm, uni)]
    ent <- rbind(tr[get(resp) == 1], tr[get(resp) == 0][sample(.N, min(.N, N_FONDO))]); ent[, y_ := get(resp)]
    pp <- preparar_pred(ajustar_xgb(ent), Df)
    P_terr[[et]] <- list(obs = predecir(pp), neu = predecir(pp, constantes(tr, resp)$p50))
  }
  R <- rbindlist(filas); fwrite(R, TAB("tabla_32c_cuaternario_pliegues.csv"))
  res <- R[, .(AUC = mean(AUC), AUC_sd = sd(AUC), TSS = mean(TSS), PR_AUC = mean(PR_AUC), Boyce = mean(Boyce, na.rm = TRUE),
               rho_vias = mean(rho_vias), desplaz_decil = mean(desplaz_decil)), by = .(conjunto, modelo)]
  W <- dcast(R, conjunto + reparto + pliegue ~ modelo, value.var = "AUC")
  res <- merge(res, W[, .(modelo = "XGBoost neutralizado", dAUC_neu_obs = mean(`XGBoost neutralizado` - `XGBoost observacional`)), by = conjunto],
               by = c("conjunto","modelo"), all.x = TRUE)
  print(res[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
  fwrite(res, TAB("tabla_32c_cuaternario_resumen.csv"))
  a <- P_terr[[1]]; b <- P_terr[[2]]
  mapa <- data.table(indicador = c("rho vías, mapa observacional (sin Cuaternario)", "rho vías, mapa neutralizado (sin Cuaternario)",
                                   "rho vías, mapa observacional (con Cuaternario)", "rho vías, mapa neutralizado (con Cuaternario)",
                                   "cambio del decil superior obs -> neu (sin Cuaternario, %)", "cambio del decil superior obs -> neu (con Cuaternario, %)",
                                   "solape decil superior neutralizado sin vs con Cuaternario (%)", "solape 1 % superior neutralizado sin vs con Cuaternario (%)"),
    valor = c(cor(a$obs, D$dist_vias_km, method = "spearman"), cor(a$neu, D$dist_vias_km, method = "spearman"),
              cor(b$obs, D$dist_vias_km, method = "spearman"), cor(b$neu, D$dist_vias_km, method = "spearman"),
              desplazamiento(a$obs, a$neu), desplazamiento(b$obs, b$neu), solape(a$neu, b$neu, .9), solape(a$neu, b$neu, .99)))
  print(mapa); fwrite(mapa, TAB("tabla_32c_cuaternario_mapa.csv"))
  reloj("Cuaternario listo")
}

# ---------------- (d) Mesozoico: paridad e incertidumbre ----------------
if (PARTE %in% c("mesozoico", "todo")) {
  N_M <- if (HUMO) 10 else 50
  filas <- list(); oof <- list()
  for (a in seq_len(ncol(AS))) for (k in PLIEGUES) {
    set.seed(100*a + k); s <- preparar(D, AS[, a] == k, "pres_mes", "tgb"); y <- s$y
    if (sum(y) < 3) { cat("reparto", a, "pliegue", k, ": menos de 3 presencias mesozoicas de prueba, se omite\n"); next }
    cs <- constantes(s$tr, "pres_mes")
    fit <- list("MaxEnt" = ajustar_mx(s$ent), "XGBoost libre" = ajustar_xgb(s$ent, FALSE),
                "XGBoost restringido" = ajustar_xgb(s$ent, TRUE), "Random forest" = ajustar_rf(s$ent))
    P <- list("Base geológico" = list(obs = base_y(s$tr, s$te, "pres_mes")))
    for (mn in names(fit)) { pp <- preparar_pred(fit[[mn]], s$te)
      P[[mn]] <- if (mn == "Random forest") list(obs = predecir(pp))
                 else c(list(obs = predecir(pp)), lapply(cs, function(v) predecir(pp, v)), list(marginal = marginal(pp, s$tr, N_M))) }
    for (mn in names(P)) for (pn in names(P[[mn]])) { m <- met4(y, P[[mn]][[pn]])
      filas[[length(filas)+1]] <- data.table(reparto = a, pliegue = k, modelo = mn, proyeccion = pn, n_pres = sum(y),
        AUC = m[["AUC"]], TSS = m[["TSS"]], PR_AUC = m[["PR"]], Boyce = m[["Boyce"]],
        rho_vias = cor(P[[mn]][[pn]], s$te$dist_vias_km, method = "spearman")) }
    if (a == 1) oof[[length(oof)+1]] <- data.table(celda = s$te$celda, y = y, sapply(P, function(z) z$obs))
    reloj(paste("Mesozoico reparto", a, "pliegue", k))
  }
  R <- rbindlist(filas); fwrite(R, TAB("tabla_32d_mesozoico_pliegues.csv"))
  res <- rbindlist(lapply(c("AUC","TSS","PR_AUC","Boyce"), function(mt)
    R[, as.list(resumir(get(mt))), by = .(modelo, proyeccion)][, metrica := mt]))
  rep_sd <- R[, lapply(.SD, mean, na.rm = TRUE), by = .(modelo, proyeccion, reparto), .SDcols = c("AUC","TSS","PR_AUC","Boyce")]
  rep_sd <- melt(rep_sd, id.vars = c("modelo","proyeccion","reparto"), variable.name = "metrica")[, .(sd_entre_repartos = sd(value)), by = .(modelo, proyeccion, metrica)]
  res <- merge(res, rep_sd, by = c("modelo","proyeccion","metrica"))
  fwrite(res[order(metrica, modelo, proyeccion)], TAB("tabla_32d_mesozoico_incertidumbre.csv"))
  print(res[proyeccion == "obs", lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)][order(metrica, -media)])
  # Bootstrap of the out-of-fold predictions of allocation 1 (presences and background resampled)
  O <- rbindlist(oof, fill = TRUE); mods <- setdiff(names(O), c("celda","y"))
  set.seed(2026); B <- if (HUMO) 20 else 500
  i1 <- which(O$y == 1); i0 <- which(O$y == 0)
  bt <- rbindlist(lapply(seq_len(B), function(b) { ii <- c(sample(i1, replace = TRUE), sample(i0, replace = TRUE))
    rbindlist(lapply(mods, function(mn) data.table(b = b, modelo = mn, AUC = auc(O$y[ii], O[[mn]][ii]), Boyce = boyce(O$y[ii], O[[mn]][ii])))) }))
  bres <- bt[, .(AUC_media = mean(AUC), AUC_ic2.5 = quantile(AUC, .025), AUC_ic97.5 = quantile(AUC, .975),
                 Boyce_media = mean(Boyce, na.rm = TRUE), Boyce_ic2.5 = quantile(Boyce, .025, na.rm = TRUE),
                 Boyce_ic97.5 = quantile(Boyce, .975, na.rm = TRUE)), by = modelo]
  print(bres); fwrite(bres, TAB("tabla_32d_mesozoico_bootstrap.csv"))
  # Map invariance: model with all data
  set.seed(1); tr <- D[!(pres_mes == 1 & unidad_no_fosilifera)]; wm <- woe_map(tr, "pres_mes"); tr[, woe_uni := woe_oof(tr, "pres_mes")]
  Df <- copy(D)[, woe_uni := aplicar_woe(wm, uni)]
  ent <- rbind(tr[pres_mes == 1], tr[pres == 1 & pres_mes == 0 & pres_sin_era == 0], tr[pres == 0][sample(.N, 2000)]); ent[, y_ := pres_mes]
  cs <- constantes(tr, "pres_mes")
  inv <- rbindlist(lapply(c("MaxEnt","XGBoost libre","XGBoost restringido"), function(mn) {
    fm <- switch(mn, "MaxEnt" = ajustar_mx(ent), "XGBoost libre" = ajustar_xgb(ent, FALSE), "XGBoost restringido" = ajustar_xgb(ent, TRUE))
    pp <- preparar_pred(fm, Df); Cn <- lapply(cs, function(v) predecir(pp, v)); po <- predecir(pp)
    data.table(modelo = mn, top1_min_constantes = solapes_lista(Cn, .99)[["min"]], top10_min_constantes = solapes_lista(Cn, .9)[["min"]],
               rho_min_constantes = rho_min(Cn), rho_vias_obs = cor(po, D$dist_vias_km, method = "spearman"),
               rho_vias_p50 = cor(Cn$p50, D$dist_vias_km, method = "spearman"), desplaz_decil_obs_p50 = desplazamiento(po, Cn$p50)) }))
  print(inv); fwrite(inv, TAB("tabla_32d_mesozoico_invariancia_mapa.csv"))
  reloj("Mesozoico listo")
}
reloj("Fin del guion 32")
