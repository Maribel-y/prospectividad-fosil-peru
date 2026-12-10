# ============================================================
# Additive versus interactions (central thesis, Peruvian data).
# Models: MaxEnt (linear + quadratic, additive on the link scale),
# unconstrained XGBoost (max_depth = 5) and XGBoost with interaction
# constraints (the 3 access covariates in one group, the 9 preservation and
# exposure covariates in another). For each model: observational projection, five
# neutralisation constants (zero, p25, median and p75 of the training
# presences, median of the training territory) and the average over 200
# observed access vectors.
# Part 1: 5 allocations of 100 km blocks x 5 folds (out-of-sample
#         test). Part 2: model with all data, national map.
# Outputs: tabla_30_aditivo_pliegues.csv (one row per allocation, fold,
# model and projection), tabla_30_aditivo_resumen.csv,
# tabla_30_aditivo_invariancia.csv and tabla_30_aditivo_mapa_nacional.csv.
# ============================================================
source(file.path(if (dir.exists("R")) "R" else ".", "comun_bloque2.R"))
t0 <- Sys.time()
AS <- asignaciones(D)
MODELOS <- list("MaxEnt" = function(e) ajustar_mx(e),
                "XGBoost libre" = function(e) ajustar_xgb(e, FALSE),
                "XGBoost restringido" = function(e) ajustar_xgb(e, TRUE))

proyecciones <- function(fm, dt, tr) {
  pp <- preparar_pred(fm, dt); cs <- constantes(tr)
  c(list(obs = predecir(pp)), lapply(cs, function(v) predecir(pp, v)), list(marginal = marginal(pp, tr)))
}

filas <- list(); inv <- list()
for (a in seq_len(ncol(AS))) for (k in PLIEGUES) {
  set.seed(100*a + k)
  s <- preparar(D, AS[, a] == k); y <- s$y
  if (sum(y) < 3) next
  dv <- s$te$dist_vias_km
  for (mn in names(MODELOS)) {
    fm <- MODELOS[[mn]](s$ent); P <- proyecciones(fm, s$te, s$tr)
    for (pn in names(P)) {
      m <- met4(y, P[[pn]])
      filas[[length(filas)+1]] <- data.table(reparto = a, pliegue = k, modelo = mn, proyeccion = pn,
        n_pres_prueba = sum(y), AUC = m[["AUC"]], TSS = m[["TSS"]], PR_AUC = m[["PR"]], Boyce = m[["Boyce"]],
        rho_vias = cor(P[[pn]], dv, method = "spearman"),
        desplaz_decil_vs_obs = if (pn == "obs") NA_real_ else desplazamiento(P$obs, P[[pn]]))
    }
    Cn <- P[c("cero","p25","p50","p75","terr")]
    inv[[length(inv)+1]] <- data.table(reparto = a, pliegue = k, modelo = mn,
      top1_min_constantes = solapes_lista(Cn, .99)[["min"]], top1_media_constantes = solapes_lista(Cn, .99)[["media"]],
      top10_min_constantes = solapes_lista(Cn, .90)[["min"]], top10_media_constantes = solapes_lista(Cn, .90)[["media"]],
      rho_min_constantes = rho_min(Cn),
      top1_p50_vs_marginal = solape(P$p50, P$marginal, .99), top10_p50_vs_marginal = solape(P$p50, P$marginal, .90),
      rho_p50_vs_marginal = cor(P$p50, P$marginal, method = "spearman"))
  }
  cat(sprintf("reparto %d pliegue %d listo (%.1f min)\n", a, k, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
R <- rbindlist(filas); I <- rbindlist(inv)
pref <- if (HUMO) "humo_" else ""
fwrite(R, file.path(RUTA, "salidas/tablas", paste0(pref, "tabla_30_aditivo_pliegues.csv")))

res <- R[, .(AUC = mean(AUC), AUC_sd_pliegues = sd(AUC), TSS = mean(TSS), PR_AUC = mean(PR_AUC),
             Boyce = mean(Boyce, na.rm = TRUE), Boyce_sd_pliegues = sd(Boyce, na.rm = TRUE),
             rho_vias = mean(rho_vias), desplaz_decil_vs_obs = mean(desplaz_decil_vs_obs)), by = .(modelo, proyeccion)]
porrep <- R[, .(AUC = mean(AUC)), by = .(modelo, proyeccion, reparto)][, .(AUC_sd_repartos = sd(AUC)), by = .(modelo, proyeccion)]
res <- merge(res, porrep, by = c("modelo","proyeccion"))
dauc <- dcast(R, reparto + pliegue + modelo ~ proyeccion, value.var = "AUC")
dd <- dauc[, .(dAUC_p50_menos_obs = mean(p50 - obs), dAUC_sd = sd(p50 - obs),
               dAUC_marginal_menos_obs = mean(marginal - obs)), by = modelo]
res <- merge(res, dd, by = "modelo")
fwrite(res[order(modelo, proyeccion)], file.path(RUTA, "salidas/tablas", paste0(pref, "tabla_30_aditivo_resumen.csv")))
invr <- I[, lapply(.SD, mean), by = modelo, .SDcols = -c("reparto","pliegue")]
invr2 <- I[, .(top1_min_peor_pliegue = min(top1_min_constantes), top10_min_peor_pliegue = min(top10_min_constantes)), by = modelo]
fwrite(merge(invr, invr2, by = "modelo"), file.path(RUTA, "salidas/tablas", paste0(pref, "tabla_30_aditivo_invariancia.csv")))
fwrite(I, file.path(RUTA, "salidas/tablas", paste0(pref, "tabla_30_aditivo_invariancia_pliegues.csv")))
cat("\n===== RESUMEN FUERA DE MUESTRA =====\n"); print(res[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
cat("\n===== INVARIANCIA ENTRE CONSTANTES (prueba) =====\n"); print(merge(invr, invr2, by = "modelo")[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])

# ---- Part 2: national map with all data (3 background seeds) ----
SEM <- if (HUMO) 1 else 1:3
mapa <- list()
for (sm in SEM) {
  set.seed(sm)
  tr <- D[!(pres == 1 & unidad_no_fosilifera)]; wm <- woe_map(tr); tr[, woe_uni := woe_oof(tr)]
  Df <- copy(D)[, woe_uni := aplicar_woe(wm, uni)]
  ent <- rbind(tr[pres == 1], tr[pres == 0][sample(.N, min(.N, N_FONDO))]); ent[, y_ := pres]
  for (mn in names(MODELOS)) {
    fm <- MODELOS[[mn]](ent); P <- proyecciones(fm, Df, tr); Cn <- P[c("cero","p25","p50","p75","terr")]
    mapa[[length(mapa)+1]] <- data.table(semilla = sm, modelo = mn,
      top1_min_constantes = solapes_lista(Cn, .99)[["min"]], top10_min_constantes = solapes_lista(Cn, .90)[["min"]],
      rho_min_constantes = rho_min(Cn),
      top1_p50_vs_marginal = solape(P$p50, P$marginal, .99), top10_p50_vs_marginal = solape(P$p50, P$marginal, .90),
      top10_obs_vs_p50 = solape(P$obs, P$p50, .90),
      rho_vias_obs = cor(P$obs, D$dist_vias_km, method = "spearman"),
      rho_vias_p50 = cor(P$p50, D$dist_vias_km, method = "spearman"),
      rho_vias_cero = cor(P$cero, D$dist_vias_km, method = "spearman"),
      rho_vias_p75 = cor(P$p75, D$dist_vias_km, method = "spearman"),
      rho_vias_marginal = cor(P$marginal, D$dist_vias_km, method = "spearman"))
    cat("mapa nacional:", mn, "semilla", sm, "\n")
  }
}
M <- rbindlist(mapa)
fwrite(M, file.path(RUTA, "salidas/tablas", paste0(pref, "tabla_30_aditivo_mapa_nacional.csv")))
print(M[, lapply(.SD, function(x) round(mean(x), 3)), by = modelo, .SDcols = -c("semilla","modelo")])
cat(sprintf("\nTiempo total: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
