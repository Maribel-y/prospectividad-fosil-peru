# ============================================================
# Access-matched AUC (logic of Hijmans, 2012).
# In each test fold, each presence is compared only with test background
# cells at a similar distance to a road, so that presences
# and background have the same access distribution.
#   calibre_vias : background with |d - d_presence| <= 0.5 km
#   bandas_vias  : 10 bands of log(1 + d) set by the deciles of the
#                  test presences
#   calibre_vp   : 0.5 km calliper on roads and 1 km on settlements
# Matched AUC = mean, over presences, of the fraction of their matched
# background with a lower score (ties count 0.5). Matched PR-AUC:
# 10 background cells per presence drawn from the calliper (20 draws).
# Models: observational XGBoost, neutralised XGBoost (median of the
# presences), neutralised constrained XGBoost, neutralised MaxEnt,
# XGBoost without access and geological baseline.
# 5 allocations of 100 km blocks x 5 folds.
# ============================================================
source(file.path(if (dir.exists("R")) "R" else ".", "comun_bloque2.R"))
t0 <- Sys.time(); AS <- asignaciones(D)

auc_calibre <- function(y, p, d, cal, d2 = NULL, cal2 = NULL, min_bg = 20) {
  ip <- which(y == 1); ib <- which(y == 0)
  s <- vapply(ip, function(i) {
    ok <- abs(d[ib] - d[i]) <= cal
    if (!is.null(d2)) ok <- ok & abs(d2[ib] - d2[i]) <= cal2
    if (sum(ok) < min_bg) return(NA_real_)
    q <- p[ib][ok]; (sum(q < p[i]) + 0.5*sum(q == p[i]))/length(q) }, numeric(1))
  c(AUC = mean(s, na.rm = TRUE), cubiertas = mean(!is.na(s)))
}
auc_bandas <- function(y, p, d, nb = 10) {
  ld <- log1p(d); br <- unique(quantile(ld[y == 1], seq(0, 1, length.out = nb + 1)))
  br[1] <- -Inf; br[length(br)] <- Inf; b <- cut(ld, br, labels = FALSE)
  w <- 0; s <- 0
  for (j in unique(b[y == 1])) { yy <- y[b == j]; if (sum(yy == 0) < 20) next
    s <- s + sum(yy == 1) * auc(yy, p[b == j]); w <- w + sum(yy == 1) }
  s / w
}
pr_calibre <- function(y, p, d, cal, n_bg = 10, sorteos = 20) {
  ip <- which(y == 1); ib <- which(y == 0)
  mean(sapply(seq_len(sorteos), function(r) { set.seed(r)
    sel <- unlist(lapply(ip, function(i) { c_ <- ib[abs(d[ib] - d[i]) <= cal]
      if (length(c_) < n_bg) return(integer(0)); c_[sample.int(length(c_), n_bg)] }))
    idx <- c(ip, sel); pr_auc(y[idx], p[idx]) }))
}

filas <- list()
for (a in seq_len(ncol(AS))) for (k in PLIEGUES) {
  set.seed(100*a + k)
  s <- preparar(D, AS[, a] == k); y <- s$y
  if (sum(y) < 3) next
  te <- s$te; dv <- te$dist_vias_km; dp <- te$dist_poblados_km
  med <- constantes(s$tr)$p50
  gx <- ajustar_xgb(s$ent, FALSE); gr <- ajustar_xgb(s$ent, TRUE); mx <- ajustar_mx(s$ent)
  g9 <- ajustar_xgb(s$ent, FALSE, F9)
  P <- list("XGBoost observacional" = predecir(preparar_pred(gx, te)),
            "XGBoost neutralizado" = predecir(preparar_pred(gx, te), med),
            "XGBoost restringido neutralizado" = predecir(preparar_pred(gr, te), med),
            "MaxEnt neutralizado" = predecir(preparar_pred(mx, te), med),
            "XGBoost sin acceso" = predecir(preparar_pred(g9, te)),
            "Base geológico" = base_y(s$tr, te, "pres"))
  for (mn in names(P)) { p <- P[[mn]]
    cv <- auc_calibre(y, p, dv, 0.5); cvp <- auc_calibre(y, p, dv, 0.5, dp, 1)
    filas[[length(filas)+1]] <- data.table(reparto = a, pliegue = k, modelo = mn, n_pres = sum(y),
      AUC_estandar = auc(y, p), PR_estandar = pr_auc(y, p),
      AUC_calibre_vias = cv[["AUC"]], cubiertas_calibre = cv[["cubiertas"]],
      AUC_bandas_vias = auc_bandas(y, p, dv),
      AUC_calibre_vias_poblados = cvp[["AUC"]], cubiertas_vp = cvp[["cubiertas"]],
      PR_calibre_vias = pr_calibre(y, p, dv, 0.5))
  }
  cat(sprintf("reparto %d pliegue %d listo (%.1f min)\n", a, k, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
R <- rbindlist(filas)
pref <- if (HUMO) "humo_" else ""
fwrite(R, file.path(RUTA, "salidas/tablas", paste0(pref, "tabla_31_auc_emparejado_pliegues.csv")))
cols <- c("AUC_estandar","PR_estandar","AUC_calibre_vias","AUC_bandas_vias","AUC_calibre_vias_poblados","PR_calibre_vias","cubiertas_calibre","cubiertas_vp")
res <- R[, c(lapply(.SD, mean, na.rm = TRUE), list(AUC_calibre_sd = sd(AUC_calibre_vias, na.rm = TRUE))), by = modelo, .SDcols = cols]
# Neutralisation penalty: neutralised - observational, paired by fold
W <- dcast(R, reparto + pliegue ~ modelo, value.var = c("AUC_estandar","AUC_calibre_vias","AUC_bandas_vias","AUC_calibre_vias_poblados"))
pen <- rbindlist(lapply(c("AUC_estandar","AUC_calibre_vias","AUC_bandas_vias","AUC_calibre_vias_poblados"), function(m) {
  d <- W[[paste0(m, "_XGBoost neutralizado")]] - W[[paste0(m, "_XGBoost observacional")]]
  data.table(metrica = m, dif_neu_menos_obs = mean(d, na.rm = TRUE), sd = sd(d, na.rm = TRUE),
             pliegues_neu_mayor = sprintf("%d/%d", sum(d > 0, na.rm = TRUE), sum(!is.na(d)))) }))
fwrite(res, file.path(RUTA, "salidas/tablas", paste0(pref, "tabla_31_auc_emparejado_resumen.csv")))
fwrite(pen, file.path(RUTA, "salidas/tablas", paste0(pref, "tabla_31_penalizacion_neutralizar.csv")))
cat("\n===== AUC ESTÁNDAR FRENTE A EMPAREJADO =====\n"); print(res[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
cat("\n===== PENALIZACIÓN POR NEUTRALIZAR =====\n"); print(pen)
cat(sprintf("\nTiempo total: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
