# ============================================================
# Phase 5 — Prediction, uncertainty and prioritisation
#
# The prospectivity map is obtained with Gradient Boosting under
# interaction constraints (access kept apart from the rest). The uncertainty is the standard deviation
# among the five models trained in the spatially blocked
# validation: it measures how much the prediction changes depending on which region of the
# country was used for training.
# ============================================================
suppressPackageStartupMessages({
  library(data.table); library(terra); library(xgboost)
})
set.seed(42)
source(file.path(if (dir.exists("R")) "R" else ".", "00_config.R"))   # defines RUTA
source(file.path(RUTA, "R", "funciones_woe.R"))                          # out-of-block WoE
D <- fread(file.path(RUTA,"datos/procesados/tabla_modelado.csv"))
D[, era := factor(era)]; D[, amb := factor(amb)]
g <- rast(file.path(RUTA,"datos/procesados/grilla_2km.tif"))
K <- 5; N_FONDO <- 10000

COVAR <- c("era","amb","log_edad","edad_na","elevacion","pendiente","rugosidad","exposicion",
           "dist_vias_km","dist_poblados_km","dist_rios_km","woe_uni")
FORM <- as.formula(paste("~", paste(COVAR, collapse=" + "), "- 1"))

# WoE (funciones_woe.R): fit with out-of-block weights; prediction with the full map
aplicar <- aplicar_woe

entrenar_gb <- function(tr, resp, diseno) {
  presencias <- tr[get(resp) == 1]
  fondo <- if (diseno == "tgb")
    rbind(tr[pres == 1 & get(resp) == 0 & pres_sin_era == 0], tr[pres == 0][sample(.N, min(.N, 2000))])
  else tr[get(resp) == 0][sample(.N, min(.N, N_FONDO))]
  ent <- rbind(presencias, fondo); y <- ent[[resp]]
  X <- model.matrix(FORM, ent)
  # The three access distances form their own interaction group: the model is
  # additive between access and the rest, so the ranking of the neutralised map
  # does not depend on the constant (same as "XGBoost restringido" in script 30).
  ia <- which(colnames(X) %in% c("dist_vias_km","dist_poblados_km","dist_rios_km")) - 1L
  stopifnot(length(ia) == 3)
  xgb.train(params = list(objective="binary:logistic", max_depth=5, eta=0.05,
                          subsample=0.8, colsample_bytree=0.8,
                          scale_pos_weight=sum(y==0)/sum(y==1), nthread=8,
                          interaction_constraints = list(ia, setdiff(seq_len(ncol(X)) - 1L, ia))),
            data = xgb.DMatrix(X, label = y),
            nrounds = 300, verbose = 0)
}

producir <- function(resp, diseno, sufijo, titulo) {
  cat("\n=====", titulo, "=====\n")
  # Predictions of the five models of the spatial validation
  P <- matrix(NA_real_, nrow = nrow(D), ncol = K)
  for (k in 1:K) {
    tr <- D[fold != k][!(get(resp) == 1 & unidad_no_fosilifera)]
    wm <- woe_map(tr, resp)
    tr[, woe_uni := woe_oof(tr, resp)]
    Dk <- copy(D)[, woe_uni := aplicar(wm, uni)]
    P[, k] <- predict(entrenar_gb(tr, resp, diseno), xgb.DMatrix(model.matrix(FORM, Dk)))
    cat("  pliegue", k, "listo\n")
  }
  # Final model with all data
  tr <- D[!(get(resp) == 1 & unidad_no_fosilifera)]
  wm <- woe_map(tr, resp); tr[, woe_uni := woe_oof(tr, resp)]
  Df <- copy(D)[, woe_uni := aplicar(wm, uni)]
  mfin <- entrenar_gb(tr, resp, diseno)
  # Scripts 15, 16 and 21 reuse this exact model, so every table and the
  # robust priority set describe the same fitted map
  saveRDS(list(modelo = mfin, woe = wm), file.path(RUTA, paste0("datos/procesados/modelo_final_", sufijo, ".rds")))
  pred <- predict(mfin, xgb.DMatrix(model.matrix(FORM, Df)))

  # Prediction with the sampling bias switched off: the accessibility
  # covariates are fixed at the typical value of the cells where people HAVE
  # searched, so that the map responds to geology and not to
  # ease of access. This is the useful map for prioritising field campaigns.
  Dc <- copy(Df)
  for (v in c("dist_vias_km","dist_poblados_km","dist_rios_km"))
    Dc[[v]] <- median(D[[v]][D[[resp]] == 1], na.rm = TRUE)
  pred_corr <- predict(mfin, xgb.DMatrix(model.matrix(FORM, Dc)))

  incert <- apply(P, 1, sd)
  D[, (paste0("prosp_", sufijo))  := pred]
  D[, (paste0("incert_", sufijo)) := incert]
  D[, (paste0("prospcorr_", sufijo)) := pred_corr]

  cap <- function(v, nm) { r <- rast(g$tierra); values(r) <- NA; r[D$celda] <- v; names(r) <- nm; r }
  writeRaster(c(cap(pred, "prospectividad"), cap(incert, "incertidumbre"),
                cap(pred_corr, "prospectividad_sin_sesgo")),
              file.path(RUTA, paste0("datos/procesados/prospectividad_", sufijo, ".tif")),
              overwrite = TRUE)

  # Prioritisation: high potential and low uncertainty
  # The most prospective cells are also the most uncertain, so the
  # uncertainty cut-off is taken WITHIN the top 1 %, not over the whole country.
  alto <- which(pred_corr >= quantile(pred_corr, 0.99))
  u_inc <- quantile(incert[alto], 0.25)
  prio <- D[alto][incert[alto] <= u_inc]
  cat("  celdas en el 1 % superior:", length(alto),
      "| priorizadas (cuartil menos incierto):", nrow(prio), "\n")
  cat("  prospectividad: mediana", round(median(pred),4), "| máximo", round(max(pred),3), "\n")
  cat("  incertidumbre : mediana", round(median(incert),4), "| máximo", round(max(incert),3), "\n")
  prio
}

prio_nac <- producir("pres",     "aleatorio", "nacional",  "PROSPECTIVIDAD NACIONAL")
prio_mes <- producir("pres_mes", "tgb",       "mesozoico", "PROSPECTIVIDAD MESOZOICA")

fwrite(D[, .(celda, x, y, pres, pres_mes, era, amb, uni,
             prosp_nacional, prospcorr_nacional, incert_nacional,
             prosp_mesozoico, prospcorr_mesozoico, incert_mesozoico)],
       file.path(RUTA,"datos/procesados/predicciones.csv"))
fwrite(prio_nac[, .(celda, x, y, era, amb, uni, prospcorr_nacional, incert_nacional)],
       file.path(RUTA,"salidas/tablas/tabla_priorizacion_nacional.csv"))
fwrite(prio_mes[, .(celda, x, y, era, amb, uni, prospcorr_mesozoico, incert_mesozoico)],
       file.path(RUTA,"salidas/tablas/tabla_priorizacion_mesozoico.csv"))
cat("\nMapas de prospectividad e incertidumbre escritos.\n")
