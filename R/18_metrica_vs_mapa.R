# ============================================================
# Metric versus map, with the SAME model and the SAME folds
#
# The 41.4 % change in the priority decile compares two projections
# of the same model (observational and neutralised), whereas the 0.042
# AUC comes from the ablation (model with and without access covariates).
# This script evaluates the three variants on identical folds and background:
#   obs : model with access, projected with the observed access values
#   neu : the same model, with access fixed at the median of the
#         TRAINING presences (no leakage into the test fold)
#   sin : model fitted without access covariates (ablation)
# and adds the random validation of the model with access (H3).
# It is repeated with REP seeds to separate the effect from the sampling noise
# of the background, which explains the small differences between the
# figures of scripts 08 and 09 (0.859 / 0.857 / 0.855).
# ============================================================
suppressPackageStartupMessages({library(data.table); library(xgboost)})
source(file.path(if (dir.exists("R")) "R" else ".", "00_config.R"))   # defines RUTA
source(file.path(RUTA, "R", "funciones_woe.R"))                          # out-of-block WoE
D <- fread(file.path(RUTA,"datos/procesados/tabla_modelado.csv"))
D[, era := factor(era)]; D[, amb := factor(amb)]
K <- 5; N_FONDO <- 10000; REP <- 10
ACC  <- c("dist_vias_km","dist_poblados_km","dist_rios_km")
BASE <- c("era","amb","log_edad","edad_na","elevacion","pendiente","rugosidad","exposicion","woe_uni")
F_CON <- as.formula(paste("~", paste(c(BASE, ACC), collapse=" + "), "- 1"))
F_SIN <- as.formula(paste("~", paste(BASE, collapse=" + "), "- 1"))

auc <- function(y,p){ r<-rank(p); n1<-sum(y==1); n0<-sum(y==0); (sum(r[y==1])-n1*(n1+1)/2)/(n1*n0) }
tss <- function(y,p){ u <- unique(quantile(p, seq(0.5,0.999,0.001), na.rm=TRUE))
  max(sapply(u, function(t) mean(p[y==1]>=t)+mean(p[y==0]<t)-1)) }
pr_auc <- function(y,p){ o<-order(-p); y<-y[o]; tp<-cumsum(y==1); fp<-cumsum(y==0)
  sum(diff(c(0, tp/sum(y==1))) * tp/(tp+fp)) }
woe_map <- function(tr){ N<-nrow(tr); Dn<-sum(tr$pres)
  w <- tr[, .(n=.N,d=sum(pres)), by=uni]; w[, Wmas := log(((d+0.5)/Dn)/((n-d+0.5)/(N-Dn)))]
  setNames(w$Wmas,w$uni) }
apl <- function(m,u){ v<-m[u]; fifelse(is.na(v),0,as.numeric(v)) }
gbm <- function(form, ent){ y <- ent$pres
  xgb.train(params=list(objective="binary:logistic",max_depth=5,eta=0.05,subsample=0.8,
                        colsample_bytree=0.8,scale_pos_weight=sum(y==0)/sum(y==1),nthread=8),
            data=xgb.DMatrix(model.matrix(form,ent),label=y), nrounds=300, verbose=0) }
prep <- function(col, k){
  tr <- D[get(col)!=k][!(pres==1 & unidad_no_fosilifera)]; te <- D[get(col)==k]
  wm <- woe_map(tr); te[, woe_uni := apl(wm,uni)]; tr[, woe_uni := woe_oof(tr, "pres")]
  list(tr=tr, te=te, ent=rbind(tr[pres==1], tr[pres==0][sample(.N,min(.N,N_FONDO))])) }
met <- function(y,p,pref) setNames(list(auc(y,p), tss(y,p), pr_auc(y,p)), paste0(pref, c("_AUC","_TSS","_PR")))

filas <- list()
for (r in 1:REP) {
  set.seed(r)
  D[, fold_aleatorio := sample(rep_len(1:K, .N))]
  for (k in 1:K) {
    s <- prep("fold", k); te <- s$te; y <- te$pres
    m_con <- gbm(F_CON, s$ent); m_sin <- gbm(F_SIN, s$ent)   # same background for both
    p_obs <- predict(m_con, xgb.DMatrix(model.matrix(F_CON, te)))
    te_n <- copy(te); for (v in ACC) te_n[[v]] <- median(s$tr[[v]][s$tr$pres==1], na.rm=TRUE)
    p_neu <- predict(m_con, xgb.DMatrix(model.matrix(F_CON, te_n)))
    p_sin <- predict(m_sin, xgb.DMatrix(model.matrix(F_SIN, te)))
    top_obs <- p_obs >= quantile(p_obs, 0.9); top_neu <- p_neu >= quantile(p_neu, 0.9)
    sa <- prep("fold_aleatorio", k)
    p_ale <- predict(gbm(F_CON, sa$ent), xgb.DMatrix(model.matrix(F_CON, sa$te)))
    filas[[length(filas)+1]] <- as.data.table(c(list(rep=r, fold=k),
      met(y,p_obs,"obs"), met(y,p_neu,"neu"), met(y,p_sin,"sin"),
      list(ale_AUC = auc(sa$te$pres,p_ale), ale_TSS = tss(sa$te$pres,p_ale),
           cambio_decil = 100*(1 - sum(top_obs & top_neu)/sum(top_obs)),
           cor_vias_obs = cor(p_obs, te$dist_vias_km, method="spearman"),
           cor_vias_neu = cor(p_neu, te$dist_vias_km, method="spearman"))))
  }
  cat("repetición", r, "de", REP, "lista\n")
}
R <- rbindlist(filas)
fwrite(R, file.path(RUTA,"salidas/tablas/tabla_metrica_vs_mapa_reps.csv"))

# mean per repetition (over folds), then mean and sd across repetitions
porrep <- R[, lapply(.SD, mean), by=rep, .SDcols=-c("rep","fold")]
porrep[, `:=`(dif_neu_obs = neu_AUC - obs_AUC, dif_sin_obs = sin_AUC - obs_AUC,
              dif_ale_obs = ale_AUC - obs_AUC, difTSS_ale_obs = ale_TSS - obs_TSS)]
vars <- setdiff(names(porrep), "rep")
res <- data.table(indicador = vars,
                  media = sapply(vars, function(v) mean(porrep[[v]])),
                  sd_entre_rep = sapply(vars, function(v) sd(porrep[[v]])),
                  min = sapply(vars, function(v) min(porrep[[v]])),
                  max = sapply(vars, function(v) max(porrep[[v]])))
cat("\n===== MÉTRICA FRENTE A MAPA (", REP, "repeticiones x", K, "pliegues espaciales ) =====\n")
print(res[, lapply(.SD, function(x) if (is.numeric(x)) round(x,4) else x)])
# paired obs vs neu difference within each fold and repetition
d <- R$neu_AUC - R$obs_AUC
cat("\nAUC neutralizado - observacional, pareado por pliegue (n =", length(d), "): media",
    round(mean(d),4), "| rango", round(min(d),4), "a", round(max(d),4), "\n")
fwrite(res, file.path(RUTA,"salidas/tablas/tabla_metrica_vs_mapa.csv"))
