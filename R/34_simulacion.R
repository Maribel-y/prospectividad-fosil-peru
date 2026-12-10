# ============================================================
# Simulation: access neutralisation with and without interactions.
# Design fixed in PROTOCOLO_v5.md, section 5, before running.
# Truth on the real 2 km grid (323 084 cells), a smooth parametric
# function (not a tree), with an omitted latent field and
# positional error. 27 scenarios x 50 repetitions.
# Modes (DINOS_SIM_MODO): "calibrar" (bias beta only),
# "banco" (1 scenario x 2 repetitions) and "completo" (default).
# Checkpoints per scenario in bloque3_trabajo/checkpoints/.
# Salidas: simulacion_corridas.csv, simulacion_resumen.csv,
# simulacion_engano_auc.csv, simulacion_invariancia.csv.
# ============================================================
suppressPackageStartupMessages({library(data.table); library(xgboost); library(parallel); library(splines)})
source(file.path(if (dir.exists("R")) "R" else ".", "00_config.R"))
MODO <- Sys.getenv("DINOS_SIM_MODO", "completo")
NREP <- as.integer(Sys.getenv("DINOS_SIM_NREP", "50"))
NCOR <- as.integer(Sys.getenv("DINOS_SIM_NUCLEOS", max(1, parallel::detectCores() - 1)))
DIRCK <- file.path(RUTA, "bloque3_trabajo", "checkpoints"); dir.create(DIRCK, recursive = TRUE, showWarnings = FALSE)
TAB <- file.path(RUTA, "salidas", "tablas")

# ---- Fixed settings (documented in the protocol) ----
N_EVAL   <- 50000   # fixed cells for rho_verdad and rec_decil
N_FONDO  <- 5000    # random training background
N_TEST   <- 1000    # unbiased test presences and background
N_MARG   <- 20      # access vectors for the marginal average
NROUNDS  <- 150
SIGMA    <- 1.2     # standard deviation of the true linear predictor
P_LAT    <- 0.22    # share of the variance from the omitted latent field
P_MIN    <- 0.21    # records with minute precision
SD_MIN   <- 1.5     # km, per-axis error of those records
SD_RESTO <- 0.2     # km, per-axis error of the rest
BETA <- c(nulo = 0, medio = 0.3, fuerte = 0.65)   # bias w = (1 + d_vias)^-beta, calibrated in "calibrar" mode
XGB_P <- list(objective = "binary:logistic", max_depth = 5, eta = 0.1, subsample = 0.8,
              colsample_bytree = 0.8, nthread = 1)

D <- fread(file.path(RUTA, "datos/procesados/tabla_modelado.csv"))
N <- nrow(D)
ACC <- c("dist_vias_km", "dist_poblados_km", "dist_rios_km")
z <- function(v) (v - mean(v)) / sd(v)

# ---- Truth (fixed world; only the relation with access changes) ----
sed  <- c(Marino = 1.0, Transicional = 0.8, Continental = 0.4, "Sin dato" = -0.6)[D$amb]
eraw <- c(Mesozoico = 0.8, Cenozoico = 0, Paleozoico_o_mas = 0.2, "Sin dato" = -0.5)[D$era]
G    <- sed + eraw
ele  <- -((D$elevacion - 1500) / 1200)^2
sl   <- z(log1p(D$pendiente)); pen <- 0.6 * sl - 0.25 * sl^2
ex   <- sqrt(D$exposicion)
E    <- z(G + 0.8 * ele + pen + 1.2 * ex * (1 + 0.5 * G))     # smooth exposure x geology interaction
xk <- D$x / 1000; yk <- D$y / 1000
L <- z(sin(2 * pi * xk / 600 + 0.7) * cos(2 * pi * yk / 800 + 1.3) + 0.5 * sin(2 * pi * (xk + yk) / 1000))
eta_corr <- SIGMA * z(sqrt(1 - P_LAT) * E + sqrt(P_LAT) * L)
LA <- log1p(as.matrix(D[, ..ACC]))
orto <- function(v) { B <- cbind(ns(LA[, 1], 4), ns(LA[, 2], 4), ns(LA[, 3], 4)); resid(lm.fit(cbind(1, B), v)) }
eta_ind <- SIGMA * z(orto(eta_corr))
A_real <- z(-LA[, 1])                                            # proximity to roads with a real effect
eta_adv <- SIGMA * z(sqrt(0.6) * E + sqrt(0.2) * L + sqrt(0.2) * A_real)
ETA <- list(independiente = eta_ind, correlacionada = eta_corr, adverso = eta_adv)
dv <- D$dist_vias_km

# ---- Grid for positional error ----
dx <- 2000.78; x0 <- min(D$x); y0 <- min(D$y)
ci <- round((D$x - x0) / dx); ri <- round((D$y - y0) / dx)
nc <- max(ci) + 1; key <- ri * nc + ci
lut <- integer(max(key) + 1); lut[] <- NA_integer_; lut[key + 1] <- seq_len(N)
desplazar <- function(idx) {
  m <- runif(length(idx)) < P_MIN
  s <- ifelse(m, SD_MIN, SD_RESTO) * 1000
  c2 <- round((D$x[idx] + rnorm(length(idx), 0, s) - x0) / dx)
  r2 <- round((D$y[idx] + rnorm(length(idx), 0, s) - y0) / dx)
  ok <- c2 >= 0 & c2 < nc & r2 >= 0
  k2 <- r2 * nc + c2; nuevo <- rep(NA_integer_, length(idx))
  nuevo[ok & k2 + 1 <= length(lut)] <- lut[k2[ok & k2 + 1 <= length(lut)] + 1]
  ifelse(is.na(nuevo), idx, nuevo)                              # off land: stays where it was
}
muestrear <- function(eta, beta, n) {
  w <- exp(eta - max(eta)) * (1 + dv)^(-beta)
  idx <- sample.int(N, n, prob = w)
  list(verdad = idx, obs = unique(desplazar(idx)))
}

if (MODO == "calibrar") {
  set.seed(1)
  for (b in c(0, 0.5, 0.7, 0.9, 1.1, 1.4, 1.6, 1.8, 2.0, 2.4)) {
    r <- sapply(names(ETA), function(e) median(dv[muestrear(ETA[[e]], b, 700)$obs]))
    cat(sprintf("beta %.1f  mediana d_vias presencias: %s\n", b, paste(names(r), round(r, 2), collapse = "  ")))
  }
  cat("mediana territorio:", round(median(dv), 2), "\n")
  vlat <- summary(lm(eta_corr ~ E))$r.squared
  cat(sprintf("R2 de E sobre eta_corr: %.3f (latente ~ %.3f)\n", vlat, 1 - vlat))
  cat(sprintf("cor(eta, cercania vias): ind %.3f corr %.3f adv %.3f\n",
      cor(eta_ind, A_real), cor(eta_corr, A_real), cor(eta_adv, A_real)))
  quit(save = "no")
}

# ---- Design matrices (fixed) ----
XN <- model.matrix(~ era + amb + log_edad + edad_na + elevacion + pendiente + rugosidad + exposicion - 1, D)
XA <- as.matrix(D[, ..ACC])
sc <- function(v) (v - mean(v)) / sd(v)
cont <- cbind(le = sc(D$log_edad), el = sc(D$elevacion), pe = sc(log1p(D$pendiente)),
              ru = sc(log1p(D$rugosidad)), ex = sc(D$exposicion))
ZN <- cbind(XN[, grepl("^era|^amb|edad_na", colnames(XN))], cont, cont^2)
colnames(ZN)[(ncol(ZN) - 4):ncol(ZN)] <- paste0(colnames(cont), "2")
mA <- colMeans(log1p(XA)); sA <- apply(log1p(XA), 2, sd)
ZA <- function(A) { l <- sweep(sweep(log1p(A), 2, mA), 2, sA, "/"); cbind(l, l^2) }
IA <- (ncol(XN):(ncol(XN) + 2))                       # zero-based indices of the access columns in XGBoost
RESTR <- list(IA, setdiff(0:(ncol(XN) + 2), IA))

set.seed(20261202); EVAL <- sample.int(N, N_EVAL)
FOLD <- D$fold

fit_xgb <- function(idx, y, acceso = TRUE, restr = FALSE) {
  X <- if (acceso) cbind(XN[idx, , drop = FALSE], XA[idx, , drop = FALSE]) else XN[idx, , drop = FALSE]
  p <- XGB_P; p$scale_pos_weight <- sum(y == 0) / sum(y == 1)
  if (restr) p$interaction_constraints <- RESTR
  list(m = xgb.train(params = p, data = xgb.DMatrix(X, label = y), nrounds = NROUNDS, verbose = 0), acc = acceso)
}
fit_glm <- function(idx, y) {
  Z <- cbind(1, ZN[idx, ], ZA(XA[idx, , drop = FALSE]))
  cf <- suppressWarnings(glm.fit(Z, y, family = binomial()))$coefficients; cf[is.na(cf)] <- 0; cf
}
# Prediction: A = NULL (observed access), vector of 3 values (constant) or n x 3 matrix (marginal)
pred_xgb <- function(f, idx, A = NULL) {
  if (!f$acc) return(predict(f$m, xgb.DMatrix(XN[idx, , drop = FALSE])))
  Aq <- if (is.null(A)) XA[idx, , drop = FALSE] else matrix(A, length(idx), 3, byrow = TRUE)
  qlogis(pmin(pmax(predict(f$m, xgb.DMatrix(cbind(XN[idx, , drop = FALSE], Aq))), 1e-7), 1 - 1e-7))
}
pred_glm <- function(cf, idx, A = NULL) {
  Aq <- if (is.null(A)) XA[idx, , drop = FALSE] else matrix(A, length(idx), 3, byrow = TRUE)
  as.numeric(cbind(1, ZN[idx, , drop = FALSE], ZA(Aq)) %*% cf)
}
marg <- function(fun, f, idx, Am) { s <- 0; for (i in seq_len(nrow(Am))) s <- s + plogis(fun(f, idx, Am[i, ])); s / nrow(Am) }
constantes <- function(pres_idx) list(p0 = c(0, 0, 0),
  p50 = apply(XA[pres_idx, , drop = FALSE], 2, median), med_terr = apply(XA, 2, median))
aucf <- function(y, p) { r <- frank(p); n1 <- sum(y == 1); n0 <- sum(y == 0); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
spear <- function(a, b) cor(frank(a), frank(b))
topk <- function(p, q) { n <- ceiling((1 - q) * length(p)); order(-p)[seq_len(n)] }
solape <- function(a, b, q) 100 * length(intersect(topk(a, q), topk(b, q))) / ceiling((1 - q) * length(a))
inv3 <- function(P) { pr <- combn(names(P), 2)
  c(top1_min = min(apply(pr, 2, function(k) solape(P[[k[1]]], P[[k[2]]], .99))),
    top10_min = min(apply(pr, 2, function(k) solape(P[[k[1]]], P[[k[2]]], .90))),
    rho_min = min(apply(pr, 2, function(k) spear(P[[k[1]]], P[[k[2]]])))) }

# All projections of a set of models fitted on (idx_pres, idx_fondo)
proyectar <- function(ip, ib, ib_tgb, celdas, Am) {
  idx <- c(ip, ib); y <- rep(1:0, c(length(ip), length(ib)))
  fl <- fit_xgb(idx, y); fr <- fit_xgb(idx, y, restr = TRUE); fs <- fit_xgb(idx, y, acceso = FALSE)
  fg <- fit_glm(idx, y)
  ft <- fit_xgb(c(ip, ib_tgb), rep(1:0, c(length(ip), length(ib_tgb))), acceso = FALSE)
  cs <- constantes(ip)
  P <- list(xgb_obs = pred_xgb(fl, celdas), xgb_sin_acceso = pred_xgb(fs, celdas),
    xgb_neu_p0 = pred_xgb(fl, celdas, cs$p0), xgb_neu_p50 = pred_xgb(fl, celdas, cs$p50),
    xgb_neu_med_terr = pred_xgb(fl, celdas, cs$med_terr), xgb_neu_marg = marg(pred_xgb, fl, celdas, Am),
    xgb_rest_neu = pred_xgb(fr, celdas, cs$p50), aditivo_neu = pred_glm(fg, celdas, cs$p50),
    xgb_tgb = pred_xgb(ft, celdas))
  INV <- list(xgb_libre = lapply(cs, function(v) pred_xgb(fl, celdas, v)),
              xgb_rest = lapply(cs, function(v) pred_xgb(fr, celdas, v)),
              aditivo = lapply(cs, function(v) pred_glm(fg, celdas, v)))
  list(P = P, INV = INV)
}

ESC <- CJ(sesgo = c("nulo", "medio", "fuerte"), relacion = c("independiente", "correlacionada", "adverso"),
          n = c(100L, 300L, 700L), sorted = FALSE)
ESC[, id := .I]

una_corrida <- function(e, r) {
  s <- ESC[e]; set.seed(100000 * e + r)
  eta <- ETA[[s$relacion]]; beta <- BETA[[s$sesgo]]
  M <- muestrear(eta, beta, s$n); ip <- M$obs
  ib <- sample(setdiff(seq_len(N), ip), N_FONDO)
  wb <- (1 + dv)^(-beta); ib_tgb <- sample(setdiff(seq_len(N), ip), N_FONDO, prob = wb[-ip])
  # unbiased test: presences from the truth, uniform background
  tp <- sample.int(N, N_TEST, prob = exp(eta - max(eta))); tb <- sample.int(N, N_TEST)
  celdas <- c(EVAL, tp, tb); ne <- length(EVAL)
  Am <- XA[ib[sample.int(length(ib), N_MARG)], , drop = FALSE]
  pr <- proyectar(ip, ib, ib_tgb, celdas, Am)
  ev <- eta[EVAL]; topv <- topk(ev, .9); yt <- rep(1:0, c(N_TEST, N_TEST))
  # biased cross-validation with 100 km blocks (Peruvian folds)
  cv <- list()
  for (k in 1:5) {
    pk <- ip[FOLD[ip] == k]; bk <- ib[FOLD[ib] == k]
    if (length(pk) < 5) next
    ipk <- ip[FOLD[ip] != k]; ibk <- ib[FOLD[ib] != k]; itk <- ib_tgb[FOLD[ib_tgb] != k]
    Pk <- proyectar(ipk, ibk, itk, c(pk, bk), Am)$P
    yk <- rep(1:0, c(length(pk), length(bk)))
    cv[[length(cv) + 1]] <- sapply(Pk, function(p) aucf(yk, p))
  }
  aucs <- if (length(cv)) colMeans(do.call(rbind, cv)) else setNames(rep(NA_real_, length(pr$P)), names(pr$P))
  res <- rbindlist(lapply(names(pr$P), function(m) { p <- pr$P[[m]]
    data.table(metodo = m, rho_verdad = spear(p[1:ne], ev),
      rec_decil = 100 * length(intersect(topk(p[1:ne], .9), topv)) / length(topv),
      auc_verdadero = aucf(yt, p[-(1:ne)]), auc_sesgado = aucs[[m]]) }))
  res[, `:=`(id = e, sesgo = s$sesgo, relacion = s$relacion, n = s$n, rep = r,
             n_efectivo = length(ip), pliegues_cv = length(cv), med_dvias_pres = median(dv[ip]))]
  inv <- rbindlist(lapply(names(pr$INV), function(m)
    as.data.table(c(list(modelo = m), as.list(inv3(lapply(pr$INV[[m]], function(p) p[1:ne])))))))
  inv[, `:=`(id = e, rep = r)]
  list(res = res, inv = inv)
}

correr_escenario <- function(e, reps) {
  ck <- file.path(DIRCK, sprintf("escenario_%02d.rds", e))
  if (MODO == "completo" && file.exists(ck)) { x <- readRDS(ck); if (length(x$reps) == length(reps)) return(x) }
  t1 <- Sys.time()
  L <- mclapply(reps, function(r) tryCatch(una_corrida(e, r), error = function(err) conditionMessage(err)),
                mc.cores = NCOR, mc.preschedule = FALSE)
  malos <- which(!sapply(L, is.list))
  if (length(malos)) stop("escenario ", e, ": fallaron ", length(malos), " corridas: ", L[[malos[1]]])
  x <- list(reps = reps, res = rbindlist(lapply(L, `[[`, "res")), inv = rbindlist(lapply(L, `[[`, "inv")),
            seg = as.numeric(difftime(Sys.time(), t1, units = "secs")))
  if (MODO == "completo") saveRDS(x, ck)
  cat(sprintf("[%s] escenario %02d (%s, %s, n=%d): %d corridas en %.0f s\n", format(Sys.time(), "%H:%M:%S"),
              e, ESC$sesgo[e], ESC$relacion[e], ESC$n[e], length(reps), x$seg)); flush.console()
  x
}

t0 <- Sys.time()
cat("núcleos:", NCOR, " modo:", MODO, "\n")
if (MODO == "banco") {
  x <- correr_escenario(which(ESC$sesgo == "fuerte" & ESC$relacion == "correlacionada" & ESC$n == 700), 1:2)
  print(x$res[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v), .SDcols = c("metodo","rep","rho_verdad","rec_decil","auc_verdadero","auc_sesgado","med_dvias_pres")])
  print(x$inv)
  cat(sprintf("Tiempo banco: %.1f s; estimado completo (1350 corridas, %d núcleos): %.1f min\n",
      x$seg, NCOR, x$seg / 2 * 1350 / NCOR / 60 * min(2, NCOR)))
  quit(save = "no")
}

X <- lapply(ESC$id, correr_escenario, reps = seq_len(NREP))
R <- rbindlist(lapply(X, `[[`, "res")); I <- rbindlist(lapply(X, `[[`, "inv"))
setcolorder(R, c("id","sesgo","relacion","n","rep","metodo"))
fwrite(R, file.path(TAB, "simulacion_corridas.csv"))
I <- merge(I, ESC, by = "id"); fwrite(I, file.path(TAB, "simulacion_invariancia.csv"))

S <- R[, .(rho_verdad = mean(rho_verdad), rho_sd = sd(rho_verdad), rec_decil = mean(rec_decil),
           auc_verdadero = mean(auc_verdadero), auc_sesgado = mean(auc_sesgado, na.rm = TRUE),
           corridas = .N), by = .(id, sesgo, relacion, n, metodo)]
fwrite(S, file.path(TAB, "simulacion_resumen.csv"))

# Deception by the biased AUC
W <- dcast(R, id + sesgo + relacion + n + rep ~ metodo, value.var = c("rho_verdad", "auc_verdadero", "auc_sesgado"))
par_eng <- function(a, b, crit) {
  ds <- W[[paste0("auc_sesgado_", a)]] - W[[paste0("auc_sesgado_", b)]]
  dt <- W[[paste0(crit, "_", a)]] - W[[paste0(crit, "_", b)]]
  ok <- !is.na(ds) & ds != 0 & dt != 0; ifelse(ok, sign(ds) != sign(dt), NA) }
W[, eng_obs_rest_rho := par_eng("xgb_obs", "xgb_rest_neu", "rho_verdad")]
W[, eng_obs_rest_aucv := par_eng("xgb_obs", "xgb_rest_neu", "auc_verdadero")]
W[, eng_obs_p50_rho := par_eng("xgb_obs", "xgb_neu_p50", "rho_verdad")]
W[, eng_obs_p50_aucv := par_eng("xgb_obs", "xgb_neu_p50", "auc_verdadero")]
CN <- c("xgb_neu_p0", "xgb_neu_p50", "xgb_neu_med_terr")
as_ <- as.matrix(W[, paste0("auc_sesgado_", CN), with = FALSE]); rv <- as.matrix(W[, paste0("rho_verdad_", CN), with = FALSE])
av <- as.matrix(W[, paste0("auc_verdadero_", CN), with = FALSE])
el <- max.col(replace(as_, is.na(as_), -Inf), "first")
W[, eng_constante_rho := ifelse(is.na(as_[, 1]), NA, rv[cbind(.I, el)] < apply(rv, 1, max) - 1e-12)]
W[, eng_constante_aucv := ifelse(is.na(as_[, 1]), NA, av[cbind(.I, el)] < apply(av, 1, max) - 1e-12)]
W[, perdida_rho_constante := apply(rv, 1, max) - rv[cbind(.I, el)]]
W[, constante_elegida := CN[el]]
EN <- W[, .(corridas = .N,
  obs_vs_rest_rho = 100 * mean(eng_obs_rest_rho, na.rm = TRUE), obs_vs_rest_aucv = 100 * mean(eng_obs_rest_aucv, na.rm = TRUE),
  obs_vs_p50_rho = 100 * mean(eng_obs_p50_rho, na.rm = TRUE), obs_vs_p50_aucv = 100 * mean(eng_obs_p50_aucv, na.rm = TRUE),
  auc_ses_prefiere_obs = 100 * mean(auc_sesgado_xgb_obs > auc_sesgado_xgb_rest_neu, na.rm = TRUE),
  rho_prefiere_obs = 100 * mean(rho_verdad_xgb_obs > rho_verdad_xgb_rest_neu),
  constante_rho = 100 * mean(eng_constante_rho, na.rm = TRUE), constante_aucv = 100 * mean(eng_constante_aucv, na.rm = TRUE),
  perdida_rho_constante = mean(perdida_rho_constante, na.rm = TRUE)), by = .(id, sesgo, relacion, n)]
fwrite(EN, file.path(TAB, "simulacion_engano_auc.csv"))
fwrite(W, file.path(RUTA, "bloque3_trabajo", "simulacion_engano_por_corrida.csv"))
cat(sprintf("Corridas: %d escenarios x %d = %d filas de métodos %d. Tiempo total: %.1f min\n",
    nrow(ESC), NREP, uniqueN(R[, .(id, rep)]), nrow(R), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
