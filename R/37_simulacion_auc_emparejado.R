# ============================================================
# Simulation: distance-matched AUC against the simulated truth.
# Repeats the 1 350 runs of 34_simulacion.R with the same seeds and adds,
# in every held-out fold, the AUC matched by distance to roads (0.5 km
# calliper and 10 bands of log(1 + d)), as in 31_auc_emparejado_acceso.R.
# The matched test background adds 3 000 cells of the fold to the original
# test background; they are drawn with the generator state saved and
# restored, so the rest of the run is identical to the original one
# (checked: the biased AUC must reproduce simulacion_corridas.csv).
# It does not modify any output of 34_simulacion.R.
# Mode (DINOS_SIM_MODO): "banco" (1 scenario x 2 repetitions) or "completo".
# Outputs: simulacion_auc_emparejado_corridas.csv and
#          simulacion_auc_emparejado_engano.csv.
# This analysis was added after the protocol (PROTOCOLO_v5.md).
# ============================================================
cod <- readLines(file.path(if (dir.exists("R")) "R" else ".", "34_simulacion.R"))
eval(parse(text = cod[seq_len(grep("^una_corrida <- function", cod) - 1)]))   # truth, sampling, models and scenarios
DIRCK2 <- file.path(RUTA, "bloque3_trabajo", "checkpoints_emparejado"); dir.create(DIRCK2, recursive = TRUE, showWarnings = FALSE)
N_FONDO_EMP <- 3000
FK <- lapply(1:5, function(k) which(FOLD == k))
MET_EMP <- c("xgb_obs", "xgb_sin_acceso", "xgb_neu_p50", "xgb_neu_marg", "xgb_rest_neu", "aditivo_neu")

auc_calibre <- function(y, p, d, cal = 0.5, min_bg = 20) {
  ip <- which(y == 1); ib <- which(y == 0)
  s <- vapply(ip, function(i) { ok <- abs(d[ib] - d[i]) <= cal
    if (sum(ok) < min_bg) return(NA_real_)
    q <- p[ib][ok]; (sum(q < p[i]) + 0.5 * sum(q == p[i])) / length(q) }, numeric(1))
  c(mean(s, na.rm = TRUE), mean(!is.na(s)))
}
auc_bandas <- function(y, p, d, nb = 10) {
  ld <- log1p(d); br <- unique(quantile(ld[y == 1], seq(0, 1, length.out = nb + 1)))
  br[1] <- -Inf; br[length(br)] <- Inf; b <- cut(ld, br, labels = FALSE)
  w <- 0; s <- 0
  for (j in unique(b[y == 1])) { yy <- y[b == j]; if (sum(yy == 0) < 20 || sum(yy == 1) == 0) next
    s <- s + sum(yy == 1) * aucf(yy, p[b == j]); w <- w + sum(yy == 1) }
  if (w == 0) NA_real_ else s / w
}

una_corrida_emp <- function(e, r) {
  s <- ESC[e]; set.seed(100000 * e + r)
  eta <- ETA[[s$relacion]]; beta <- BETA[[s$sesgo]]
  M <- muestrear(eta, beta, s$n); ip <- M$obs
  ib <- sample(setdiff(seq_len(N), ip), N_FONDO)
  wb <- (1 + dv)^(-beta); ib_tgb <- sample(setdiff(seq_len(N), ip), N_FONDO, prob = wb[-ip])
  tp <- sample.int(N, N_TEST, prob = exp(eta - max(eta))); tb <- sample.int(N, N_TEST)
  celdas <- c(EVAL, tp, tb)
  Am <- XA[ib[sample.int(length(ib), N_MARG)], , drop = FALSE]
  pr <- proyectar(ip, ib, ib_tgb, celdas, Am)            # same generator use as the original run
  cv <- list()
  for (k in 1:5) {
    pk <- ip[FOLD[ip] == k]; bk <- ib[FOLD[ib] == k]
    if (length(pk) < 5) next
    ipk <- ip[FOLD[ip] != k]; ibk <- ib[FOLD[ib] != k]; itk <- ib_tgb[FOLD[ib_tgb] != k]
    est <- get(".Random.seed", envir = globalenv())      # the matched background leaves the original sequence untouched
    cand <- setdiff(FK[[k]], c(ip, bk)); bx <- cand[sample.int(length(cand), min(N_FONDO_EMP, length(cand)))]
    assign(".Random.seed", est, envir = globalenv())
    Pk <- proyectar(ipk, ibk, itk, c(pk, bk, bx), Am)$P
    n1 <- length(pk); n0 <- length(bk)
    yk <- rep(1:0, c(n1, n0)); ye <- rep(1:0, c(n1, n0 + length(bx))); de <- dv[c(pk, bk, bx)]
    cv[[length(cv) + 1]] <- rbindlist(lapply(MET_EMP, function(m) { p <- Pk[[m]]; ac <- auc_calibre(ye, p, de)
      data.table(metodo = m, auc_sesgado = aucf(yk, p[seq_len(n1 + n0)]), auc_calibre = ac[1], cubiertas = ac[2],
                 auc_bandas = auc_bandas(ye, p, de)) }))
  }
  if (!length(cv)) return(NULL)
  res <- rbindlist(cv)[, .(auc_sesgado = mean(auc_sesgado), auc_calibre = mean(auc_calibre, na.rm = TRUE),
                           cubiertas = mean(cubiertas), auc_bandas = mean(auc_bandas, na.rm = TRUE),
                           pliegues_cv = .N), by = metodo]
  res[, `:=`(id = e, sesgo = s$sesgo, relacion = s$relacion, n = s$n, rep = r)]
  res
}

correr_emp <- function(e, reps) {
  ck <- file.path(DIRCK2, sprintf("escenario_%02d.rds", e))
  if (MODO == "completo" && file.exists(ck)) return(readRDS(ck))
  t1 <- Sys.time()
  L <- mclapply(reps, function(r) tryCatch(una_corrida_emp(e, r), error = function(err) conditionMessage(err)),
                mc.cores = NCOR, mc.preschedule = FALSE)
  malos <- which(sapply(L, is.character))
  if (length(malos)) stop("scenario ", e, ": ", length(malos), " runs failed: ", L[[malos[1]]])
  x <- rbindlist(L)
  if (MODO == "completo") saveRDS(x, ck)
  cat(sprintf("[%s] scenario %02d (%s, %s, n=%d): %d runs in %.0f s\n", format(Sys.time(), "%H:%M:%S"), e,
              ESC$sesgo[e], ESC$relacion[e], ESC$n[e], length(reps), as.numeric(difftime(Sys.time(), t1, units = "secs"))))
  flush.console(); x
}

t0 <- Sys.time(); cat("cores:", NCOR, " mode:", MODO, "\n")
ORI <- fread(file.path(TAB, "simulacion_corridas.csv"))
comprobar <- function(R) { m <- merge(R, ORI[, .(id, rep, metodo, ori = auc_sesgado, rho_verdad, auc_verdadero)], by = c("id", "rep", "metodo"))
  cat(sprintf("Biased AUC against the original run: maximum difference %.2e in %d rows\n", max(abs(m$auc_sesgado - m$ori)), nrow(m))); m }
if (MODO == "banco") {
  x <- correr_emp(which(ESC$sesgo == "fuerte" & ESC$relacion == "correlacionada" & ESC$n == 100), 1:2)
  m <- comprobar(x); print(m[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 4) else v)])
  cat(sprintf("Time, quick check: %.1f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs")))); quit(save = "no")
}
R <- rbindlist(lapply(ESC$id, correr_emp, reps = seq_len(NREP)))
R <- comprobar(R); R[, ori := NULL]
setcolorder(R, c("id", "sesgo", "relacion", "n", "rep", "metodo"))
fwrite(R, file.path(TAB, "simulacion_auc_emparejado_corridas.csv"))

# How often does each metric choose, between xgb_obs and xgb_rest_neu, the map with the lower rho_verdad?
W <- dcast(R[metodo %in% c("xgb_obs", "xgb_rest_neu")], id + sesgo + relacion + n + rep ~ metodo,
           value.var = c("rho_verdad", "auc_verdadero", "auc_sesgado", "auc_calibre", "auc_bandas"))
eng <- function(met, crit) { ds <- W[[paste0(met, "_xgb_obs")]] - W[[paste0(met, "_xgb_rest_neu")]]
  dt <- W[[paste0(crit, "_xgb_obs")]] - W[[paste0(crit, "_xgb_rest_neu")]]
  ok <- !is.na(ds) & ds != 0 & dt != 0; ifelse(ok, sign(ds) != sign(dt), NA) }
for (met in c("auc_sesgado", "auc_calibre", "auc_bandas")) for (crit in c("rho_verdad", "auc_verdadero"))
  W[, (paste0("eng_", met, "_", crit)) := eng(met, crit)]
EN <- W[, c(list(corridas = .N), lapply(.SD, function(v) 100 * mean(v, na.rm = TRUE))), by = .(sesgo, relacion),
        .SDcols = patterns("^eng_")]
EN <- merge(EN, R[metodo %in% c("xgb_obs", "xgb_rest_neu"), .(cubiertas = 100 * mean(cubiertas)), by = .(sesgo, relacion)],
            by = c("sesgo", "relacion"))
fwrite(EN, file.path(TAB, "simulacion_auc_emparejado_engano.csv"))
print(EN[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 1) else v)])
cat(sprintf("Total time: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
