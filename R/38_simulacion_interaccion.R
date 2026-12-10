# ============================================================
# Additional simulation: detection bias with an access x rock-exposure
# interaction.
# In 34_simulacion.R the bias is w = (1 + d_roads)^-beta, the same over
# the whole territory, so access and geology are separable and the model
# with constrained interactions is correctly specified.
# Here the exponent changes with rock exposure: where no rock is exposed
# detection decays faster with distance to roads (beta x 1.5) and where
# rock is exposed it decays more slowly (beta x 0.5). The truth (eta) is
# that of 34_simulacion.R and access carries no signal.
# 12 scenarios (medium and strong bias x independent and correlated
# relation x n = 100, 300, 700) x 50 repetitions = 600 runs.
# Added after the protocol (PROTOCOLO_v5.md). It does not modify any
# earlier output.
# Mode (DINOS_SIM_MODO): "banco" (1 scenario x 2 repetitions) or "completo".
# Outputs: simulacion_interaccion_corridas.csv, _resumen.csv,
#          _engano.csv and _invariancia.csv.
# ============================================================
cod <- readLines(file.path(if (dir.exists("R")) "R" else ".", "34_simulacion.R"))
i1 <- grep("^una_corrida <- function", cod); i2 <- grep("^t0 <- Sys.time\\(\\)", cod)
eval(parse(text = cod[seq_len(i1 - 1)]))                      # truth, sampling, models

MOD <- ifelse(D$exposicion > 0, 0.5, 1.5)                      # multiplier of the bias exponent, by cell
ESC <- CJ(sesgo = c("medio", "fuerte"), relacion = c("independiente", "correlacionada"),
          n = c(100L, 300L, 700L), sorted = FALSE)
ESC[, id := .I]
DIRCK <- file.path(RUTA, "bloque3_trabajo", "checkpoints_interaccion"); dir.create(DIRCK, recursive = TRUE, showWarnings = FALSE)

# Same run as in 34_simulacion.R, with the cell-specific exponent and its own seeds
fun <- cod[i1:(i2 - 1)]
cambiar <- function(txt, viejo, nuevo) { k <- grep(viejo, txt, fixed = TRUE); stopifnot(length(k) == 1); sub(viejo, nuevo, txt, fixed = TRUE) }
fun <- cambiar(fun, "beta <- BETA[[s$sesgo]]", "beta <- BETA[[s$sesgo]] * MOD")
fun <- cambiar(fun, "set.seed(100000 * e + r)", "set.seed(100000 * (100 + e) + r)")
eval(parse(text = fun))

t0 <- Sys.time()
cat("cores:", NCOR, " mode:", MODO, " cells with exposed rock:", round(100 * mean(MOD == 0.5), 1), "%\n")
if (MODO == "banco") {
  x <- correr_escenario(which(ESC$sesgo == "fuerte" & ESC$relacion == "correlacionada" & ESC$n == 700), 1:2)
  print(x$res[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v),
              .SDcols = c("metodo", "rep", "rho_verdad", "rec_decil", "auc_verdadero", "auc_sesgado", "med_dvias_pres")])
  print(x$inv)
  cat(sprintf("Bench time: %.1f s\n", x$seg)); quit(save = "no")
}

X <- lapply(ESC$id, correr_escenario, reps = seq_len(NREP))
R <- rbindlist(lapply(X, `[[`, "res")); I <- rbindlist(lapply(X, `[[`, "inv"))
setcolorder(R, c("id", "sesgo", "relacion", "n", "rep", "metodo"))
fwrite(R, file.path(TAB, "simulacion_interaccion_corridas.csv"))
I <- merge(I, ESC, by = "id"); fwrite(I, file.path(TAB, "simulacion_interaccion_invariancia.csv"))

S <- R[, .(rho_verdad = mean(rho_verdad), rho_sd = sd(rho_verdad), rec_decil = mean(rec_decil),
           auc_verdadero = mean(auc_verdadero), auc_sesgado = mean(auc_sesgado, na.rm = TRUE),
           corridas = .N), by = .(sesgo, relacion, metodo)]
fwrite(S, file.path(TAB, "simulacion_interaccion_resumen.csv"))

# How often does the biased AUC choose, between xgb_obs and xgb_rest_neu, the map with the lower rho_verdad?
# And how often does the constrained model fall below the unconstrained neutralised one?
W <- dcast(R, id + sesgo + relacion + n + rep ~ metodo, value.var = c("rho_verdad", "auc_sesgado"))
ds <- W$auc_sesgado_xgb_obs - W$auc_sesgado_xgb_rest_neu; dt <- W$rho_verdad_xgb_obs - W$rho_verdad_xgb_rest_neu
W[, eng := ifelse(!is.na(ds) & ds != 0 & dt != 0, sign(ds) != sign(dt), NA)]
EN <- W[, .(corridas = .N, engano_auc_sesgado = 100 * mean(eng, na.rm = TRUE),
            rest_mejor_que_obs = 100 * mean(rho_verdad_xgb_rest_neu > rho_verdad_xgb_obs),
            rest_mejor_que_p50 = 100 * mean(rho_verdad_xgb_rest_neu > rho_verdad_xgb_neu_p50),
            rest_mejor_que_marg = 100 * mean(rho_verdad_xgb_rest_neu > rho_verdad_xgb_neu_marg),
            dif_rest_menos_p50 = mean(rho_verdad_xgb_rest_neu - rho_verdad_xgb_neu_p50),
            dif_rest_menos_marg = mean(rho_verdad_xgb_rest_neu - rho_verdad_xgb_neu_marg)), by = .(sesgo, relacion)]
fwrite(EN, file.path(TAB, "simulacion_interaccion_engano.csv"))

cat("\nMean rho_verdad by scenario and method:\n")
print(dcast(S, sesgo + relacion ~ metodo, value.var = "rho_verdad")[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
cat("\nDeception and comparison of the constrained model:\n")
print(EN[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
cat("\nMinimum overlap of the top 1 % between constants (mean):\n")
print(I[, .(top1_min = round(mean(top1_min), 1)), by = .(sesgo, modelo)])
cat(sprintf("\nRuns: %d. Total time: %.1f min\n", uniqueN(R[, .(id, rep)]), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
