# ============================================================
# Utilities of block 2 (scripts 30 to 33).
# Reuses data, metrics and out-of-block WoE from comun_modelado.R.
#   - asignaciones(): 5 allocations of the 100 km blocks to 5 folds
#     (1 is the original allocation in column `fold`; 2 to 5 are random).
#   - preparar(): training/test with out-of-block WoE and random
#     or target-group background (tgb; without the 60 cells without era).
#   - ajustar_xgb(): unconstrained XGBoost or with interaction constraints
#     (access in one group; geology, relief and exposure in another).
#   - ajustar_mx(): linear + quadratic MaxEnt (additive on the link scale).
#   - predecir(): prediction with observed access, fixed at a constant
#     or averaged over observed access vectors.
# Environment variables: DINOS_NTHREAD (threads, 4 by default) and
# DINOS_HUMO=1 (smoke test: 1 allocation, 1 fold, few vectors).
# ============================================================
source(file.path(if (dir.exists("R")) "R" else ".", "comun_modelado.R"))
suppressPackageStartupMessages({library(maxnet); library(ranger)})
K     <- 5
NTHR  <- as.integer(Sys.getenv("DINOS_NTHREAD", "4"))
HUMO  <- Sys.getenv("DINOS_HUMO", "0") == "1"
N_ASIG <- if (HUMO) 1 else 5
PLIEGUES <- if (HUMO) 2 else 1:K
N_MARG <- if (HUMO) 10 else 200
V9  <- c(GEO, TOPO, EXPO)          # preservation and exposure
V12 <- c(V9, ACC)                  # the 12 covariates
F12 <- form(V12); F9 <- form(V9)

asignaciones <- function(dt, n = N_ASIG) {
  bl <- sort(unique(dt$bloque))
  A <- sapply(seq_len(n), function(s) {
    if (s == 1) return(dt$fold)
    set.seed(1000 + s); f <- sample(rep_len(1:K, length(bl))); f[match(dt$bloque, bl)] })
  matrix(A, ncol = n)
}

preparar <- function(dt, es_test, resp = "pres", diseno = "aleatorio", n_tgb = 2000) {
  tr <- dt[!es_test][!(get(resp) == 1 & unidad_no_fosilifera)]; te <- dt[es_test]
  wm <- woe_map(tr, resp); te[, woe_uni := aplicar_woe(wm, uni)]; tr[, woe_uni := woe_oof(tr, resp)]
  fondo <- if (diseno == "tgb")
    rbind(tr[pres == 1 & get(resp) == 0 & pres_sin_era == 0], tr[pres == 0][sample(.N, min(.N, n_tgb))])
  else tr[get(resp) == 0][sample(.N, min(.N, N_FONDO))]
  ent <- rbind(tr[get(resp) == 1], fondo); ent[, y_ := get(resp)]
  list(tr = tr, te = te, ent = ent, y = te[[resp]], resp = resp)
}

ajustar_xgb <- function(ent, restringido = FALSE, f = F12) {
  X <- model.matrix(f, ent); y <- ent$y_
  p <- list(objective = "binary:logistic", max_depth = 5, eta = 0.05, subsample = 0.8,
            colsample_bytree = 0.8, scale_pos_weight = sum(y == 0)/sum(y == 1), nthread = NTHR)
  if (restringido) {
    ia <- which(colnames(X) %in% ACC) - 1L
    p$interaction_constraints <- list(ia, setdiff(seq_len(ncol(X)) - 1L, ia))
  }
  structure(list(m = xgb.train(params = p, data = xgb.DMatrix(X, label = y), nrounds = 300, verbose = 0),
                 f = f), class = "fx")
}
ajustar_mx <- function(ent, v = V12) {
  Xe <- as.data.frame(ent[, ..v])
  structure(list(m = maxnet(ent$y_, Xe, f = maxnet.formula(ent$y_, Xe, classes = "lq"), regmult = 2),
                 v = v), class = "fm")
}
ajustar_rf <- function(ent, v = V12) { y <- ent$y_
  structure(list(m = ranger(x = as.data.frame(ent[, ..v]), y = factor(y), probability = TRUE,
                            num.trees = 500, min.node.size = 5, num.threads = NTHR,
                            case.weights = ifelse(y == 1, sum(y == 0)/sum(y == 1), 1)), v = v), class = "fr")
}
base_y <- function(tr, te, resp) {
  Xtr <- model.matrix(~ era + amb + woe_uni - 1, tr); Xte <- model.matrix(~ era + amb + woe_uni - 1, te)
  cf <- suppressWarnings(glm.fit(Xtr, tr[[resp]], family = binomial()))$coefficients
  cf[is.na(cf)] <- 0; as.numeric(plogis(Xte %*% cf)) }

# Prediction. vals = NULL (observed access) or a list with one value per access variable
preparar_pred <- function(fm, dt) {
  X <- if (inherits(fm, "fx")) model.matrix(fm$f, dt) else as.data.frame(dt[, fm$v, with = FALSE])
  list(fm = fm, X = X)
}
predecir <- function(pp, vals = NULL) {
  X <- pp$X
  if (!is.null(vals)) for (v in names(vals)) if (v %in% colnames(X)) X[, v] <- vals[[v]]
  fm <- pp$fm
  if (inherits(fm, "fx")) predict(fm$m, xgb.DMatrix(X))
  else if (inherits(fm, "fm")) as.numeric(predict(fm$m, X, type = "cloglog"))
  else predict(fm$m, X, num.threads = NTHR)$predictions[, "1"]
}
# Five constants, computed on the training data (training presences or territory)
constantes <- function(tr, resp = "pres") {
  pr <- tr[[resp]] == 1
  q <- function(fun) setNames(lapply(ACC, function(v) fun(tr[[v]], pr)), ACC)
  list(cero = setNames(as.list(rep(0, length(ACC))), ACC),
       p25  = q(function(x, s) unname(quantile(x[s], 0.25))),
       p50  = q(function(x, s) median(x[s])),
       p75  = q(function(x, s) unname(quantile(x[s], 0.75))),
       terr = q(function(x, s) median(x)))
}
# Average of the prediction over n access vectors observed in the training data
marginal <- function(pp, tr, n = N_MARG, semilla = 7) {
  set.seed(semilla); A <- tr[sample(.N, n), ..ACC]; acc <- 0
  for (i in seq_len(n)) acc <- acc + predecir(pp, as.list(A[i]))
  acc / n
}
# Top sets by rank (ties broken by position)
top_idx <- function(p, q) { n <- ceiling((1 - q) * length(p)); order(-p, seq_along(p))[seq_len(n)] }
solape <- function(a, b, q) 100 * length(intersect(top_idx(a, q), top_idx(b, q))) / ceiling((1 - q) * length(a))
# Summary of overlaps between all projections in a list
solapes_lista <- function(P, q) { pares <- combn(names(P), 2)
  s <- apply(pares, 2, function(z) solape(P[[z[1]]], P[[z[2]]], q)); c(min = min(s), media = mean(s)) }
rho_min <- function(P) { pares <- combn(names(P), 2)
  min(apply(pares, 2, function(z) cor(P[[z[1]]], P[[z[2]]], method = "spearman"))) }
met4 <- function(y, p) c(AUC = auc(y, p), TSS = tss(y, p), PR = pr_auc(y, p), Boyce = boyce(y, p))
resumir <- function(x) c(media = mean(x, na.rm = TRUE), sd = sd(x, na.rm = TRUE),
                         p25 = unname(quantile(x, .25, na.rm = TRUE)), p75 = unname(quantile(x, .75, na.rm = TRUE)),
                         p2.5 = unname(quantile(x, .025, na.rm = TRUE)), p97.5 = unname(quantile(x, .975, na.rm = TRUE)),
                         n = sum(!is.na(x)))
