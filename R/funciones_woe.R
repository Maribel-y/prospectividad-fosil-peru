# ============================================================
# Weights of evidence (WoE, W+) of the geological unit.
#
# woe_map(tr)      map unit -> W+ estimated with the whole `tr`. It is applied to the
#                  test cells and to the prediction of the territory.
# woe_oof(tr)      W+ for the TRAINING cells, out of block: each cell
#                  receives the weight estimated without the cells of its own
#                  100 km spatial block (and therefore without its own label).
#                  It is an exact leave-one-block-out, computed by subtracting the
#                  block counts from the totals.
# Continuity correction of 0.5 in both. Unit without cells outside the block
# (or absent from training): weight 0, the same as an unseen unit.
# ============================================================

woe_map <- function(tr, resp = "pres", var = "uni") {
  y <- tr[[resp]]; u <- tr[[var]]
  N <- length(y); Dn <- sum(y)
  n <- tapply(y, u, length); d <- tapply(y, u, sum)
  w <- log(((d + 0.5) / Dn) / ((n - d + 0.5) / (N - Dn)))
  setNames(as.numeric(w), names(w))
}

aplicar_woe <- function(mapa, u) {
  v <- unname(mapa[as.character(u)])
  ifelse(is.na(v), 0, v)
}

woe_oof <- function(tr, resp = "pres", var = "uni", grupo = "bloque") {
  stopifnot(grupo %in% names(tr))
  y <- tr[[resp]]; u <- as.character(tr[[var]]); b <- as.character(tr[[grupo]])
  N <- length(y); Dn <- sum(y)
  # Totals per unit and per block, and unit x block counts
  n_u <- tapply(y, u, length); d_u <- tapply(y, u, sum)
  n_b <- tapply(y, b, length); d_b <- tapply(y, b, sum)
  ub  <- paste(u, b, sep = "\r")
  n_ub <- tapply(y, ub, length); d_ub <- tapply(y, ub, sum)
  # Counts outside the block of each cell
  n_out  <- as.numeric(n_u[u]) - as.numeric(n_ub[ub])
  d_out  <- as.numeric(d_u[u]) - as.numeric(d_ub[ub])
  N_out  <- N  - as.numeric(n_b[b])
  Dn_out <- Dn - as.numeric(d_b[b])
  w <- log(((d_out + 0.5) / Dn_out) / ((n_out - d_out + 0.5) / (N_out - Dn_out)))
  w[n_out == 0] <- 0                      # unit that only exists in that block
  if (any(Dn_out == 0)) stop("Un bloque contiene todas las presencias: WoE fuera de bloque indefinido")
  w
}
