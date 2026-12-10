# ============================================================
# Main figures of the Computers & Geosciences manuscript (Figs. 1-5).
# One figure per message, no panel repeated across figures:
#   fig1_study_area_bias          study area, inventory and sampling bias
#   fig2_invariance_mechanism     why unconstrained trees break invariance
#   fig3_auc_trap_simulation_peru biased spatial-block AUC picks the worse map
#   fig4_peru_prospectivity_shift national map, rank shift, model comparison
#   fig5_mesozoic_vs_national     Mesozoic map and priority sets
#   figS1_uncertainty_blocks      (supplement) fold-model SD and spatial folds
# Reads rasters and tables written by scripts 01-34; refits nothing.
# Output: salidas/figuras/<name>.png (300 dpi) and .pdf (vector + raster).
# Colour-blind safe palettes (viridis family, HCL diverging, muted accents).
# ============================================================
suppressPackageStartupMessages({library(data.table); library(terra); library(sf); library(ggplot2); library(grid)})
source(file.path(if (dir.exists("R")) "R" else ".", "00_config.R"))   # defines RUTA
sf_use_s2(FALSE)
TAB <- file.path(RUTA, "salidas/tablas")
FIG <- file.path(RUTA, "salidas/figuras")
PRO <- file.path(RUTA, "datos/procesados")

# ---- Style ----------------------------------------------------------
C <- c(navy = "#1F3A5F", burnt = "#C8553D", teal = "#2A7F7F", slate = "#5B6770",
       gold = "#D99A2B", sky = "#8DB3D3", ink = "#1A1A1A", carmine = "#9E2A2B")
MOD_COL <- c("MaxEnt" = C[["gold"]], "Unconstrained XGBoost" = C[["burnt"]], "Constrained XGBoost" = C[["navy"]])
TXT <- 2.6   # geom_text size (mm) = 7.4 pt

theme_q1 <- theme_minimal(base_size = 8, base_family = "sans") +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "grey92", linewidth = 0.25),
        axis.line = element_line(colour = "grey35", linewidth = 0.3),
        axis.ticks = element_line(colour = "grey35", linewidth = 0.3),
        axis.text = element_text(size = 7, colour = "grey20"),
        axis.title = element_text(size = 7.5, colour = "grey10"),
        strip.text = element_text(size = 7.5, face = "bold", hjust = 0, colour = "grey10"),
        legend.text = element_text(size = 7), legend.title = element_text(size = 7.5),
        legend.key.size = unit(3.2, "mm"),
        plot.title = element_text(size = 8.5, face = "bold", colour = "grey10", margin = margin(0, 0, 2, 0)),
        plot.subtitle = element_text(size = 7.2, colour = "grey30", margin = margin(0, 0, 4, 0)),
        plot.title.position = "plot",
        plot.tag = element_text(size = 11, face = "bold", hjust = 0, vjust = 1),
        plot.tag.location = "plot", plot.tag.position = c(0.004, 0.998),
        plot.background = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(4, 6, 4, 4))
theme_map <- theme_q1 + theme(axis.line = element_blank(), axis.ticks = element_blank(),
                              axis.title = element_blank(), axis.text = element_text(size = 6.5, colour = "grey45"),
                              panel.grid.major = element_line(colour = "grey85", linewidth = 0.2))

# Compose a figure from ggplots placed at npc boxes; write PNG and PDF
componer <- function(nombre, paneles, ancho = 180, alto = 180) {
  dib <- function() { grid.newpage(); grid.rect(gp = gpar(fill = "white", col = NA))
    for (q in paneles) print(q[[1]], vp = viewport(q[[2]], q[[3]], q[[4]], q[[5]], just = c("left", "bottom"))) }
  png(file.path(FIG, paste0(nombre, ".png")), width = ancho, height = alto, units = "mm", res = 300, bg = "white")
  dib(); invisible(dev.off())
  pdf(file.path(FIG, paste0(nombre, ".pdf")), width = ancho / 25.4, height = alto / 25.4, bg = "white",
      useDingbats = FALSE)
  dib(); invisible(dev.off())
  # Embed the fonts (journal requirement) when Ghostscript is on the PATH
  gs <- Sys.getenv("R_GSCMD", Sys.which("gs"))
  if (nzchar(gs)) { f <- file.path(FIG, paste0(nombre, ".pdf"))
    embedFonts(f, outfile = f, options = "-dPDFSETTINGS=/prepress -dAutoFilterColorImages=false -dColorImageFilter=/FlateEncode") }
  cat("written:", nombre, "(.png, .pdf)\n")
}

# ---- Shared spatial data ----------------------------------------------
g    <- rast(file.path(PRO, "grilla_2km.tif"))
CRSG <- st_crs(crs(g))
peru <- st_transform(st_as_sf(unwrap(readRDS(file.path(RUTA, "datos/crudos/gadm/gadm41_PER_0_pk.rds")))), CRSG)
deps <- st_transform(st_as_sf(unwrap(readRDS(file.path(RUTA, "datos/crudos/gadm/gadm41_PER_1_pk.rds")))), CRSG)
bb   <- st_bbox(peru)
XL <- c(bb[["xmin"]] - 15e3, bb[["xmax"]] + 15e3); YL <- c(bb[["ymin"]] - 15e3, bb[["ymax"]] + 15e3)
tierra <- which(!is.na(values(g$tierra)) & values(g$tierra) == 1)
rdf <- function(cells, v, nm = "v") { d <- as.data.table(xyFromCell(g, cells)); d[, (nm) := v]; d }
pct_rank <- function(v) 100 * (frank(v, ties.method = "average") - 0.5) / length(v)

# Scale bar (metres, projected grid) and north arrow, lower-right corner
barra <- function(km = 200, x0 = XL[1] + 50e3, y0 = YL[1] + 50e3) {
  s <- km * 1e3 / 2
  list(annotate("rect", xmin = x0 + c(0, s), xmax = x0 + c(s, 2 * s), ymin = y0, ymax = y0 + 14e3,
                fill = c("grey20", "white"), colour = "grey20", linewidth = 0.25),
       annotate("text", x = x0 + c(0, 2 * s), y = y0 + 40e3, label = c("0", paste(km, "km")),
                size = 2.3, colour = "grey20"))
}
norte <- function(x = XL[1] + 60e3, y = YL[2] - 190e3, h = 70e3) list(
  annotate("polygon", x = c(x, x - h * 0.3, x, x + h * 0.3), y = c(y + h, y, y + h * 0.28, y),
           fill = "grey20", colour = NA),
  annotate("text", x = x, y = y + h * 1.3, label = "N", size = 2.5, fontface = "bold", colour = "grey20"))
mapa <- function(...) list(...,
  geom_sf(data = deps, fill = NA, colour = "white", linewidth = 0.18, alpha = 0.9),
  geom_sf(data = peru, fill = NA, colour = "grey15", linewidth = 0.35),
  barra(), norte(),
  coord_sf(crs = CRSG, datum = st_crs(4326), xlim = XL, ylim = YL, expand = FALSE),
  scale_x_continuous(breaks = c(-80, -75, -70)), scale_y_continuous(breaks = c(-15, -10, -5, 0)),
  theme_map)

leg_bottom <- theme(legend.position = "bottom", legend.justification = "center", legend.direction = "horizontal",
                    legend.title.position = "top", legend.title = element_text(size = 7.2, hjust = 0.5),
                    legend.key.width = unit(9, "mm"), legend.key.height = unit(2.4, "mm"),
                    legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"))
leg_cat <- theme(legend.position = "bottom", legend.direction = "vertical", legend.box = "horizontal",
                 legend.justification = "center", legend.title.position = "top",
                 legend.title = element_text(size = 7.2, face = "bold"), legend.key.size = unit(3, "mm"),
                 legend.spacing.x = unit(1, "mm"), legend.box.spacing = unit(1, "mm"),
                 legend.margin = margin(0, 4, 0, 4), legend.text = element_text(size = 6.8))

# Modelling table: presence cells used for fitting (unit rule applied)
tm <- fread(file.path(PRO, "tabla_modelado.csv"),
            select = c("celda", "pres", "pres_mes", "unidad_no_fosilifera", "dist_vias_km", "fold"))
tm[, fit := pres == 1 & !unidad_no_fosilifera]
tm[, fit_mes := pres_mes == 1 & !unidad_no_fosilifera]
pres <- tm[fit == TRUE]
cat("presence cells for fitting:", nrow(pres), "| Mesozoic:", sum(tm$fit_mes), "\n")

# ============================================================
# Figure 1. Study area, inventory and sampling bias
# ============================================================
geo <- rast(file.path(PRO, "covar_geologia_2km.tif"))$fuente_geol
fu  <- rdf(tierra, values(geo)[tierra], "fuente")[!is.na(fuente)]
fu[, fuente := factor(fuente, 1:2, c("1:50 000 (58.7 % of cells)", "1:100 000 (41.1 %)"))]
cat("geology source shares (%):", round(100 * prop.table(table(fu$fuente)), 1), "\n")

# Very soft hillshade from the SRTM DEM resampled to the grid
el <- project(rast(file.path(RUTA, "datos/crudos/elevation/PER_elv_msk.tif")), g, method = "bilinear")
hs <- shade(terrain(el, "slope", unit = "radians"), terrain(el, "aspect", unit = "radians"), 40, 315)
hsd <- rdf(tierra, values(hs)[tierra], "hs")[!is.na(hs)]

vias <- st_read(file.path(RUTA, "datos/crudos/osm/PER_highways.gpkg"), quiet = TRUE)
vias <- st_transform(vias[vias$highway %in% c("motorway", "trunk", "primary"), ], CRSG)

pts <- rdf(pres$celda, ifelse(tm[fit == TRUE]$fit_mes, "Mesozoic (127)", "Other (465)"), "tipo")
pts[, tipo := factor(tipo, c("Other (465)", "Mesozoic (127)"))]
setorder(pts, tipo)

p1a <- ggplot() +
  geom_raster(data = fu, aes(x, y, fill = fuente)) +
  scale_fill_manual(values = c("#CFE2DE", "#EFE3C8"), name = "Geological base map") +
  geom_raster(data = hsd, aes(x, y, alpha = 1 - hs), fill = "black", show.legend = FALSE) +
  scale_alpha(range = c(0, 0.22)) +
  geom_sf(data = vias, aes(linetype = "Main road (OSM)"), colour = "grey35", linewidth = 0.22) +
  geom_point(data = pts, aes(x, y, colour = tipo, size = tipo), alpha = 0.9, stroke = 0) +
  scale_linetype_manual(values = "solid", name = "Roads") +
  scale_colour_manual(values = c(C[["burnt"]], C[["navy"]]), name = "Presence cells (2 km)") +
  scale_size_manual(values = c(0.8, 1.25), name = "Presence cells (2 km)") +
  guides(fill = guide_legend(order = 1), linetype = guide_legend(order = 3, override.aes = list(linewidth = 0.6)),
         colour = guide_legend(order = 2, override.aes = list(size = 2)), size = guide_legend(order = 2)) +
  mapa() + labs(tag = "A", title = "      Inventory on the geological base maps") + leg_cat

# B: cumulative distribution of distance to roads
dd <- rbind(data.table(grupo = "All land cells", d = tm$dist_vias_km),
            data.table(grupo = "Presence cells", d = pres$dist_vias_km),
            data.table(grupo = "Mesozoic presence cells", d = tm[fit_mes == TRUE]$dist_vias_km))
dd[, grupo := factor(grupo, c("Presence cells", "Mesozoic presence cells", "All land cells"))]
med <- dd[, .(m = median(d), n = .N), by = grupo]
cat("median distance to roads (km):\n"); print(med)
GCOL <- c("Presence cells" = C[["burnt"]], "Mesozoic presence cells" = C[["navy"]], "All land cells" = C[["slate"]])
med[, lab := sprintf("%s: %.1f km", c("Presence cells", "Mesozoic cells", "All land cells")[as.integer(grupo)], m)]
med[, `:=`(lx = 255, ly = c(0.36, 0.25, 0.14)[as.integer(grupo)])]
p1b <- ggplot(dd, aes(d, colour = grupo)) +
  geom_hline(yintercept = 0.5, colour = "grey75", linewidth = 0.3, linetype = "dotted") +
  geom_segment(data = med, aes(x = m, xend = m, y = 0, yend = 0.5), linetype = "dashed", linewidth = 0.3) +
  stat_ecdf(linewidth = 0.7, pad = FALSE) +
  geom_point(data = med, aes(x = m, y = 0.5), size = 1.4) +
  geom_text(data = med, aes(x = lx, y = ly, label = lab), hjust = 1, size = 2.4, fontface = "bold", show.legend = FALSE) +
  annotate("text", x = 255, y = 0.465, label = "Median distance", hjust = 1, size = 2.4, colour = "grey30") +
  scale_colour_manual(values = GCOL, guide = "none") +
  scale_x_continuous(trans = "log1p", breaks = c(0, 1, 2, 5, 10, 20, 50, 100, 200), expand = c(0.01, 0)) +
  scale_y_continuous(labels = function(x) paste0(100 * x, "%"), expand = c(0.01, 0)) +
  coord_cartesian(xlim = c(0, 260)) +
  labs(tag = "B", title = "      Fossil cells sit next to roads",
       x = "Distance to the nearest road (km, log scale)", y = "Cumulative share of cells") + theme_q1

# C: occurrences by era and source
oc <- fread(file.path(PRO, "ocurrencias_final_con_cuaternario.csv"), select = c("fuente", "era", "es_cuaternario"))
oc[, clase := fcase(es_cuaternario == TRUE, "Quaternary", era == "Cenozoico", "Cenozoic (pre-Quaternary)",
                    era == "Mesozoico", "Mesozoic", era == "Paleozoico", "Paleozoic or older", default = "No age")]
ce <- oc[, .N, by = .(clase, fuente)]
ce[, clase := factor(clase, rev(c("Cenozoic (pre-Quaternary)", "Quaternary", "Mesozoic", "Paleozoic or older", "No age")))]
ce[, fuente := factor(fuente, c("GBIF", "PBDB"))]
tot <- ce[, .(N = sum(N)), by = clase]
tot[, lab := ifelse(clase == "Quaternary", paste0(format(N, big.mark = " "), " (excluded)"),
                    format(N, big.mark = " "))]
cat("occurrences by era:\n"); print(dcast(ce, clase ~ fuente, value.var = "N")); cat("total", sum(ce$N), "\n")
p1c <- ggplot(ce, aes(N, clase, fill = fuente)) +
  geom_col(aes(alpha = clase == "Quaternary"), width = 0.68) +
  geom_text(data = tot, aes(N, clase, label = lab), inherit.aes = FALSE, hjust = -0.06, size = 2.4, colour = "grey15") +
  scale_alpha_manual(values = c(`FALSE` = 1, `TRUE` = 0.4), guide = "none") +
  scale_fill_manual(values = c(PBDB = C[["navy"]], GBIF = C[["teal"]]), name = NULL, breaks = c("PBDB", "GBIF")) +
  scale_x_continuous(expand = c(0, 0), limits = c(0, 9800), breaks = seq(0, 6000, 2000),
                     labels = function(x) format(x, big.mark = " ")) +
  labs(tag = "C", title = sprintf("      %s occurrences by era and source", format(sum(ce$N), big.mark = " ")),
       x = "Occurrences", y = NULL) + theme_q1 +
  theme(panel.grid.major.y = element_blank(), axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        legend.position = "inside", legend.position.inside = c(0.98, 0.04), legend.justification = c(1, 0),
        legend.direction = "horizontal")

componer("fig1_study_area_bias", list(
  list(p1a, 0.00, 0.00, 0.56, 1.00),
  list(p1b, 0.57, 0.50, 0.43, 0.50),
  list(p1c, 0.57, 0.00, 0.43, 0.48)), alto = 150)

# ============================================================
# Figure 2. Mechanism, Peru and simulation for neutralisation invariance
# ============================================================
# A: exact schematic. Additive: s = g(G) + h(A); interaction: s = g(G) + b(G) h(A)
Ax <- seq(0, 30, length.out = 200); h <- function(a) -1.2 * log1p(a / 2)
gG <- c(2, 1, 0); bG <- c(1.8, 1.0, 0.2); sitios <- paste("Site", 1:3)
esq <- rbind(
  data.table(forma = "Additive link:  g(G) + h(A)", sitio = rep(sitios, each = 200), A = Ax,
             s = rep(gG, each = 200) + h(Ax)),
  data.table(forma = "Interaction:  f(G, A)", sitio = rep(sitios, each = 200), A = Ax,
             s = rep(gG, each = 200) + rep(bG, each = 200) * h(Ax)))
cs <- c(0.5, 22)
pun <- esq[, .(A = cs, s = approx(A, s, cs)$y), by = .(forma, sitio)]
pun[, rk := frank(-s), by = .(forma, A)]
SCOL <- setNames(c(C[["navy"]], C[["teal"]], C[["gold"]]), sitios)
fin <- esq[A == max(A)]
lab_c <- data.table(A = cs, lab = c("c[1]", "c[2]"))
msg <- data.table(forma = unique(esq$forma), lab = c("Parallel curves: same ranking for every c",
                                                     "Curves cross: ranking depends on c"))
p2a <- ggplot(esq, aes(A, s, colour = sitio)) +
  geom_vline(xintercept = cs, linetype = "dashed", colour = "grey60", linewidth = 0.3) +
  geom_text(data = lab_c, aes(A, Inf, label = lab), parse = TRUE, inherit.aes = FALSE, vjust = 1.2, hjust = 1.3,
            size = TXT, colour = "grey30") +
  geom_line(linewidth = 0.8) +
  geom_point(data = pun, size = 4.2, colour = "white") +
  geom_point(data = pun, size = 4.2, shape = 21, fill = "white", stroke = 0.7) +
  geom_text(data = pun, aes(label = rk), size = 2.4, fontface = "bold", show.legend = FALSE) +
  geom_text(data = fin, aes(label = sitio), hjust = -0.15, size = TXT, show.legend = FALSE) +
  geom_label(data = msg, aes(x = 1.5, y = -4.5, label = lab), inherit.aes = FALSE, hjust = 0, vjust = 0,
             size = TXT, linewidth = 0, fill = alpha("grey96", 0.9), colour = "grey15") +
  facet_wrap(~forma) +
  scale_colour_manual(values = SCOL, guide = "none") +
  scale_x_continuous(limits = c(0, 36), breaks = seq(0, 30, 10)) + coord_cartesian(ylim = c(-4.6, 2.6)) +
  labs(tag = "A", title = "      Fixing access A at a constant c ranks sites by geology G if A enters additively",
       x = "Access covariate A (e.g. distance to roads, km)", y = "Score (logit)") + theme_q1 +
  theme(panel.spacing = unit(6, "mm"))

# B: Peru, overlap of top sets and validated AUC across the five constants
MODS <- c("MaxEnt" = "MaxEnt", "XGBoost libre" = "Unconstrained XGBoost", "XGBoost restringido" = "Constrained XGBoost")
CONST <- c("cero", "p25", "p50", "p75", "terr")
inv_nac <- fread(file.path(TAB, "tabla_30_aditivo_mapa_nacional.csv"))[,
  .(top1 = mean(top1_min_constantes), top10 = mean(top10_min_constantes)), by = modelo]
inv_mes <- fread(file.path(TAB, "tabla_32d_mesozoico_invariancia_mapa.csv"))[,
  .(modelo, top1 = top1_min_constantes, top10 = top10_min_constantes)]
ov <- rbind(inv_nac[, estrato := "National (592 cells)"], inv_mes[, estrato := "Mesozoic (127 cells)"])
ov <- melt(ov, id.vars = c("modelo", "estrato"), variable.name = "umbral", value.name = "solape")
ov[, `:=`(modelo = factor(MODS[modelo], rev(MODS)), estrato = factor(estrato, c("National (592 cells)", "Mesozoic (127 cells)")),
          umbral = factor(umbral, c("top1", "top10"), c("Top 1 %", "Top 10 %")))]
cat("Peru overlap across constants:\n"); print(ov)
p2b1 <- ggplot(ov, aes(solape, modelo, colour = umbral)) +
  geom_vline(xintercept = 100, colour = "grey80", linewidth = 0.3) +
  geom_line(aes(group = modelo), colour = "grey80", linewidth = 0.8) +
  geom_point(size = 2.4) +
  geom_text(data = ov[solape < 99.99], aes(label = sprintf("%.1f", solape), vjust = ifelse(umbral == "Top 1 %", -1.0, 2.0)), size = 2.4,
            show.legend = FALSE) +
  geom_text(data = ov[solape >= 99.99 & umbral == "Top 1 %"], aes(label = "100 (both)"), hjust = 1.25, size = 2.4,
            colour = "grey30") +
  facet_wrap(~estrato, ncol = 1) +
  scale_colour_manual(values = c("Top 1 %" = C[["burnt"]], "Top 10 %" = C[["sky"]]), name = NULL) +
  scale_x_continuous(limits = c(0, 104), breaks = seq(0, 100, 25)) +
  scale_y_discrete(expand = expansion(add = c(0.5, 0.9))) + coord_cartesian(clip = "off") +
  labs(tag = "B", title = "      Peru: map agreement across five constants",
       x = "Minimum overlap of the top set (%)", y = NULL) + theme_q1 +
  theme(legend.position = "top", legend.justification = "left", legend.margin = margin(0, 0, 0, 0),
        panel.grid.major.y = element_blank())

auc_nac <- fread(file.path(TAB, "tabla_30_aditivo_resumen.csv"))[proyeccion %in% c(CONST, "marginal"),
  .(modelo, proyeccion, AUC, estrato = "National (592 cells)")]
auc_mes <- fread(file.path(TAB, "tabla_32d_mesozoico_incertidumbre.csv"))[metrica == "AUC" &
  proyeccion %in% c(CONST, "marginal") & modelo %in% names(MODS), .(modelo, proyeccion, AUC = media, estrato = "Mesozoic (127 cells)")]
au <- rbind(auc_nac, auc_mes)
au[, `:=`(modelo = factor(MODS[modelo], rev(MODS)), estrato = factor(estrato, levels(ov$estrato)),
          tipo = ifelse(proyeccion == "marginal", "Marginal average", "Fixed constant"))]
rg <- au[tipo == "Fixed constant", .(lo = min(AUC), hi = max(AUC)), by = .(modelo, estrato)]
cat("AUC range across constants:\n"); print(rg[, r := hi - lo])
p2b2 <- ggplot(au, aes(AUC, modelo)) +
  geom_segment(data = rg, aes(x = lo, xend = hi, y = modelo, yend = modelo, colour = modelo),
               linewidth = 2.6, alpha = 0.25, lineend = "round") +
  geom_point(data = au[tipo == "Fixed constant"], aes(colour = modelo), size = 1.5, alpha = 0.9) +
  geom_point(data = au[tipo == "Marginal average"], shape = 23, size = 2.2, fill = "white", colour = "grey10", stroke = 0.5) +
  geom_text(data = rg, aes(x = hi, y = modelo, label = sprintf("range %.3f", r)), hjust = -0.2, size = 2.4,
            colour = "grey25") +
  facet_wrap(~estrato, ncol = 1) +
  scale_colour_manual(values = MOD_COL, guide = "none") +
  scale_x_continuous(limits = c(0.60, 0.86), breaks = seq(0.60, 0.80, 0.05)) +
  scale_y_discrete(expand = expansion(add = 0.7), labels = NULL) +
  labs(title = " ", subtitle = "dots: five constants; open diamond: marginal average",
       x = "Spatial-block AUC of the neutralised map", y = NULL) + theme_q1 +
  theme(panel.grid.major.y = element_blank(), axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        plot.subtitle = element_text(margin = margin(0, 0, 6, 0)))

# C: simulation, overlap between constants per run
iv <- fread(file.path(TAB, "simulacion_invariancia.csv"))
ivl <- melt(iv, id.vars = c("id", "modelo", "rep", "sesgo"), measure.vars = c("top1_min", "top10_min"),
            variable.name = "umbral", value.name = "solape")
ivl[, `:=`(sesgo = factor(sesgo, c("nulo", "medio", "fuerte"), c("None", "Medium", "Strong")),
           umbral = factor(umbral, c("top1_min", "top10_min"), c("Top 1 %", "Top 10 %")))]
ms <- ivl[, .(m = mean(solape), mn = min(solape), n = .N), by = .(modelo, sesgo, umbral)]
cat("simulation overlap:\n"); print(dcast(ms, modelo + umbral ~ sesgo, value.var = "m"))
cat("min overlap unconstrained top1:", min(ivl[modelo == "xgb_libre" & umbral == "Top 1 %"]$solape), "\n")
cat("constrained/additive runs with 100 % top1:", ivl[modelo != "xgb_libre" & umbral == "Top 1 %", sum(solape >= 99.999)],
    "of", ivl[modelo != "xgb_libre" & umbral == "Top 1 %", .N], "\n")
fl <- ivl[modelo == "xgb_libre"]; mfl <- ms[modelo == "xgb_libre"]
p2c <- ggplot(fl, aes(sesgo, solape)) +
  geom_hline(yintercept = 100, colour = C[["navy"]], linewidth = 0.8) +
  geom_violin(fill = C[["burnt"]], colour = NA, alpha = 0.28, width = 0.85, scale = "width") +
  annotate("text", x = 0.5, y = 104.5, label = "Constrained XGBoost and additive model: 100 % in all 2 700 runs",
           hjust = 0, size = 2.4, colour = C[["navy"]], fontface = "bold") +
  geom_jitter(width = 0.13, height = 0, size = 0.25, alpha = 0.25, colour = C[["burnt"]], stroke = 0) +
  geom_point(data = mfl, aes(y = m), size = 2.2, colour = C[["ink"]]) +
  geom_text(data = mfl, aes(y = m, label = sprintf("%.1f", m)), hjust = -0.45, size = 2.4, colour = C[["ink"]]) +
  facet_wrap(~umbral) +
  scale_y_continuous(limits = c(0, 108), breaks = seq(0, 100, 25)) +
  labs(tag = "C", title = "      Simulation: unconstrained XGBoost maps change with the constant even without bias",
       subtitle = "1 350 runs (450 per bias level); violin and dots: unconstrained XGBoost; black dot: mean",
       x = "Strength of the access bias", y = "Minimum overlap between\nthree constants (%)") + theme_q1 +
  theme(panel.spacing = unit(6, "mm"))

componer("fig2_invariance_mechanism", list(
  list(p2a,  0.00, 0.69, 1.00, 0.31),
  list(p2b1, 0.00, 0.36, 0.55, 0.33),
  list(p2b2, 0.55, 0.36, 0.45, 0.33),
  list(p2c,  0.00, 0.00, 1.00, 0.36)), alto = 185)

# ============================================================
# Figure 3. Biased spatial-block AUC selects the worse map
# ============================================================
S <- fread(file.path(TAB, "simulacion_corridas.csv"))
nv_s <- function(x) factor(x, c("nulo", "medio", "fuerte"), c("No bias", "Medium bias", "Strong bias"))
nv_r <- function(x) factor(x, c("independiente", "correlacionada", "adverso"),
                           c("Independent", "Correlated", "Adverse (access is real signal)"))
MET <- c(xgb_obs = "Unconstrained XGBoost, observed access", xgb_rest_neu = "Constrained XGBoost, neutralised")
# A: every simulated run as one point. x = advantage of the unconstrained map by the true AUC,
#    y = the same advantage by the biased spatial-block AUC. In the shaded quadrants the two AUCs
#    prefer different maps; the cloud moves into the upper-left one as the bias grows.
dA <- dcast(S[metodo %in% names(MET)], sesgo + relacion + n + rep ~ metodo, value.var = c("auc_verdadero", "auc_sesgado"))
dA <- dA[, .(sesgo = nv_s(sesgo), relacion = nv_r(relacion),
             x = auc_verdadero_xgb_obs - auc_verdadero_xgb_rest_neu,
             y = auc_sesgado_xgb_obs - auc_sesgado_xgb_rest_neu)][!is.na(x) & !is.na(y)]
REL_COL <- setNames(c("#008FA3", "#C97A0A", "#7A4FB5"), levels(dA$relacion))   # validated categorical palette
mA <- dA[, .(x = mean(x), y = mean(y)), by = .(sesgo, relacion)]
pcA <- dA[, .(pct = 100 * mean((x > 0) != (y > 0)), k = sum((x > 0) != (y > 0)), n = .N), by = .(sesgo, relacion)]
cat("runs where the two AUCs prefer different maps:\n"); print(pcA[order(sesgo, relacion)])
zA <- dA[sesgo != "No bias" & relacion != "Adverse (access is real signal)"]
cat(sprintf("medium+strong non-adverse: %d/%d = %.1f %%\n", sum((zA$x > 0) != (zA$y > 0)), nrow(zA),
            100 * mean((zA$x > 0) != (zA$y > 0))))
XL3 <- c(-0.09, 0.09); YL3 <- c(-0.06, 0.26)
pcA[, `:=`(lx = XL3[1] + 0.005, ly = YL3[2] - 0.012 - 0.021 * (as.integer(relacion) - 1),
           txt = sprintf("%s  %.0f %%", c("Independent", "Correlated", "Adverse")[as.integer(relacion)], pct))]
p3a <- ggplot(dA, aes(x, y)) +
  annotate("rect", xmin = -Inf, xmax = 0, ymin = 0, ymax = Inf, fill = "#F6E3DC") +
  annotate("rect", xmin = 0, xmax = Inf, ymin = -Inf, ymax = 0, fill = "#F6E3DC") +
  geom_abline(slope = 1, intercept = 0, colour = "grey60", linewidth = 0.3, linetype = "22") +
  geom_hline(yintercept = 0, colour = "grey35", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey35", linewidth = 0.3) +
  geom_point(aes(colour = relacion), size = 0.55, alpha = 0.4, stroke = 0) +
  geom_point(data = mA, aes(fill = relacion), shape = 21, size = 2.8, colour = "white", stroke = 0.9, show.legend = FALSE) +
  geom_text(data = pcA, aes(lx, ly, label = txt, colour = relacion), hjust = 0, size = 2.4, fontface = "bold",
            show.legend = FALSE) +
  facet_grid(. ~ sesgo) +
  scale_colour_manual(values = REL_COL, name = "Access-truth relation") +
  scale_fill_manual(values = REL_COL) +
  scale_x_continuous(limits = XL3, breaks = c(-0.05, 0, 0.05), labels = c("-0.05", "0", "+0.05"), expand = c(0, 0)) +
  scale_y_continuous(limits = YL3, breaks = seq(0, 0.2, 0.1), labels = c("0", "+0.10", "+0.20"), expand = c(0, 0)) +
  guides(colour = guide_legend(override.aes = list(size = 2.2, alpha = 1))) +
  labs(tag = "A", title = "      Simulation: every run, judged by the true and by the biased AUC",
       subtitle = paste0("One point per run (150 per scenario), large points are means. Shaded: the two AUCs prefer different maps;\n",
                         "percentages give the share of runs there. Dashed line: equal differences"),
       x = "True AUC: observational unconstrained minus neutralised constrained XGBoost",
       y = "Biased spatial-block AUC: observational\nunconstrained minus neutralised constrained XGBoost") + theme_q1 +
  theme(legend.position = "top", legend.justification = "left", legend.margin = margin(0, 0, 0, 0),
        panel.spacing = unit(4, "mm"), panel.grid.major = element_blank(),
        panel.border = element_rect(fill = NA, colour = "grey88", linewidth = 0.3))

# B: share of runs where the biased AUC picks the map with lower rho_verdad
w <- dcast(S[metodo %in% names(MET)], sesgo + relacion + n + rep ~ metodo, value.var = c("auc_sesgado", "rho_verdad"))
w <- w[auc_sesgado_xgb_obs != auc_sesgado_xgb_rest_neu & rho_verdad_xgb_obs != rho_verdad_xgb_rest_neu]
w[, error := (auc_sesgado_xgb_obs > auc_sesgado_xgb_rest_neu) != (rho_verdad_xgb_obs > rho_verdad_xgb_rest_neu)]
er <- w[, .(pct = 100 * mean(error), k = sum(error), n = .N), by = .(sesgo, relacion)]
zi <- w[sesgo %in% c("medio", "fuerte") & relacion != "adverso"]
cat(sprintf("deception, medium+strong non-adverse: %d/%d = %.1f %%\n", sum(zi$error), nrow(zi), 100 * mean(zi$error)))
print(er)
er[, `:=`(sesgo = nv_s(sesgo), relacion = nv_r(relacion))]
er[, relacion := factor(relacion, levels(relacion), c("Indep.", "Correl.", "Adverse"))]
p3b <- ggplot(er, aes(relacion, sesgo, fill = pct)) +
  geom_tile(colour = "white", linewidth = 1.2) +
  geom_text(aes(label = sprintf("%.0f %%", pct), colour = pct > 30), size = 2.9, fontface = "bold", show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey15")) +
  scale_fill_gradientn(colours = rev(hcl.colors(9, "Rocket"))[2:9], limits = c(0, 100), breaks = c(0, 50, 100),
                       name = "Wrong\nchoice (%)") +
  labs(tag = "B", title = "      Biased AUC picks the worse map",
       subtitle = sprintf("Medium + strong bias, non-adverse:\n%d of %d runs (%.1f %%)", sum(zi$error), nrow(zi), 100 * mean(zi$error)),
       x = "Access-truth relation", y = NULL) + theme_q1 +
  theme(panel.grid.major = element_blank(), axis.line = element_blank(), axis.ticks = element_blank(),
        legend.key.height = unit(5, "mm"), legend.key.width = unit(2.5, "mm"))

# C: Peru, AUC penalty of neutralising under matched evaluation designs
pe <- fread(file.path(TAB, "tabla_31_penalizacion_neutralizar.csv"))
pe[, dis := factor(metrica, rev(c("AUC_estandar", "AUC_bandas_vias", "AUC_calibre_vias", "AUC_calibre_vias_poblados")),
                   rev(c("Standard spatial blocks", "Road-distance bands", "Matched on road distance",
                         "Matched on roads + settlements")))]
pe[, k := sub("/25", "", pliegues_neu_mayor)]
print(pe)
p3c <- ggplot(pe, aes(dif_neu_menos_obs, dis)) +
  geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.35) +
  geom_col(aes(fill = metrica == "AUC_estandar"), width = 0.6) +
  geom_errorbar(aes(xmin = dif_neu_menos_obs - sd, xmax = pmin(dif_neu_menos_obs + sd, 0.012)),
                width = 0.18, linewidth = 0.3, colour = "grey30", orientation = "y") +
  geom_text(aes(x = 0.004, label = sprintf("%+.3f", dif_neu_menos_obs)), hjust = 0, size = 2.5, fontface = "bold",
            colour = "grey15") +
  geom_text(aes(x = 0.036, label = paste0(k, "/25")), hjust = 0, size = 2.4, colour = "grey30") +
  annotate("text", x = 0.036, y = 4.55, label = "folds with\nneu. > obs.", hjust = 0, size = 2.2, colour = "grey30",
           lineheight = 0.85) +
  scale_fill_manual(values = c(`TRUE` = C[["burnt"]], `FALSE` = C[["sky"]]), guide = "none") +
  scale_x_continuous(limits = c(-0.14, 0.062), breaks = c(-0.12, -0.08, -0.04, 0)) +
  scale_y_discrete(expand = expansion(add = c(0.6, 1.0))) +
  labs(tag = "C", title = "      Peru: most of the AUC penalty is tied to road distance",
       subtitle = "Neutralised minus observational XGBoost, 25 folds (mean \u00B1 SD)",
       x = expression(Delta * " AUC (neutralised - observational)"), y = NULL) + theme_q1 +
  theme(panel.grid.major.y = element_blank(), axis.line.y = element_blank(), axis.ticks.y = element_blank())

componer("fig3_auc_trap_simulation_peru", list(
  list(p3a, 0.00, 0.40, 1.00, 0.60),
  list(p3b, 0.00, 0.00, 0.40, 0.40),
  list(p3c, 0.41, 0.00, 0.59, 0.40)), alto = 175)

# ============================================================
# Figure 4. National prospectivity, rank shift and model comparison
# ============================================================
# Map shown: final national XGBoost of script 10 (unconstrained, random background),
# access fixed at the median of the presences; the operational map behind the priority sets.
rn <- rast(file.path(PRO, "prospectividad_nacional.tif"))
obs <- values(rn$prospectividad)[tierra]; neu <- values(rn$prospectividad_sin_sesgo)[tierra]
ok <- !is.na(obs) & !is.na(neu)
pr_obs <- pct_rank(obs[ok]); pr_neu <- pct_rank(neu[ok])
m4 <- rdf(tierra[ok], pr_neu, "pr")[, shift := pr_neu - pr_obs]
dec_o <- pr_obs >= 90; dec_n <- pr_neu >= 90
turn <- 100 * (1 - sum(dec_o & dec_n) / sum(dec_n))
rho_o <- cor(obs[ok], tm[match(tierra[ok], celda)]$dist_vias_km, method = "spearman")
rho_n <- cor(neu[ok], tm[match(tierra[ok], celda)]$dist_vias_km, method = "spearman")
cat(sprintf("national map: top-decile turnover %.1f %% | rho roads obs %.3f, neu %.3f\n", turn, rho_o, rho_n))

leg_in <- theme(legend.position = "inside", legend.position.inside = c(0.02, 0.02), legend.justification = c(0, 0),
                legend.direction = "horizontal", legend.title.position = "top",
                legend.key.width = unit(9, "mm"), legend.key.height = unit(2.4, "mm"),
                legend.background = element_rect(fill = alpha("white", 0.85), colour = NA),
                legend.margin = margin(2, 4, 2, 3))
p4a <- ggplot() + geom_raster(data = m4, aes(x, y, fill = pr)) +
  scale_fill_gradientn(colours = viridisLite::magma(256, begin = 0.04, end = 0.98),
                       limits = c(0, 100), breaks = c(0, 25, 50, 75, 90, 100),
                       name = "Percentile rank of the neutralised score") +
  mapa() + leg_bottom + labs(tag = "A", title = "      Prospectivity with access neutralised",
                             subtitle = "Unconstrained XGBoost, access fixed at the presence median")

DIV <- colorRampPalette(c("#163E6B", "#4F7FAF", "#B7CCE0", "#F7F3EA", "#E6B79F", "#C46A4A", "#8E2424"))(256)
p4b <- ggplot() + geom_raster(data = m4, aes(x, y, fill = pmax(pmin(shift, 60), -60))) +
  scale_fill_gradientn(colours = DIV, limits = c(-60, 60), breaks = seq(-60, 60, 30),
                       labels = c("< -60", "-30", "0", "+30", "> +60"),
                       name = "Rank shift, neutralised minus observed (percentile points)") +
  mapa() + leg_bottom + theme(legend.key.width = unit(8, "mm")) +
  labs(tag = "B", title = "      Where priority moves once access is neutralised",
       subtitle = sprintf("Top-decile turnover %.1f %%; rho with roads from %.3f to %.3f",
                          turn, rho_o, rho_n))

cm <- fread(file.path(TAB, "tabla_30_aditivo_resumen.csv"))
cmp <- rbind(cm[proyeccion == "p50", .(modelo = MODS[modelo], tipo = "Neutralised (presence median)", AUC, Boyce, rho_vias)],
             cm[proyeccion == "obs" & modelo == "XGBoost libre", .(modelo = "Unconstrained XGBoost",
                tipo = "Observed access (biased reference)", AUC, Boyce, rho_vias)])
cmp <- melt(cmp, id.vars = c("modelo", "tipo"), variable.name = "met")
cmp[, `:=`(modelo = factor(modelo, rev(MODS)),
           met = factor(met, c("AUC", "Boyce", "rho_vias"),
                        c("AUC (higher = better)", "Boyce index (higher = better)",
                          "Rho with roads")))]
print(dcast(cmp, modelo + tipo ~ met, value.var = "value"))
neu_c <- cmp[tipo != "Observed access (biased reference)"]
ref_c <- cmp[tipo == "Observed access (biased reference)"]
guia <- data.table(met = factor(levels(cmp$met)[3], levels(cmp$met)), x = 0)
p4c <- ggplot(neu_c, aes(value, modelo)) +
  geom_vline(data = guia, aes(xintercept = x), colour = "grey50", linetype = "dashed", linewidth = 0.3) +
  geom_segment(aes(x = ifelse(met == levels(met)[3], 0, -Inf), xend = value, yend = modelo, colour = modelo),
               linewidth = 0.7) +
  geom_point(aes(colour = modelo), size = 2.8) +
  geom_point(data = ref_c, shape = 21, fill = "white", colour = "grey45", size = 2.3, stroke = 0.6,
             position = position_nudge(y = 0.28)) +
  geom_text(aes(label = sprintf("%.3f", value), colour = modelo), vjust = -1.0, size = 2.4, fontface = "bold",
            show.legend = FALSE) +
  facet_wrap(~met, scales = "free_x", nrow = 1) +
  scale_x_continuous(expand = expansion(mult = c(0.12, 0.12))) + coord_cartesian(clip = "off") +
  scale_colour_manual(values = MOD_COL, guide = "none") +
  scale_y_discrete(expand = expansion(add = c(0.5, 0.8))) +
  labs(tag = "C", title = "      Neutralised models, Peru national (25 spatial-block folds)",
       subtitle = "Filled dots: access fixed at the presence median;  open dots: unconstrained XGBoost with observed access",
       x = NULL, y = NULL) + theme_q1 +
  theme(panel.grid.major.y = element_blank(), panel.spacing = unit(5, "mm"),
        axis.text.y = element_text(size = 7.2, face = "bold", colour = rev(MOD_COL)), plot.margin = margin(4, 12, 4, 4))

componer("fig4_peru_prospectivity_shift", list(
  list(p4a, 0.00, 0.30, 0.50, 0.70),
  list(p4b, 0.50, 0.30, 0.50, 0.70),
  list(p4c, 0.00, 0.00, 1.00, 0.29)), alto = 200)

# ============================================================
# Figure 5. Mesozoic prospectivity and national vs Mesozoic priority sets
# ============================================================
rm_ <- rast(file.path(PRO, "prospectividad_mesozoico.tif"))
mz <- values(rm_$prospectividad_sin_sesgo)[tierra]; okm <- !is.na(mz)
m5 <- rdf(tierra[okm], pct_rank(mz[okm]), "pr")
pm <- rdf(tm[fit_mes == TRUE]$celda, 1, "z")
p5a <- ggplot() + geom_raster(data = m5, aes(x, y, fill = pr)) +
  scale_fill_gradientn(colours = hcl.colors(256, "Mako"), limits = c(0, 100), breaks = c(0, 25, 50, 75, 90, 100),
                       name = "Percentile rank of the neutralised score") +
  geom_point(data = pm, aes(x, y, shape = "Mesozoic presence\ncell (127)"), size = 1.2, fill = C[["gold"]],
             colour = "grey10", stroke = 0.2) +
  scale_shape_manual(values = 21, name = NULL) +
  guides(fill = guide_colourbar(order = 1), shape = guide_legend(order = 2, override.aes = list(size = 1.8))) +
  mapa() + leg_bottom + labs(tag = "A", title = "      Mesozoic model, access neutralised",
                             subtitle = "Unconstrained XGBoost, target-group background;\naccess fixed at the median of the Mesozoic presences")

rob <- fread(file.path(TAB, "tabla_priorizacion_robusta.csv"))$celda
mes <- fread(file.path(TAB, "tabla_priorizacion_mesozoico.csv"))$celda
nac <- fread(file.path(TAB, "tabla_priorizacion_nacional.csv"))$celda
sh_rob <- length(intersect(rob, mes)); sh_nac <- length(intersect(nac, mes))
cat(sprintf("priority sets: robust national %d, national single-projection %d, Mesozoic %d | shared robust-Mesozoic %d, national-Mesozoic %d\n",
            length(rob), length(nac), length(mes), sh_rob, sh_nac))
reg <- fread(file.path(PRO, "region_natural.csv"))
rg5 <- rdf(reg$celda, reg$region, "region")
rg5[, region := factor(region, c("Costa", "Sierra", "Selva"), c("Coast", "Andes (Sierra)", "Amazon (Selva)"))]
sets <- rbind(rdf(rob, "National robust set (2 089 cells)", "set"), rdf(mes, "Mesozoic set (808 cells)", "set"))
sets[, set := factor(set, c("National robust set (2 089 cells)", "Mesozoic set (808 cells)"))]
sh <- rdf(intersect(rob, mes), "shared", "set")
SETCOL <- setNames(c(C[["burnt"]], C[["navy"]]), levels(sets$set))
p5b <- ggplot() +
  geom_raster(data = rg5, aes(x, y, fill = region)) +
  scale_fill_manual(values = c("#F1E6CF", "#E2E0DB", "#DCE9DC"), name = "Natural region") +
  geom_raster(data = hsd, aes(x, y, alpha = 1 - hs), fill = "black", show.legend = FALSE) +
  scale_alpha(range = c(0, 0.18)) +
  geom_point(data = sets, aes(x, y, colour = set), size = 0.75, alpha = 0.85, stroke = 0) +
  { if (nrow(sh)) list(geom_point(data = sh, aes(x, y), shape = 21, size = 4.5, colour = C[["carmine"]], fill = NA, stroke = 0.8),
                       geom_segment(data = sh, aes(x = x - 60e3, xend = x - 230e3, y = y, yend = y), colour = C[["carmine"]], linewidth = 0.3),
                       geom_text(data = sh, aes(x = x - 240e3, y = y, label = "shared\ncell"), hjust = 1, size = 2.4,
                                 colour = C[["carmine"]], fontface = "bold", lineheight = 0.85)) } +
  scale_colour_manual(values = SETCOL, name = "Priority set") +
  guides(colour = guide_legend(order = 1, override.aes = list(size = 2.2)), fill = guide_legend(order = 2)) +
  mapa() + leg_cat +
  labs(tag = "B", title = "      Two different sets of field targets",
       subtitle = sprintf("Cells shared with the Mesozoic set: %d of %d (robust national set);\n%d of %d (national top set of equal size)",
                          sh_rob, length(mes), sh_nac, length(nac)))

pr5 <- rbind(data.table(celda = rob, set = levels(sets$set)[1]), data.table(celda = mes, set = levels(sets$set)[2]))
pr5 <- merge(pr5, reg, by = "celda")[, .N, by = .(set, region)][, pct := 100 * N / sum(N), by = set]
pr5[, `:=`(set = factor(set, rev(levels(sets$set))),
           region = factor(region, c("Costa", "Sierra", "Selva"), c("Coast", "Andes (Sierra)", "Amazon (Selva)")))]
print(pr5)
p5c <- ggplot(pr5, aes(pct, set, fill = region)) +
  geom_col(width = 0.62, colour = "white", linewidth = 0.4, position = position_stack(reverse = TRUE)) +
  geom_text(data = pr5[pct >= 6], aes(label = sprintf("%.0f %%", pct)), position = position_stack(vjust = 0.5, reverse = TRUE),
            size = 2.5, colour = "grey10") +
  scale_fill_manual(values = c("#E3C98F", "#B9B4AA", "#9CC29C"), name = NULL) +
  scale_x_continuous(expand = c(0, 0), labels = function(x) paste0(x, "%")) +
  labs(tag = "C", title = "      Priority cells by natural region", x = "Share of the priority set", y = NULL) + theme_q1 +
  theme(panel.grid.major.y = element_blank(), axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        legend.position = "top", legend.justification = "left", legend.margin = margin(0, 0, 0, 0),
        axis.text.y = element_text(size = 7.2, face = "bold", colour = rev(SETCOL)), plot.margin = margin(4, 12, 4, 4))

componer("fig5_mesozoic_vs_national", list(
  list(p5a, 0.00, 0.20, 0.50, 0.80),
  list(p5b, 0.50, 0.20, 0.50, 0.80),
  list(p5c, 0.00, 0.00, 1.00, 0.19)), alto = 190)

# ============================================================
# Supplementary Fig. S1. Uncertainty of the national map and spatial folds
# ============================================================
inc <- values(rn$incertidumbre)[tierra]; oki <- !is.na(inc)
mS1 <- rdf(tierra[oki], inc[oki], "sd")
pS1a <- ggplot() + geom_raster(data = mS1, aes(x, y, fill = sd)) +
  scale_fill_gradientn(colours = hcl.colors(256, "Rocket", rev = TRUE), limits = c(0, NA),
                       name = "SD of the five fold models") +
  mapa() + leg_bottom + labs(tag = "A", title = "      Uncertainty of the national map",
                             subtitle = "Partial measure: spread between the five spatial-fold models")
fo <- rdf(tm$celda, factor(tm$fold), "fold")
pS1b <- ggplot() + geom_raster(data = fo, aes(x, y, fill = fold)) +
  scale_fill_manual(values = c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9"), name = "Fold") +
  guides(fill = guide_legend(nrow = 1)) +
  mapa() + theme(legend.position = "bottom", legend.title.position = "left", legend.key.size = unit(3, "mm")) +
  labs(tag = "B", title = "      Spatial validation design",
       subtitle = "172 blocks of 100 km allocated to five folds")
componer("figS1_uncertainty_blocks", list(
  list(pS1a, 0.00, 0.00, 0.50, 1.00),
  list(pS1b, 0.50, 0.00, 0.50, 1.00)), alto = 135)
cat("Done.\n")
