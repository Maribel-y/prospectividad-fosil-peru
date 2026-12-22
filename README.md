# prospectividad-fosil-peru

Code and derived products for national-scale paleontological prospectivity modelling in Peru (2 km grid), with an explicit treatment of sampling bias: when fixing an access covariate to a constant removes the bias from a map, and why standard spatial-block validation prefers the biased map.

Version **1.4.0** · Zenodo concept DOI (always resolves to the latest version): [10.5281/zenodo.22947850](https://doi.org/10.5281/zenodo.22947850) · MIT licence · Authors: Dina Maribel Yana-Yucra (corresponding), Fred Torres-Cruz, Vladimiro Ibañez-Quispe, Richar Andre Vilca-Solorzano and Adderly Mamani-Flores (Universidad Nacional del Altiplano).

Companion manuscript: submitted to *Computers & Geosciences*. The pre-specified simulation protocol is `PROTOCOLO_v5.md`.

## Requirements

- R 4.6.1 and [`renv`](https://rstudio.github.io/renv/); the 70 CRAN packages are pinned in `renv.lock`.
- Python 3 (INGEMMET download scripts), GDAL (`gdal_translate`) and `curl` (Sentinel-2 step).
- Internet access for the download steps, and about 700 MB of disk for `datos/` (not versioned).

```r
renv::restore()        # once, from the project root
```

## Run

From the project root:

```sh
sh reproducir.sh          # whole pipeline, in order, logs in salidas/log_*.log
sh reproducir.sh 07       # resume from step label 07
Rscript tests/test_funciones_criticas.R   # unit tests (needs renv::restore() done); exit status 0 = all pass
```

Every stochastic step fixes its seed inside its script. The simulation (`R/34_simulacion.R`, 27 scenarios x 50 replicates) writes checkpoints in `bloque3_trabajo/` (not versioned) and takes about 22 minutes.

## Quickstart / User guide and tutorial

All commands run from the project root (the folder that holds `R/`, `datos/` and `reproducir.sh`). The scripts find the root by themselves; set `DINOS_RUTA=/path/to/project` only if you call them from elsewhere.

**1. Install the pinned R environment (once).**

```sh
Rscript -e 'install.packages("renv"); renv::restore()'
```

**2. Run the unit tests (about 2 s, no data needed).**

```sh
Rscript tests/test_funciones_criticas.R
```

The script prints one `[PASS]`/`[FAIL]` line per check and ends with `54 passed, 0 failed`; its exit status is 0 only if every check passes.

**3. Reproduce the synthetic simulation (Sect. 2.12 and 3.9; Tables 5-6, Figs. 2C and 3A-B).**

The simulated truth, sampling bias and positional error are generated inside `R/34_simulacion.R`; no fossil occurrence is used. The script does read the real 2 km grid with its covariates, `datos/procesados/tabla_modelado.csv` (written by step `07`), because the simulation is run on the real correlations between access, relief, exposure and geology of Peru. That table is not distributed in this repository (see "Protection of fossil localities"), so build it first with steps `00` to `07` of the pipeline (step 4 below). The PBDB and GBIF files are needed because steps `00`-`01` build the grid together with its presence columns; the simulation itself ignores those columns.

```sh
# quick check: 1 scenario x 2 replicates, prints timing and an estimate for the full run
DINOS_SIM_MODO=banco Rscript R/34_simulacion.R

# full pre-specified run: 27 scenarios x 50 replicates; uses all cores but one by default
# (about 22 min with 11 cores on an Apple M2 Pro); set DINOS_SIM_NUCLEOS=<n> to change it
Rscript R/34_simulacion.R

```

`R/38_simulacion_interaccion.R` adds 600 runs in which the detection bias depends on rock exposure (the bias exponent is multiplied by 0.5 in cells with exposed rock and by 1.5 elsewhere). It was added after the protocol, reuses the code of `R/34_simulacion.R` and writes `salidas/tablas/simulacion_interaccion_corridas.csv`, `_resumen.csv`, `_engano.csv` and `_invariancia.csv` (Table S8).

Outputs: `salidas/tablas/simulacion_corridas.csv`, `simulacion_resumen.csv`, `simulacion_engano_auc.csv`, `simulacion_invariancia.csv`, `bloque3_trabajo/simulacion_engano_por_corrida.csv`. The simulation panels of Figs. 2 and 3 are drawn by `R/36_figuras_cageo_q1.R` together with the Peruvian panels, so that script runs after the whole pipeline (step 4). Per-scenario checkpoints are kept in `bloque3_trabajo/checkpoints/`, so an interrupted full run resumes where it stopped. `R/37_simulacion_auc_emparejado.R` repeats the same runs with the same seeds and adds the distance-matched AUC in every held-out fold (about 16 minutes; checkpoints in `bloque3_trabajo/checkpoints_emparejado/`); it was added after the protocol and writes `simulacion_auc_emparejado_corridas.csv` and `simulacion_auc_emparejado_engano.csv` without touching the other outputs. The shipped `salidas/tablas/simulacion_*.csv` hold the values reported in the manuscript and are overwritten by the full run; keep a copy first (or use `git diff`) to compare your run with them.

**4. Reproduce the whole Peruvian case study.**

Place the PBDB and GBIF extractions in `datos/crudos/` (see "Input data you must provide"), then:

```sh
sh reproducir.sh       # all steps in order; one log per script in salidas/log_*.log
sh reproducir.sh 07    # resume from a step label after an interruption
```

Every table and figure of the manuscript is rewritten in `salidas/`; the table in "Where each manuscript item comes from" maps each item to its script and output file.

## Input data you must provide

`reproducir.sh` downloads geology (INGEMMET/GEOCATMIN), relief, OpenStreetMap, HydroRIVERS, GADM, WorldCover and Sentinel-2 layers. It does **not** download the two occurrence extractions. Place them before step `00`:

| File in `datos/crudos/` | Source | Content |
|---|---|---|
| `pbdb_peru_2026-08-18.csv` | [Paleobiology Database](https://paleobiodb.org) data service | Peru occurrences retrieved 18 August 2026 (needs `occurrence_no`, `lng`, `lat`, `max_ma`, `formation`, `accepted_name`, `class`, `latlng_basis`, `latlng_precision`) |
| `gbif_peru.csv` | [GBIF](https://www.gbif.org) | `basisOfRecord = FOSSIL_SPECIMEN`, `hasCoordinate = true`, country Peru, retrieved 18 August 2026 (Darwin Core columns, including `earliest*`/`latest*` geological-time fields, `coordinateUncertaintyInMeters`, `year`, `datasetKey`) |

Later extractions will differ from the 18 August 2026 cut-off, so the numbers in the manuscript are reproduced exactly only with data retrieved on that date. `salidas/gbif_derived_dataset.csv` and `salidas/gbif_datasets_citados.json` list the GBIF datasets (key, record count, DOI, licence) used.

## Protection of fossil localities

Exact coordinates of fossil localities are not published in this repository, to avoid exposing sites to uncontrolled collecting and because PBDB and GBIF records keep the licence of their source datasets (GBIF: CC0, CC BY or CC BY-NC per dataset).

- Everything under `salidas/` is aggregated to the 2 km analysis grid (cell index and cell-centre coordinates in a projected system) or is a summary statistic. No file carries per-occurrence longitude/latitude.
- `datos/crudos/`, `datos/procesados/` (except the small category dictionaries `dic_*.csv`) and every `ocurrencias_*.csv` are excluded by `.gitignore`.
- Two diagnostic tables are written locally by steps `00` and `00b` with per-record coordinates (`salidas/tablas/auditoria_eras_gbif.csv`, `salidas/tablas/tabla_descartadas_diagnostico.csv`). They are excluded by `.gitignore` and are not in the archive.
- To rebuild the occurrence-level inventory, download the original records from PBDB and GBIF under their terms (previous section) and run the pipeline.

## Repository layout

```
R/                     analysis scripts, in run order (reproducir.sh), plus shared modules
tests/                 unit tests for the three critical modules
salidas/tablas/        derived tables (2 km cells or aggregates)
salidas/figuras/       final figures of the manuscript (English)
datos/procesados/      category dictionaries only (everything else is regenerated)
PROTOCOLO_v5.md        protocol of the pre-specified simulation (criteria fixed before the run)
reproducir.sh          full pipeline
renv.lock, renv/       pinned R environment
```

Shared modules sourced by the scripts: `00_config.R` (project root, projection, boundary), `funciones_era.R` (era and Quaternary flag), `regla_litologia.R` (a-priori non-fossiliferous lithology rule), `funciones_woe.R` (weights of evidence outside the block), `comun_modelado.R` and `comun_bloque2.R` (shared modelling and block-2 helpers).

## Where each manuscript item comes from

Figure and table numbers follow the companion manuscript. Paths are relative to the project root; tables are in `salidas/tablas/`, figures in `salidas/figuras/`.

| Manuscript item | Script(s) in `R/` | Output |
|---|---|---|
| Sect. 2.2 Fossil inventory, census | `00_censo_viabilidad.R`, `00b_revisar_descartados.R`, `00c_recuperar_costeras.R`, `01_grilla_presencias.R`, `funciones_era.R` | `tabla_censo_viabilidad.csv`, `tabla_censo_por_fuente.csv`, `tabla_censo_por_era.csv`, `tabla_censo_definitivo.csv`, `tabla_censo_por_era_definitivo.csv`, `tabla_motivo_era_definitivo.csv`, `tabla_unidad_analisis.csv` |
| GBIF datasets used (Data availability) | `27_gbif_derived_dataset.R` | `salidas/gbif_derived_dataset.csv`, `salidas/gbif_datasets_citados.json` |
| Sect. 2.3 Lithology rule | `regla_litologia.R`, `07_datos_modelado.R` | `regla_no_fosilifera_unidades.csv`, `tabla_presencias_sospechosas.csv`, `tabla_n_presencias.csv` |
| Sect. 2.4, Table 1 (12 covariates) | `02`-`05c`, `33_tabla_covariables.R` | `tabla_12_covariables.csv`, `tabla_cobertura_geologica.csv`, `tabla_cobertura_50k_area_vs_celdas.csv` |
| Sect. 2.5 Weights of evidence | `funciones_woe.R`, `06_modelo_base_geologico.R`, `15_sensibilidad.R` | `tabla_modelo_base.csv`, `woe_unidad.csv`, `woe_era.csv`, `woe_ambiente.csv`, `tabla_estabilidad_woe.csv` |
| Sect. 2.6-2.7 Models, spatial validation | `07_datos_modelado.R`, `08_entrenamiento.R`, `09_hipotesis.R`, `comun_modelado.R` | `tabla_comparacion_modelos.csv`, `tabla_hipotesis.csv`, `tabla_hiperparametros.csv` (static) |
| Table 2 (observational models, 10 seeds x 5 folds) | `14_metricas_revisor.R` | `tabla_comparacion_modelos_rep.csv`, `tabla_metricas_por_pliegue.csv`, `tabla_test_pareado.csv` |
| Table 3 (observational vs neutralised, national) | `30_aditivo_vs_interacciones.R` | `tabla_30_aditivo_resumen.csv`, `tabla_30_aditivo_invariancia.csv`, `tabla_30_aditivo_pliegues.csv`, `tabla_30_aditivo_mapa_nacional.csv` |
| Table 3 (Mesozoic rows) | `32_controles_datos_reales.R` (block d) | `tabla_32d_mesozoico_pliegues.csv`, `tabla_32d_mesozoico_invariancia_mapa.csv`, `tabla_32d_mesozoico_bootstrap.csv`, `tabla_32d_mesozoico_incertidumbre.csv` |
| Table 4 (distance-matched AUC) | `31_auc_emparejado_acceso.R` | `tabla_31_auc_emparejado_resumen.csv`, `tabla_31_penalizacion_neutralizar.csv`, `tabla_31_auc_emparejado_pliegues.csv` |
| Sect. 3.6 Sensitivity controls | `32_controles_datos_reales.R` | `tabla_32a_*.csv` (precision), `tabla_32b_*.csv` (roads, collection year), `tabla_32c_*.csv` (Quaternary) |
| Sect. 3.7 Transfer and ablation | `19_ablacion.R`, `20_validacion_regional.R`, `26_pliegue_debil.R` | `tabla_ablacion*.csv`, `tabla_validacion_regional*.csv`, `tabla_validacion_departamento*.csv`, `tabla_rendimiento_por_pliegue.csv` |
| Sect. 3.9, Tables 5-6 (simulation) | `34_simulacion.R`, `37_simulacion_auc_emparejado.R` | `simulacion_resumen.csv` (Table 5), `simulacion_engano_auc.csv` and `simulacion_auc_emparejado_engano.csv` (Table 6), `simulacion_corridas.csv`, `simulacion_auc_emparejado_corridas.csv`, `simulacion_invariancia.csv` |
| Table S8 (exposure-dependent detection) | `38_simulacion_interaccion.R` | `simulacion_interaccion_resumen.csv`, `simulacion_interaccion_engano.csv`, `simulacion_interaccion_invariancia.csv`, `simulacion_interaccion_corridas.csv` |
| Fig. 1 (study area, inventory and sampling bias) | `36_figuras_cageo_q1.R` (inputs from `01`, `04`, `05b`, `07`) | `fig1_study_area_bias.pdf`, `.png` |
| Fig. 2 (mechanism, Peru and simulation invariance) | `36_figuras_cageo_q1.R` (tables of `30`, `32` block d, `34`) | `fig2_invariance_mechanism.pdf`, `.png` |
| Fig. 3 (biased AUC picks the worse map; Peru matched AUC) | `36_figuras_cageo_q1.R` (tables of `31`, `34`) | `fig3_auc_trap_simulation_peru.pdf`, `.png` |
| Sect. 3.3, Fig. 4 (national map, rank shift, model comparison) | `10_prediccion_final.R`, `21_efecto_sesgo.R`, `30_aditivo_vs_interacciones.R`, `36_figuras_cageo_q1.R` | `fig4_peru_prospectivity_shift.pdf`, `.png`, `tabla_efecto_sesgo.csv`, `tabla_metrica_vs_mapa.csv` (`18_metrica_vs_mapa.R`) |
| Sect. 3.8, Fig. 5 (Mesozoic map and priority sets) | `10_prediccion_final.R`, `16_priorizacion_robusta.R`, `25_dependencia_imputacion.R`, `36_figuras_cageo_q1.R` | `fig5_mesozoic_vs_national.pdf`, `.png`, `tabla_priorizacion_nacional.csv`, `tabla_priorizacion_mesozoico.csv`, `tabla_priorizacion_robusta.csv`, `tabla_dependencia_imputacion.csv` |
| Supplement: Fig. S1 (uncertainty and spatial folds) | `10_prediccion_final.R`, `36_figuras_cageo_q1.R` | `figS1_uncertainty_blocks.pdf`, `.png` |
| Supplement: Fig. S3 (baseline, ROC by fold, importance) | `13_figuras_diagnostico.R`, `17b_figuras_compuestas_en.R` | `comp2_modelo_en.png`, `importancia.csv` |
| Supplement: Fig. S2 (calibration) | `24_calibracion.R` | `figS_calibracion.png`, `tabla_calibracion*.csv` |
| Supplement: block size | `23_tamano_bloque.R` | `tabla_tamano_bloque*.csv` |
| Supplement: localities vs presence cells | `22_localidades_vs_celdas.R` | `tabla_localidades_vs_celdas.csv` |
| Supplement: protocol vs results (Sect. 5.8) | `34_simulacion.R`, `PROTOCOLO_v5.md` | `PROTOCOLO_v5.md` |

## Changes in version 1.4.0

The final national and Mesozoic maps, their uncertainty and the priority sets now come from XGBoost with interaction constraints (`R/10_prediccion_final.R`), so they do not depend on the constant at which access is fixed. Versions up to 1.3.0 used unconstrained XGBoost for these maps. The model comparisons and the simulation are unchanged.

## Tests

`tests/test_funciones_criticas.R` uses base-R assertions only and builds its own synthetic inputs; it reads no project data. It covers:

- `regla_litologia.R`: intrusive units excluded (by name and by dominant 1:50 000 type); metamorphic basement excluded unless the name starts with Grupo, Formación or Miembro; anthropogenic deposits excluded; generic labels (`Sin denominación`, `NN`) judged by name only; sedimentary, volcanic and metasedimentary units accepted.
- `funciones_woe.R`: out-of-block weights equal an exact leave-one-block-out recomputation, do not change when the labels of a cell's own block are altered, are finite (no NaN/Inf), and the function stops when one block holds all presences.
- `funciones_era.R`: era from PBDB `max_ma` and from the GBIF `earliest*`/`latest*` fields (Cenozoico, Mesozoico, Paleozoico, Precambrico, none), Quaternary flag, and contradictory or unreadable fields.

## Known limitations

- The 1:50 000 geological map covers 58.7 % of the grid cells; the rest uses the 1:100 000 map with imputation.
- The INGEMMET palaeontological collection (about 20 000 specimens) is not integrated.
- Scores are relative prioritisation indices, not calibrated probabilities.

## Licence and citation

Code: [MIT](LICENSE). Derived tables and figures follow the terms of their sources: PBDB (CC BY 4.0), GBIF (licence of each dataset), INGEMMET (derived works with attribution), ESA WorldCover (CC BY 4.0), OpenStreetMap (ODbL). GADM boundaries are not redistributed.

Cite as (see `CITATION.cff`):

Yana-Yucra, D. M., Torres-Cruz, F., Ibañez-Quispe, V., Vilca-Solorzano, R. A., & Mamani-Flores, A. (2026). *prospectividad-fosil-peru* (v1.4.0) [Software]. Zenodo. https://doi.org/10.5281/zenodo.25532744
