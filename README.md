# Sampling bias does not only inflate metrics, it moves the map: national-scale palaeontological prospectivity modelling in Peru

[![Status](https://img.shields.io/badge/Status-Manuscript_under_review-7B1FA2?style=flat-square)](#status)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.22947851-1682D4?style=flat-square)](https://doi.org/10.5281/zenodo.22947851)
[![License: MIT](https://img.shields.io/badge/License-MIT-337AB7?style=flat-square)](LICENSE)
[![R](https://img.shields.io/badge/R-4.6.1-276DC3?style=flat-square&logo=r&logoColor=white)](https://www.r-project.org/)
[![renv](https://img.shields.io/badge/Environment-renv_lockfile-4B8BBE?style=flat-square)](renv.lock)
[![Data: PBDB + GBIF](https://img.shields.io/badge/Data-PBDB_%2B_GBIF-0B7A75?style=flat-square)](https://paleobiodb.org/)

Open, reproducible pipeline that builds a national inventory of Peruvian fossil
localities from public databases and models palaeontological prospectivity with
explicit control of sampling bias. Accessibility covariates (roads, populated places,
rivers) are kept in the fit and **neutralised at prediction**, and the effect of that
correction is measured on the map itself, not only on the validation metric.

![Study area and fossil inventory](salidas/figuras/fig_area_estudio_en.png)

## Status

The full pipeline (v1.1.1) produces every number, table and figure of the manuscript,
which is currently under peer review. Inventory cut-off date: 18 August 2026.
Numbers from earlier versions of this repository should not be cited.

## Questions

1. **Metric versus map.** Does neutralising the sampling bias at prediction change
   which areas a field team would visit, and does the validated metric detect it?
2. **Machine learning versus geology.** Do MaxEnt, random forest and gradient boosting
   clearly outperform a mandatory Weights-of-Evidence geological baseline under spatial
   block validation?
3. **Validation optimism.** How much does random cross-validation overestimate
   performance compared with 50-200 km spatial blocks?
4. **Stratification.** Does a model stratified to the Mesozoic prioritise different
   areas from the aggregate model?

## Results at a glance

| | |
|---|---|
| Independent fossil localities / 2 km presence cells | 655 / 699 (of 323,084 land cells) |
| AUC, gradient boosting, 100 km spatial blocks (10 repetitions) | 0.866 (geological baseline 0.759) |
| Optimism of random cross-validation | +0.030 AUC (+0.063 with 200 km blocks) |
| Correlation of the map with distance to roads | −0.60 observational → −0.12 neutralised |
| Top-decile cells that change when the bias is neutralised | 37.9% |
| Validated AUC of the neutralised projection | −0.052, lower in all 50 folds |
| Robust national priority set | 1,991 cells, 7,964 km² (0.62% of Peru) |
| Mesozoic model, gradient boosting AUC | 0.827 (baseline 0.736) |

The validated metric penalises the corrected map because the held-out presences share
the access bias of the training ones. The result holds for blocks of 50 to 200 km.

![Effect of sampling bias on the national map](salidas/figuras/comp3_sesgo_en.png)

Relative prospectivity (bias neutralised) and between-fold variability:

![National products](salidas/figuras/comp4_productos_en.png)

Mesozoic stratum and field prioritisation:

![Prioritisation](salidas/figuras/comp5_priorizacion_en.png)

## Data

| Source | Use | Access |
|---|---|---|
| [Paleobiology Database](https://paleobiodb.org/) | Fossil occurrences (6,933 records) | Public API, CC BY 4.0 |
| [GBIF](https://www.gbif.org/) | Fossil specimens with coordinates (4,465 records, 26 datasets) | `rgbif`, licence of each dataset |
| INGEMMET / [GEOCATMIN](https://geocatmin.ingemmet.gob.pe/arcgis/rest/services) | Geological maps 1:50,000 and 1:100,000 | REST API |
| [ESA WorldCover](https://esa-worldcover.org/) | Sentinel-2 annual NDVI p90 (bare-rock fraction) | CC BY 4.0 |
| SRTM (via `geodata`) | Elevation, slope, roughness | Automatic download |
| OpenStreetMap (via `geodata`) | Roads and populated places | ODbL |
| [HydroRIVERS](https://www.hydrosheds.org/products/hydrorivers) | Major watercourses | Automatic download |
| GADM 4.1 | National boundary | Automatic download, not redistributed |

Source data are **not versioned**: the scripts download them. Only the cleaned
inventory (`datos/procesados/ocurrencias_final.csv`) and the category dictionaries
are included. The GBIF datasets used are listed with their DOIs in
`salidas/gbif_datasets_citados.json`. The INGEMMET palaeontological collection
(~20,000 specimens) is not integrated, because it requires an institutional request.

## Running

Requirements: R ≥ 4.6, Python 3, GDAL (`gdal_translate`) and `curl`.

```r
renv::restore()        # 70 packages pinned in renv.lock
```

```sh
sh reproducir.sh       # whole pipeline, in order (about one hour on a laptop)
sh reproducir.sh 07    # resume from step 07
```

Every stochastic step fixes its seed inside the script. Hyperparameters are in
`salidas/tablas/tabla_hiperparametros.csv`; the order and purpose of each script
are commented in `reproducir.sh`.

| Stage | Scripts |
|---|---|
| Inventory and grid | `00_*` – `01_*` |
| Covariates (relief, Sentinel-2 exposure, geology, access) | `02_*` – `05_*` |
| Geological baseline and model comparison | `06_*` – `09_*`, `14_*` |
| Final prediction, bias neutralisation, priority sets | `10_*`, `15_*`, `16_*`, `21_*` |
| Metric versus map, ablation, transferability | `18_*` – `20_*`, `22_*` – `26_*` |
| Figures and GBIF derived dataset | `11_*` – `13_*`, `17_*`, `27_*`, `28_*` |

## Repository structure

```
R/            analysis scripts, in execution order (plus Python downloaders)
datos/        raw and processed data (regenerated by the scripts; not versioned)
salidas/      figures (salidas/figuras) and tables (salidas/tablas) of the article
reproducir.sh runs the whole pipeline
renv.lock     pinned R environment
```

## Technical notes

Four pitfalls found during development, documented because they produce results
that look correct:

1. ArcGIS `maxAllowableOffset` is read in the units of `outSR`. With `outSR=4326`
   these are **degrees**: use `0.001`, not `100`.
2. `terra` 1.9-34: `makeValid()` collapses the whole layer (157,105 polygons to 18)
   and leaves the attributes detached. It is not used here.
3. Multi-layer GeoTIFFs with categorical layers store missing cells with the sentinel
   `-2147483648`, which R reads as a valid category and which inflates coverage.
   Native `.grd` files are used instead.
4. The GEOCATMIN field `AMBIENTE_S` uses the domain `DGR_AMBIETE_SED`:
   `1` = continental, `2` = transitional, `3` = marine.

## Known limitations

- The output is a **relative prospectivity score**, not a calibrated probability
  (PR-AUC 0.054; see the calibration figure `salidas/figuras/figS_calibracion.png`).
- Transfer to regions without a collecting history is weak (AUC 0.59-0.68 when a whole
  natural region is held out).
- The 1:50,000 geological map covers 61% of Peru; the rest uses the 1:100,000 map and
  imputation, and the boundary between both leaves straight-edged artefacts.
- The between-fold variability layer is a partial measure of uncertainty.
- Occurrence `id`s were written without `bit64` and cannot be used to trace the
  original record.

Palaeontological heritage is protected by law in Peru (Ley N.° 31204) and collecting
requires authorisation. The priority maps are a planning tool, not a guide for
informal extraction.

## Authors

| Author | Role (CRediT) | Links |
|---|---|---|
| Dina Maribel Yana-Yucra (corresponding) | Conceptualisation, methodology, software, formal analysis, data curation, visualisation, writing | [GitHub](https://github.com/Maribel-y) · [ORCID](https://orcid.org/0009-0003-6218-2735) |
| Fred Torres-Cruz | Software | [ORCID](https://orcid.org/0000-0003-0834-6834) |
| Richar Andre Vilca-Solorzano | Writing – original draft, review and editing | [GitHub](https://github.com/Andre031222) · [ORCID](https://orcid.org/0009-0003-2385-5263) |
| Adderly Mamani-Flores | Supervision, review and editing | [ORCID](https://orcid.org/0000-0002-5141-1366) |

Universidad Nacional del Altiplano, Puno, Peru.

### Contributors

<table>
  <tr>
    <td align="center"><a href="https://github.com/Maribel-y"><img src="https://github.com/Maribel-y.png?size=100" width="80" alt="Maribel-y"/><br/><sub><b>Maribel-y</b></sub></a><br/><sub>Lead author · maintainer</sub></td>
    <td align="center"><a href="https://github.com/Andre031222"><img src="https://github.com/Andre031222.png?size=100" width="80" alt="Andre031222"/><br/><sub><b>Andre031222</b></sub></a><br/><sub>Co-author · code and documentation</sub></td>
  </tr>
</table>

## Licence

Code: [MIT](LICENSE). Derived data (tables and maps in `salidas/` and
`datos/procesados/`) follow the terms of their sources: PBDB (CC BY 4.0), GBIF (licence
of each dataset; part of the records are CC BY-NC 4.0), INGEMMET (derivative works with
attribution), ESA WorldCover (CC BY 4.0) and OpenStreetMap (ODbL). GADM boundaries are
not redistributed.

## Citation

If you use this code, please cite the software archive (see also [`CITATION.cff`](CITATION.cff)):

> Yana-Yucra, D. M., Torres-Cruz, F., Vilca-Solorzano, R. A., & Mamani-Flores, A. (2026).
> *prospectividad-fosil-peru* (v1.1.1) [Software]. Zenodo.
> https://doi.org/10.5281/zenodo.22947851

The article reference will be added here after the editorial decision.
