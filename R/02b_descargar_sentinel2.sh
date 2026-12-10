#!/bin/sh
# ============================================================
# Downloads the annual 90th percentile of Sentinel-2 NDVI (2021)
# published by ESA WorldCover (10 m composites, 1-degree tiles;
# open data CC-BY 4.0, no account needed). Only band 1
# (NDVI p90) is read, at its first internal overview of ~20 m (6000 x 6000 px
# per degree): enough to resolve outcrops tens of
# metres wide without downloading the native 10 m data.
#
# Each tile is immediately reduced to counts per 2 km cell
# (script 02c_conteos_mosaico.R) and the 20 m raster is deleted, so
# that only the counts remain on disk (datos/crudos/sentinel2_conteos).
# If $OUT/necesarios.txt exists (script 02a), only those tiles are processed.
# Usage: sh R/02b_descargar_sentinel2.sh   (from the project root)
# ============================================================
export OUT=datos/crudos/sentinel2_conteos
export TMPD="${TMPDIR:-/tmp}/s2_ndvi20"
export BASE=/vsicurl/https://esa-worldcover-s2.s3.eu-central-1.amazonaws.com/ndvi/2021
mkdir -p "$OUT" "$TMPD"

# 1-degree tiles inside the 26 three-degree WorldCover tiles
for t in $(cat datos/crudos/worldcover/mosaicos.txt); do
  lat=$(echo "$t" | cut -c2-3); lon=$(echo "$t" | cut -c5-7)
  for dy in 0 1 2; do for dx in 0 1 2; do
    printf "S%02dW%03d\n" $((10#$lat - dy)) $((10#$lon - dx))
  done; done
done | sort -u | { if [ -s "$OUT/necesarios.txt" ]; then grep -F -x -f "$OUT/necesarios.txt"; else cat; fi; } | while read -r m; do
  [ -s "$OUT/conteos_${m}.tif" ] || [ -e "$OUT/sin_mosaico_${m}" ] || echo "$m"
done | xargs -P 6 -n 1 sh -c '
  m=$1; lat=$(echo "$m" | cut -c1-3); f="$TMPD/ndvi20_${m}.tif"
  if gdal_translate -q -b 1 -ovr 0 -co COMPRESS=DEFLATE \
       "$BASE/$lat/ESA_WorldCover_10m_2021_v200_${m}_NDVI.tif" "$f" 2>/dev/null; then
    Rscript R/02c_conteos_mosaico.R "$f" "$OUT/conteos_${m}.tif" >/dev/null 2>&1 \
      && echo "ok $m" || echo "FALLO conteo $m"
    rm -f "$f"
  else
    touch "$OUT/sin_mosaico_${m}"; echo "sin mosaico (mar): $m"
  fi' _
ls "$OUT"/conteos_*.tif | wc -l
