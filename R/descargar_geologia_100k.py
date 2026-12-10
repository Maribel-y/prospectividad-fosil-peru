"""Downloads the geology layer of the 1:100 000 Geological Map of Peru (INGEMMET)
through the GEOCATMIN REST API. The service does not support pagination, so the script advances
by OBJECTID ranges. Geometry simplified to 0.001 degrees (~110 m; the analysis grid is 2 km).
NOTE: maxAllowableOffset is given in the units of outSR, which here are DEGREES, not metres.
Uses curl because the system Python has no certificate bundle."""
import json, os, subprocess, time
from pathlib import Path

B = ("https://geocatmin.ingemmet.gob.pe/arcgis/rest/services/"
     "SERV_MAPAS_GEOLOGICOS/MapServer/11/query")
DEST = str(Path(__file__).resolve().parent.parent / "datos" / "crudos" / "geologia_100k")
CAMPOS = "OBJECTID,UNIDAD,DESCRIP,NAME,HOJA"

PASO, MAXID = 1000, 119000

def pedir(desde, hasta, destino, intentos=4):
    cmd = ["curl", "-s", "--max-time", "180", "-G", B,
           "--data-urlencode", f"where=OBJECTID BETWEEN {desde} AND {hasta}",
           "--data-urlencode", f"outFields={CAMPOS}",
           "--data-urlencode", "returnGeometry=true",
           "--data-urlencode", "maxAllowableOffset=0.001",
           "--data-urlencode", "outSR=4326",
           "--data-urlencode", "f=geojson", "-o", destino]
    for i in range(intentos):
        subprocess.run(cmd, check=False)
        try:
            d = json.load(open(destino))
            if "features" in d:
                return len(d["features"])
        except Exception:
            pass
        time.sleep(4 * (i + 1))
    print(f"  FALLO {desde}-{hasta}", flush=True)
    if os.path.exists(destino):
        os.remove(destino)
    return 0

total = 0
for desde in range(1, MAXID, PASO):
    hasta = desde + PASO - 1
    f_out = os.path.join(DEST, f"lote_{desde:06d}.geojson")
    if os.path.exists(f_out):
        try:
            total += len(json.load(open(f_out))["features"]); continue
        except Exception:
            os.remove(f_out)
    n = pedir(desde, hasta, f_out)
    total += n
    if n == 0 and os.path.exists(f_out):
        os.remove(f_out)          # empty range: no file is left
    if desde % 10000 == 1:
        print(f"  OBJECTID {desde:>6} … acumulado {total:>7} polígonos", flush=True)
    time.sleep(0.3)
print(f"LISTO: {total} polígonos", flush=True)
