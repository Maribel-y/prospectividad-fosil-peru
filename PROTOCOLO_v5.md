# Protocolo v5

Fecha: 1 de diciembre de 2026 (hora de Lima, UTC-5).
Copia de trabajo: `dinos_v5/`.
No se modifica `dinos/`, `dinos_publico/` ni `Envio_Palaeontologia_Electronica/`.

## 1. Objetivo y alcance

El artículo no presenta la invariancia del orden del mapa ante una constante como un hallazgo nuevo. Si el acceso entra de forma aditiva en la escala del enlace, fijarlo a cualquier constante no cambia ese orden. Eso es un corolario de Warton, Renner y Ramp (2013) y de El-Gabbas y Dormann (2018).

Lo que se pone a prueba es otra cosa. En árboles con interacciones (XGBoost o bosque aleatorio sin restricción), el mapa sí depende de la constante elegida. La validación con datos sesgados puede preferir el mapa peor. Baker, Maclean y Gaston (2024) mostraron el fallo de la validación interna en modelos lineales generalizados aditivos. Coolbaugh, Raines y Zehner (2007) lo documentaron en prospectividad mineral con pesos de evidencia. Aquí se mide ese efecto en modelos arbóreos y se comparan cuatro modos de corrección: constante fija, promedio sobre la distribución del acceso, árboles con restricción de interacciones y un modelo aditivo.

Queda fuera de este envío el uso de redes neuronales, la incorporación de más covariables y la espera a datos nuevos de INGEMMET.

## 2. Reglas fijas antes de recalcular

Estas reglas se escriben ahora y no se cambian después de ver los resultados.

### Era en GBIF

En `00_censo_viabilidad.R` la era se calcula solo a partir de `max_ma`. Para GBIF, `max_ma` se rellena con `NA_real_` (línea 54) y no se leen `earliestPeriodOrLowestSystem`, `latestPeriodOrHighestSystem`, `earliestEraOrLowestErathem` ni el resto de campos estratigráficos. El propio script afirma «solo PBDB tiene edad», y eso es falso: en `gbif_peru.csv` hay 2 888 registros con periodo (de 4 465), entre ellos 1 463 del Cuaternario, 297 del Cretácico y 11 del Jurásico. `00c_recuperar_costeras.R` aplica el mismo criterio (líneas 15-17). `01_grilla_presencias.R` solo hereda la columna `era` ya vacía.

Antes de volver a correr el censo:

- asignar la era a partir del periodo o de la era declarada en GBIF, con un orden fijo de campos;
- si no hay dato, dejarla vacía y anotar el motivo (campo ausente, texto no interpretable o contradicción entre campos);
- guardar esa decisión en una tabla, registro por registro.

Regla aplicada (`R/funciones_era.R`):

- La era es la del límite más antiguo del intervalo, igual para las dos fuentes.
- PBDB: `max_ma`, como en la versión enviada. Cenozoico hasta 66 Ma, Mesozoico hasta 251,9 Ma, Paleozoico hasta 538,8 Ma y Precámbrico por encima. Ningún registro de PBDB pasa de 477,1 Ma.
- GBIF: campos `earliest…` de Darwin Core en este orden: era, periodo, época, piso. La primera que tenga dato da la era. Si dos de esos campos dan eras distintas, o si un campo `latest…` es más antiguo que el `earliest…`, la era queda vacía.
- Motivo por registro: `pbdb_max_ma`, `gbif_era`, `gbif_periodo`, `gbif_epoca`, `gbif_piso`, `campo_ausente`, `texto_no_interpretable` o `contradiccion_campos`.
- No se usa el nombre de la formación para deducir la edad.
- Tabla por registro: `salidas/tablas/auditoria_eras_gbif.csv`; resumen en `auditoria_eras_gbif_resumen.csv`.

### Cuaternario

Aprobado el 1 de diciembre de 2026. Los registros cuaternarios salen del modelo principal y se evalúan aparte, como análisis de sensibilidad.

Un registro es cuaternario si todo su intervalo cae en el Cuaternario: en PBDB, `max_ma` ≤ 2,58; en GBIF, el límite más antiguo es Cuaternario, Pleistoceno, Holoceno o un piso de esas series. Un intervalo que empieza en el Plioceno y acaba en el Pleistoceno no es cuaternario. Un registro sin era no se marca como cuaternario y queda en el conjunto principal, con su motivo.

Conjuntos:

- principal: `datos/procesados/ocurrencias_final.csv`, `celdas_presencia.csv`, `grilla_2km.tif`;
- sensibilidad: `ocurrencias_final_con_cuaternario.csv`, `celdas_presencia_con_cuaternario.csv`, `grilla_2km_con_cuaternario.tif`.

### Litologías sin potencial fosilífero

La regla se fija por el código o el nombre de la unidad, antes de calcular pesos. Entran en esta clase las rocas intrusivas, los depósitos antropogénicos y los cuerpos sin potencial sedimentario.

Regla fijada el 1 de diciembre de 2026, antes del recálculo. Para escribirla se miraron solo los 3 588 nombres de unidad del diccionario y el campo `TIPO_UNIDAD` del mapa 1:50 000, sin cruzarlos con presencias. Está en `R/regla_litologia.R`. Los nombres se pasan a minúsculas y sin tildes antes de comparar.

Una unidad no es fosilífera si cumple una de estas tres condiciones:

1. Antropogénica: el nombre contiene `antropog|antropic|relleno artificial|relave|desmonte`.
2. Intrusiva: el nombre contiene `batolito|granit|granodiorit|tonalit|trondhjemit|diorit|monzonit|sienit|gabro|norita|peridotit|piroxenit|dunita|hornblendit|anortosit|aplita|pegmatit|porfido|lamprofid|intrusiv|intrusion|pluton|\bstock\b|\bdique|super ?unidad|hipabisal|subvolcanic`, o su `TIPO_UNIDAD` más frecuente en el 1:50 000 (sin contar vacíos) es plutónica, subvolcánica, hipabisal, intrusivo o dique. Así entran plutones y superunidades cuyo nombre no dice la roca (por ejemplo, «Unidad Quiparacra»).
3. Basamento metamórfico: el nombre contiene `gneis|migmatit|anfibolit|granulit|eclogit|esquisto|complejo metamorfico|complejo basal`, o su `TIPO_UNIDAD` más frecuente es «Metamórfica»; en los dos casos, solo si el nombre no empieza por Grupo, Formación o Miembro. Por eso «Grupo Ollantaytambo - esquisto, pizarra» y «Formación Macno» quedan fuera de la regla.

Corrección del 1 de diciembre, tras la primera corrida de `07`: los rótulos genéricos «Sin denominación» y «NN» no son unidades. Agrupan polígonos sin nombre de cualquier tipo (el subvolcánico solo era mayoría, 56 % y 62 %) y la primera versión los marcaba como intrusivos por su tipo dominante. Se detectó al leer la lista de unidades con presencias, así que se declara aquí. Desde esa corrección, esos rótulos solo se juzgan por nombre y, por tanto, no se marcan.

No entran: unidades volcánicas y volcanosedimentarias (tobas y volcanoclásticos pueden tener fósiles), metasedimentarias (por ejemplo, Grupo San José y Grupo Cabanillas), depósitos residuales, zonas de alteración y celdas sin unidad.

La expresión anterior (`batolito|tonalita|…|dique|stock`) solo veía nombres con la roca escrita. Ahora la marca se llama `unidad_no_fosilifera`, con su motivo en `motivo_no_fosilifera`. La lista de unidades marcadas se escribe en `salidas/tablas/regla_no_fosilifera_unidades.csv` y los N de cada conjunto en `tabla_n_presencias.csv`. Hoy el código solo marca unidades intrusivas con una expresión regular en `07_datos_modelado.R` (líneas 21-25): 15 de 699 celdas de presencia, 11 de ellas en el Batolito de San Nicolás. Esas 15 se excluyen del entrenamiento en `08_entrenamiento.R`, `10_prediccion_final.R`, `15_sensibilidad.R` y `comun_modelado.R`; el inventario publicado sigue en 699. No aparece la cifra 684 en tablas ni en el texto. Los depósitos antropogénicos y residuales no se filtran por haber salido entre las unidades de mayor peso. La lista completa de códigos se cierra por escrito antes del recálculo.

### Pesos de evidencia (WoE) fuera de pliegue

En la validación, el peso de la unidad se estima con el conjunto de entrenamiento y se aplica al de prueba. Eso evita que la prueba reciba información de sus propias etiquetas (`06_modelo_base_geologico.R`, líneas 93-105; `08_entrenamiento.R`, líneas 38-58; `comun_modelado.R`, líneas 30-38). En cambio, cada celda de entrenamiento recibe el peso calculado con su propia etiqueta, porque el mapa se estima con todo el pliegue de entrenamiento. El mapa final de `06` (línea 127) y el de `10` (líneas 55-57) usan todos los datos de ajuste. En el recálculo, el peso de las celdas de entrenamiento se calculará fuera de pliegue, de modo que ninguna celda de ajuste reciba un peso que incluya su propia etiqueta.

Método (`R/funciones_woe.R`): cada celda de ajuste recibe el W+ calculado sin las celdas de su bloque espacial de 100 km. Es un «dejar un bloque fuera» exacto dentro del pliegue de ajuste. Las celdas de prueba y la predicción del territorio usan el mapa estimado con todo el ajuste. Se mantiene la corrección de 0,5. Una unidad sin celdas fuera del bloque recibe 0, igual que una unidad no vista. Se usa en `06`, `08`, `09`, `10`, `13`, `14`, `18` y en `comun_modelado.R` (`19`, `20`, `23`, `24`).

### Decisiones cerradas antes del bloque 2

Aprobadas el 1 de diciembre de 2026, antes de recalcular los guiones 08 a 26.

1. Rótulos «Sin denominación» y «NN»: se juzgan solo por nombre y no se marcan como no fosilíferos. Quedan 31 presencias en unidad no fosilífera (16 intrusivas, 9 de basamento, 6 antropogénicas). Para el ajuste quedan 592 celdas en el modelo nacional y 127 en el mesozoico.
2. Fondo del modelo mesozoico: las 60 celdas con presencia sin ninguna era (`pres_sin_era`) salen del fondo de grupo objetivo. Solo las celdas con era conocida no mesozoica sirven de fondo. Las 60 celdas siguen en el inventario y en la prueba. Cambio aplicado en `08_entrenamiento.R`, `10_prediccion_final.R`, `14_metricas_revisor.R` y `R/comun_bloque2.R`.

### Reglas de los controles del bloque 2

Fijadas antes de la corrida completa (solo se probó antes un pliegue para verificar que el código corre).

- Coordenadas precisas. PBDB: `latlng_precision` «seconds» o 3 o más decimales, y `latlng_basis` distinto de «based on nearby landmark» y de «based on political unit». GBIF: `coordinateUncertaintyInMeters` hasta 1 000 m. Una celda es precisa si tiene al menos una ocurrencia precisa. Las celdas con solo ocurrencias imprecisas salen del análisis, ni presencia ni fondo. Control: submuestra al azar del mismo número de celdas.
- Vías principales. La capa de OSM solo trae vías primarias, secundarias y terciarias. El control usa solo primarias y secundarias.
- Colectas recientes. PBDB no trae año de colecta en la descarga. GBIF trae `year`, pero solo 11 celdas tienen colectas de 2000 en adelante. No alcanza para ajustar un modelo; se describe.
- Repartos de bloques: el reparto 1 es la columna `fold` original; los repartos 2 a 5 asignan al azar los mismos bloques de 100 km a cinco pliegues (semillas 1002 a 1005).
- Neutralización: cinco constantes (cero, p25, mediana y p75 de las presencias de ajuste, mediana del territorio de ajuste) y promedio de la predicción sobre 200 vectores de acceso observados en el ajuste (50 en el Mesozoico).
- XGBoost restringido: `interaction_constraints` con las 3 variables de acceso en un grupo y las demás columnas en otro. Así ningún árbol mezcla acceso con geología, relieve o exposición.
- AUC emparejado: cada presencia de prueba se compara con fondo de prueba a menos de 0,5 km de su misma distancia a vías.

## 3. Limpieza de código y reproducibilidad

Casi todos los scripts fijan `RUTA <- path.expand("~/Desktop/dinos")`. Esa carpeta ya no existe. `reproducir.sh` lanza los scripts y escribe bitácoras con rutas relativas, pero los scripts de R y Python siguen leyendo y escribiendo en el Escritorio. `descargar_geologia.py` y `descargar_geologia_100k.py` apuntan a `/Users/maribelbel/Desktop/dinos/datos/crudos/...`. Los scripts `17_figuras_compuestas.R`, `17b_figuras_compuestas_en.R`, `17c_figuras_compuestas_pe.R` y `29_figura_calibracion_pe.R` heredan la ruta de `00_config.R`. Solo `02b_descargar_sentinel2.sh` usa rutas relativas.

Hay que sustituir esas rutas por una raíz relativa a la carpeta del proyecto, definida una sola vez en `00_config.R` y leída por el resto. La prueba de cierre es esta: desde una copia limpia de `dinos_v5/`, `sh reproducir.sh` debe terminar y cada cifra del texto debe salir de un CSV generado en esa misma copia.

El 58,7 % de la Tabla 2 es la proporción de celdas terrestres de 2 km cuya fuente es el mapa 1:50 000: 189 746 de 323 084 celdas, según `05b_limpiar_geologia.R` y `tabla_cobertura_geologica.csv`. El 61,4 % aparece en el texto y en el comentario de `05_geologia_combinada.R` («cubre el 61 %»), pero no lo produce el código actual y no queda bitácora de ese paso. Esa cifra no se corrige hasta comprobar si el 61,4 % es área de polígonos y el 58,7 % es recuento de celdas, u otra diferencia de denominador.

Comprobado con `R/05c_cobertura_50k_area_celdas.R` (`salidas/tablas/tabla_cobertura_50k_area_vs_celdas.csv`). Con el límite GADM (1 292 463 km²):

- unión de polígonos 1:50 000 dentro del límite: 758 727 km², 58,70 % del área;
- celdas terrestres de 2 km con fuente 1:50 000: 189 746, 58,73 %;
- suma simple de áreas de polígonos: 789 697 km², 61,10 % (cuenta dos veces unos 6 000 km² de solapes entre lotes y unos 25 000 km² fuera del límite);
- celdas de 2 km con centro en el 1:50 000, sin recortar a tierra: 195 990, 60,66 % (la cifra del registro antiguo de `05`).

Área y celdas coinciden: 58,7 %. El 61,4 % no sale de ningún cálculo actual. Coincide con la suma simple de áreas dividida por la superficie oficial del Perú (1 285 216 km²): 789 697 / 1 285 216 = 61,44 %. Es una inferencia, no hay bitácora de ese paso. En el texto debe decir 58,7 % y 41,3 % para el relleno 1:100 000 (o 41,1 % de celdas con fuente 100k más 0,2 % sin unidad).

## 4. Controles con los datos del Perú

Con los datos ya disponibles, sin esperar a INGEMMET:

- AUC emparejado por distancia a vías: comparar presencias y fondo a igual distancia.
- Repetir el ajuste solo con coordenadas precisas, para separar el error de georreferencia del sesgo de acceso.
- Repetir con vías principales y con colectas recientes, porque el mapa de OpenStreetMap de 2026 no representa el acceso en la fecha de cada colecta.
- Usar varias asignaciones de bloques en los análisis principales, no siempre los mismos cinco pliegues de la semilla 42.
- Verificación externa ciega: contrastar formaciones o localidades publicadas fuera de PBDB y GBIF en celdas promovidas por el mapa neutralizado, en celdas degradadas y en celdas tomadas al azar. No se miran solo las promovidas.

Si hay fechas suficientes, pasan al suplemento —si el tiempo alcanza— la validación temporal (entrenar con colectas antiguas y probar con las recientes), el recuento de duplicados entre PBDB y GBIF, la neutralización por promedio del acceso, y un conjunto de prioridad que también varíe semilla, fondo y pliegues.

## 5. Diseño de la simulación

Fijado el 2 de diciembre de 2026, antes de la corrida completa. Antes de escribir esta sección solo se corrió la calibración del sesgo (sin modelos) y una prueba de velocidad de 1 escenario × 2 repeticiones. Ningún criterio se cambió después de esa prueba. Guion: `R/34_simulacion.R`.

### 5.1 Verdad

Se usa la grilla real de 2 km (323 084 celdas) y sus covariables. La verdad es una función paramétrica suave, no un árbol:

- geología: ambiente (marino 1,0; transicional 0,8; continental 0,4; sin dato −0,6) más era (Mesozoico 0,8; Paleozoico o más 0,2; Cenozoico 0; sin dato −0,5);
- elevación: término cuadrático con máximo en 1 500 m, −((elev − 1 500)/1 200)²;
- pendiente: 0,6 s − 0,25 s², con s = log(1 + pendiente) tipificada;
- exposición Sentinel-2: 1,2 √exp × (1 + 0,5 geología), una interacción suave entre exposición y geología.

Esa parte ambiental (E) se tipifica. La variable omitida es un campo latente suave en las coordenadas, L = sen(2πx/600 km + 0,7) cos(2πy/800 km + 1,3) + 0,5 sen(2π(x + y)/1 000 km), también tipificado. Ningún modelo lo recibe. Predictor lineal: η = 1,2 × tip(√0,78 E + √0,22 L). En la calibración, E explica el 81 % de la varianza de η y el campo latente el 19 %.

Relación entre acceso y verdad:

- `independiente`: η se ortogonaliza respecto del acceso (residuo de una regresión sobre splines naturales de 4 grados de libertad de log(1 + distancia) a vías, poblados y ríos) y se vuelve a escalar. Correlación con la cercanía a vías: 0,000.
- `correlacionada`: η tal cual. La correlación entre acceso, relieve, exposición y geología es la del Perú. Correlación con la cercanía a vías: 0,041.
- `adverso`: el acceso tiene efecto real. η = 1,2 × tip(√0,6 E + √0,2 L + √0,2 A), con A = −log(1 + distancia a vías) tipificada (cortes de carretera y valles que exponen roca más allá de lo que captan pendiente y Sentinel-2). Correlación con la cercanía a vías: 0,45. Aquí neutralizar quita señal verdadera.

La intensidad verdadera es exp(η).

### 5.2 Sesgo, muestreo y error de posición

- Se toman n celdas sin reemplazo con probabilidad proporcional a exp(η) × (1 + d)^−β, con d la distancia a vías en km.
- β: `nulo` 0; `medio` 0,3; `fuerte` 0,65. Calibrado sin modelos para que el caso fuerte reproduzca el Perú: en el Perú, las presencias tienen mediana de 2,0 km, media de 7,0 km y 36 % en celdas con vía; el territorio, 12,7 km, 35,1 km y 12 %. Con β = 0,65 y n = 700, las muestras simuladas quedan entre mediana 2,0 y 2,8 km y entre 35 % y 40 % en celdas con vía (independiente y correlacionada). `medio` queda entre ambos: mediana de 4,0 a 4,5 km y de 21 % a 24 % en celdas con vía.
- Error de posición: el 21 % de las presencias (precisión de minuto) se desplaza con error normal de 1,5 km por eje, y el resto con 0,2 km por eje. Luego se ajusta a la celda de 2 km más cercana. Si cae fuera de tierra, queda en su celda. Los duplicados se eliminan; se guarda el n efectivo.

### 5.3 Diseño factorial

Sesgo (nulo, medio, fuerte) × relación (independiente, correlacionada, adverso) × presencias (100, 300, 700) = 27 escenarios × 50 repeticiones = 1 350 corridas. Semilla de cada corrida: 100 000 × escenario + repetición.

### 5.4 Métodos

Covariables observadas: era y ambiente (indicadoras), log edad, edad faltante, elevación, pendiente, rugosidad, exposición y las 3 distancias de acceso. No se usa el WoE, porque depende de las etiquetas de cada corrida. Fondo: 5 000 celdas al azar del territorio.

- `xgb_obs`: XGBoost libre, proyección con el acceso real.
- `xgb_sin_acceso`: XGBoost sin las 3 variables de acceso.
- `xgb_neu_p0`, `xgb_neu_p50`, `xgb_neu_med_terr`: XGBoost libre con el acceso fijado en 0, en la mediana de las presencias de ajuste o en la mediana del territorio.
- `xgb_neu_marg`: XGBoost libre, promedio de la probabilidad sobre 20 vectores de acceso tomados del fondo de ajuste.
- `xgb_rest_neu`: XGBoost con `interaction_constraints` (acceso en un grupo, el resto en otro), neutralizado en la mediana de presencias.
- `aditivo_neu`: regresión logística aditiva (indicadoras, términos lineales y cuadráticos de las 5 continuas y de log(1 + distancia) de acceso), neutralizada en la mediana de presencias. Equivale a un modelo de proceso puntual con fondo.
- `xgb_tgb`: XGBoost sin acceso con fondo de grupo objetivo: 5 000 celdas tomadas con el mismo sesgo (1 + d)^−β que las presencias, sin el factor de la verdad (Phillips et al., 2009).

XGBoost: `max_depth` = 5, `eta` = 0,1, `subsample` = 0,8, `colsample_bytree` = 0,8, `nrounds` = 150, `scale_pos_weight` = fondo/presencias, `nthread` = 1 dentro de cada proceso. Paralelo con `mclapply` sobre las repeticiones de cada escenario (núcleos − 1).

Aviso escrito antes de correr: la verdad usa términos cuadráticos, así que el modelo aditivo cuadrático tiene una forma cercana a la verdadera, salvo la interacción exposición × geología y el campo latente. La comparación central es XGBoost libre frente a XGBoost restringido. La del modelo aditivo se lee con esa ventaja en mente.

### 5.5 Métricas

- `rho_verdad`: Spearman entre el mapa y η en 50 000 celdas fijas tomadas al azar (semilla 20261202).
- `rec_decil`: porcentaje del 10 % superior de η que cae en el 10 % superior del mapa, en esas mismas celdas.
- `auc_verdadero`: AUC en una muestra independiente y sin sesgo: 1 000 presencias tomadas con probabilidad exp(η), sin error de posición, frente a 1 000 celdas al azar.
- `auc_sesgado`: validación cruzada por los mismos 5 pliegues de bloques de 100 km del Perú (columna `fold`). Prueba: presencias sesgadas del pliegue frente al fondo aleatorio del pliegue. Media de los pliegues con al menos 5 presencias. Las constantes y los vectores marginales se recalculan en cada pliegue de ajuste.
- Invariancia: solape del 1 % y del 10 % superior y Spearman mínimo entre las tres constantes (0, mediana de presencias, mediana del territorio), para XGBoost libre, XGBoost restringido y aditivo.
- `prob_auc_engana`, en porcentaje de corridas por escenario:
  (a) `xgb_obs` frente a `xgb_rest_neu`, y `xgb_obs` frente a `xgb_neu_p50`: el AUC sesgado prefiere el mapa con menor `rho_verdad` (y, aparte, con menor `auc_verdadero`). Se excluyen los empates exactos.
  (b) entre las constantes {p0, p50, med_terr} de XGBoost libre: la constante con mayor AUC sesgado no es la de mayor `rho_verdad` (o `auc_verdadero`). Si se eligiera al azar, el engaño esperado sería 67 %. También se informa la pérdida media de `rho_verdad` por elegir así.

### 5.6 Criterios de éxito (fijados antes de correr)

Zona de interés: sesgo medio o fuerte con relación independiente o correlacionada (12 escenarios).

- C1. `xgb_rest_neu` tiene mayor `rho_verdad` media y mayor `rec_decil` media que `xgb_obs` en al menos 10 de los 12 escenarios.
- C2. `xgb_rest_neu` y `aditivo_neu` mantienen 100 % de solape del 1 % superior entre constantes en todas las corridas. XGBoost libre queda por debajo de 100 % en la media de cada escenario con sesgo medio o fuerte.
- C3. En la zona de interés, el AUC sesgado elige el mapa peor (criterio `rho_verdad`) entre `xgb_obs` y `xgb_rest_neu` en más del 50 % de las corridas agrupadas.
- C4. Entre constantes de XGBoost libre, el AUC sesgado no supera claramente al azar: engaño de al menos 50 % agrupado en la zona de interés.
- C5. `xgb_neu_marg` tiene `rho_verdad` media mayor o igual que la mejor constante fija de XGBoost libre en al menos 8 de los 12 escenarios.
- C6. Con sesgo nulo, en relación independiente o correlacionada, neutralizar cuesta poco: |`rho_verdad`(`xgb_rest_neu`) − `rho_verdad`(`xgb_obs`)| < 0,05 en la media de cada escenario.
- C7. Caso adverso (previsión, no éxito): con sesgo nulo, todos los métodos neutralizados o sin acceso pierden `rho_verdad` frente a `xgb_obs`. Con sesgo medio y fuerte, se informa cuál gana sin ajustar la conclusión.

Se publican los 27 escenarios. Un criterio que falle se informa como fallo.

### 5.7 Salidas

`salidas/tablas/simulacion_corridas.csv` (fila por corrida y método), `simulacion_resumen.csv` (medias por escenario y método), `simulacion_engano_auc.csv` (engaño por escenario), `simulacion_invariancia.csv` (solape entre constantes por corrida). Puestos de control por escenario en `bloque3_trabajo/checkpoints/`.

### 5.8 Resultado frente a los criterios (corrida del 2 de diciembre de 2026, 21,6 min, 1 350 corridas)

- C1: se cumple a medias. `rho_verdad` es mayor en 12 de 12 escenarios, pero `rec_decil` solo en 9 de 12: falla en sesgo medio independiente con n = 100, 300 y 700 (39,1 frente a 41,9; 47,7 frente a 49,3; 53,6 frente a 53,6).
- C2: se cumple. 2 700 de 2 700 corridas con 100 % de solape (XGBoost restringido y aditivo). XGBoost libre: solape medio del 1 % superior entre constantes de 25,6 % a 31,4 %, por debajo de 100 % en los 18 escenarios con sesgo.
- C3: se cumple. 95,2 % en la zona de interés.
- C4: se cumple por poco. 53,5 % (al azar sería 67 %); la pérdida media de `rho_verdad` por elegir la constante con el AUC sesgado es de 0,014 a 0,026.
- C5: se cumple. 12 de 12 (y 27 de 27), con ventajas de 0,000 a 0,024.
- C6: se cumple. Diferencias de −0,003 a 0,043.
- C7: falla en parte. Con sesgo nulo y caso adverso, todos los XGBoost neutralizados o sin acceso pierden frente a `xgb_obs` (0,629 a 0,687 frente a 0,736), pero `aditivo_neu` no pierde (0,746). Se atribuye a la ventaja de forma ya avisada en 5.4.

## 6. Cierre

Al final, y no antes: limpiar `renv.lock` de paquetes que no se usan; no difundir coordenadas exactas de zonas prioritarias; publicar una versión nueva en Zenodo solo cuando el recálculo esté comprobado. Antes de esa versión, confirmar cuál DOI es el de concepto y cuál el de versión (`10.5281/zenodo.22947850` frente a `10.5281/zenodo.22947851`).

Visto bueno de la sección 2 recibido el 1 de diciembre de 2026, con el Cuaternario fuera del modelo principal. El bloque 1 (rutas, era, Cuaternario, regla litológica y WoE fuera de bloque) se aplicó ese día en `dinos_v5/`.
