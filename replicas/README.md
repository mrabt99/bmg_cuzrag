# replicas: vidrios independientes para correr en sol67 (PBS)

Carpeta creada el 18/11/2026 para la etapa 2c de `estructura_deformacion/PLAN.md`. **No se corre en Negishi** (pedido del usuario): se corre en **sol67**, el cluster institucional (LabSim, CNEA; PBS, cola `long`, 72 h, máximo 10 jobs en cola).

## Para qué

El chequeo por octantes (`estructura_deformacion/README.md`, "Etapa 2c") mostró que con un vidrio por tasa alcanza para Ep, orden local y Tg, pero no para la **densidad**: entre tasas vecinas la diferencia es ~1 sd de la variación entre vidrios (±0,008 Å³/átomo). Las réplicas sirven para dos cosas:

1. **Medir directamente la variación entre vidrios de una misma tasa** y validar la estimación por octantes (fase 1, barata).
2. **Resolver la densidad entre 1e12 y 2e10**: con 3 vidrios por tasa (el de Negishi + 2 réplicas) la diferencia de 0,023 Å³ queda en ~3 sd (fase 2, cara). Entre tasas vecinas harían falta ~10 por tasa: fuera de alcance.

## Protocolo: el de los vidrios de Negishi, con el líquido re-sorteado

Igual que `rate_2e10`, `rate_1e11` y `rate_1e12`:
- NPT isotrópico a P = 0, Tdamp 0,1 ps, Pdamp 10 ps, dt = 1 fs;
- mismo potencial (`comun/ZrCuAg.lammps.eam`, sha256 f56d1043…);
- mismos halts (T > 8000 K, |P| > 10 GPa);
- tramos de 100 K, dumps cada 10 K, 10 ns de relajación a 300 K.

| etapa | qué hace | pasos 1e12 | 1e11 | 2e10 |
|---|---|---|---|---|
| e00 | líquido de 2000 K + `velocity create` con semilla nueva + 1 ns NPT a 2000 K | 1 M | 1 M | 1 M |
| s01 | 2000 → 1900 K | 0,1 M | 1 M | 5 M |
| q02–q17 | 16 tramos de 100 K, 1900 → 300 K | 1,6 M | 16 M | 80 M |
| r18 | 10 ns a 300 K; escribe `data.glass300K_<réplica>` y `glass300K_<réplica>.dump` | 10 M | 10 M | 10 M |
| **total** | | **12,7 M** | **28 M** | **96 M** |

**El líquido de partida.** `comun/data.liquido2000K_N65536` es `rate_2e10/restart.equil2000K_N65536_1e10`, el líquido del que salen todos los vidrios de Negishi, convertido a `data`. Hace falta en ese formato porque los restart dependen de la versión de LAMMPS (Negishi 20220623, sol67 2025). Con velocidades nuevas y 1 ns a 2000 K, cada átomo recorre ~50 Å (D ~ 5·10⁻⁹ m²/s), así que la configuración queda descorrelacionada. Negishi usó 2 ns; acá se usa 1 ns para pasar menos tiempo a 2000 K, donde ocurrieron las explosiones.

**Réplicas generadas** (`generar.py`, lista `REPLICAS`):

| fase | réplicas | para qué |
|---|---|---|
| 1 | `1e12_s7121`, `1e12_s7122` | variación entre vidrios, validar los octantes |
| 2 | `2e10_s7101`, `2e10_s7102` | densidad 1e12 contra 2e10 |
| 3 (opcional) | `1e11_s7111`, `1e11_s7112` | completar la serie |

**Probado en Negishi el 18/11/2026**, con las etapas acortadas a 200 pasos y en serie: la cadena e00 → s01 → q02 escribe restart, log.dat y dump, el `reseed` funciona y r18 escribe `data` y dump finales.

## Paso a paso

### 1. Llevar el paquete (Negishi → pendrive → sol67)
1. **En Negishi:** `cd /scratch/negishi/aaabt/bmg_cuzrag/replicas && ./empaquetar.sh` → `replicas_sol67.tar.gz` (~8 MB) y `replicas_sol67.sha256`.
2. **Bajarlo a tu PC**, con *Download* desde VS Code o con `scp aaabt@negishi.rcac.purdue.edu:/scratch/negishi/aaabt/bmg_cuzrag/replicas/replicas_sol67.* .`, y copiarlo al pendrive.
3. **En una PC con acceso a sol67:** `scp replicas_sol67.* <usuario>@sol67:~/`.
4. **En sol67 (head node):** `sha256sum -c replicas_sol67.sha256 && tar -xzf replicas_sol67.tar.gz && cd replicas && sha256sum -c comun/SHA256SUMS.txt`.

   (Si sol67 tiene salida a internet, el paquete también se puede bajar con `git clone` del repo privado; la carpeta `replicas/` está en git sin los resultados.)

### 2. Fase 0: validación y benchmark (~15 min)
```
cd replicas/validacion
qsub -l select=1:ncpus=128:c128=True -v NP=64 validar.pbs
qsub -l select=1:ncpus=48:c48=True  -v NP=24 validar.pbs
```

**Validación.** Tiene que imprimir `### VALIDACION pe = -316554.836766 eV ; press = 249.2936 bar ; density = 7.462834 g/cc`, lo que dio Negishi con lammps/20220623. Ese mismo vidrio leído en Python (`estructura_deformacion/scripts/eam_py.py`) coincide a 0,08 µeV/átomo. Diferencias de ~10⁻⁶ relativo son aceptables por la versión y el compilador; **diferencias mayores = no seguir** (potencial o compilación distintos).

**Benchmark.** Anotar `timesteps/s` de la línea `Performance` para c128 (64 ranks) y c48 (24 ranks).

**Horas por réplica** = pasos totales / (timesteps/s × 3600). Ejemplos:

| velocidad | 1e12 | 1e11 | 2e10 |
|---|---|---|---|
| 300 pasos/s (lo de Negishi con 48 ranks) | 12 h | 26 h | 89 h |
| 150 pasos/s | 24 h | 52 h | 178 h |

**Jobs de 72 h por réplica** = horas/72, redondeado hacia arriba.

**Resultado de la fase 0 en sol67 (18/11/2026)**, con LAMMPS 22 Jul 2025 - Update 2:

**Validación.** pe = −316554,836766 eV, press = 249,2936 bar, density = 7,462834 g/cc: **idéntico a Negishi en todos los dígitos**, en c128 y en c48.

**Benchmark:**

| clase | ranks | pasos/s | 1e12 | 1e11 | 2e10 |
|---|---|---|---|---|---|
| c128 | 64 | **400** | 8,8 h | 19 h | 67 h (2 jobs, por margen) |
| c48 | 24 | 108 | 33 h | 72 h (2 jobs) | 246 h (4 jobs) |

### 3. Lanzar (desde `replicas/`, en el head node)
```
./lanzar.sh 2e10_s7101 2 c128      # las largas en los dos c128 (~67 h c/u; 2 jobs por margen)
./lanzar.sh 2e10_s7102 2 c128
./lanzar.sh 1e12_s7121 1 c48       # las cortas en c48 (~33 h, entra en un job)
./lanzar.sh 1e12_s7122 1 c48
# opcional, fase 3 (completa los 10 jobs permitidos): ./lanzar.sh 1e11_s7111 2 c48 ; ./lanzar.sh 1e11_s7112 2 c48
```
- `correr.pbs` es idempotente. Saltea las etapas con `restart.<etapa>`, así que si un job se corta por walltime, el siguiente de la cadena sigue desde la última etapa completa (se pierde a lo sumo lo que iba de esa etapa: ≤ 5 ns en 2e10).
- **Cuidado con el máximo de 10 jobs en cola**, que cuenta todos los encadenados. Lanzar la fase 2 cuando la 1 libere lugar.
- **Seguimiento:** `./estado.sh` (etapas hechas, FALLO/TERMINADO, última línea del log.dat de cada réplica y `qstat`). Más detalle: `cat <réplica>/bitacora_corrida.txt`.

### Incidentes
- **18/11/2026: dos jobs en el mismo nodo.** Los dos 2e10 cayeron en compute-3-0 y se ataron a los mismos 64 cores, así que cada uno corría a la mitad de velocidad. El motivo es que `lanzar.sh` pedía `ncpus` = ranks y PBS cuenta threads. **Corregido:** ahora pide el nodo entero (c128 → `ncpus=128`, c48 → `ncpus=48`) con los mismos 64/24 ranks.
- **18/11/2026: explosión de `2e10_s7102` en e00,** al paso 67 000 (67 ps a 2000 K, semilla 7102). Antes de cortar, LAMMPS avisó que se superó el rhomax de la tabla EAM; después halt_T con T = 201 751 K. Se relanza con otra semilla (8102).
- **18/11/2026: explosión de `1e12_s7121` en q02** (1900 → 1800 K; halt_T con T = 271 852 K, job 131972). Reseed 4245 (job 132013) y pasó.
- **18/11/2026: explosión de `1e11_s7111` en s01** (2000 → 1900 K; halt_T con T = 285 008 K, job 131974). Reseed 4244 (job 132011) y pasó.
- **`2e10_s7102` explotó tres veces en total.** e00 con la semilla 7102 (arriba). Después s01 (2000 → 1900 K): primero con la semilla original al paso 3 876 000 (job 131980, T = 382 619 K) y después **otra vez con el reseed 4243** al paso 1 094 000 (job 132009, T = 194 523 K). Es la situación del paso 4, "si la misma etapa vuelve a explotar con otra semilla, parar y revisar"; se probó una tercera semilla (5243, job 132053) y pasó. **En esa corrida que pasó, LAMMPS también avisó que se superó el rhomax** (cerca del paso 4,94 M de s01), pero no hubo halt: en el thermo (cada 10 000 pasos) T queda en ~1930 K (máximo 2015 K), sin saltos, y Ep es continua. Con esa cadencia, un evento de pocos ps podría no verse.
- **`2e10_s7101` explotó tres veces en total.** s01 (2000 → 1900 K) con la semilla original (job 131968, T = 319 495 K); pasó con el reseed 4242 (job 132007). Después q02 (1900 → 1800 K) con la semilla heredada de s01, 4242 (job 132007, T = 223 252 K), y otra vez con el reseed 5242 (job 132051, T = 218 486 K). Es la segunda vez que se da la situación del paso 4, "si la misma etapa vuelve a explotar con otra semilla, parar y revisar". Como con `2e10_s7102`, se siguió con una tercera semilla (6242, job 132119) y pasó.
- **El aviso de rhomax precede a todas las explosiones** (las 8 corridas que cortaron con halt_T lo tienen). La única corrida terminada que lo tiene es el s01 de `2e10_s7102` (job 132053). Las demás etapas terminadas de las 6 réplicas no lo tienen, incluidas las 18 de `2e10_s7101`. Ver `potencial_eam/` (bolsillo de pares Cu a ~1,7 Å).
- **El nodo c128 donde corrió `2e10_s7102` tenía el reloj en junio de 2023** (zona HDT). Las fechas de `bitacora_corrida.txt` y `TERMINADO` de esa réplica están mal; las duraciones están bien (~3,5 h por tramo de 5 M pasos = 400 pasos/s, como en el benchmark). Las anotaciones a mano en la bitácora (hora −03) son las fechas reales. Los primeros jobs de `2e10_s7101` (131968, 132007, 132051) también tienen fecha de junio de 2023. Desde el job 132119, las fechas son correctas (en hora HST).
- **24/11/2026: resultados traídos a Negishi** (`resultados_replicas_20261124.tar`, 2,6 GB, sha256 OK): `1e12_s7121`, `1e12_s7122`, `1e11_s7111`, `1e11_s7112` y `2e10_s7102`, completas con dumps.
- **29/11/2026: llegó la última** (`resultados_replicas_20261127.tar`, 528 MB, sha256 OK): `2e10_s7101`, completa con dumps (terminó el 26/11). Los `validacion/log.*` del tar son idénticos a los que ya estaban.

### 4. Si una etapa explota
Pasó una vez en 2e10, en el tramo 2 (ver `rate_2e10/ESTADO_PROYECTO_meltquench_1e10.md`). Si `fix halt` corta o LAMMPS termina sin restart, `correr.pbs` escribe `FALLO` y los jobs siguientes de la cadena salen sin correr.

**Recuperación**, la misma que se usó en Negishi:
```
cd <réplica>
cat FALLO                       # qué etapa y qué log
echo 4242 > reseed.<etapa>      # semilla nueva: velocidades nuevas a T0 + 0,5 ns NPT a T0, y después la etapa completa
                                # (en e00, reseed.e00 reemplaza la semilla de la réplica; los in.e00 de antes del 18/11 no lo leen: cambiar la semilla con sed)
rm FALLO
cd .. && ./lanzar.sh <réplica> <n_jobs> <clase>
```
Anotar la recuperación en `bitacora_corrida.txt`. Si la misma etapa vuelve a explotar con otra semilla, parar y revisar.

### 5. Traer los resultados (sol67 → pendrive → Negishi)
1. **En sol67:** `./juntar_resultados.sh` (todas las réplicas con `TERMINADO`), o `./juntar_resultados.sh --sin_dumps` para traer solo lo liviano. Genera `resultados_replicas_<fecha>.tar` y su `.sha256`.
   - **Con dumps:** ~0,5 GB por réplica. Hacen falta para Voronoi y Tg por regiones.
   - **Sin dumps:** ~15 MB por réplica.
   - **Los restart no se traen:** son de lammps/2025. En Negishi se usa el `data` final.
2. Pendrive → PC → `scp resultados_replicas_* aaabt@negishi.rcac.purdue.edu:/scratch/negishi/aaabt/bmg_cuzrag/replicas/`.
3. **En Negishi:** `sha256sum -c resultados_*.sha256 && tar -xf resultados_*.tar`. Cada réplica recupera su carpeta con los logs, el vidrio y los dumps.

### 6. Qué se analiza al volver (`analisis_replicas.py`)
- **Ep, ρ y V/N finales a 300 K**, de las últimas líneas de `log.dat.r18`, como en Negishi. Se comparan con el vidrio de Negishi de la misma tasa y con la sd predicha por los octantes: ±0,3 meV/átomo, ±0,008 Å³/átomo, ±0,003 g/cc.
- **Tg** con `structural_analysis/compute_tg.py`, sin cambios, sobre los `log.dat` de s01–q17; la predicción es sd ≤ 6–11 K.
- **Voronoi del vidrio final** (Cu-ico, Zr FK, CN); la predicción es ±0,2 %.
- **Efecto de plataforma.** sol67 usa otra versión de LAMMPS y otro compilador. Si las dos réplicas de 1e12 y las dos de 2e10 quedan corridas en el mismo sentido respecto de Negishi, puede ser un efecto sistemático de máquina. Por eso la diferencia 1e12 − 2e10 también se calcula **solo entre réplicas de sol67**.

**Script:** `module load anaconda/2024.02-py311 && python analisis_replicas.py` (sin `-I`: OVITO está en el site de usuario). Tarda ~15 s; Voronoi queda en `analisis/cache_voronoi/`. Toma solo las réplicas que tienen `TERMINADO`. Salidas: `analisis/valores_por_vidrio.csv`, `analisis/resumen.txt` y `analisis/figs/rep_*.png` (banda = vidrio de Negishi ± sd predicha por octantes; lleno = Negishi, hueco = sol67).

**El mismo criterio para Negishi y para las réplicas:**
- final a 300 K = promedio de los últimos 0,5 ns de la relajación (Negishi: `relax300K_*.log.dat`);
- Tg solo sobre la rampa, con la curva de Negishi promediada por bloques a la cadencia de las réplicas (1 K). Así se reproduce la Tg oficial a ≤ 0,4 K: ni la cadencia ni las filas de relajación que traen los CSV de 1e11 y 1e12u la mueven;
- el Voronoi de Negishi recalculado coincide exactamente con la caché de octantes.

**Resultado (29/11/2026, las 6 réplicas: n = 3 por tasa contando el vidrio de Negishi; 6 grados de libertad):**

| magnitud | sd entre vidrios observada (combinada) | predicha por octantes | obs/pred (IC 95 %) |
|---|---|---|---|
| Ep | 0,21 meV/átomo | 0,31 | 0,66 (0,42–1,45) |
| V/N | 0,0011 Å³/átomo | 0,0078 | **0,14** (0,09–0,31) |
| ρ | 0,00046 g/cc | 0,0033 | **0,14** (0,09–0,31) |
| Tg(Ep) | 2,6 K | ≤ 9 (cota) | 0,29 |
| Cu-ico | 0,17 % | 0,22 | 0,80 |
| Zr FK | 0,13 % | 0,15 | 0,89 |
| CN | 0,0033 | 0,0042 | 0,77 |

La versión con 5 réplicas (24/11, sin `2e10_s7101`) quedó en `analisis/resumen_5replicas_20261124.txt` y `analisis/valores_por_vidrio_5replicas_20261124.csv`. La sexta réplica no cambia ninguna conclusión.

- **Densidad: los octantes sobrestimaron ~7 veces la variación entre vidrios.** Con la sd observada, ρ sí se resuelve entre tasas vecinas: 1e12 − 1e11 = −0,0059 g/cc y 1e11 − 2e10 = −0,0041 g/cc, ≥ 10 sd (≥ 4 sd aun con el extremo alto del IC). Los 3 vidrios de 2e10 dan 7,4712, 7,4711 y 7,4710 g/cc. Esto contradice la conclusión de la Etapa 2c en `estructura_deformacion/README.md`. Una hipótesis a probar: el volumen de Voronoi sumado por región tiene un ruido de borde estático que la covarianza entre dos fotos no saca, y ese ruido no escala como volumen.
- **Orden local (Voronoi de una foto): la predicción se cumple** (obs/pred 0,84–0,98).
- **Ep y Tg:** la variación queda por debajo de lo predicho, lo que es compatible con la predicción (en Tg era una cota superior).
- **Plataforma:** Ep, ρ y Voronoi no muestran nada sistemático (z medio ≤ 0,3). **Tg sí: las 6 réplicas dan más alto que Negishi** (+1,9 a +5,4 K en la Tg media, +3,1 K de promedio; `2e10_s7101` da +3,8 K). Con signos al azar eso pasaría 1 vez en 32, aunque es menos significativo de lo que parece porque las réplicas de una misma tasa comparten el vidrio de Negishi. Queda confirmado, pero sin explicación: puede venir de la máquina o del protocolo (1 ns a 2000 K en lugar de 2 ns). Con estos datos no se pueden separar. Las diferencias entre tasas solo con sol67 coinciden con las de todos los vidrios.
- **De paso:** en `structural_analysis/1e12u/Tg_1e12u.csv`, la fila "final" de 2e10 (Ep −4,83682, ρ 7,4705) sale del final de la rampa, porque el CSV de 2e10 no tiene la relajación. Relajado da Ep −4,83718 eV/átomo y ρ 7,4712 g/cc. 1e11 y 1e12u sí salen de la relajación.

## Archivos

| archivo | qué es |
|---|---|
| `generar.py` | genera las carpetas de réplica (inputs `in.e00` … `in.r18` y `etapas.txt`); no pisa resultados |
| `correr.pbs` | corre las etapas de una réplica, con la receta paralela de sol67 |
| `estado.sh` | resumen del estado de todas las réplicas |
| `analisis_replicas.py` | análisis de la sección 6 → `analisis/` |
| `lanzar.sh` | `qsub` con clase de nodo y cadena de n jobs (`afterany`) |
| `empaquetar.sh` / `juntar_resultados.sh` | ida y vuelta por pendrive, con sha256 |
| `comun/` | potencial, líquido de 2000 K en `data` y `SHA256SUMS.txt` |
| `validacion/` | `in.validacion`, `in.benchmark`, `validar.pbs` y el vidrio 1e12u en `data` |
| `<tasa>_s<semilla>/` | una carpeta por réplica; ahí quedan restarts, logs y dumps |
