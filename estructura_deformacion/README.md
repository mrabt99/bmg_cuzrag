# estructura_deformacion: relación entre la estructura inicial y los mecanismos de deformación

Carpeta creada el 17/11/2026 a pedido del usuario. Junta todo lo que asocia la estructura (Voronoi, BOO, icosaedros, Frank-Kasper) con la deformación (η de von Mises, D²min, STZ, nucleación). **Es un análisis en curso.** El 18/11/2026 el usuario pidió una sección propia en la bitácora (sección 10, marcada como preliminar: `bitacora/secciones/10_estructura_deformacion.tex`, figuras `bitacora/figuras/fig_ed_evolucion.py`); la fuente de verdad sigue siendo esta carpeta.

## Qué hay y de dónde viene

- **Datos por caso:** se quedan en `mechanical/matrix/<caso>/analysis/` (`structure/`, `stz/`, `eta_loncha.npz`), al lado de los dumps. Los scripts los leen de ahí con la ruta absoluta `M`.
- `scripts/`: se mudaron con `git mv` desde `mechanical/matrix/scripts/`. Solo se cambiaron las rutas, no la lógica:
  - `M` = `mechanical/matrix` (casos, `manifest.csv`, `resumen.csv`);
  - `ED` = esta carpeta (`datos/`, `figs/`).

  Verificado: `nucleacion_figuras.py` reproduce idéntico `nucleacion_resumen.txt`.

| script | qué hace | salidas (`datos/`, `figs/`) |
|---|---|---|
| `structure_evolution.py` | Voronoi en los 41 cuadros de cada tracción (OVITO) | `<caso>/analysis/structure/voro_frames.npz` |
| `structure_vs_mechanics.py` | CN e icosaedros contra σ–ε | `estructura_vs_mecanica.csv`, `figs/estructura_*.png` |
| `stz_analysis.py` | D²min por ventana de Δε = 0.01, umbral p99.9 de la 1.ª ventana, clusters, control al azar | `<caso>/analysis/stz/stz_d2min.npz`, `stz_windows.csv` |
| `stz_figures.py`, `stz_largest_cluster_shape.py` | figuras de STZ y forma del cluster mayor | `stz_resumen.txt`, `stz_mayor_cluster.csv`, `figs/stz_*.png` |
| `nucleacion.py`, `nucleacion_figuras.py` | dónde nace la actividad: logística, riesgo relativo, celdas | `nucleacion_*.csv/txt`, `figs/nucleacion_resumen.png` |
| `evidencia_ico.py`, `ico_survival_eta.py` | pruebas A/B/C y supervivencia tipo Méndez | `evidencia_ico*.csv/txt`, `ico_survival_eta_1e9.csv` |
| `eta_loncha.py` (nuevo, OVITO) | η acumulada desde ε = 0 hasta 0.02 … 0.20, posiciones de ε = 0 | `<caso>/analysis/eta_loncha.npz` |
| `fig_mec_eta_loncha.py` (nuevo) | mapas de η a 0.06 y 0.10 y η por celdas contra fracción ico | `figs/mec_eta_*.png` |
| `evolucion_deformacion.py` (nuevo) | evolución con ε: mapas de STZ y de η sobre la loncha z < 12 Å (la de los mapas de q6), curvas contra ε | `datos/evolucion_deformacion.csv`, `figs/stz_loncha_*`, `figs/eta_loncha_*`, `figs/evol_*`, `figs/hoja_*` |

Uso: la mayoría corre con `/scratch/negishi/aaabt/venv_structural/bin/python`. Los que dicen OVITO necesitan `module load anaconda/2024.02-py311` y `python`.

## Primeros resultados (17/11, tracción en x, 300 K, 1e9 s⁻¹; 1e11, 2e10 y qgrad_ext; la 1e12u se sumó después, ver abajo)

- **La protección de los icosaedros depende de ε.** P(activo | Cu-ico) / P(activo | otro Cu), por ventana:
  - ≈ 0–0.4 antes del pico (ε ≤ 0.06);
  - ≈ 0.5–0.7 en el pico;
  - ≈ 0.8–1.1 en el flujo (ε ≥ 0.12).

  Los icosaedros frenan el *inicio* de la plasticidad. Una vez que el vidrio fluye, esa memoria se borra.
- η de los Cu-ico en clusters de 5 o más, frente a los otros Cu: mínimo ≈ 0.77–0.80 en ε ≈ 0.06–0.10; sube a 0.87–0.90 en 0.20.
- **Celdas de ~10.5 Å**, Spearman entre η y fracción ico: de −0.07 a −0.22. Lo más fuerte es qgrad_ext antes del pico.
- **STZ:**
  - activos: 0.2 % en ε = 0.03 → 2–3 % en 0.07 → 4–9 % en 0.10–0.20;
  - tamaño medio de cluster: 3–4 átomos al principio → 9–10 en el pico → 11–55 después;
  - qgrad_ext en ε = 0.10 tiene un cluster de 4759 átomos (avalancha que percola justo después del pico).

## Pendientes

- Plan completo (estadística, nucleación y coalescencia, fractura, 3D): `PLAN.md` (17/11/2026).

## 1e12u sumada (17/11/2026)
- Por caso (OVITO, log `datos/ovito_1e12u.log`): `structure_evolution.py --sample 1e12u` (15 casos: 300 K × 3 tasas, 450 y 540 K a 1e9), `stz_analysis.py` (mismos 15; filas agregadas a `datos/stz_windows.csv`, respaldo `stz_windows.csv.bak_pre_1e12u`), `eta_loncha.py 1e12u_300K_1e9_x`.
- Copias nuevas (originales intactos): `stz_figures_1e12u.py` → `datos/stz_resumen_1e12u.txt`, `figs/stz_*_1e12u.png` (reproduce idénticas las otras muestras); `stz_largest_cluster_shape_1e12u.py` (sin correr). `nucleacion.py --sample 1e12u --tag _1e12u` → `datos/nucleacion_casos_1e12u.csv`, `nucleacion_indices_1e12u.csv`.
- 1e12u (300 K, 1e9): activos estacionarios 3.49 % (vieja 3.62), tamaño medio 10.4 (10.6), mayor 149 (143); actividad relativa Cu-ico 0.58 (0.64), Cu no-ico 1.18, Zr CN15 0.82, Ag 1.12. AUC M4 0.593 (0.577); coef ico −0.13, entorno ico −0.16; riesgo relativo Cu ⟨0,0,12,0⟩ 0.42–0.56 según la tasa.
- **Los tres que faltaban, rehechos con 1e12u (17/11/2026, a pedido):**
  - `evidencia_ico_1e12u.py` (copia; solo procesa las muestras de SAMPLES) → `datos/evidencia_ico_1e12u.csv`, `evidencia_ico_resumen_1e12u.txt`, `figs/evidencia_ico_1e12u.png`. (B) pares emparejados 1e12u: razón 0.60 / 0.56 / 0.51 (1e8/1e9/1e10; vieja 0.51/0.47/0.46); las demás muestras 0.30–0.44. La protección local sigue en todos los vidrios y es la más débil en el rápido. (C) inicio 0.5 %: 1e12u 0.027 / 0.039 / 0.059 (vieja 0.026 / 0.034 / 0.061): sigue siendo el que arranca antes a 1e8 y 1e9, pero a 1e9 por menos (0.003 contra 1e11). (A, control qgrad exploratorio) igual que antes: Ep predice 2.320 (obs. 2.263), f_ico 2.439.
  - `structure_vs_mechanics_1e12u.py` (copia) → `datos/estructura_vs_mecanica_1e12u.csv`, `datos/estructura_resumen_1e12u.txt`, `figs/estructura_*_1e12u.png`. 1e12u: f0 = 0.0763 (vieja 0.0754), pérdida al pico 9.8 / 12.3 / 17.5 %, supervivencia a 0.20 ≈ 0.11. Correlaciones con 4 vidrios: σmax vs Ep r = −1.00, vs f_ico +0.99 (igual que antes).
  - `evolucion_deformacion.py` vuelto a correr tal cual (ya leía 1e12u); salidas anteriores en `respaldo_pre_1e12u_evolucion/`. 1e12u: P(activo|Cu-ico)/P(activo|otro Cu) 0.21–0.25 en ε 0.02–0.04, 0.48–0.49 en 0.05–0.06, 0.64–0.69 en 0.07–0.09 → ≈1 en el flujo (mismo patrón que 1e11); η de Cu-ico en clusters / Cu: mínimo 0.76 en ε = 0.06; Spearman de celdas −0.08 a −0.13. Único aviso de estilo: `evol_eta_celdas` (Spearman adimensional, benigno).

## Etapa 2a del PLAN: estadística con lo que ya existe (18/11/2026)

`scripts/estadistica_2a.py` (anaconda: OVITO + sklearn; ~5 min) y `scripts/estadistica_2a_figuras.py` (venv). Entran 60 tracciones de 2e10, 1e11, 1e12u y qgrad_ext (sin qgrad ni la 1e12 vieja): a 300 K, 3 direcciones × 3 tasas; a 450/540 K, 3 direcciones a 1e9; a 750/900 K solo 2e10. Mismas definiciones que `nucleacion.py`. Salidas: `datos/estadistica_2a_{casos,ventanas,combinado,diferencias,techo,transferencia}.csv`, `datos/estadistica_2a_resumen.txt`, `datos/estadistica_2a_boot.npz` y `figs/ed2a_{R_eps,auc_techo,dauc_ico}.png`. `datos/cache_2a/` guarda los descriptores del cuadro 0 (26 MB, se regenera; no va a git).

**Método.**
- IC 95 % por bootstrap espacial en 4³ = 64 bloques de ~26 Å.
- Los combinados usan bootstrap **conjunto**: los mismos bloques en todas las realizaciones de un vidrio, porque comparten la estructura.
- AUC con validación cruzada espacial en 8 octantes.
- ΔAUC_ico = AUC(M4) − AUC(M4 sin ico ni entorno ico).
- Permutación ingenua: no tiene en cuenta la correlación espacial. Se informa, pero el criterio es el IC por bloques.
- Controles: CN e ico recalculados coinciden al 100 % con `voro_frames.npz`. El AUC M4 de x/1e9 reproduce el de `nucleacion.py`: 0,602 contra 0,608 con media caja.

**Hecho verificado que cambia la lectura de las "realizaciones".** Para un mismo vidrio y T, las 9 (o 3) tracciones parten del **mismo cuadro 0**, con las mismas posiciones y las mismas velocidades. El `read_restart` no crea velocidades nuevas. Las realizaciones difieren solo en la dirección y la tasa de carga. **No son réplicas térmicas independientes.** Eso sigue haciendo falta, y es la 2b.

**Resultados.**
1. **La protección de los icosaedros es real y robusta.** R = P(activo | Cu-ico)/P(activo | otro Cu) antes del pico, a 300 K:

   | vidrio | R | IC 95 % |
   |---|---|---|
   | 2e10 | 0,31 | [0,26; 0,35] |
   | 1e11 | 0,34 | [0,29; 0,38] |
   | 1e12u | 0,46 | [0,40; 0,51] |
   | qgrad_ext | 0,30 | [0,26; 0,34] |

   El IC excluye 1 en 56 de los 60 casos. Las excepciones son los 3 de 900 K (líquido) y 1e12u 450 K y, que queda en el límite, con [0,49; 1,04].
2. **Depende del vidrio, pero solo el rápido se separa.** R(2e10)/R(1e12u) = 0,68 [0,55; 0,83] y R(1e11)/R(1e12u) = 0,73 [0,60; 0,88]. En cambio 2e10, 1e11 y qgrad_ext no se distinguen entre sí: los cocientes están entre 0,93 y 1,12 y todos los IC incluyen 1.
3. **Rango de ε (1e9, x+y+z combinadas).** El efecto es significativo (IC < 1) hasta ε ≈ 0,13–0,16 a 300 K, no solo antes del pico. En las primeras ventanas R vale 0,2–0,45; en 0,10 ronda 0,8 y en 0,17–0,20 vale ≈ 1. qgrad_ext sigue por debajo de 1 hasta 0,20. Esto corrige la lectura del 17/11 ("≈ 0,8–1,1 en el flujo, memoria borrada"): a ε 0,11–0,16 quedan R ≈ 0,8–0,9 que sí son significativos.
4. **Lo que agregan los icosaedros a la predicción es real pero chico.** ΔAUC_ico a 300 K:

   | vidrio | ΔAUC_ico | IC 95 % |
   |---|---|---|
   | 1e12u | +0,014 | [0,009; 0,018] |
   | 1e11 | +0,023 | |
   | 2e10 | +0,025 | |
   | qgrad_ext | +0,026 | [0,020; 0,033] |

   Es mayor en los vidrios lentos: 2e10 − 1e12u = +0,011 [0,004; 0,017]. Con T baja en 1e12u, hasta +0,005 [−0,001; 0,009] a 540 K, y se mantiene en 2e10. El AUC M4 total es 0,59–0,61.
5. **La dispersión entre realizaciones supera al IC de un caso.** sd(log R) entre las 9 realizaciones es 0,21–0,34; dentro de un caso, por bootstrap, es 0,16–0,20. La dirección y la tasa de carga mueven R más que el ruido espacial, así que **un caso solo subestima la incertidumbre**. Hay que usar los combinados.
6. **Techo dinámico.** Se toma como predictor la actividad media de las otras 8 trayectorias del mismo vidrio y se deja una afuera. Da AUC 0,66–0,69 a 300 K, contra 0,59–0,61 de la estructura (`figs/ed2a_auc_techo.png`). La estructura captura ~55–60 % de la señal reproducible: (AUC − 0,5)/(techo − 0,5).
   - **La dirección pesa mucho.** Una sola trayectoria en la *misma dirección*, con otra tasa, predice 0,57–0,60. En la *misma tasa* y otra dirección, solo 0,53. Dónde se activa depende de la orientación de la carga respecto del entorno local, y M4 no ve la orientación. Es la mejora más clara: descriptores tensoriales (tensión atómica inicial, fluencia local en la dirección de carga).
   - **Salvedad.** Las trayectorias en la misma dirección comparten posiciones y velocidades iniciales. Parte de su acuerdo puede ser memoria dinámica de los primeros ps y no estructura, así que el techo es una cota optimista. El techo limpio es el de la 2b.
   - A 450/540 K hay solo 2 trayectorias más, y en otra dirección, así que el techo queda en 0,54–0,57.
   - A 750/900 K (líquido) el techo es ≈ 0,51–0,53, pero M4 da 0,68. Ahí la actividad la fija la especie (movilidad de Cu/Ag), no una memoria estructural.
7. **Transferencia.** Un M4 entrenado en x predice y, z del mismo vidrio igual que la validación cruzada (0,59–0,62 a 300 K). Entrenado en un vidrio y probado en otro pierde solo 0,01–0,02 (0,57–0,61): la relación estructura → actividad es casi la misma en los 4 vidrios.

**Lectura.** La correlación existe y no es un artefacto de una sola realización. Es local (ver vóxeles en `nucleacion_resumen.txt`), más fuerte en los vidrios lentos y dura hasta ε ≈ 0,15. Como predictor, los icosaedros aportan ~0,02 de AUC. Lo que falta para llegar al techo depende sobre todo de la dirección de carga, y eso apunta a descriptores orientacionales y a la 2b.

## Etapa 2b del PLAN: ensamble isoconfiguracional (18/11/2026)

**Corridas.** Están en `mechanical/matrix/isoconf/`: `in.tension_isoconf` y `isoconf.sbatch`. Son 4 vidrios × 11 réplicas, arrays 46192458 (prueba: 1e12u s0 y s1) y 46192881 (las otras 42). Las 44 completaron, cada una con 49 cuadros, en 6,6–9,6 min por réplica.
- **Punto de partida:** el `ref.restart` de la tracción x/1e9/300 K, que es exactamente el cuadro 0. Se verificó: |Δx₀| = 0.
- **Velocidades:** seed 0 = control con las velocidades originales; seeds 1–10 = `velocity create` a 300 K.
- **Alcance:** hasta ε = 0,12, con dumps cada Δε = 0,0025.

**Análisis.** `scripts/isoconf_analisis.py` → `datos/isoconf_{replicas,vidrios,control}.csv`, `datos/isoconf_resumen.txt`, `isoconf/propension_<vidrio>.npz`.
- **Umbral:** el de la tracción original del vidrio, común a las 10 réplicas.
- **Propensión p:** fracción de réplicas en que el átomo está activo antes del pico.
- **Propensión continua q:** media de log₁₀(máx. D²min antes del pico / umbral).

**Resultados.**

| vidrio | confiabilidad de q | techo AUC | R_p (IC 95 %) | R² M4 sobre q | % de lo reproducible | AUC por réplica (M4) | ΔAUC_ico |
|---|---|---|---|---|---|---|---|
| 2e10 | 0,88 | 0,83 | 0,36 [0,28; 0,44] | 0,084 | 9,5 % | 0,586 | +0,020 |
| 1e11 | 0,89 | 0,82 | 0,37 [0,30; 0,45] | 0,076 | 8,6 % | 0,598 | +0,018 |
| 1e12u | 0,87 | 0,79 | 0,52 [0,43; 0,61] | 0,079 | 9,0 % | 0,600 | +0,015 |
| qgrad_ext | 0,89 | 0,84 | 0,30 [0,25; 0,35] | 0,109 | 12,3 % | 0,602 | +0,026 |

- **Columnas:** la confiabilidad es Spearman-Brown entre mitades de réplicas. El techo es el AUC que da la media de las otras 9 réplicas como predictor. R_p = ⟨p | Cu-ico⟩ / ⟨p | otro Cu⟩. El % de lo reproducible es R² / confiabilidad.

1. **Dónde se activa el vidrio está fijado en gran parte por la configuración inicial.** La confiabilidad de q es 0,87–0,89, y con 9 réplicas se predice la décima con AUC ≈ 0,8. En la 2a el techo era 0,66–0,69: una sola trayectoria por carga es muy ruidosa. Entre dos réplicas, el Spearman de D²min en una ventana es apenas 0,13–0,20.
2. **Los descriptores de Voronoi explican solo ~9–12 % de esa parte reproducible.** El AUC por réplica sigue en ≈ 0,60. Los icosaedros aportan ΔAUC ≈ +0,015–0,026, igual que en la 2a.
3. **La protección icosaédrica se confirma con la propensión** y con el mismo orden que en la 2a: 1e12u es el más débil (0,52) y 2e10, 1e11 y qgrad_ext quedan en 0,30–0,37.
4. **Control seed 0 contra la original.** D²min idéntico en las ventanas de ε 0,01 y 0,02, es decir los primeros 20 ps. Desde 0,03 el Spearman baja a 0,35 y después a 0,15–0,20, lo mismo que entre réplicas independientes. **La memoria de las velocidades dura ~20 ps**, así que en la 2a, que comparte velocidades iniciales, no infla nada más allá de las dos primeras ventanas a 1e9.
5. **Pista para un descriptor mejor: la blandura vibracional.** Se toma D²min en la ventana elástica (ε < 0,01), que a 300 K es amplitud térmica. Medido en las réplicas 1–5, predice la plasticidad de ε 0,01–0,06 en las réplicas 6–10 sin circularidad:
   - Spearman 0,32–0,35;
   - AUC para "activo en ≥ 3 de 5" de 0,63–0,68, contra 0,61–0,65 de M4.

   Va en la línea del volumen de flexibilidad (Ding *et al.* 2016). Es el próximo descriptor para probar en serio: ⟨u²⟩ de una NVT corta sin deformar, combinado con Voronoi.

## Etapa 2c, chequeo previo sin jobs: variación entre vidrios estimada por octantes (18/11/2026)

**Pregunta.** Con un vidrio por tasa, ¿las diferencias entre tasas son mayores que lo que variaría otro vidrio de la misma tasa?

**Método.** `scripts/octantes_2c.py` (OVITO) y `scripts/eam_py.py`.
- **Energía por átomo:** EAM en Python; reproduce la Ep de LAMMPS a 0,08 µeV/átomo.
- **Regiones:** la caja se parte en 8 octantes y en 64 bloques. Se toma sd(caja) ≈ sd(región)/√n. Que 8 y 64 coincidan confirma que las regiones son casi independientes.
- **Ruido térmico:** se quita con la covarianza entre dos fotos del mismo vidrio separadas 50 ps (fin de la relajación y cuadro 0 de la tracción).
- **Composición local:** se corrige, porque la composición de la caja está fija. Ep, V/N y CN se recombinan por especie con la composición global, y a las fracciones se les resta la regresión en x_Cu y x_Ag. Sin esta corrección, la sd de Ep salía 10 veces mayor.
- **Salidas:** `datos/octantes_300K.csv`, `octantes_tg.csv`, `octantes_resumen.txt` y la caché `datos/cache_octantes/` (1,2 GB, no va a git).

**Resultados a 300 K** (sd(caja) = dispersión esperada entre vidrios de la misma tasa):

| magnitud | sd(caja) | tasas vecinas | 1e12u − 2e10 |
|---|---|---|---|
| Ep | 0,27–0,36 meV/átomo | 3,1–4,0 meV = 7,5–8,4 sd | 7,1 meV = 16 sd |
| Cu-ico | 0,18–0,24 % | 0,8–1,1 % = 3–4 sd | 2,0 % = 7 sd |
| Zr FK (Z14–16) | 0,07–0,12 % | 2,4–2,8 sd | 4,9 sd |
| CN | 0,003 | 2,4–2,6 sd | 5,1 sd |
| V/N | 0,007–0,009 Å³/átomo (sobrestimado ~7×, ver corrección abajo) | 0,011 Å³ = 1,0–1,1 sd | 2,1 sd |
| ρ | 0,003 g/cc (sobrestimado ~7×, ver corrección abajo) | 1,0–1,1 sd | 2,0 sd |

**Tg por región**, desde Ep(T) con los cuadros del temple, una foto cada 10 K:

| vidrio | Tg de la caja con los mismos cuadros | Tg oficial (Ep) | sd(caja) |
|---|---|---|---|
| 2e10 | 638,5 K | 637,2 K | ≤ 7–9 K |
| 1e11 | 667,8 K | 663,0 K | ≤ 6–11 K |
| 1e12u | 690,7 K | 698,0 K | ≤ 6–7 K |

- **Es una cota superior:** incluye el ruido de ajuste de una foto por región.
- **Diferencias entre tasas vecinas:** 23–29 K, o sea ≥ 2–3 sd aun con la cota.
- **Tg(V) por región no se puede medir así.** El V/N de una región fluctúa demasiado y las dos rectas no se separan: con 64 regiones salen valores de miles de K. Es una limitación del método, no un resultado.

**Conclusión.** Para Ep, orden local (Cu-ico, FK, CN) y Tg, un vidrio por tasa alcanza: las diferencias superan con holgura la variación entre muestras. ~~**La densidad no se resuelve entre tasas vecinas** (~1 sd). Eso es físico: son las fluctuaciones de densidad congeladas en Tg, ~0,05 % en una caja de 65 536 átomos. La tendencia monótona en los 4 vidrios es solo indicativa; el orden se daría por azar 1 vez en 24. La 2c (más vidrios) solo hace falta si se quiere afirmar la dependencia de ρ con la tasa. En ese caso, fuera de Negishi.~~ (refutado, ver abajo)

**Corrección con vidrios independientes (29/11/2026).** Con 3 vidrios por tasa (el de Negishi y 2 de sol67; ver `replicas/README.md`, sección 6), la sd(ρ) observada es 0,00046 g/cc, ~7 veces menos que lo predicho (obs/pred 0,14, IC 95 % 0,09–0,31; lo mismo para V/N). **ρ sí se resuelve entre tasas vecinas:** 1e12 − 1e11 = −0,0059 g/cc y 1e11 − 2e10 = −0,0041 g/cc, ≥ 10 sd (≥ 5 sd aun con el extremo alto del IC).
- **Orden local:** la predicción se cumple (obs/pred 0,8–0,9 para Cu-ico, Zr FK y CN).
- **Ep y Tg:** varían menos de lo predicho (obs/pred 0,66 y 0,29; en Tg la predicción era una cota).
- **Conclusión:** sigue valiendo que un vidrio por tasa alcanza para Ep, orden local y Tg, y ahora también vale para ρ.
- **Por qué falló para el volumen:** el método de octantes sobrestima la variación de volumen entre vidrios. Una hipótesis es el ruido de borde estático del volumen de Voronoi sumado por región: no lo saca la covarianza entre dos fotos y no escala como volumen.
- **Estado:** la 2c (más vidrios) ya está hecha en sol67.
