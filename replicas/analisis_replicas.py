#!/usr/bin/env python3
"""Análisis de las réplicas de sol67 (README.md, sección 6): ¿cuánto varían entre sí los vidrios independientes de una misma tasa,
y alcanza esa variación con lo que predijo el chequeo por octantes (estructura_deformacion/README.md, "Etapa 2c")?

Vidrios: el de Negishi de cada tasa (2e10, 1e11, 1e12u) + cada réplica con TERMINADO en replicas/<tasa>_s<semilla>/ (se suman solas
cuando llegan, p. ej. 2e10_s7101).

Qué mide, con EL MISMO criterio para Negishi y para las réplicas:
  1. Final a 300 K: Ep, V/N, ρ, T, P = promedio de los últimos 0,5 ns de la relajación de 10 ns.
       réplicas: log.dat.r18 (una fila cada 100 000 pasos -> últimas 5 filas)
       Negishi:  rate_<tasa>/prod_<tasa>/relax300K_N65536_<tasa>.log.dat (una fila cada 10 000 pasos -> últimas 50)
  2. Tg(V) y Tg(Ep) con compute_tg.py tal cual (bines de 10 K, rectas 900-1200 K y 300-600 K), SOLO sobre la rampa 2000 -> 300 K.
       réplicas: log.dat.s01 ... log.dat.q17 (100 filas por tramo de 100 K = una cada 1 K)
       Negishi:  structural_analysis/<tasa>/thermo_<tasa>.csv recortado a la rampa (sin las filas de la relajación, que en 1e11 y 1e12u
                 están en el CSV y caen en la ventana vítrea) y promediado por bloques a la misma cadencia de 1 K que las réplicas.
     Para Negishi también se informan la Tg con la cadencia original y la oficial (structural_analysis/1e12u/Tg_1e12u.csv), para ver
     cuánto pesan la cadencia y las filas de la relajación.
  3. Voronoi del vidrio final (glass300K_*.dump, una foto): fracción de Cu <0,0,12,0> entre los Cu, fracción de Zr Frank-Kasper Z14-16
     entre los Zr, CN media. OVITO por defecto, mismas definiciones que estructura_deformacion/scripts/octantes_2c.py. Para Negishi se
     recalcula y se compara con la caché de octantes (datos/cache_octantes/<tasa>_glass300K.npz): tiene que coincidir.

Comparaciones (analisis/resumen.txt):
  - sd entre vidrios observada por tasa y combinada (pooled) contra la sd predicha por octantes (datos/octantes_300K.csv, 64 regiones:
    sd_caja_est para promedios temporales, sd_caja_una_foto para Voronoi de una foto; Tg: cota de datos/octantes_tg.csv, Ep).
  - Diferencias entre tasas en unidades de sd de la diferencia, con la sd predicha y con la observada.
  - Efecto de plataforma: réplica - Negishi en unidades de sqrt(2)·sd predicha; si todas van para el mismo lado puede ser la máquina
    (lammps/2025 en sol67 vs 20220623 en Negishi). Por eso las diferencias entre tasas también se dan solo con réplicas de sol67.

Salidas: analisis/valores_por_vidrio.csv, analisis/resumen.txt, analisis/cache_voronoi/<vidrio>.npz, analisis/figs/rep_*.png.
Uso (OVITO está en el módulo de anaconda, no en venv_structural; corre en el login en pocos minutos, la parte pesada es Voronoi y queda en caché):
    module load anaconda/2024.02-py311
    python /scratch/negishi/aaabt/bmg_cuzrag/replicas/analisis_replicas.py   (sin -I: OVITO está en el site de usuario)
"""
import csv, sys, time, warnings
from pathlib import Path
import numpy as np

R0 = Path("/scratch/negishi/aaabt/bmg_cuzrag"); REP = R0 / "replicas"; OUT = REP / "analisis"
CACHE = OUT / "cache_voronoi"; FIGS = OUT / "figs"
for d in (OUT, CACHE, FIGS): d.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(R0 / "structural_analysis")); sys.path.insert(0, str(R0 / "estilo"))
from compute_tg import bin_by_temperature, two_branch_tg, TG_WINDOWS   # tal cual
N = 65536; T_BIN = 10.0
TASAS = ["2e10", "1e11", "1e12"]                                  # 1e12 = la unificada (1e12u)
OCT = {"2e10": "2e10", "1e11": "1e11", "1e12": "1e12u"}          # clave en los CSV de octantes / structural_analysis
TDOT = {"2e10": 2e10, "1e11": 1e11, "1e12": 1e12}
NFREQ_REP = {"2e10": 50000, "1e11": 10000, "1e12": 1000}          # pasos por fila de log.dat en las réplicas (= 1 K de rampa)
# Fin de la rampa en Negishi: se toma del primer paso de la relajación (su log.dat tiene una fila cada 10 000 pasos), no a mano: en 2e10 la rampa
# termina en 88,5 M y no en 88,0 M porque el log.dat incluye los 0,5 ns a T0 del reseed del tramo 2 (a 1800 K, fuera de las ventanas de ajuste).
def fin_rampa(t):
    return leer_logdat(R0 / f"rate_{t}/prod_{t}/relax300K_N65536_{t}.log.dat")[0, 0] - 10000
ETAPAS_RAMPA = ["s01"] + [f"q{i:02d}" for i in range(2, 18)]
OUTLOG = open(OUT / "resumen.txt", "w")
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUTLOG.write(s + "\n")


def leer_logdat(f):
    """fix ave/time: step T Ep Lx rho P (2 líneas de comentario)."""
    return np.array([[float(x) for x in l.split()] for l in open(f) if not l.startswith("#") and len(l.split()) == 6])


# ------------------------------------------------------------------ vidrios
vidrios = []   # dict(nombre, tasa, origen, ...)
for t in TASAS:
    vidrios.append(dict(nombre=f"negishi_{t}", tasa=t, origen="Negishi"))
for d in sorted(REP.glob("*_s*")):
    if (d / "TERMINADO").exists() and (d / "log.dat.r18").exists():
        vidrios.append(dict(nombre=d.name, tasa=d.name.split("_")[0], origen="sol67"))
P(time.strftime("%F %T"), "analisis_replicas.py |", ", ".join(v["nombre"] for v in vidrios))
falta = [d.name for d in sorted(REP.glob("*_s*")) if d.is_dir() and not (d / "TERMINADO").exists()]
if falta: P("sin TERMINADO (no entran):", ", ".join(falta))

# ------------------------------------------------------------------ 1. final a 300 K
for v in vidrios:
    if v["origen"] == "Negishi":
        a = leer_logdat(R0 / f"rate_{v['tasa']}/prod_{v['tasa']}/relax300K_N65536_{v['tasa']}.log.dat"); a = a[-50:]
    else:
        a = leer_logdat(REP / v["nombre"] / "log.dat.r18"); assert len(a) == 100, (v["nombre"], len(a)); a = a[-5:]
    v.update(T300=a[:, 1].mean(), Ep=a[:, 2].mean(), VN=(a[:, 3] ** 3).mean() / N, rho=a[:, 4].mean(), P300=a[:, 5].mean())


# ------------------------------------------------------------------ 2. Tg
def tg(T, Ep, V):
    Tb, Vb = bin_by_temperature(T, V, T_BIN); _, Eb = bin_by_temperature(T, Ep, T_BIN)
    return (two_branch_tg(Tb, Vb, TG_WINDOWS["liquid"], TG_WINDOWS["glass"])[0],
            two_branch_tg(Tb, Eb, TG_WINDOWS["liquid"], TG_WINDOWS["glass"])[0])


tg_neg_extra = {}
oficial = {r["muestra"]: r for r in csv.DictReader(open(R0 / "structural_analysis/1e12u/Tg_1e12u.csv"))}
OFIC = {"2e10": "2e10", "1e11": "1e11", "1e12": "1e12 unificada"}
for v in vidrios:
    t = v["tasa"]
    if v["origen"] == "Negishi":
        d = np.loadtxt(R0 / f"structural_analysis/{OCT[t]}/thermo_{OCT[t]}.csv", delimiter=",", skiprows=1)   # step,T,Ep,Lx,rho,P
        d = d[d[:, 0] <= fin_rampa(t)]
        nat = tg(d[:, 1], d[:, 2], d[:, 3] ** 3)
        blk = np.floor((d[:, 0] - 3_000_000 - 1) / NFREQ_REP[t]).astype(int)          # bloque = mismas ventanas que el ave/time de las réplicas
        u, inv = np.unique(blk, return_inverse=True)
        prom = lambda y: np.bincount(inv, weights=y) / np.bincount(inv)
        T_, E_, V_ = prom(d[:, 1]), prom(d[:, 2]), prom(d[:, 3] ** 3)
        o = oficial[OFIC[t]]
        tg_neg_extra[t] = dict(filas_rampa=len(d), bloques=len(u), TgV_nat=nat[0], TgEp_nat=nat[1], TgV_of=float(o["Tg_V_K"]), TgEp_of=float(o["Tg_Ep_K"]),
                               Ep_of=float(o["Ep_final_eV"]), rho_of=float(o["rho_final"]))
    else:
        a = []
        for st in ETAPAS_RAMPA:
            x = leer_logdat(REP / v["nombre"] / f"log.dat.{st}"); assert len(x) == 100, (v["nombre"], st, len(x)); a.append(x)
        a = np.vstack(a); T_, E_, V_ = a[:, 1], a[:, 2], a[:, 3] ** 3
    v["TgV"], v["TgEp"] = tg(T_, E_, V_); v["Tg"] = (v["TgV"] + v["TgEp"]) / 2


# ------------------------------------------------------------------ 3. Voronoi (OVITO)
ICO = np.array([0, 0, 12, 0]); FK = [np.array([0, 0, 12, k]) for k in (2, 3, 4)]
def dump_final(v):
    t = v["tasa"]
    return (R0 / f"rate_{t}/prod_{t}/glass300K_N65536_{t}.dump") if v["origen"] == "Negishi" else (REP / v["nombre"] / f"glass300K_{v['nombre']}.dump")


def voronoi(v):
    f = CACHE / f"{v['nombre']}.npz"
    if not f.exists():
        from ovito.io import import_file
        from ovito.modifiers import VoronoiAnalysisModifier
        t0 = time.time(); pv = import_file(str(dump_final(v))); pv.modifiers.append(VoronoiAnalysisModifier(compute_indices=True)); d = pv.compute(0)
        o = np.argsort(d.particles["Particle Identifier"][...]); vi = d.particles["Voronoi Index"][...][o][:, 2:6]
        np.savez_compressed(f, type=d.particles["Particle Type"][...][o].astype(int), cn=d.particles["Coordination"][...][o].astype(float),
                            vol=d.particles["Atomic Volume"][...][o].astype(float), ico=(vi == ICO).all(1), fk=np.any([(vi == z).all(1) for z in FK], 0))
        P(f"  Voronoi {v['nombre']}: {time.time() - t0:.0f} s")
    z = np.load(f); t = z["type"]; cu, zr = t == 2, t == 1
    return dict(f_cuico=(cu & z["ico"]).sum() / cu.sum(), f_zrfk=(zr & z["fk"]).sum() / zr.sum(), CN=z["cn"].mean(), VN_vor=z["vol"].mean())


for v in vidrios:
    v.update(voronoi(v))
P("## Chequeo: Voronoi de Negishi recalculado = caché de octantes")
for t in TASAS:
    f = R0 / f"estructura_deformacion/datos/cache_octantes/{OCT[t]}_glass300K.npz"
    if not f.exists(): P(f"  {t}: no está {f.name}"); continue
    z = np.load(f); ty = z["type"]; cu, zr = ty == 2, ty == 1; v = vidrios[TASAS.index(t)]
    ref = dict(f_cuico=(cu & z["ico"]).sum() / cu.sum(), f_zrfk=(zr & z["fk"]).sum() / zr.sum(), CN=z["cn"].mean())
    P(f"  {t}: " + "  ".join(f"{k} {v[k]:.6f} vs {ref[k]:.6f}" for k in ref) + ("  OK" if all(abs(v[k] - ref[k]) < 1e-9 for k in ref) else "  DIFIEREN"))

# ------------------------------------------------------------------ tabla por vidrio
COLS = ["nombre", "tasa", "origen", "T300", "P300", "Ep", "VN", "rho", "TgV", "TgEp", "Tg", "f_cuico", "f_zrfk", "CN", "VN_vor"]
with open(OUT / "valores_por_vidrio.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(COLS)
    for v in vidrios: w.writerow([v[c] if isinstance(v[c], str) else f"{v[c]:.8g}" for c in COLS])

# ------------------------------------------------------------------ sd predichas (octantes)
oc = {(r["muestra"], r["magnitud"]): r for r in csv.DictReader(open(R0 / "estructura_deformacion/datos/octantes_300K.csv")) if r["n_regiones"] == "64"}
otg = [r for r in csv.DictReader(open(R0 / "estructura_deformacion/datos/octantes_tg.csv")) if r["propiedad"] == "Ep"]
def sd_pred(t, k):
    if k in ("Ep", "VN", "rho"): return float(oc[(OCT[t], k)]["sd_caja_est"])          # promedio de 0,5 ns: sin ruido térmico
    if k in ("f_cuico", "f_zrfk", "CN"): return float(oc[(OCT[t], k)]["sd_caja_una_foto"])   # una foto: con ruido térmico
    if k == "TgEp": return max(float(r["sd_Tg_caja_cota"]) for r in otg if r["muestra"] == OCT[t])   # cota superior
    return np.nan


# (clave, nombre, factor, unidad, decimales)
PROPS = [("Ep", "Ep", 1e3, "meV/át", 2), ("VN", "V/N", 1, "Å3/át", 4), ("rho", "ρ", 1, "g/cc", 4), ("TgV", "Tg(V)", 1, "K", 1),
         ("TgEp", "Tg(Ep)", 1, "K", 1), ("Tg", "Tg media", 1, "K", 1), ("f_cuico", "Cu-ico", 100, "%", 3), ("f_zrfk", "Zr FK", 100, "%", 3), ("CN", "CN", 1, "", 4)]
por = {t: [v for v in vidrios if v["tasa"] == t] for t in TASAS}

P("\n## Negishi: Tg según cómo se arme la curva (K). 'rampa 1 K' es la que se compara con las réplicas")
for t in TASAS:
    e = tg_neg_extra[t]
    P(f"  {t}: oficial (Tg_1e12u.csv) V {e['TgV_of']:.1f} / Ep {e['TgEp_of']:.1f} | rampa, cadencia original ({e['filas_rampa']} filas) V {e['TgV_nat']:.1f} / Ep {e['TgEp_nat']:.1f}"
      f" | rampa a 1 K ({e['bloques']} bloques) V {por[t][0]['TgV']:.1f} / Ep {por[t][0]['TgEp']:.1f}")
P("## Negishi: final a 300 K, últimos 0,5 ns de la relajación vs 'final' de Tg_1e12u.csv (últimas 50 filas del thermo CSV)")
for t in TASAS:
    e = tg_neg_extra[t]; v = por[t][0]
    P(f"  {t}: Ep {v['Ep']:.5f} vs {e['Ep_of']:.5f} eV/át ; ρ {v['rho']:.4f} vs {e['rho_of']:.4f} g/cc")

P("\n## Valores por vidrio (Negishi primero). T y P finales para control:")
for v in vidrios:
    P(f"  {v['nombre']:14s} T {v['T300']:6.1f} K  P {v['P300']:7.1f} bar  Ep {v['Ep']:.5f}  V/N {v['VN']:.4f}  ρ {v['rho']:.4f}  Tg V/Ep {v['TgV']:.1f}/{v['TgEp']:.1f}"
      f"  Cu-ico {100*v['f_cuico']:.3f} %  ZrFK {100*v['f_zrfk']:.3f} %  CN {v['CN']:.4f}")
P("  control: V/N del log (caja) vs Voronoi (suma = caja, foto final): " + "; ".join(f"{v['nombre']} {v['VN']:.4f}/{v['VN_vor']:.4f}" for v in vidrios))

P("\n## Dispersión entre vidrios de la misma tasa: observada (sd, ddof=1) vs predicha por octantes")
pooled = {}
for k, nom, f, u, nd in PROPS:
    P(f"{nom} [{u}]")
    num_, df_ = 0.0, 0
    for t in TASAS:
        x = np.array([v[k] for v in por[t]]) * f; n = len(x); sp = sd_pred(t, k) * f
        sdo = x.std(ddof=1) if n > 1 else np.nan
        if n > 1: num_ += (n - 1) * sdo ** 2; df_ += n - 1
        P(f"   {t}: n={n}  " + "  ".join(f"{y:.{nd}f}" for y in x) + f"  | media {x.mean():.{nd}f}  sd obs {sdo:.{nd+1}f}  sd pred {sp:.{nd+1}f}"
          + (f"  -> obs/pred {sdo/sp:.2f}" if np.isfinite(sp) and n > 1 else ""))
    sdp = np.sqrt(num_ / df_) if df_ else np.nan; pooled[k] = (sdp / f, df_)
    spm = np.nanmean([sd_pred(t, k) for t in TASAS]) * f
    try:
        from scipy.stats import chi2
        lo, hi = np.sqrt(df_ / chi2.ppf(0.975, df_)), np.sqrt(df_ / chi2.ppf(0.025, df_))
        ic = f" (IC 95 % de la sd: {sdp*lo:.{nd+1}f}-{sdp*hi:.{nd+1}f})"
    except Exception:
        ic = ""
    P(f"   combinada: sd {sdp:.{nd+1}f} con {df_} g.l.{ic}  | predicha media {spm:.{nd+1}f}" + (f"  -> obs/pred {sdp/spm:.2f}" if np.isfinite(spm) else ""))

P("\n## Diferencias entre tasas (media de todos los vidrios). z_pred: con sd predicha; z_obs: con la sd combinada observada")
PARES = [("1e12", "1e11"), ("1e11", "2e10"), ("1e12", "2e10")]
for k, nom, f, u, nd in PROPS:
    s = []
    for a, b in PARES:
        xa, xb = np.array([v[k] for v in por[a]]), np.array([v[k] for v in por[b]]); dd = xa.mean() - xb.mean()
        sp = np.sqrt(sd_pred(a, k) ** 2 / len(xa) + sd_pred(b, k) ** 2 / len(xb)); so = pooled[k][0] * np.sqrt(1 / len(xa) + 1 / len(xb))
        s.append(f"{a}-{b} {dd*f:+.{nd}f} (z_pred {dd/sp:+.1f}, z_obs {dd/so:+.1f})" if np.isfinite(sp) else f"{a}-{b} {dd*f:+.{nd}f} (z_obs {dd/so:+.1f})")
    P(f"  {nom} [{u}]: " + " ; ".join(s))

P("\n## Solo sol67 (sin el vidrio de Negishi): diferencias entre tasas")
for k, nom, f, u, nd in PROPS:
    s = []
    for a, b in PARES:
        xa = np.array([v[k] for v in por[a] if v["origen"] == "sol67"]); xb = np.array([v[k] for v in por[b] if v["origen"] == "sol67"])
        if len(xa) and len(xb):
            dd = xa.mean() - xb.mean(); sp = np.sqrt(sd_pred(a, k) ** 2 / len(xa) + sd_pred(b, k) ** 2 / len(xb))
            s.append(f"{a}-{b} {dd*f:+.{nd}f}" + (f" (z_pred {dd/sp:+.1f})" if np.isfinite(sp) else "") + f" [n={len(xa)},{len(xb)}]")
    P(f"  {nom} [{u}]: " + " ; ".join(s))

P("\n## Efecto de plataforma: réplica - Negishi de su tasa, en unidades de sqrt(2)·sd predicha")
P("   (sin efecto: z ~ N(0,1) y signos al azar; las réplicas de una misma tasa comparten el vidrio de Negishi, así que no son independientes)")
for k, nom, f, u, nd in PROPS:
    zs = []
    for v in vidrios:
        if v["origen"] != "sol67": continue
        ref = por[v["tasa"]][0]; sp = sd_pred(v["tasa"], k)
        zs.append(((v[k] - ref[k]) * f, (v[k] - ref[k]) / (np.sqrt(2) * sp) if np.isfinite(sp) else np.nan, v["nombre"]))
    z = np.array([q[1] for q in zs])
    P(f"  {nom}: " + "  ".join(f"{q[2]} {q[0]:+.{nd}f}" + (f" ({q[1]:+.1f})" if np.isfinite(q[1]) else "") for q in zs)
      + (f"  | z medio {np.nanmean(z):+.2f}, {int((z > 0).sum())}+/{int((z < 0).sum())}-" if np.isfinite(z).any() else
         f"  | {sum(q[0] > 0 for q in zs)}+/{sum(q[0] < 0 for q in zs)}-"))


# ------------------------------------------------------------------ figuras (una por magnitud)
import matplotlib; matplotlib.use("Agg")
warnings.filterwarnings("ignore", category=UserWarning, module="matplotlib")
import bmg_estilo as be
FIGP = [("Ep", 1, be.ETQ["Ep"], "rep_ep"), ("rho", 1, be.ETQ["rho"], "rep_rho"), ("VN", 1, be.ETQ["V_at"], "rep_vn"), ("Tg", 1, r"$T_g$ (K)", "rep_tg"),
        ("f_cuico", 100, r"Cu $\langle 0,0,12,0\rangle$ (%)", "rep_cuico")]
for k, f, etq, nombre in FIGP:
    fig, ax = be.figura("media")
    for t in TASAS:
        st = be.linea(t); x0 = TDOT[t]; neg = por[t][0]
        sp = sd_pred(t, "TgEp" if k == "Tg" else k) * f
        if np.isfinite(sp):   # banda: Negishi ± sd predicha por octantes
            ax.fill_between([x0 / 1.35, x0 * 1.35], neg[k] * f - sp, neg[k] * f + sp, color=st["color"], alpha=0.18, lw=0)
        ax.plot([x0], [neg[k] * f], ls="none", marker=st["marker"], color=st["color"], ms=6, label=st["label"])
        reps = [v for v in por[t] if v["origen"] == "sol67"]
        for i, v in enumerate(reps):
            ax.plot([x0 * 1.12 ** (i + 1)], [v[k] * f], ls="none", marker=st["marker"], color=st["color"], mfc="white", ms=6)
    ax.plot([], [], ls="none", marker="o", color="k", label="Negishi"); ax.plot([], [], ls="none", marker="o", color="k", mfc="white", label="sol67")
    ax.set_xscale("log"); ax.set_xlim(1.1e10, 2.2e12); ax.set_xlabel(be.ETQ["tasa"]); ax.set_ylabel(etq)
    be.leyenda(ax, afuera=True)
    be.guardar(fig, nombre, script=__file__, destino=FIGS, fuentes=["replicas/analisis/valores_por_vidrio.csv"])
P("\nfiguras en", FIGS, "| banda = vidrio de Negishi ± sd predicha por octantes (para Tg, cota de Tg(Ep)); lleno = Negishi, hueco = réplicas de sol67")
P(time.strftime("%F %T"), "listo")
