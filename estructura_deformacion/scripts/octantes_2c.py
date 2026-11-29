#!/usr/bin/env python3
"""PLAN.md, etapa 2c, chequeo previo sin jobs (18/11/2026): ¿cuánto variaría una propiedad entre vidrios independientes de la misma tasa?
Estimación desde UN vidrio: se parte la caja en regiones fijas del espacio (8 octantes de ~52 Å y 64 bloques de ~26 Å) y se mide la dispersión
entre regiones. Si las regiones son más grandes que la longitud de correlación, la caja entera es un promedio de regiones casi independientes y
sd(caja) ≈ sd(región)/sqrt(n_regiones). Que 8 y 64 regiones den el mismo sd(caja) es el chequeo de esa independencia.

Parte A (300 K, 2e10 / 1e11 / 1e12u / qgrad_ext): dos fotos del MISMO vidrio separadas 50 ps (glass300K_*.dump = fin de la relajación y el cuadro 0
  de la tracción x/1e9 = tras 50 ps de mantenimiento). La covarianza entre regiones de las dos fotos quita el ruido térmico (independiente entre
  fotos) y deja la variación estructural: var_estruct = cov(A, B). Magnitudes por región: Ep (EAM en Python, eam_py.py), V/N y ρ de Voronoi,
  fracción de Cu-ico <0,0,12,0> entre los Cu, fracción de Zr Frank-Kasper Z14-Z16 entre los Zr, CN media y fracción de Cu (composición).
Parte B (Tg por región; 2e10, 1e11, 1e12u): cuadros del temple (quench_N65536_<tasa>.dump.seg1-16, cada 10 K de 1900 a 300 K). T de cada cuadro
  = temperatura instantánea de la caja (velocidades del dump). Por región, V/N (Voronoi) y Ep/N contra T y dos rectas (900-1200 K y 300-600 K,
  las ventanas de compute_tg.py) -> Tg_V y Tg_Ep por región. Se compara con la Tg de la caja con los mismos cuadros. Con una foto cada 10 K el
  ruido de ajuste por región entra en la dispersión: el sd(caja) estimado es una COTA SUPERIOR.
Salidas: datos/octantes_300K.csv, octantes_tg.csv, octantes_resumen.txt; caché por cuadro en datos/cache_octantes/.
Uso (OVITO): module load anaconda/2024.02-py311; python octantes_2c.py [--sin_tg]
"""
import csv, glob, sys, time, warnings
warnings.filterwarnings("ignore")
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from eam_py import EAM

R0 = Path("/scratch/negishi/aaabt/bmg_cuzrag"); ED = R0 / "estructura_deformacion"; M = R0 / "mechanical/matrix"
CACHE = ED / "datos/cache_octantes"; CACHE.mkdir(parents=True, exist_ok=True)
MASA = np.array([91.224, 63.546, 107.8682]); KB = 8.617333262e-5; MVV = 1.0364269e-4   # amu (Å/ps)^2 -> eV
FOTOS = {"2e10": [R0 / "rate_2e10/prod_2e10/glass300K_N65536_2e10.dump", M / "2e10_300K_1e9_x/tens_2e10_300K_1e9_x.dump"],
         "1e11": [R0 / "rate_1e11/prod_1e11/glass300K_N65536_1e11.dump", M / "1e11_300K_1e9_x/tens_1e11_300K_1e9_x.dump"],
         "1e12u": [R0 / "rate_1e12/prod_1e12/glass300K_N65536_1e12.dump", M / "1e12u_300K_1e9_x/tens_1e12u_300K_1e9_x.dump"],
         "qgrad_ext": [R0 / "qgrad_ext/glass300K_N65536_gradext.dump", M / "qgrad_ext_300K_1e9_x/tens_qgrad_ext_300K_1e9_x.dump"]}
TEMPLE = {"2e10": R0 / "rate_2e10/prod_2e10/quench_N65536_2e10.dump.seg{}", "1e11": R0 / "rate_1e11/prod_1e11/quench_N65536_1e11.dump.seg{}",
          "1e12u": R0 / "rate_1e12/prod_1e12/quench_N65536_1e12.dump.seg{}"}
FK = [np.array([0, 0, 12, k]) for k in (2, 3, 4)]; ICO = np.array([0, 0, 12, 0])
eam = EAM(); log = open(ED / "datos/octantes_2c.log", "a")
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); log.write(s + "\n"); log.flush()


def cuadro(dump, k, clave):
    """Por cuadro: tipo, posiciones en [0,L), L, T instantánea, E_i, volumen de Voronoi, CN, ico, FK. Caché en npz."""
    f = CACHE / f"{clave}.npz"
    if f.exists(): return dict(np.load(f))
    from ovito.io import import_file
    from ovito.modifiers import VoronoiAnalysisModifier
    pv = import_file(str(dump)); pv.modifiers.append(VoronoiAnalysisModifier(compute_indices=True)); d = pv.compute(k)
    o = np.argsort(d.particles["Particle Identifier"][...]); t = d.particles["Particle Type"][...][o].astype(int)
    c = np.array(d.cell[...]); L = np.array([c[0, 0], c[1, 1], c[2, 2]]); x = (d.particles["Position"][...][o].astype(float) - c[:, 3]) % L
    v = d.particles["Velocity"][...][o].astype(float) if "Velocity" in d.particles else None
    T = float((MASA[t - 1] * (v ** 2).sum(1)).sum() * MVV / (3 * len(t) * KB)) if v is not None else np.nan
    vi = d.particles["Voronoi Index"][...][o][:, 2:6]
    out = dict(type=t, x=x, L=L, T=T, E=eam.energia(x.copy(), t, L), vol=d.particles["Atomic Volume"][...][o].astype(float),
               cn=d.particles["Coordination"][...][o].astype(float), ico=(vi == ICO).all(1), fk=np.any([(vi == z).all(1) for z in FK], 0),
               step=int(d.attributes["Timestep"]))
    np.savez_compressed(f, **out); return out


def regiones(F, nb):
    return (np.floor(F["x"] / F["L"] * nb).astype(int) % nb) @ np.array([nb * nb, nb, 1])


XG = np.array([0.475, 0.475, 0.05])   # composición global (fija en todas las cajas)


def por_region(F, nb):
    """Magnitudes por región CORREGIDAS por composición local: la composición de la caja está fija, así que la fluctuación de composición
    entre regiones no pasa a la variación entre vidrios. Ep, V/N, CN: promedio por especie en la región recombinado con la composición
    global; ρ desde V/N por especie. f_cuico, f_zrfk: crudas aquí; se les resta después la regresión en x_Cu, x_Ag (corregir_fracciones)."""
    g = regiones(F, nb); m = nb ** 3; t = F["type"]; cu, zr = t == 2, t == 1
    s = lambda w: np.bincount(g, weights=np.asarray(w, float), minlength=m)
    esp = lambda y: np.array([s(y * (t == k)) / s(t == k) for k in (1, 2, 3)])   # [3, m] promedio por especie
    Es, Vs, Cs = esp(F["E"]), esp(F["vol"]), esp(F["cn"]); n = np.bincount(g, minlength=m)
    return dict(Ep=XG @ Es, VN=XG @ Vs, rho=(XG @ MASA) / (XG @ Vs) * 1.66053906660, f_cuico=s(cu & F["ico"]) / s(cu),
                f_zrfk=s(zr & F["fk"]) / s(zr), CN=XG @ Cs, x_Cu=s(cu) / n, x_Ag=s(t == 3) / n)


def corregir_fracciones(ra, rb):
    """Resta a f_cuico y f_zrfk la parte lineal en (x_Cu, x_Ag) local, ajustada con las dos fotos juntas."""
    X = np.c_[np.ones(2 * len(ra["x_Cu"])), np.r_[ra["x_Cu"], rb["x_Cu"]] - 0.475, np.r_[ra["x_Ag"], rb["x_Ag"]] - 0.05]
    for k in ("f_cuico", "f_zrfk"):
        y = np.r_[ra[k], rb[k]]; b = np.linalg.lstsq(X, y, rcond=None)[0]; r = y - X[:, 1:] @ b[1:]; h = len(ra[k])
        ra[k], rb[k] = r[:h], r[h:]
    return ra, rb


def caja(F):
    t = F["type"]; cu, zr = t == 2, t == 1
    return dict(Ep=F["E"].mean(), VN=F["vol"].mean(), rho=MASA[t - 1].sum() / F["vol"].sum() * 1.66053906660, f_cuico=(cu & F["ico"]).sum() / cu.sum(),
                f_zrfk=(zr & F["fk"]).sum() / zr.sum(), CN=F["cn"].mean(), x_Cu=cu.mean(), x_Ag=(t == 3).mean())


P(time.strftime("%F %T"), "octantes_2c")
# ---------------- Parte A
filas_a, cajas = [], {}
for s, (fa, fb) in FOTOS.items():
    A, B = cuadro(fa, 0, f"{s}_glass300K"), cuadro(fb, 0, f"{s}_tens0")
    cajas[s] = {k: (caja(A)[k] + caja(B)[k]) / 2 for k in caja(A)}
    P(f"{s}: fotos T = {A['T']:.1f} / {B['T']:.1f} K, Ep caja {caja(A)['Ep']:.5f} / {caja(B)['Ep']:.5f} eV/at, f_cuico {caja(A)['f_cuico']:.4f} / {caja(B)['f_cuico']:.4f}")
    for nb in (2, 4):
        ra, rb = corregir_fracciones(por_region(A, nb), por_region(B, nb)); m = nb ** 3
        for k in ra:
            cov = np.cov(ra[k], rb[k])[0, 1]; sd1 = np.std(ra[k], ddof=1)
            filas_a.append(dict(muestra=s, n_regiones=m, magnitud=k, valor_caja=cajas[s][k], sd_region_una_foto=sd1, sd_region_estructural=np.sqrt(max(cov, 0)),
                                corr_fotos=np.corrcoef(ra[k], rb[k])[0, 1], sd_caja_est=np.sqrt(max(cov, 0) / m), sd_caja_una_foto=sd1 / np.sqrt(m)))
# ---------------- Parte B
filas_b = []
if "--sin_tg" not in sys.argv:
    from scipy.optimize import brentq  # noqa: F401  (no se usa; two_branch es cerrada)
    def tg2(T, y):
        lm, gm = (T >= 900) & (T <= 1200), (T >= 300) & (T <= 600)
        a1, b1 = np.polyfit(T[lm], y[lm], 1); a2, b2 = np.polyfit(T[gm], y[gm], 1); return (b2 - b1) / (a1 - a2)
    for s, pat in TEMPLE.items():
        Ts, reg8, reg64, box = [], [], [], []
        for seg in range(1, 17):
            dump = Path(str(pat).format(seg)); nf = sum(1 for l in open(dump) if l.startswith("ITEM: TIMESTEP"))
            for k in range(0 if seg == 1 else 1, nf):          # el cuadro 0 de cada tramo repite el último del anterior
                F = cuadro(dump, k, f"{s}_seg{seg:02d}_{k:02d}"); Ts.append(F["T"])
                reg8.append(por_region(F, 2)); reg64.append(por_region(F, 4)); box.append(caja(F))
            P(f"  {s} tramo {seg}: {len(Ts)} cuadros, T último {Ts[-1]:.0f} K")
        T = np.array(Ts)
        for prop in ("VN", "Ep"):
            tb = tg2(T, np.array([b[prop] for b in box]))
            for nb, R in ((8, reg8), (64, reg64)):
                Y = np.array([r[prop] for r in R]); tgs = np.array([tg2(T, Y[:, i]) for i in range(nb)])
                filas_b.append(dict(muestra=s, propiedad=prop, n_regiones=nb, Tg_caja_mismos_cuadros=tb, Tg_region_media=tgs.mean(), sd_Tg_region=tgs.std(ddof=1),
                                    sd_Tg_caja_cota=tgs.std(ddof=1) / np.sqrt(nb), Tg_region_min=tgs.min(), Tg_region_max=tgs.max()))
                P(f"{s} Tg({prop}) caja {tb:.1f} K; {nb} regiones: media {tgs.mean():.1f}, sd {tgs.std(ddof=1):.1f} -> sd(caja) ≤ {tgs.std(ddof=1)/np.sqrt(nb):.1f} K")


def escribir(nombre, filas):
    if not filas: return
    with open(ED / f"datos/{nombre}.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(filas[0].keys())); w.writeheader()
        w.writerows([{k: (f"{v:.6g}" if isinstance(v, (float, np.floating)) else v) for k, v in f.items()} for f in filas])


escribir("octantes_300K", filas_a); escribir("octantes_tg", filas_b)
# ---------------- resumen: diferencia entre tasas contra la dispersión esperada entre vidrios
L_ = ["# Chequeo por octantes (2c sin jobs). sd(caja) = dispersión esperada entre vidrios independientes de la misma tasa (estructural, sin ruido térmico, corregida por composición local)",
      "## 300 K: sd(caja) con 8 / 64 regiones, y diferencias entre vidrios en unidades de sd de la diferencia (sqrt(2)·sd(caja), con 64 regiones)"]
UN = dict(Ep=("meV/at", 1e3), VN=("Å3/at", 1), rho=("g/cc", 1), f_cuico=("%", 100), f_zrfk=("%", 100), CN=("", 1))
for k, (u, f) in UN.items():
    sdd = {s: {r["n_regiones"]: r["sd_caja_est"] for r in filas_a if r["muestra"] == s and r["magnitud"] == k} for s in FOTOS}
    L_.append(f"{k} [{u}]: " + "; ".join(f"{s} {cajas[s][k]*f:.4f} ± {sdd[s][8]*f:.4f}/{sdd[s][64]*f:.4f}" for s in FOTOS))
    for a, b in (("1e12u", "1e11"), ("1e11", "2e10"), ("2e10", "qgrad_ext"), ("1e12u", "2e10")):
        sd = np.sqrt(sdd[a][64] ** 2 + sdd[b][64] ** 2)
        L_.append(f"    {a} - {b}: {(cajas[a][k]-cajas[b][k])*f:+.4f} {u} = {(cajas[a][k]-cajas[b][k])/sd if sd > 0 else np.inf:+.1f} sd")
if filas_b:
    L_.append("## Tg por región (cota superior de sd entre vidrios)")
    for r in filas_b: L_.append(f"{r['muestra']} Tg({r['propiedad']}) {r['n_regiones']} reg.: caja {r['Tg_caja_mismos_cuadros']:.1f} K, sd región {r['sd_Tg_region']:.1f} K -> sd(caja) ≤ {r['sd_Tg_caja_cota']:.1f} K")
open(ED / "datos/octantes_resumen.txt", "w").write("\n".join(L_) + "\n"); P("\n".join(L_)); P(time.strftime("%F %T"), "listo")
