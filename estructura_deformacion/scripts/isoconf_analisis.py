#!/usr/bin/env python3
"""PLAN.md, etapa 2b (18/11/2026): análisis del ensamble isoconfiguracional (mechanical/matrix/isoconf/, in.tension_isoconf).

Por vidrio (2e10, 1e11, 1e12u, qgrad_ext): 10 réplicas (seed 1..10) con la MISMA estructura inicial (cuadro 0 de la tracción x/1e9/300 K) y
velocidades nuevas, más el control seed 0 (velocidades originales) y la tracción original como referencia.

Definiciones (como nucleacion.py / estadistica_2a.py):
  D2min de Falk-Langer en ventanas NO solapadas de Δε = 0,01 (OVITO AtomicStrain, cutoff 3,75 Å, referencia = inicio de la ventana).
  Umbral = thr_rel de la tracción ORIGINAL del vidrio (p99,9 de su 1.ª ventana), común a todas las réplicas -> etiquetas comparables.
  activo antes del pico = D2min > umbral en alguna ventana hasta la que contiene el pico de σ de ESA réplica (argmax de sxx en curve.dat).
  propensión p_i = fracción de las réplicas (seed 1..10) en que el átomo i es activo antes del pico.
Qué calcula:
  1. Confiabilidad: Spearman de p entre mitades de réplicas (20 particiones al azar) y corrección de Spearman-Brown -> cuánto de p es
     reproducible. Techo limpio: AUC de (media de las otras 9) para predecir la actividad de una réplica.
  2. Estructura -> propensión: R_p = <p | Cu-ico> / <p | otro Cu> (IC bootstrap en 64 bloques); regresión lineal de p con los descriptores M4
     (validación cruzada en 8 octantes): R² y Spearman; logística entrenada con p (pesos p y 1-p) -> AUC para una réplica; ΔAUC_ico.
     Fracción explicada = R²_cv / confiabilidad.
  3. Control seed 0 contra la tracción original: Spearman de D2min y Jaccard de activos por ventana (¿cuánto dura la memoria de las velocidades?)
     y diferencia de la curva σ-ε.
Lee: mechanical/matrix/isoconf/<vidrio>_s<seed>/iso_*.{dump,curve.dat}; mechanical/matrix/<vidrio>_300K_1e9_x/analysis/stz/stz_d2min.npz y
     su curve.dat; estructura_deformacion/datos/cache_2a/<vidrio>_300K.npz (descriptores del cuadro 0, de estadistica_2a.py).
Escribe: isoconf/<vidrio>_s<seed>/d2min.npz (caché por réplica), isoconf/propension_<vidrio>.npz,
         estructura_deformacion/datos/isoconf_{replicas,vidrios,control}.csv, isoconf_resumen.txt.
Uso: module load anaconda/2024.02-py311; python isoconf_analisis.py [--solo 1e12u] [--prueba]
     --prueba: usa como "réplicas" las tracciones originales x a 1e8/1e9/1e10 del vidrio (solo para probar el código).
"""
import csv, glob, sys, time, warnings
warnings.filterwarnings("ignore")
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression, LinearRegression

R0 = Path("/scratch/negishi/aaabt/bmg_cuzrag"); M = R0 / "mechanical/matrix"; ISO = M / "isoconf"; ED = R0 / "estructura_deformacion"
arg = lambda k, d=None: sys.argv[sys.argv.index(k) + 1] if k in sys.argv else d
MUESTRAS = arg("--solo", "2e10,1e11,1e12u,qgrad_ext").split(","); PRUEBA = "--prueba" in sys.argv
CUT = 3.75; NB = 4; B = 1000; NW = 12; SEEDS = range(1, 11)
rng = np.random.default_rng(20261118)
sfx = "_prueba" if PRUEBA else ""
log = open(ED / f"datos/isoconf{sfx}.log", "a")
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); log.write(s + "\n"); log.flush()


def d2min(dump, cache):
    """D2min por ventana de Δε = 0,01 (hasta NW ventanas) y ε del pico; caché en npz."""
    if cache is not None and Path(cache).exists(): return dict(np.load(cache))
    from ovito.io import import_file
    from ovito.modifiers import AtomicStrainModifier
    pv = import_file(dump); nf = pv.source.num_frames
    c0 = np.array(pv.source.compute(0).cell[...]); c1 = np.array(pv.source.compute(1).cell[...])
    deps = (c1[0, 0] - c0[0, 0]) / c0[0, 0]; off = int(round(0.01 / deps))
    pv.modifiers.append(AtomicStrainModifier(cutoff=CUT, output_nonaffine_squared_displacements=True, use_frame_offset=True, frame_offset=-off,
                                             affine_mapping=AtomicStrainModifier.AffineMapping.ToReference))
    nw = min(NW, (nf - 1) // off); D2 = np.zeros((nw, 65536), np.float32); X0 = None
    for w in range(nw):
        d = pv.compute(off * (w + 1)); o = np.argsort(d.particles["Particle Identifier"][...]); D2[w] = d.particles["Nonaffine Squared Displacement"][...][o]
    d = pv.source.compute(0); o = np.argsort(d.particles["Particle Identifier"][...]); c = np.array(d.cell[...]); L = np.array([c[0, 0], c[1, 1], c[2, 2]])
    X0 = (d.particles["Position"][...][o].astype(np.float64) - c[:, 3]) % L
    out = dict(d2=D2, deps_dump=deps, x0=X0, L0=L)
    if cache is not None: np.savez_compressed(cache, **out)
    return out


def pico(curve):
    a = np.loadtxt(curve, encoding="latin-1"); return float(a[np.argmax(a[:, 2]), 1]), a


class AUCw:
    def __init__(self, s, y):
        u, g = np.unique(s, return_inverse=True); self.g, self.ng, self.y = g, len(u), np.asarray(y, bool)
    def __call__(self, w=None):
        w = np.ones(len(self.y)) if w is None else w
        p = np.bincount(self.g, weights=w * self.y, minlength=self.ng); q = np.bincount(self.g, weights=w * ~self.y, minlength=self.ng)
        return float((p * (np.cumsum(q) - q + 0.5 * q)).sum() / (p.sum() * q.sum()))


def ic(v): return float(np.nanpercentile(v, 2.5)), float(np.nanpercentile(v, 97.5))


def matriz(F, sin_ico=False):
    cols = [(F["type"] == 2), (F["type"] == 3), F["cn"], F["ico"], F["vrel"], F["cg_ico"], F["cg_vol"]]
    if sin_ico: cols = [cols[i] for i in (0, 1, 2, 4, 6)]
    X = np.c_[tuple(np.asarray(c, float) for c in cols)]; return (X - X.mean(0)) / (X.std(0) + 1e-12)


filas_r, filas_v, filas_c = [], [], []
W = rng.multinomial(NB ** 3, np.full(NB ** 3, 1 / NB ** 3), size=B).astype(float)
P(time.strftime("%F %T"), "isoconf_analisis", "PRUEBA" if PRUEBA else "", MUESTRAS)
for s in MUESTRAS:
    caso = f"{s}_300K_1e9_x"; Z = np.load(M / caso / "analysis/stz/stz_d2min.npz"); thr = float(Z["thr_rel"]); oz = np.argsort(Z["id"])
    F = dict(np.load(ED / "datos/cache_2a" / f"{s}_300K.npz")); n = len(F["type"]); cu = F["type"] == 2; ico = cu & F["ico"]; oth = cu & ~F["ico"]
    blk = (np.floor(F["pos"] / F["L"] * NB).astype(int) % NB) @ np.array([NB * NB, NB, 1]); fold = (np.floor(F["pos"] / F["L"] * 2).astype(int) % 2) @ np.array([4, 2, 1])
    if PRUEBA:
        reps = {k + 1: (glob.glob(str(M / f"{s}_300K_{e}_x" / "*.dump"))[0], glob.glob(str(M / f"{s}_300K_{e}_x" / "*.curve.dat"))[0], None)
                for k, e in enumerate(("1e8", "1e9", "1e10"))}
        ctrl = None
    else:
        reps = {}
        for k in list(SEEDS) + [0]:
            d = ISO / f"{s}_s{k}"; dm = glob.glob(str(d / "*.dump")); cv = glob.glob(str(d / "*.curve.dat"))
            if dm and cv: reps[k] = (dm[0], cv[0], d / "d2min.npz")
        ctrl = reps.pop(0, None)
    if len(reps) < 2: P(f"{s}: {len(reps)} réplicas -> salteado"); continue
    acts, prop_w, lmax = {}, {}, {}
    for k, (dump, curve, cache) in sorted(reps.items()):
        D = d2min(dump, cache); ep, _ = pico(curve); pk = int(np.clip(round(ep / 0.01) - 1, 0, len(D["d2"]) - 1))
        dx = np.abs(((D["x0"] - F["pos"]) + F["L"] / 2) % F["L"] - F["L"] / 2).max()
        a = (D["d2"][: pk + 1] > thr).any(0); acts[k] = a; prop_w[k] = D["d2"] > thr; lmax[k] = np.log10(D["d2"][: pk + 1].max(0) / thr)
        filas_r.append(dict(sample=s, seed=k, eps_pico=ep, frac_activo=a.mean(), thr_propio=float(np.percentile(D["d2"][0], 99.9)), thr_orig=thr,
                            dx_cuadro0_max=dx, R=(a[ico].mean() / a[oth].mean())))
        P(f"  {s} seed {k}: pico ε = {ep:.4f}, activos {a.mean():.3%}, R = {a[ico].mean() / a[oth].mean():.3f}, umbral propio/orig {filas_r[-1]['thr_propio']:.3f}/{thr:.3f}, |Δx0|max {dx:.1e} Å")
    ks = sorted(acts); A = np.array([acts[k] for k in ks], float); K = len(ks); p = A.mean(0)
    # 1. confiabilidad y techo limpio
    rs = []
    for _ in range(20):
        q = rng.permutation(K); h = K // 2; rs.append(spearmanr(A[q[:h]].mean(0), A[q[h:2 * h]].mean(0))[0])
    r_half = float(np.mean(rs)); r_sb = 2 * r_half / (1 + r_half)
    # propensión continua q = media entre réplicas de log10(max D2min antes del pico / umbral); confiabilidad de Pearson por mitades
    Q = np.array([lmax[k] for k in ks]); q = Q.mean(0); rq = []
    for _ in range(20):
        o = rng.permutation(K); h = K // 2; rq.append(np.corrcoef(Q[o[:h]].mean(0), Q[o[h:2 * h]].mean(0))[0, 1])
    rq_sb = 2 * np.mean(rq) / (1 + np.mean(rq))
    techo = [AUCw(np.delete(A, i, 0).mean(0), A[i])() for i in range(K)]
    # 2. estructura -> propensión
    a1, n1 = np.bincount(blk, p * ico, NB ** 3), np.bincount(blk, ico, NB ** 3); a0, n0 = np.bincount(blk, p * oth, NB ** 3), np.bincount(blk, oth, NB ** 3)
    Rp = (a1.sum() / n1.sum()) / (a0.sum() / n0.sum()); Rb = (W @ a1 / (W @ n1)) / (W @ a0 / (W @ n0))
    res = {}
    for nm, X in (("M4", matriz(F)), ("M4sinico", matriz(F, True))):
        lin = np.zeros(n); lg = np.zeros(n); lq = np.zeros(n)
        for f in range(8):
            tr = fold != f
            lin[~tr] = LinearRegression().fit(X[tr], p[tr]).predict(X[~tr]); lq[~tr] = LinearRegression().fit(X[tr], q[tr]).predict(X[~tr])
            Xd = np.r_[X[tr], X[tr]]; yd = np.r_[np.ones(tr.sum()), np.zeros(tr.sum())]; wd = np.r_[p[tr], 1 - p[tr]]
            lg[~tr] = LogisticRegression(max_iter=1000).fit(Xd, yd, sample_weight=wd).decision_function(X[~tr])
        r2 = 1 - ((p - lin) ** 2).sum() / ((p - p.mean()) ** 2).sum()
        auc1 = [AUCw(lg, A[i])() for i in range(K)]
        r2q = 1 - ((q - lq) ** 2).sum() / ((q - q.mean()) ** 2).sum()
        res[nm] = dict(r2q=r2q, r2=r2, rho=spearmanr(lin, p)[0], auc_rep=np.mean(auc1), auc_p05=AUCw(lg, p >= 0.5)() if (p >= 0.5).any() else np.nan, lg=lg)
    fb = AUCw(res["M4"]["lg"], A[0]); fs = AUCw(res["M4sinico"]["lg"], A[0]); dB = np.array([fb(w) - fs(w) for w in W[:300, blk]])
    fila = dict(sample=s, n_rep=K, frac_activo_media=A.mean(), p_media=p.mean(), frac_p_ge_05=(p >= 0.5).mean(), frac_p_ge_05_cuico=(p[ico] >= 0.5).mean(),
                frac_p_ge_05_otrocu=(p[oth] >= 0.5).mean(), frac_nunca=(p == 0).mean(), r_mitades=r_half, confiabilidad_SB=r_sb,
                techo_AUC=np.mean(techo), techo_min=min(techo), techo_max=max(techo), R_p=Rp, R_p_lo=ic(Rb)[0], R_p_hi=ic(Rb)[1],
                R2_M4=res["M4"]["r2"], R2_M4sinico=res["M4sinico"]["r2"], rho_M4=res["M4"]["rho"], frac_explicada=res["M4"]["r2"] / r_sb,
                AUC_M4_entrenado_p=res["M4"]["auc_rep"], AUC_M4sinico_entrenado_p=res["M4sinico"]["auc_rep"],
                dAUC_ico=res["M4"]["auc_rep"] - res["M4sinico"]["auc_rep"], dAUC_ico_lo_rep1=ic(dB)[0], dAUC_ico_hi_rep1=ic(dB)[1],
                AUC_M4_para_p_ge_05=res["M4"]["auc_p05"], confiab_q=rq_sb, R2q_M4=res["M4"]["r2q"], R2q_M4sinico=res["M4sinico"]["r2q"],
                frac_explicada_q=res["M4"]["r2q"] / rq_sb, q_cuico_menos_otrocu=q[ico].mean() - q[oth].mean())
    filas_v.append(fila)
    P(f"   continua q: confiabilidad {rq_sb:.3f}, R² M4 {res['M4']['r2q']:.3f} (sin ico {res['M4sinico']['r2q']:.3f}) -> explica {fila['frac_explicada_q']:.1%}; q(Cu-ico) - q(otro Cu) = {fila['q_cuico_menos_otrocu']:+.3f} décadas")
    P(f"== {s}: K = {K}, confiabilidad (Spearman-Brown) {r_sb:.3f}, techo AUC {np.mean(techo):.3f} ({min(techo):.3f}-{max(techo):.3f}); "
      f"R_p {Rp:.3f} [{ic(Rb)[0]:.3f}, {ic(Rb)[1]:.3f}]; R² M4 {res['M4']['r2']:.3f} (sin ico {res['M4sinico']['r2']:.3f}) -> explica {fila['frac_explicada']:.1%} de lo reproducible;"
      f" AUC por réplica con M4 entrenado en p {res['M4']['auc_rep']:.3f}, ΔAUC_ico {fila['dAUC_ico']:+.4f}; p ≥ 0,5: {fila['frac_p_ge_05']:.2%} (Cu-ico {fila['frac_p_ge_05_cuico']:.2%}, otro Cu {fila['frac_p_ge_05_otrocu']:.2%})")
    pw = np.array([prop_w[k][:min(len(v) for v in prop_w.values())] for k in ks], float).mean(0)
    np.savez_compressed((ED / "datos" if PRUEBA else ISO) / f"propension_{s}{sfx}.npz", id=F["id"], p=p, A=A.astype(bool), seeds=np.array(ks), p_ventana=pw.astype(np.float32),
                        score_M4=res["M4"]["lg"].astype(np.float32), thr=thr)
    # 3. control seed 0 contra la original
    if ctrl is not None:
        D = d2min(ctrl[0], ctrl[2]); d2o = Z["d2min"][:, oz]; ep0, c0 = pico(ctrl[1]); epo, co = pico(glob.glob(str(M / caso / "*.curve.dat"))[0])
        m = min(len(c0), len(co)); dsig = np.sqrt(np.mean((c0[:m, 2] - co[:m, 2]) ** 2))
        for w in range(min(len(D["d2"]), 12)):
            x, y = D["d2"][w] > thr, d2o[w] > thr
            filas_c.append(dict(sample=s, eps_fin=0.01 * (w + 1), spearman_d2=spearmanr(D["d2"][w], d2o[w])[0], jaccard=(x & y).sum() / max((x | y).sum(), 1),
                                jaccard_azar=x.mean() * y.mean() / max(x.mean() + y.mean() - x.mean() * y.mean(), 1e-12), eps_pico_ctrl=ep0, eps_pico_orig=epo, rms_dsigma_GPa=dsig))
        P(f"   control seed 0: pico {ep0:.4f} (orig {epo:.4f}), rms Δσ {dsig:.4f} GPa; Spearman D2 por ventana " +
          " ".join(f"{f['spearman_d2']:.2f}" for f in filas_c if f["sample"] == s))


def escribir(nombre, filas):
    if not filas: return
    with open(ED / f"datos/{nombre}{sfx}.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(filas[0].keys())); w.writeheader()
        w.writerows([{k: (f"{v:.5g}" if isinstance(v, (float, np.floating)) else v) for k, v in f.items()} for f in filas])


for nm, fl in (("isoconf_replicas", filas_r), ("isoconf_vidrios", filas_v), ("isoconf_control", filas_c)): escribir(nm, fl)
open(ED / f"datos/isoconf_resumen{sfx}.txt", "w").write("\n".join(
    f"{f['sample']}: K={f['n_rep']} confiab {f['confiabilidad_SB']:.3f} techo {f['techo_AUC']:.3f} R_p {f['R_p']:.3f} [{f['R_p_lo']:.3f},{f['R_p_hi']:.3f}] "
    f"R2 {f['R2_M4']:.3f}/{f['R2_M4sinico']:.3f} explica {f['frac_explicada']:.3f} | q: confiab {f['confiab_q']:.3f} R2 {f['R2q_M4']:.3f}/{f['R2q_M4sinico']:.3f} explica {f['frac_explicada_q']:.3f} | AUC {f['AUC_M4_entrenado_p']:.3f} dAUC_ico {f['dAUC_ico']:+.4f}" for f in filas_v) + "\n")
P(time.strftime("%F %T"), "listo")
