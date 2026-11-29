#!/usr/bin/env python3
"""PLAN.md, etapa 2a (18/11/2026): estadística de la relación estructura inicial -> actividad STZ, solo con lo que ya existe (sin jobs).

Vidrios: 2e10, 1e11, 1e12u, qgrad_ext (sin qgrad ni la 1e12 vieja). Todas las tracciones con stz_d2min.npz (x, y, z; 1e8/1e9/1e10; 300-900 K).
Hecho clave verificado al armar esto: para un mismo vidrio y T, las 9 (o 3) tracciones parten del MISMO cuadro 0 (mismas posiciones Y velocidades,
read_restart sin velocity create). Las realizaciones difieren solo por la dirección y la tasa de carga (y la divergencia caótica que eso produce).

Definiciones (iguales a nucleacion.py): activo antes del pico = D2min > thr_rel en alguna ventana de Δε = 0,01 hasta la que contiene el pico;
descriptores en ε = 0 (Voronoi OVITO default): especie, CN, ico <0,0,12,0>, volumen relativo a la especie, entorno r < 6 Å sin el propio átomo
(fracción de ico y volumen relativo medio). Cu-ico = Cu con <0,0,12,0>.

Qué calcula:
  1. R = P(activo | Cu-ico) / P(activo | otro Cu), antes del pico y por ventana. IC 95 % por bootstrap espacial en bloques (4^3 = 64 bloques de ~26 Å,
     2000 réplicas). p de permutación (etiquetas ico barajadas entre los Cu; ingenuo: ignora la correlación espacial, el IC por bloques es el criterio).
  2. AUC de las logísticas M0..M4 (las de nucleacion.py) y de M4 sin ico (M4-ico: especie, CN, vol, entorno vol), con validación cruzada
     espacial en 8 octantes (2x2x2). ΔAUC_ico = AUC(M4) - AUC(M4-ico) y AUC(M2) - AUC(M1). IC por bootstrap en bloques (500 réplicas).
  3. Combinado por vidrio y T: media de log R, AUC y ΔAUC entre realizaciones con bootstrap CONJUNTO (los mismos bloques en todas, porque comparten
     estructura). Diferencias entre vidrios a 300 K (bootstraps independientes).
  4. Techo dinámico: la actividad media de las OTRAS realizaciones del mismo vidrio y T como predictor (dejar una afuera). Mide cuánto de la
     actividad está fijado por el cuadro 0 (estructura + velocidades) y se repite entre cargas. Comparar con el AUC estructural.
  5. Transferencia: M4 entrenado en x (1e9) y probado en y, z (mismo vidrio); y entrenado en un vidrio y probado en otro (x, 1e9, 300 K).

Lee (solo lectura): mechanical/matrix/manifest.csv, resumen.csv, <caso>/*.dump (cuadro 0), <caso>/analysis/stz/stz_d2min.npz,
                    <caso>/analysis/structure/voro_frames.npz (control: CN e ico del cuadro 0 iguales a los recalculados).
Escribe: caché en estructura_deformacion/datos/cache_2a/<muestra>_<T>K.npz (descriptores del cuadro 0),
         datos/estadistica_2a_{casos,ventanas,combinado,diferencias,techo,transferencia}.csv, datos/estadistica_2a_resumen.txt,
         datos/estadistica_2a_boot.npz (réplicas bootstrap del combinado, para figuras).
Uso (necesita OVITO + sklearn):  module load anaconda/2024.02-py311; python estadistica_2a.py
"""
import csv, glob, os, sys, time, warnings
warnings.filterwarnings("ignore")
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from sklearn.linear_model import LogisticRegression

R0 = Path("/scratch/negishi/aaabt/bmg_cuzrag"); M = R0 / "mechanical/matrix"; ED = R0 / "estructura_deformacion"
CACHE = ED / "datos/cache_2a"; CACHE.mkdir(parents=True, exist_ok=True)
MUESTRAS = ["2e10", "1e11", "1e12u", "qgrad_ext"]
SOLO = sys.argv[sys.argv.index("--solo") + 1].split(",") if "--solo" in sys.argv else MUESTRAS
RCG = 6.0; NB = 4; B_R = 2000; B_AUC = 500; NPERM = 1000
rng = np.random.default_rng(20261118)
log = open(ED / "datos/estadistica_2a.log", "a")
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); log.write(s + "\n"); log.flush()


# ---------------------------------------------------------------- descriptores del cuadro 0 (una vez por vidrio y T)
def features(sample, T, dump):
    f = CACHE / f"{sample}_{int(T)}K.npz"
    if f.exists(): return dict(np.load(f))
    from ovito.io import import_file
    from ovito.modifiers import VoronoiAnalysisModifier
    pv = import_file(dump); pv.modifiers.append(VoronoiAnalysisModifier(compute_indices=True)); d = pv.compute(0)
    o = np.argsort(d.particles["Particle Identifier"][...]); ids = d.particles["Particle Identifier"][...][o]
    t = d.particles["Particle Type"][...][o].astype(int); cn = d.particles["Coordination"][...][o].astype(float)
    vol = d.particles["Atomic Volume"][...][o]; vi = d.particles["Voronoi Index"][...][o][:, 2:6]
    cell = np.array(d.cell[...]); L = np.array([cell[0, 0], cell[1, 1], cell[2, 2]])
    pos = (d.particles["Position"][...][o].astype(np.float64) - cell[:, 3]) % L; pos[pos >= L] -= L[np.where(pos >= L)[1]]
    ico = (vi == np.array([0, 0, 12, 0])).all(1)
    vrel = vol.copy()
    for s in (1, 2, 3): vrel[t == s] /= vol[t == s].mean()
    pr = cKDTree(pos, boxsize=L).query_pairs(RCG, output_type="ndarray"); n = len(t)
    A = coo_matrix((np.ones(2 * len(pr)), (np.r_[pr[:, 0], pr[:, 1]], np.r_[pr[:, 1], pr[:, 0]])), shape=(n, n)).tocsr()
    deg = np.asarray(A.sum(1)).ravel(); cg_ico = A @ ico.astype(float) / np.maximum(deg, 1); cg_vol = A @ vrel / np.maximum(deg, 1)
    out = dict(id=ids, type=t, cn=cn, ico=ico, vrel=vrel, cg_ico=cg_ico, cg_vol=cg_vol, pos=pos, L=L)
    np.savez_compressed(f, **out); return out


def cuadro0(dump, nl=40):
    with open(dump) as fh: return [next(fh) for _ in range(nl)]


# ---------------------------------------------------------------- AUC con pesos (bootstrap rápido, empates = 1/2)
class AUCw:
    def __init__(self, s, y):
        u, g = np.unique(s, return_inverse=True); self.g, self.ng, self.y = g, len(u), y.astype(bool)
    def __call__(self, w=None):
        w = np.ones(len(self.y)) if w is None else w
        p = np.bincount(self.g, weights=w * self.y, minlength=self.ng); q = np.bincount(self.g, weights=w * ~self.y, minlength=self.ng)
        cq = np.cumsum(q) - q; return float((p * (cq + 0.5 * q)).sum() / (p.sum() * q.sum()))


MODELOS = [("M0", ["Cu", "Ag"]), ("M1", ["Cu", "Ag", "CN"]), ("M2", ["Cu", "Ag", "CN", "ico"]),
           ("M3", ["Cu", "Ag", "CN", "ico", "vrel"]), ("M4", ["Cu", "Ag", "CN", "ico", "vrel", "cg_ico", "cg_vol"]),
           ("M4sinico", ["Cu", "Ag", "CN", "vrel", "cg_vol"])]


def matriz(F, ks):
    col = dict(Cu=(F["type"] == 2).astype(float), Ag=(F["type"] == 3).astype(float), CN=F["cn"], ico=F["ico"].astype(float), vrel=F["vrel"],
               cg_ico=F["cg_ico"], cg_vol=F["cg_vol"])
    return np.c_[tuple(col[k] for k in ks)]


def oof(X, y, fold):
    s = np.zeros(len(y))
    for k in range(8):
        tr = fold != k; mu, sd = X[tr].mean(0), X[tr].std(0) + 1e-12
        m = LogisticRegression(max_iter=1000).fit((X[tr] - mu) / sd, y[tr]); s[~tr] = m.decision_function((X[~tr] - mu) / sd)
    return s


def ajuste(X, y):
    mu, sd = X.mean(0), X.std(0) + 1e-12; m = LogisticRegression(max_iter=1000).fit((X - mu) / sd, y)
    return lambda Z: m.decision_function((Z - mu) / sd)


def ic(v): return np.nanpercentile(v, 2.5), np.nanpercentile(v, 97.5)


# ---------------------------------------------------------------- casos
man = [r for r in csv.DictReader(open(M / "manifest.csv")) if r["stage"] != "extra" and r["status"].startswith("ok") and r["sample"] in SOLO
       and (M / r["path"] / "analysis/stz/stz_d2min.npz").exists()]
res = {r["case_id"]: r for r in csv.DictReader(open(M / "resumen.csv"))}
grupos = {}
for r in man: grupos.setdefault((r["sample"], float(r["T"])), []).append(r)
P(time.strftime("%F %T"), f"{len(man)} casos en {len(grupos)} grupos (vidrio, T)")

W_R = rng.multinomial(NB ** 3, np.full(NB ** 3, 1 / NB ** 3), size=B_R).astype(float)       # mismos pesos de bloque en todo (bootstrap conjunto)
W_A = W_R[:B_AUC]
filas_c, filas_v, filas_comb, filas_techo, filas_tr = [], [], [], [], []
boot = {}; modelos_x = {}

for (sample, T), rows in sorted(grupos.items(), key=lambda k: (MUESTRAS.index(k[0][0]), k[0][1])):
    rows = sorted(rows, key=lambda r: (r["erate"], r["dir"]))
    dumps = [glob.glob(str(M / r["path"] / "*.dump"))[0] for r in rows]
    c0 = cuadro0(dumps[0]); same = all(cuadro0(d) == c0 for d in dumps[1:])
    F = features(sample, T, dumps[0]); n = len(F["type"]); cu = F["type"] == 2; ico = F["ico"] & cu; oth = cu & ~F["ico"]
    blk = (np.floor(F["pos"] / F["L"] * NB).astype(int) % NB) @ np.array([NB * NB, NB, 1])
    fold = (np.floor(F["pos"] / F["L"] * 2).astype(int) % 2) @ np.array([4, 2, 1])
    P(f"== {sample} {int(T)} K: {len(rows)} casos, cuadro 0 idéntico en todos: {same}; Cu-ico {ico.sum()} / Cu {cu.sum()}")
    Xs = {nm: matriz(F, ks) for nm, ks in MODELOS}
    acts, logR_b, auc_b, dauc_b, Rw_b = [], [], [], [], []
    for r, dump in zip(rows, dumps):
        c = r["case_id"]; Z = np.load(M / r["path"] / "analysis/stz/stz_d2min.npz"); oz = np.argsort(Z["id"]); assert (Z["id"][oz] == F["id"]).all()
        d2 = Z["d2min"][:, oz]; thr = float(Z["thr_rel"]); efin = Z["eps_fin"]
        V = np.load(M / r["path"] / "analysis/structure/voro_frames.npz"); ov = np.argsort(V["id"])
        ok_v = (V["cn"][0][ov] == F["cn"]).mean(), ((V["cls"][0][ov] == 1) == F["ico"]).mean()
        pk = int(np.clip(round(float(res[c]["eps_sigma_max"]) / 0.01) - 1, 0, 19)); act = (d2[: pk + 1] > thr).any(0); acts.append(act)
        # 1. R antes del pico
        a1, n1 = np.bincount(blk, act & ico, NB ** 3), np.bincount(blk, ico, NB ** 3); a0, n0 = np.bincount(blk, act & oth, NB ** 3), np.bincount(blk, oth, NB ** 3)
        Rb = (W_R @ a1 / (W_R @ n1)) / (W_R @ a0 / (W_R @ n0)); Robs = (a1.sum() / n1.sum()) / (a0.sum() / n0.sum()); logR_b.append(np.log(Rb))
        ac = act[cu]; ic_cu = F["ico"][cu]; perm = np.empty(NPERM)
        for k in range(NPERM):
            q = rng.permutation(ic_cu); perm[k] = ac[q].mean() / ac[~q].mean()
        p_perm = (np.sum(perm <= Robs) + 1) / (NPERM + 1)
        # ventanas
        Rw = []
        for w in range(len(efin)):
            aw = d2[w] > thr; b1, b0 = np.bincount(blk, aw & ico, NB ** 3), np.bincount(blk, aw & oth, NB ** 3)
            rb = (W_R @ b1 / (W_R @ n1)) / np.maximum(W_R @ b0 / (W_R @ n0), 1e-12); ro = (b1.sum() / n1.sum()) / max(b0.sum() / n0.sum(), 1e-12)
            Rw.append(np.log(np.maximum(rb, 1e-6))); lo, hi = ic(rb)
            filas_v.append(dict(case_id=c, sample=sample, T=int(T), erate=r["erate"], dir=r["dir"], eps_fin=round(float(efin[w]), 3), frac_activo=aw.mean(),
                                n_act_ico=int(b1.sum()), R=ro, R_lo=lo, R_hi=hi, antes_pico=int(w <= pk)))
        Rw_b.append(np.array(Rw))
        # 2. AUC con validación cruzada espacial
        sc = {nm: oof(X, act, fold) for nm, X in Xs.items()}; fa = {nm: AUCw(s, act) for nm, s in sc.items()}
        wa = W_A[:, blk]; aucs = {nm: f() for nm, f in fa.items()}
        b4 = np.array([fa["M4"](w) for w in wa]); b4s = np.array([fa["M4sinico"](w) for w in wa])
        b2 = np.array([fa["M2"](w) for w in wa]); b1_ = np.array([fa["M1"](w) for w in wa])
        auc_b.append(b4); dauc_b.append(b4 - b4s)
        if r["erate"] == "1e9" and r["dir"] == "x": modelos_x[(sample, T)] = (ajuste(Xs["M4"], act), act)
        lo, hi = ic(Rb); fila = dict(case_id=c, sample=sample, T=int(T), erate=r["erate"], dir=r["dir"], eps_pico=round(0.01 * (pk + 1), 2),
                    frac_activo=act.mean(), R=Robs, R_lo=lo, R_hi=hi, p_perm=p_perm, R_perm_med=np.median(perm),
                    **{f"AUC_{k}": v for k, v in aucs.items()})
        fila.update(AUC_M4_lo=ic(b4)[0], AUC_M4_hi=ic(b4)[1], dAUC_ico=aucs["M4"] - aucs["M4sinico"], dAUC_ico_lo=ic(b4 - b4s)[0], dAUC_ico_hi=ic(b4 - b4s)[1],
                    dAUC_M2M1=aucs["M2"] - aucs["M1"], dAUC_M2M1_lo=ic(b2 - b1_)[0], dAUC_M2M1_hi=ic(b2 - b1_)[1],
                    ctrl_cn_igual=ok_v[0], ctrl_ico_igual=ok_v[1])
        filas_c.append(fila)
        P(f"   {c}: pico {fila['eps_pico']}, activos {act.mean():.3%}, R = {Robs:.3f} [{lo:.3f}, {hi:.3f}] p_perm {p_perm:.4f}; "
          f"AUC M4 {aucs['M4']:.3f} [{fila['AUC_M4_lo']:.3f}, {fila['AUC_M4_hi']:.3f}], ΔAUC_ico {fila['dAUC_ico']:+.4f} [{fila['dAUC_ico_lo']:+.4f}, {fila['dAUC_ico_hi']:+.4f}]"
          f"; control voro CN {ok_v[0]:.4f} ico {ok_v[1]:.4f}")
    # 3. combinado (bootstrap conjunto)
    lr = np.array(logR_b); ab = np.array(auc_b); db = np.array(dauc_b); rw = np.array(Rw_b)
    mR = np.exp(lr.mean(0)); mA = ab.mean(0); mD = db.mean(0)
    cs = [f for f in filas_c if f["sample"] == sample and f["T"] == int(T)]
    Robs_m = np.exp(np.mean([np.log(f["R"]) for f in cs])); A_m = np.mean([f["AUC_M4"] for f in cs]); D_m = np.mean([f["dAUC_ico"] for f in cs])
    sd_entre = np.std([np.log(f["R"]) for f in cs], ddof=1) if len(cs) > 1 else np.nan; sd_dentro = np.mean([np.std(x[np.isfinite(x)]) for x in lr])   # réplicas con 0 Cu-ico activos (log 0) se descartan
    filas_comb.append(dict(sample=sample, T=int(T), n_real=len(cs), R_geo=Robs_m, R_lo=ic(mR)[0], R_hi=ic(mR)[1], sd_logR_entre_real=sd_entre,
                           sd_logR_bootstrap=sd_dentro, AUC_M4=A_m, AUC_lo=ic(mA)[0], AUC_hi=ic(mA)[1], dAUC_ico=D_m, dAUC_lo=ic(mD)[0], dAUC_hi=ic(mD)[1]))
    boot[f"{sample}_{int(T)}_logR"] = lr.mean(0); boot[f"{sample}_{int(T)}_AUC"] = mA; boot[f"{sample}_{int(T)}_dAUC"] = mD
    # ventanas combinadas: solo 1e9 (mismas ventanas en ε)
    i9 = [i for i, rr in enumerate(rows) if rr["erate"] == "1e9"]
    if i9:
        boot[f"{sample}_{int(T)}_logRw_1e9"] = rw[i9].mean(0)
        for w in range(rw.shape[1]):
            v = np.exp(rw[i9, w].mean(0)); obs = [f for f in filas_v if f["sample"] == sample and f["T"] == int(T) and f["erate"] == "1e9" and f["dir"] != "xyz" and f["eps_fin"] == round(0.01 * (w + 1), 3)]
            g = np.exp(np.mean([np.log(max(f["R"], 1e-6)) for f in obs])); lo, hi = ic(v)
            filas_v.append(dict(case_id="combinado_1e9_xyz", sample=sample, T=int(T), erate="1e9", dir="xyz", eps_fin=round(0.01 * (w + 1), 3),
                                frac_activo=np.mean([f["frac_activo"] for f in obs]), n_act_ico=sum(f["n_act_ico"] for f in obs), R=g, R_lo=lo, R_hi=hi, antes_pico=""))
    # 4. techo dinámico (dejar una realización afuera)
    A = np.array(acts, float)
    if len(rows) >= 3:
        for i, r in enumerate(rows):
            pred = np.delete(A, i, 0).mean(0); f = AUCw(pred, A[i].astype(bool)); b = np.array([f(w) for w in W_A[:, blk]])
            fs = [x for x in filas_c if x["case_id"] == r["case_id"]][0]
            filas_techo.append(dict(case_id=r["case_id"], sample=sample, T=int(T), erate=r["erate"], dir=r["dir"], n_otras=len(rows) - 1,
                                    AUC_techo=f(), AUC_techo_lo=ic(b)[0], AUC_techo_hi=ic(b)[1], AUC_M4=fs["AUC_M4"]))
        # pares: misma dirección / distinta tasa, misma tasa / distinta dirección
        for i in range(len(rows)):
            for j in range(len(rows)):
                if i == j: continue
                tipo = "misma_dir" if rows[i]["dir"] == rows[j]["dir"] else "misma_tasa" if rows[i]["erate"] == rows[j]["erate"] else "nada_comun"
                filas_techo.append(dict(case_id=f"par:{rows[i]['case_id']}<-{rows[j]['case_id']}", sample=sample, T=int(T), erate=rows[i]["erate"],
                                        dir=rows[i]["dir"], n_otras=tipo, AUC_techo=AUCw(A[j], A[i].astype(bool))(), AUC_techo_lo="", AUC_techo_hi="", AUC_M4=""))
    # 5a. transferencia x -> y, z (1e9)
    if (sample, T) in modelos_x:
        fx, _ = modelos_x[(sample, T)]; s = fx(Xs["M4"])
        for i, r in enumerate(rows):
            if r["erate"] == "1e9" and r["dir"] != "x":
                f = AUCw(s, acts[i]); b = np.array([f(w) for w in W_A[:, blk]])
                filas_tr.append(dict(entrena=f"{sample}_{int(T)}K_1e9_x", prueba=r["case_id"], AUC=f(), AUC_lo=ic(b)[0], AUC_hi=ic(b)[1]))
    grupos[(sample, T)] = (rows, F, acts, Xs, blk)

# 5b. transferencia entre vidrios (x, 1e9, 300 K)
for sa in MUESTRAS:
    for sb in MUESTRAS:
        if sa == sb or (sa, 300.0) not in modelos_x or (sb, 300.0) not in modelos_x: continue
        rows, F, acts, Xs, blk = grupos[(sb, 300.0)]; i = [k for k, r in enumerate(rows) if r["erate"] == "1e9" and r["dir"] == "x"][0]
        f = AUCw(modelos_x[(sa, 300.0)][0](Xs["M4"]), acts[i]); b = np.array([f(w) for w in W_A[:, blk]])
        filas_tr.append(dict(entrena=f"{sa}_300K_1e9_x", prueba=rows[i]["case_id"], AUC=f(), AUC_lo=ic(b)[0], AUC_hi=ic(b)[1]))

# diferencias entre vidrios a 300 K (bootstraps independientes: otro vidrio = otros bloques)
filas_dif = []
for i, sa in enumerate(MUESTRAS):
    for sb in MUESTRAS[i + 1:]:
        ka, kb = f"{sa}_300", f"{sb}_300"
        if f"{ka}_logR" not in boot or f"{kb}_logR" not in boot: continue
        perm_b = rng.permutation(B_R); perm_a = rng.permutation(B_AUC)
        dR = np.exp(boot[f"{ka}_logR"] - boot[f"{kb}_logR"][perm_b]); dA = boot[f"{ka}_AUC"] - boot[f"{kb}_AUC"][perm_a]; dD = boot[f"{ka}_dAUC"] - boot[f"{kb}_dAUC"][perm_a]
        ca = [f for f in filas_comb if f["sample"] == sa and f["T"] == 300][0]; cb = [f for f in filas_comb if f["sample"] == sb and f["T"] == 300][0]
        filas_dif.append(dict(a=sa, b=sb, R_a_sobre_b=ca["R_geo"] / cb["R_geo"], lo=ic(dR)[0], hi=ic(dR)[1], AUC_a_menos_b=ca["AUC_M4"] - cb["AUC_M4"],
                              AUC_lo=ic(dA)[0], AUC_hi=ic(dA)[1], dAUC_ico_a_menos_b=ca["dAUC_ico"] - cb["dAUC_ico"], dAUC_lo=ic(dD)[0], dAUC_hi=ic(dD)[1]))


def escribir(nombre, filas):
    if not filas: return
    with open(ED / f"datos/{nombre}.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(filas[0].keys())); w.writeheader()
        w.writerows([{k: (f"{v:.5g}" if isinstance(v, (float, np.floating)) else v) for k, v in f.items()} for f in filas])


for nm, fl in (("casos", filas_c), ("ventanas", filas_v), ("combinado", filas_comb), ("diferencias", filas_dif), ("techo", filas_techo), ("transferencia", filas_tr)):
    escribir(f"estadistica_2a_{nm}", fl)
np.savez_compressed(ED / "datos/estadistica_2a_boot.npz", **boot)

# resumen
L_ = []
L_.append(f"# Etapa 2a ({time.strftime('%F')}): IC 95 % = bootstrap espacial en 64 bloques; combinados = media geométrica (R) o aritmética (AUC) entre realizaciones")
L_.append("## Combinado por vidrio y T (todas las realizaciones: 300 K = 3 dir x 3 tasas; resto = 3 dir a 1e9)")
for f in filas_comb:
    L_.append(f"{f['sample']:>9} {f['T']:>4} K n={f['n_real']}: R = {f['R_geo']:.3f} [{f['R_lo']:.3f}, {f['R_hi']:.3f}]  sd(logR) entre real. {f['sd_logR_entre_real']:.3f} vs bootstrap {f['sd_logR_bootstrap']:.3f}"
              f" | AUC M4 = {f['AUC_M4']:.3f} [{f['AUC_lo']:.3f}, {f['AUC_hi']:.3f}] | ΔAUC_ico = {f['dAUC_ico']:+.4f} [{f['dAUC_lo']:+.4f}, {f['dAUC_hi']:+.4f}]")
L_.append("## Diferencias entre vidrios a 300 K")
for f in filas_dif:
    L_.append(f"{f['a']} / {f['b']}: R {f['R_a_sobre_b']:.3f} [{f['lo']:.3f}, {f['hi']:.3f}] | ΔAUC {f['AUC_a_menos_b']:+.3f} [{f['AUC_lo']:+.3f}, {f['AUC_hi']:+.3f}]"
              f" | Δ(ΔAUC_ico) {f['dAUC_ico_a_menos_b']:+.4f} [{f['dAUC_lo']:+.4f}, {f['dAUC_hi']:+.4f}]")
L_.append("## Casos con IC de R que incluye 1 / p_perm > 0,01")
for f in filas_c:
    if f["R_hi"] >= 1 or f["p_perm"] > 0.01: L_.append(f"{f['case_id']}: R = {f['R']:.3f} [{f['R_lo']:.3f}, {f['R_hi']:.3f}] p = {f['p_perm']:.4f}")
L_.append("## Ventanas (1e9, x+y+z combinadas): R por ε; * = IC excluye 1")
for sample, T in sorted({(f["sample"], f["T"]) for f in filas_v if f["dir"] == "xyz"}, key=lambda k: (MUESTRAS.index(k[0]), k[1])):
    v = [f for f in filas_v if f["dir"] == "xyz" and f["sample"] == sample and f["T"] == T]
    L_.append(f"{sample} {T} K: " + " ".join(f"{f['eps_fin']:.2f}:{f['R']:.2f}{'*' if f['R_hi'] < 1 or f['R_lo'] > 1 else ''}" for f in v))
L_.append("## Techo dinámico (dejar una afuera) contra AUC estructural M4, media por grupo")
for sample, T in sorted({(f["sample"], f["T"]) for f in filas_techo}, key=lambda k: (MUESTRAS.index(k[0]), k[1])):
    v = [f for f in filas_techo if f["sample"] == sample and f["T"] == T and not str(f["case_id"]).startswith("par:")]
    pares = {}
    for f in filas_techo:
        if f["sample"] == sample and f["T"] == T and str(f["case_id"]).startswith("par:"): pares.setdefault(f["n_otras"], []).append(f["AUC_techo"])
    L_.append(f"{sample} {T} K: techo {np.mean([f['AUC_techo'] for f in v]):.3f} (rango {min(f['AUC_techo'] for f in v):.3f}-{max(f['AUC_techo'] for f in v):.3f}),"
              f" M4 {np.mean([f['AUC_M4'] for f in v]):.3f}; pares (una sola trayectoria como predictor): " + ", ".join(f"{k} {np.mean(x):.3f}" for k, x in pares.items()))
L_.append("## Transferencia")
for f in filas_tr: L_.append(f"{f['entrena']} -> {f['prueba']}: AUC {f['AUC']:.3f} [{f['AUC_lo']:.3f}, {f['AUC_hi']:.3f}]")
L_.append(f"## Controles: cuadro 0 idéntico dentro de cada grupo; CN/ico recalculados = voro_frames: min CN {min(f['ctrl_cn_igual'] for f in filas_c):.4f}, min ico {min(f['ctrl_ico_igual'] for f in filas_c):.4f}")
open(ED / "datos/estadistica_2a_resumen.txt", "w").write("\n".join(L_) + "\n")
P("\n".join(L_)); P(time.strftime("%F %T"), "listo")
