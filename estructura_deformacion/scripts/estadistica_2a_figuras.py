#!/usr/bin/env python3
"""Figuras de la etapa 2a (lee solo las salidas de estadistica_2a.py; escribe en estructura_deformacion/figs/).

Lee: estructura_deformacion/datos/estadistica_2a_{ventanas,combinado,techo}.csv
Saca:
  figs/ed2a_R_eps.png      (solo ventanas con >= 10 Cu-ico activos sumando x, y, z) R = P(activo | Cu-ico)/P(activo | otro Cu) por ventana de Δε = 0,01 contra ε (300 K, 1e9, x+y+z combinadas),
                           banda = IC 95 % por bootstrap espacial en 64 bloques (conjunto en las 3 direcciones). Escala log.
  figs/ed2a_auc_techo.png  AUC estructural (M4, validación cruzada por octantes) y techo dinámico (actividad media de las otras 8
                           realizaciones del mismo vidrio) a 300 K; barras = rango entre las 9 realizaciones (3 direcciones x 3 tasas).
  figs/ed2a_dauc_ico.png   ΔAUC_ico = AUC(M4) - AUC(M4 sin ico) contra T; barras = IC 95 % del combinado (bootstrap conjunto).
Chequeo impreso: R combinado y AUC por vidrio a 300 K (deben coincidir con estadistica_2a_resumen.txt).
Uso: /scratch/negishi/aaabt/venv_structural/bin/python estadistica_2a_figuras.py
"""
import csv, sys
from pathlib import Path
import numpy as np
R = Path("/scratch/negishi/aaabt/bmg_cuzrag"); ED = R / "estructura_deformacion"; D = ED / "datos"
sys.path.insert(0, str(R / "estilo"))
import bmg_estilo as be  # noqa: E402

CLAVE = {"2e10": "2e10", "1e11": "1e11", "1e12u": "1e12", "qgrad_ext": "qgrad_ext"}   # 1e12u se dibuja con el color de 1e12
ORDEN = ["1e12u", "1e11", "2e10", "qgrad_ext"]
rd = lambda n: list(csv.DictReader(open(D / f"estadistica_2a_{n}.csv")))
FV, FC, FT = (f"estructura_deformacion/datos/estadistica_2a_{n}.csv" for n in ("ventanas", "combinado", "techo"))

# ---- R(ε)
V = [f for f in rd("ventanas") if f["dir"] == "xyz" and f["T"] == "300"]
fig, ax = be.figura("dos_tercios")
for s in ORDEN:
    v = [f for f in V if f["sample"] == s and int(f["n_act_ico"]) >= 10]   # ventanas con al menos 10 Cu-ico activos (x+y+z)
    if not v: continue
    e = np.array([float(f["eps_fin"]) for f in v]); r, lo, hi = (np.array([float(f[k]) for f in v]) for k in ("R", "R_lo", "R_hi"))
    st = be.linea(CLAVE[s]); ax.fill_between(e, lo, hi, color=st["color"], alpha=0.18, lw=0)
    ax.plot(e, r, **st, ms=3)
    print(f"{s}: R(ε=0,03/0,06/0,10/0,15) = " + " / ".join(f"{r[np.argmin(abs(e - x))]:.2f}" for x in (0.03, 0.06, 0.10, 0.15)))
ax.axhline(1, color="0.4", lw=0.8, ls=":")
ax.set_yscale("log"); ax.set_xlabel(be.ETQ["eps"]); ax.set_ylabel(r"$P$(activo | Cu-ico) / $P$(activo | otro Cu)")
ax.set_xlim(0.035, 0.205); ax.set_ylim(0.1, 1.5)
import matplotlib.ticker as mt
ax.yaxis.set_major_locator(mt.FixedLocator([0.1, 0.2, 0.3, 0.5, 0.7, 1.0])); ax.yaxis.set_major_formatter(mt.FormatStrFormatter("%g")); ax.yaxis.set_minor_formatter(mt.NullFormatter())
be.leyenda(ax, loc="lower right", fontsize=7)
be.guardar(fig, "ed2a_R_eps", script=__file__, fuentes=[FV], destino=ED / "figs")

# ---- AUC estructural contra techo dinámico (300 K)
T = [f for f in rd("techo") if f["T"] == "300" and not f["case_id"].startswith("par:")]
fig, ax = be.figura("media")
for i, s in enumerate(ORDEN):
    v = [f for f in T if f["sample"] == s]
    if not v: continue
    st = be.linea(CLAVE[s]); a4 = np.array([float(f["AUC_M4"]) for f in v]); at = np.array([float(f["AUC_techo"]) for f in v])
    for x, a, mk in ((i - 0.15, a4, st["marker"]), (i + 0.15, at, "none")):
        ax.errorbar(x, a.mean(), yerr=[[a.mean() - a.min()], [a.max() - a.mean()]], color=st["color"], marker=st["marker"],
                    mfc=st["color"] if a is a4 else "white", ls="none", capsize=2, ms=4)
    print(f"{s}: AUC M4 {a4.mean():.3f} ({a4.min():.3f}-{a4.max():.3f}), techo {at.mean():.3f} ({at.min():.3f}-{at.max():.3f})")
ax.axhline(0.5, color="0.4", lw=0.8, ls=":")
ax.set_xticks(range(len(ORDEN))); ax.set_xticklabels([r"$10^{12}$", r"$10^{11}$", r"$2\times10^{10}$", "qgrad_ext"])
ax.set_xlabel("vidrio (tasa de enfriamiento)"); ax.set_ylabel("AUC")
ax.plot([], [], "ko", ms=4, label="estructura (M4)"); ax.plot([], [], "ko", mfc="white", ms=4, label="otras trayectorias")
be.leyenda(ax, loc="upper left", fontsize=7)
be.guardar(fig, "ed2a_auc_techo", script=__file__, fuentes=[FT], destino=ED / "figs")

# ---- ΔAUC_ico contra T
C = rd("combinado")
fig, ax = be.figura("media")
for s in ORDEN:
    v = sorted([f for f in C if f["sample"] == s and float(f["T"]) < 700], key=lambda f: float(f["T"]))
    if not v: continue
    t = np.array([float(f["T"]) for f in v]); d, lo, hi = (np.array([float(f[k]) for f in v]) for k in ("dAUC_ico", "dAUC_lo", "dAUC_hi"))
    t = t + {"1e12u": -6, "1e11": -2, "2e10": 2, "qgrad_ext": 6}[s]   # corrimiento para que no se tapen las barras
    ax.errorbar(t, d, yerr=[d - lo, hi - d], capsize=2, ms=4, **be.linea(CLAVE[s]))
ax.axhline(0, color="0.4", lw=0.8, ls=":")
ax.set_xlabel(be.ETQ["T"]); ax.set_ylabel(r"$\Delta$AUC por los icosaedros")
ax.set_ylim(-0.004, 0.05); be.leyenda(ax, loc="upper right", fontsize=7, ncol=2)
be.guardar(fig, "ed2a_dauc_ico", script=__file__, fuentes=[FC], destino=ED / "figs")
