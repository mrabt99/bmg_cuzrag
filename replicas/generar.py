#!/usr/bin/env python3
"""Genera las carpetas de réplicas (vidrios independientes, PLAN 2c de estructura_deformacion) para correr en sol67 (PBS, lammps/2025).

Protocolo = el de los vidrios de Negishi (rate_2e10, rate_1e11, rate_1e12; NPT iso P = 0, Tdamp 0,1 ps, Pdamp 10 ps, dt = 1 fs, mismo potencial),
con una sola diferencia buscada: el líquido de partida se re-sortea.
  e00  líquido de 2000 K (comun/data.liquido2000K_N65536 = restart.equil2000K_N65536_1e10, del que salen TODOS los vidrios de Negishi)
       + velocity create con semilla nueva + 1 ns NPT a 2000 K. Con D ~ 5e-9 m²/s a 2000 K, en 1 ns cada átomo recorre ~50 Å:
       la configuración queda descorrelacionada del líquido original. (Negishi usó 2 ns; se usa 1 ns para pasar menos tiempo a 2000 K,
       donde ocurrieron las "explosiones", ver rate_2e10/ESTADO_PROYECTO_meltquench_1e10.md.)
  s01  2000 -> 1900 K a la tasa (como sweep_<tasa>).
  q02..q17  16 tramos de 100 K, 1900 -> 300 K (como prod_<tasa>/in.quench_*_segNN).
  r18  10 ns NPT a 300 K (como in.relax300K_<tasa>), escribe data/dump del vidrio final.
Cada etapa: lee restart.<anterior>, escribe log.dat.<etapa> (fix ave/time, mismas columnas que Negishi: T Ep Lx rho P; 100 líneas por etapa),
dump.<etapa> (solo id type x y z, cada 10 K; en r18 cada 1 ns) y restart.<etapa>. La recuperación tras una explosión se hace con
reseed.<etapa> (ver README.md).
Uso (en Negishi o donde sea, solo Python 3): python3 generar.py   -> crea/actualiza las carpetas de REPLICAS (no pisa restarts ni logs)
"""
from pathlib import Path
import unicodedata
ascii_ = lambda t: unicodedata.normalize("NFKD", t).encode("ascii", "ignore").decode().replace("->", "->")   # LAMMPS avisa por no-ASCII

AQUI = Path(__file__).resolve().parent
# (tasa en K/s, semilla). Prioridad en README.md: fase 1 = 1e12 s1-s2, fase 2 = 2e10 s1-s2, fase 3 (opcional) = 1e11 s1-s2.
REPLICAS = [("1e12", 7121), ("1e12", 7122), ("2e10", 7101), ("2e10", 7102), ("1e11", 7111), ("1e11", 7112)]
TASAS = {"1e12": 1e12, "1e11": 1e11, "2e10": 2e10}
PASOS_EQ = 1_000_000; PASOS_RELAX = 10_000_000; PDAMP = 10.0

CABEZA = """# Réplica {nombre} (tasa {tasa} K/s, semilla {seed}) -- etapa {etapa}: {desc}
# Generado por replicas/generar.py. Protocolo de Negishi (NPT iso, Tdamp 0.1, Pdamp {pdamp}, dt 1 fs). Ver replicas/README.md.
variable        reseed index 0
{lectura}
pair_style      eam/alloy
pair_coeff      * * ../comun/ZrCuAg.lammps.eam Zr Cu Ag
neighbor        2.0 bin
neigh_modify    delay 0 every 1 check yes
timestep        0.001
thermo          {thermo}
thermo_style    custom step temp press vol density pe etotal
variable        Tinst equal temp
variable        Pinst equal press
variable        PEat  equal pe/atoms
variable        Lbox  equal lx
variable        Rho   equal density
fix             halt_T all halt 1000 v_Tinst > 8000.0 error hard
fix             halt_P all halt 1000 v_Pinst > 1.0e5 error hard    # |P| > ~10 GPa
"""
RESEED = """# Recuperación tras una explosión (README.md): si se pasa -var reseed N (N > 0), velocidades nuevas a T0 + 0,5 ns NPT a T0 antes de la etapa.
if "${{reseed}} > 0" then &
   "velocity all create {T0} ${{reseed}} dist gaussian mom yes rot yes loop geom" &
   "fix hold all npt temp {T0} {T0} 0.1 iso 0.0 0.0 {pdamp}" &
   "run 500000" &
   "unfix hold"
"""
CUERPO = """fix             log2 all ave/time {nev} 100 {nfreq} v_Tinst v_PEat v_Lbox v_Rho v_Pinst &
                file log.dat.{etapa} title2 "# T(K)  Ep(eV/at)  Lx(A)  rho(g/cc)  P(bar)"
dump            traj all custom {ndump} dump.{etapa} id type x y z
dump_modify     traj sort id first yes format float %.8g
print           "### {nombre} etapa {etapa}: {desc}"
fix             q all npt temp {T0} {T1} 0.1 iso 0.0 0.0 {pdamp}
run             {pasos}
unfix           q
undump          traj
print           "### {nombre} etapa {etapa} terminada: T=${{Tinst}} K  P=${{Pinst}} bar  Ep=${{PEat}} eV  Lx=${{Lbox}} A  rho=${{Rho}} g/cc"
write_restart   restart.{etapa}
"""
FINAL = """write_data      data.glass300K_{nombre}
write_dump      all custom glass300K_{nombre}.dump id type x y z vx vy vz modify sort id
print           "### VIDRIO LISTO {nombre} (los valores finales estan en la linea 'etapa r18 terminada')"
"""


def etapas(tasa):
    pt = int(round(100.0 / TASAS[tasa] / 1e-15))            # pasos por 100 K
    E = [("e00", 2000.0, 2000.0, PASOS_EQ, "líquido 2000 K, velocidades nuevas, 1 ns NPT"),
         ("s01", 2000.0, 1900.0, pt, "2000 -> 1900 K")]
    for k in range(16):
        T0 = 1900.0 - 100 * k; E.append((f"q{k + 2:02d}", T0, T0 - 100, pt, f"{T0:.0f} -> {T0 - 100:.0f} K (tramo {k + 1}/16)"))
    E.append(("r18", 300.0, 300.0, PASOS_RELAX, "relajación 10 ns NPT a 300 K"))
    return E


for tasa, seed in REPLICAS:
    nombre = f"{tasa}_s{seed}"; d = AQUI / nombre; d.mkdir(exist_ok=True); E = etapas(tasa); ant = None
    for etapa, T0, T1, pasos, desc in E:
        lect = ("units           metal\natom_style      atomic\nboundary        p p p\nread_data       ../comun/data.liquido2000K_N65536" if ant is None
                else f"read_restart    restart.{ant}")
        relax = etapa == "r18"
        txt = CABEZA.format(nombre=nombre, tasa=tasa, seed=seed, etapa=etapa, desc=desc, pdamp=PDAMP, lectura=lect, thermo=10000 if pasos >= 1e6 else 1000)
        if etapa == "e00":
            # reseed.e00 (si e00 explota): otra semilla para las velocidades iniciales, en vez de la de la réplica
            txt += (f'if "${{reseed}} > 0" then "velocity all create 2000.0 ${{reseed}} dist gaussian mom yes rot yes loop geom" '
                    f'else "velocity all create 2000.0 {seed} dist gaussian mom yes rot yes loop geom"\n')
        else:
            txt += RESEED.format(T0=T0, pdamp=PDAMP)
        nfreq = pasos // 100
        txt += CUERPO.format(nombre=nombre, etapa=etapa, desc=desc, T0=T0, T1=T1, pasos=pasos, pdamp=PDAMP, nev=max(nfreq // 100, 1), nfreq=nfreq,
                             ndump=pasos // 10)
        if relax: txt += FINAL.format(nombre=nombre)
        (d / f"in.{etapa}").write_text(ascii_(txt)); ant = etapa
    (d / "etapas.txt").write_text("\n".join(e[0] for e in E) + "\n")
    tot = sum(e[3] for e in E)
    (d / "PASOS.txt").write_text(f"{nombre}: {len(E)} etapas, {tot} pasos ({tot / 1e6:.1f} ns)\n")
    print(f"{nombre}: {len(E)} etapas, {tot / 1e6:.1f} M pasos")
