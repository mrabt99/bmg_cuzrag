"""Energía potencial por átomo con el EAM/alloy del proyecto (rate_2e10/ZrCuAg.lammps.eam, setfl), en Python puro.
E_i = F_{t_i}(rho_i) + 1/2 sum_j phi_{t_i t_j}(r_ij),  rho_i = sum_j rho_{t_j}(r_ij),  r < cutoff (6,5 Å), condiciones periódicas.
Interpolación cúbica (scipy CubicSpline) sobre las tablas; LAMMPS usa su propio spline cúbico -> diferencias ~1e-6 eV/átomo.
Validación (18/11/2026): cuadro 0 de mechanical/matrix/1e12u_300K_1e9_x, Ep = -316544,27 eV en el log de LAMMPS (paso 50000).
Uso: from eam_py import EAM; e = EAM(); ei = e.energia(pos, tipos(1..3), L)
"""
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.spatial import cKDTree

POT = Path("/scratch/negishi/aaabt/bmg_cuzrag/rate_2e10/ZrCuAg.lammps.eam")


class EAM:
    def __init__(self, pot=POT):
        L = Path(pot).read_text().splitlines(); self.el = L[3].split()[1:]; ne = len(self.el)
        nrho, drho, nr, dr, rc = L[4].split()[:5]; nrho, nr = int(nrho), int(nr); drho, dr, self.rc = float(drho), float(dr), float(rc)
        toks = []; i = 5; F, RHO = [], []
        for _ in range(ne):
            i += 1; v = []
            while len(v) < nrho + nr: v.extend(float(x) for x in L[i].split()); i += 1
            F.append(v[:nrho]); RHO.append(v[nrho:nrho + nr])
        rest = []
        for l in L[i:]: rest.extend(float(x) for x in l.split())
        rg = np.arange(nr) * dr; self.rhog = np.arange(nrho) * drho
        self.F = [CubicSpline(self.rhog, np.array(f)) for f in F]; self.R = [CubicSpline(rg, np.array(r)) for r in RHO]
        self.P = {}; k = 0
        for a in range(ne):
            for b in range(a + 1):
                rphi = np.array(rest[k * nr:(k + 1) * nr]); k += 1
                rr = rg.copy(); rr[0] = rr[1]; phi = rphi / rr; phi[0] = phi[1]
                self.P[(a, b)] = self.P[(b, a)] = CubicSpline(rg, phi)

    def energia(self, pos, t, L):
        """pos (N,3) en [0,L), t tipos 1..3, L (3,). Devuelve E_i (eV)."""
        pos = np.mod(pos, L); pos[pos >= L] -= L[np.where(pos >= L)[1]]
        pr = cKDTree(pos, boxsize=L).query_pairs(self.rc, output_type="ndarray"); i, j = pr[:, 0], pr[:, 1]
        d = pos[j] - pos[i]; d -= L * np.round(d / L); r = np.sqrt((d * d).sum(1)); t0 = np.asarray(t) - 1; ti, tj = t0[i], t0[j]
        n = len(t0); rho = np.zeros(n); ephi = np.zeros(n)
        for b in range(len(self.el)):
            m = tj == b; np.add.at(rho, i[m], self.R[b](r[m]))
            m = ti == b; np.add.at(rho, j[m], self.R[b](r[m]))
        for a in range(len(self.el)):
            for b in range(a, len(self.el)):
                m = ((ti == a) & (tj == b)) | ((ti == b) & (tj == a))
                v = self.P[(a, b)](r[m]); np.add.at(ephi, i[m], 0.5 * v); np.add.at(ephi, j[m], 0.5 * v)
        emb = np.zeros(n)
        for a in range(len(self.el)): m = t0 == a; emb[m] = self.F[a](rho[m])
        return emb + ephi
