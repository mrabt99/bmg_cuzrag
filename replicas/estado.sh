#!/bin/bash
# Estado de todas las réplicas en sol67: etapas, FALLO/TERMINADO, última línea del log.dat, disco, avisos de LAMMPS y uso de CPU por job.
# Columnas del log.dat: paso  T(K)  Ep(eV/at)  Lx(A)  rho(g/cc)  P(bar).   Uso: ~/replicas/estado.sh
cd "$(dirname "$0")"
echo "== réplicas"
for d in 1e12_s* 1e11_s* 2e10_s*; do
  [ -f "$d/etapas.txt" ] || continue
  n=$(ls "$d"/restart.* 2>/dev/null | wc -l); tot=$(wc -l < "$d/etapas.txt")
  est="en curso o en cola"; [ -f "$d/FALLO" ] && est="*** FALLO: $(cat "$d/FALLO")"; [ -f "$d/TERMINADO" ] && est="TERMINADO"
  ult=$(ls -t "$d"/log.dat.* 2>/dev/null | head -1)
  printf "%-12s %2d/%d etapas  %s\n" "$d" "$n" "$tot" "$est"
  [ -n "$ult" ] && printf "    %-12s %s   (modificado %s)\n" "${ult##*/}" "$(tail -1 "$ult")" "$(date -r "$ult" '+%d/%m %H:%M')"
done
echo; echo "== disco (hace falta ~0,6 GB por réplica, ~4 GB en total)"
df -h . | tail -1 | awk '{print "  filesystem " $1 ": usado " $3 " de " $2 ", libre " $4 " (" $5 ")"}'
echo "  replicas/ ocupa $(du -sh . 2>/dev/null | cut -f1)"
command -v quota >/dev/null && quota -s 2>/dev/null | tail -n +3 | sed 's/^/  cuota: /'
echo; echo "== avisos de LAMMPS en los logs (conocido y esperable antes de un halt: 'rhomax of EAM')"
for d in 1e12_s* 1e11_s* 2e10_s*; do
  w=$(cat "$d"/log.[eqrs][0-9][0-9].* 2>/dev/null | grep -E "WARNING|ERROR" | sed 's/(src.*//' | sort | uniq -c)
  [ -n "$w" ] && { echo "  $d:"; echo "$w" | sed 's/^/    /'; }
done
echo; echo "== CPU por job corriendo: cput/walltime ≈ n.º de ranks (64 en c128, 24 en c48) si el nodo no está compartido"
for j in $(qstat -u "$USER" 2>/dev/null | awk '$10 == "R" {print $1}'); do
  qstat -f "$j" | awk -v j="$j" '
    function s(t, a) { split(t, a, ":"); return a[1] * 3600 + a[2] * 60 + a[3] }
    /Job_Name/ {n = $3} /exec_host/ {h = $3} /resources_used.cput/ {c = s($3)} /resources_used.walltime/ {w = s($3)}
    END {printf "  %-14s %-16s %-22s cput/wall = %5.1f\n", j, n, h, (w > 0 ? c / w : 0)}'
done
echo; qstat -u "$USER"
