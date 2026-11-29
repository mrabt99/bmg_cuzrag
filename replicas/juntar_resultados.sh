#!/bin/bash
# En sol67: junta los resultados de las réplicas TERMINADAS para traerlos a Negishi (pendrive) -> resultados_replicas_<fecha>.tar
# Trae: log.dat.* (termo por etapa), logs de LAMMPS, bitacora_corrida.txt, data.glass300K_* y glass300K_*.dump (vidrio final, portable),
#       dump.* (trayectorias cada 10 K, para Voronoi y Tg por regiones). NO trae restart.* (dependen de la versión de LAMMPS; en Negishi se
#       usa el data). Tamaño aprox.: ~0,5 GB por réplica con dumps; con --sin_dumps, ~15 MB por réplica.
# Uso: ./juntar_resultados.sh [--sin_dumps] [carpeta ...]   (sin carpetas: todas las que tengan TERMINADO)
set -eu
cd "$(dirname "$0")"
sd=0; [ "${1:-}" = "--sin_dumps" ] && { sd=1; shift; }
reps=("$@"); [ ${#reps[@]} -eq 0 ] && reps=($(for f in */TERMINADO; do dirname "$f"; done))
out=resultados_replicas_$(date +%Y%m%d).tar; lista=()
for d in "${reps[@]}"; do
  lista+=("$d"/log.* "$d"/bitacora_corrida.txt "$d"/data.glass300K_* "$d"/glass300K_*.dump "$d"/PASOS.txt "$d"/TERMINADO)
  [ $sd -eq 0 ] && lista+=("$d"/dump.*)
done
tar -cf "$out" "${lista[@]}" validacion/log.* 2>/dev/null || tar -cf "$out" "${lista[@]}"
sha256sum "$out" > "$out.sha256"; ls -la "$out"; cat "$out.sha256"
