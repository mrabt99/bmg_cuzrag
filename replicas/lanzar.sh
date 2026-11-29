#!/bin/bash
# Lanza (desde el head node de sol67) una réplica como cadena de N jobs PBS encadenados (afterany: cada uno sigue donde quedó el anterior).
# Uso:  ./lanzar.sh <carpeta_réplica> [n_jobs=1] [clase=c128]
#   clase c128 -> 64 ranks (64 cores físicos) ; c48 -> 24 ranks (los nombres de clase cuentan threads: c48 = 24 físicos)
# Ejemplos:  ./lanzar.sh 1e12_s7121            (1 job de 72 h: alcanza para un 1e12)
#            ./lanzar.sh 2e10_s7101 3          (3 jobs encadenados)
# Ojo: máximo 10 jobs por usuario en cola (contar todos los encadenados). Verificar con qstat -u $USER.
set -eu
d=${1:?carpeta}; n=${2:-1}; clase=${3:-c128}
# np = ranks (cores físicos); nc = ncpus pedidos a PBS = TODOS los threads del nodo. PBS cuenta threads: si se piden solo np,
# mete dos jobs en el mismo nodo y los dos se atan (--bind-to core) a los mismos cores físicos -> cada uno a la mitad de velocidad
# (pasó el 18/11/2026: dos 2e10 en compute-3-0). Pidiendo el nodo entero, PBS no los junta.
case $clase in c128) np=64; nc=128;; c48) np=24; nc=48;; c40) np=20; nc=40;; *) echo "clase desconocida: $clase"; exit 1;; esac
[ -f "$d/etapas.txt" ] || { echo "$d no es una carpeta de réplica"; exit 1; }
rep=$(cd "$d" && pwd); nom=r_$(basename "$d")
prev=""
for i in $(seq 1 "$n"); do
  dep=""; [ -n "$prev" ] && dep="-W depend=afterany:$prev"
  prev=$(qsub -N "$nom" -l select=1:ncpus=$nc:$clase=True $dep -v REPDIR="$rep",NP=$np correr.pbs)
  echo "job $i/$n: $prev"
done
