#!/bin/bash
# En Negishi: arma el paquete para llevar a sol67 (pendrive) -> replicas_sol67.tar.gz + replicas_sol67.sha256 (en esta carpeta).
# Lleva SOLO lo necesario para correr: comun/, validacion/, las carpetas de réplica (inputs), los scripts y el README. ~8 MB comprimido.
set -eu
cd "$(dirname "$0")"
python3 generar.py > /dev/null
sha256sum comun/ZrCuAg.lammps.eam comun/data.liquido2000K_N65536 validacion/data.glass300K_N65536_1e12 > comun/SHA256SUMS.txt
tar --exclude='restart.*' --exclude='dump.*' --exclude='log.*' --exclude='*.tar.gz' --exclude='resultados*' \
    -czf replicas_sol67.tar.gz -C .. replicas/README.md replicas/generar.py replicas/correr.pbs replicas/lanzar.sh replicas/juntar_resultados.sh replicas/estado.sh \
    replicas/comun replicas/validacion $(for d in */etapas.txt; do echo replicas/$(dirname $d); done)
sha256sum replicas_sol67.tar.gz > replicas_sol67.sha256
ls -la replicas_sol67.tar.gz; cat replicas_sol67.sha256
