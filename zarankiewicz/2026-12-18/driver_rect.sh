#!/bin/bash
cd ~/workspace/research/zarankiewicz
for cfg in "15 4 146" "16 4 161" "17 4 178"; do set -- $cfg
 for s in 21 22; do echo "=== n=$1 t=$2 W=$3 seed=$s $(date -Is)"; ./zar_sa inc-$1-$2.txt $2 $3 600 $s out$1-$3-s$s.txt | tail -2; done
done
echo DONEZAR
