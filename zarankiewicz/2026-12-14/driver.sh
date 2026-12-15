#!/bin/bash
cd ~/workspace/research/zarankiewicz
END=$(( $(date +%s) + $1*60 ))
while [ $(date +%s) -lt $END ]; do
  for cfg in "bc 6 3 5 234" "bc 9 2 5 234" "bc 3 6 5 234" "bc 2 9 5 234"; do
    set -- $cfg; echo "=== $cfg $(date -Is)" >> search.log
    ./zaran_bc_tabu $2 $3 $4 $5 120 >> search.log 2>&1
    [ $(date +%s) -ge $END ] && break 2
  done
  for cfg in "zm 4 4 1 5 209" "zm 8 2 1 5 209" "zm 2 8 1 5 209" "zm 3 5 2 5 209" "zm 5 3 2 5 209"; do
    set -- $cfg; echo "=== $cfg $(date -Is)" >> search.log
    ./zaran_zm $2 $3 $4 $5 $6 120 >> search.log 2>&1
    [ $(date +%s) -ge $END ] && break 2
  done
done
echo "DRIVER DONE $(date -Is)" >> search.log
