#!/bin/bash
cd ~/workspace/research/ternary
seed=100
for cycle in 1 2 3 4 5 6; do
  for cfg in "7 3 11" "6 2 16" "6 1 72"; do
    seed=$((seed+1))
    echo "=== cycle $cycle cfg $cfg seed $seed $(date -Is)"
    ./sa3 $cfg 120 $seed | tail -15
  done
done
echo DONE
