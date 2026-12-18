#!/bin/bash
cd ~/workspace/research/bookramsey
for s in 11 12 13 14 15 16; do
  echo "=== 22 4 7 seed=$s $(date -Is)"
  ./tabu 22 4 7 600 $s > "seed${s}.out" 2>&1
  grep -E '^done' "seed${s}.out"
  cat "seed${s}.out"
done
echo DONEBOOK
