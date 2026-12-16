#!/bin/bash
cd ~/workspace/research/dd82
PY=~/workspace/research/degree-diameter/venv/bin/python
for seed in 11 12 13 14; do
  echo "=== cayley seed $seed $(date -Is)"; ./cayley 8 300 $seed | tee cayley_seed${seed}.log | tail -2
  echo "=== sa seed $seed $(date -Is)"; ./dd_sa2 8 58 300 $seed init58.txt | tee sa_seed${seed}.log | tail -2
done
echo "=== cpsat $(date -Is)"; timeout 1300 $PY cpsat_dd.py 58 1200 2>&1 | tee cpsat.log | tail -3
echo DONEDD
