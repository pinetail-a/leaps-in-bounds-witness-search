#!/bin/bash
cd ~/workspace/research/covering
PY=~/workspace/research/degree-diameter/venv/bin/python
for seed in 101 102 103 104 105 106; do
  echo "=== K5(4,1)<=50 seed $seed $(date -Is)"; ./probe 5 4 1 50 600 $seed best50-s$seed.txt | tail -2
done
for seed in 201 202; do
  echo "=== K5(4,1)<=51 seed $seed $(date -Is)"; ./probe 5 4 1 51 600 $seed best51-s$seed.txt | tail -2
done
echo DONECOV
