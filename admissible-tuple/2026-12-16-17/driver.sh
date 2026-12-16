#!/bin/bash
cd ~/workspace/research/admissible
for seed in 21 22 23 24 25 26; do
  echo "=== N=1170 seed $seed $(date -Is)"; ./adm_sa 343 1170 600 $seed best.txt | tail -2
done
for seed in 31 32; do
  echo "=== N=1169 seed $seed $(date -Is)"; ./adm_sa 343 1169 600 $seed best.txt | tail -2
done
echo DONEADM
