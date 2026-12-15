#!/bin/bash
# usage: driver.sh <minutes> <seed_start>
cd ~/workspace/research/schur
END=$(( $(date +%s) + $1*60 )); SEED=$2
while [ $(date +%s) -lt $END ]; do
  echo "=== S6 seed $SEED $(date -Is)" >> search.log
  ./schur_extend 6 schur-6-lower-545.txt best6-$SEED.txt 240 $SEED >> search.log 2>&1
  SEED=$((SEED+1))
  [ $(date +%s) -ge $END ] && break
  echo "=== S7 seed $SEED $(date -Is)" >> search.log
  ./schur_extend 7 schur-7-lower-1778.txt best7-$SEED.txt 240 $SEED >> search.log 2>&1
  SEED=$((SEED+1))
done
echo "DRIVER DONE $(date -Is)" >> search.log
