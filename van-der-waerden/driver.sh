#!/bin/bash
# Usage: driver.sh <minutes> <seed_start>
cd ~/workspace/research/vdw || exit 1
END=$(( $(date +%s) + $1 * 60 ))
SEED=$2
BEST=48904
cp best-48905.txt best-current.txt
while [ $(date +%s) -lt $END ]; do
  SEED=$((SEED+1))
  ./palette_fast seed-6-4.txt 10 $SEED pal-cur.txt > /dev/null 2>&1
  timeout 45 ./walksat_extend 10 pal-cur.txt out-cur.txt 40 $SEED > ws-cur.log 2>&1
  if [ -f out-cur.txt ]; then
    L=$(tr -d '\n' < out-cur.txt | wc -c)
    echo "seed $SEED palette+walksat len $L"
    if [ "$L" -gt "$BEST" ]; then BEST=$L; cp out-cur.txt best-current.txt; echo "NEW BEST $BEST seed $SEED"; fi
    rm -f out-cur.txt
  else
    echo "seed $SEED no extension"
  fi
  # also try extending current best with this seed
  timeout 35 ./walksat_extend 10 best-current.txt out-best.txt 30 $((SEED+100000)) > ws-best.log 2>&1
  if [ -f out-best.txt ]; then
    L=$(tr -d '\n' < out-best.txt | wc -c)
    echo "seed $SEED extend-best len $L"
    if [ "$L" -gt "$BEST" ]; then BEST=$L; cp out-best.txt best-current.txt; echo "NEW BEST $BEST extend seed $SEED"; fi
    rm -f out-best.txt
  fi
done
echo "DRIVER DONE best_len=$BEST bound>=$((BEST+1))"
