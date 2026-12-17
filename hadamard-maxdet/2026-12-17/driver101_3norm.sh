#!/bin/bash
# n=101 3-normalized search driver. See search101_3norm.cpp header for bound proof.
# Phase 1 (deterministic): bound, Paley II q=49, Williamson m=25 exhaustive
#   enumeration + evaluation, Williamson Z5xZ5 exhaustive + evaluation.
# Phase 2 (parallel, 4 cores): GS cyclic SA seed=101001 600s, GS cyclic SA
#   seed=202002 600s, GS Z5xZ5 SA seed=303003 600s, shiftsAll shard 0/4;
#   then shiftsAll shards 1,2,3/4 (exhaustive GS relative shifts of all 65
#   Williamson quadruples, + transpose).
# Stopping rule: fixed time budgets above; nu>=940 impossible by bound (916),
#   win file would be saved by search mode if it ever occurred.
set -u
cd "$(dirname "$0")"
LOG=search101_3norm.log
{
  echo "=== n=101 3-normalized search driver start $(date '+%Y-%m-%dT%H:%M:%S%z') ==="
  echo "target nu>=940 (mu>=285); constructions: PaleyII q=49, Williamson/GS m=25 cyclic, Williamson/GS Z5xZ5"
  ./search101_3norm bound
  ./search101_3norm paley
  ./search101_3norm enumW
  ./search101_3norm evalquads 0 1 best101_enumW.txt
  ./search101_3norm enumW5
  ./search101_3norm evalquads5 0 1 best101_enumW5.txt
  echo "=== phase2 parallel start $(date '+%Y-%m-%dT%H:%M:%S%z') ==="
} > "$LOG" 2>&1

./search101_3norm search gs 600 101001 best101_gs_0.txt 20 > search101_gs0.log 2>&1 &
PID_GS0=$!
./search101_3norm search gs 600 202002 best101_gs_1.txt 20 > search101_gs1.log 2>&1 &
PID_GS1=$!
./search101_3norm search5 600 303003 best101_gs5_0.txt 20 > search101_gs5_0.log 2>&1 &
PID_GS5=$!
./search101_3norm shiftsAll 0 4 best101_shiftsAll_0.txt > search101_shifts0.log 2>&1 &
PID_SH0=$!

wait $PID_GS0 $PID_GS1 $PID_GS5
echo "SA jobs done $(date '+%Y-%m-%dT%H:%M:%S%z'), starting shiftsAll shards 1-3" >> "$LOG"
./search101_3norm shiftsAll 1 4 best101_shiftsAll_1.txt > search101_shifts1.log 2>&1 &
PID_SH1=$!
./search101_3norm shiftsAll 2 4 best101_shiftsAll_2.txt > search101_shifts2.log 2>&1 &
PID_SH2=$!
./search101_3norm shiftsAll 3 4 best101_shiftsAll_3.txt > search101_shifts3.log 2>&1 &
PID_SH3=$!
wait $PID_SH0 $PID_SH1 $PID_SH2 $PID_SH3

{
  echo "=== phase2 logs ==="
  for f in search101_gs0.log search101_gs1.log search101_gs5_0.log \
           search101_shifts0.log search101_shifts1.log search101_shifts2.log search101_shifts3.log; do
    echo "--- $f ---"
    cat "$f"
  done
  echo "=== driver done $(date '+%Y-%m-%dT%H:%M:%S%z') ==="
} >> "$LOG" 2>&1
echo "DRIVER101 DONE"
grep -h "DONE\|global_best\|best_nu=" "$LOG" | tail -n 40
