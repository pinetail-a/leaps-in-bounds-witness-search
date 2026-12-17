#!/bin/bash
# n=85 3-normalized search driver. Incremental logs per shard; main log assembled at end.
set -u
cd ~/workspace/research/maxdet
LOG=search85_3norm.log
{
echo "=== n=85 3-normalized search $(date -Is) ==="
echo "nu(H)=max over row triples sum_i |(Hc)_i|, c=product of triple rows; OS det=2^84*mu*21^41, mu=(168+nu)/4; record needs nu>=692 (mu>=215)"
echo "THEORETICAL BOUND: |(Hc)_i| in {4,12,20,...} and sum (Hc)_i^2=84^2 over 81 nonzero rows => nu<=36*4+45*12=684 for ANY H84. nu>=692 unattainable via OS lift from H84."
echo "Plan: Paley I validation + Paley II q=41; Williamson m=21 exhaustive (meet-in-the-middle, SA alone is hopeless: only 34 quadruples); exhaustive GS shifts of all 34 quadruples; GS SA 4 parallel x 1500s with 20 random shifts/solution."
} > "$LOG"
./search85_3norm paley >> "$LOG" 2>&1
./search85_3norm enumW >> "$LOG" 2>&1
echo "=== shiftsAll 4 shards $(date -Is) ===" >> "$LOG"
for s in 0 1 2 3; do
  ./search85_3norm shiftsAll $s 4 best85_shiftsAll_$s.txt > search85_3norm_shifts$s.log 2>&1 &
done
wait
for s in 0 1 2 3; do echo "--- shifts shard $s ---" >> "$LOG"; cat search85_3norm_shifts$s.log >> "$LOG"; done
echo "=== GS SA 4 parallel x 1500s $(date -Is) ===" >> "$LOG"
for s in 0 1 2 3; do
  ./search85_3norm searchGS 1500 $((2026121701+s)) best85_gs_$s.txt 20 > search85_3norm_gs$s.log 2>&1 &
done
wait
for s in 0 1 2 3; do echo "--- GS SA shard $s ---" >> "$LOG"; cat search85_3norm_gs$s.log >> "$LOG"; done
echo "=== ALL DONE $(date -Is) ===" >> "$LOG"
grep -h "DONE\|best_nu\|nu_hist" "$LOG" | tail -40
