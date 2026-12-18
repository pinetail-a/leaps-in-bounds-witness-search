#!/bin/bash
cd ~/workspace/research/covering2
for cfg in "11 7 31" "11 7 32" "12 13 33" "12 13 34" "11 6 35" "12 12 36"; do set -- $cfg; echo "=== r=$1 M=$2 seed=$3 $(date -Is)"; ./matrix 15 3 $1 $2 600 $3 | tail -3; done
echo DONECOV
