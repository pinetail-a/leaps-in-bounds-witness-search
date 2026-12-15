#!/bin/bash
cd ~/workspace/research/ternary
for cycle in 1 2 3 4; do
  echo "=== cycle $cycle guided 7 2 33 $(date -Is)"
  ./guided2 7 2 33 180 win-7-2-c$cycle.txt 2 4 1.0 0.01
  echo "=== cycle $cycle guided 6 1 72 $(date -Is)"
  ./guided2 6 1 72 180 win-6-1-c$cycle.txt 2 4 1.0 0.01
  echo "=== cycle $cycle matrix 6 4 8 $(date -Is)"
  ./matrix 6 4 8 60 $((200+cycle)) | tail -2
done
echo DONE2
