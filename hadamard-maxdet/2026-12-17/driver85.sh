#!/bin/bash
cd ~/workspace/research/maxdet
for cfg in "21 1" "22 2" "23 4" "24 5" "25 10" "26 20"; do set -- $cfg; echo "=== seed $1 mult $2 $(date -Is)"; ./excess 600 $1 $2 | tail -3; done
echo DONE85
