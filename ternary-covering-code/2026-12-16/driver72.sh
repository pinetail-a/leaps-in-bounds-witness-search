#!/bin/bash
cd ~/workspace/research/ternary
PY=~/workspace/research/degree-diameter/venv/bin/python
for cycle in 1 2 3 4 5 6; do
  echo "=== cycle $cycle guided $(date -Is)"
  ./guided2 7 2 33 300 win72-c$cycle.txt 2 6 1.0 0.01
  head -1 win72-c$cycle.txt.best0 win72-c$cycle.txt.best1
  echo "=== cycle $cycle vlns $(date -Is)"
  $PY vlns.py 7 2 33 300 win-7-2-c1.txt.best0
done
echo DONE72
