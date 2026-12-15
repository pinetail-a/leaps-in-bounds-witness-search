#!/bin/bash
cd ~/workspace/research/ternary
PY=~/workspace/research/degree-diameter/venv/bin/python
for cycle in 1 2 3 4; do
  echo "=== cycle $cycle vlns 7 3 11 $(date -Is)"
  $PY vlns.py 7 3 11 240 seed-7-3-11.txt.best0
  echo "=== cycle $cycle vlns 7 2 33 $(date -Is)"
  $PY vlns.py 7 2 33 240 win-7-2-c1.txt.best0
  echo "=== cycle $cycle vlns 6 1 72 $(date -Is)"
  $PY vlns.py 6 1 72 240 win-6-1-c1.txt.best0
done
echo DONE3
