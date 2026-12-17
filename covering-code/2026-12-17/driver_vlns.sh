#!/bin/bash
cd ~/workspace/research/covering
PY=~/workspace/research/degree-diameter/venv/bin/python
echo "=== VLNS 51 $(date -Is)"; $PY vlns_q.py 5 4 1 51 1800 best51-s201.txt | tail -3
echo "=== VLNS 50 $(date -Is)"; $PY vlns_q.py 5 4 1 50 1800 best50-s101.txt | tail -3
echo DONEVLNS
