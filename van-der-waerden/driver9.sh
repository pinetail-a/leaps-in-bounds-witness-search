#!/bin/bash
cd ~/workspace/research/vdw
PY=~/workspace/research/degree-diameter/venv/bin/python
for cfg in "200 end" "200 start" "800 end" "800 start" "1500 end" "1500 start"; do
  echo "=== window $cfg $(date -Is)"
  set -- $cfg
  timeout 400 $PY window_lns.py $1 360 $2 2>&1 | grep -vE "^#|Bound|objective" | tail -3
  if [ -f win-9-4-32239.txt ]; then echo "WIN found"; break; fi
done
echo DONE9
