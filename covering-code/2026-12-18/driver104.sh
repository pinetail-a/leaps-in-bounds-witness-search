#!/bin/bash
cd ~/workspace/research/covering2
for s in 41 42 43 44 45 46 47 48; do echo "=== r=12 M=13 seed=$s $(date -Is)"; ./matrix 15 3 12 13 450 $s | tail -3; done
echo DONE104
