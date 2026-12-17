#!/bin/bash
cd ~/workspace/research/maxdet
for s in 11 12 13 14 15 16; do echo "=== seed $s $(date -Is)"; ./bicirc 27 600 $s | tail -3; done
echo DONE55
