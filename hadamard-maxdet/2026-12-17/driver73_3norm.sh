#!/bin/bash
cd ~/workspace/research/maxdet
# Main run: 4 streams in parallel, ~40min wall. Seeds fixed below.
( ./search73_3norm deterministic 73001
  ./search73_3norm gs_mitm Z18 1200 73201
  ./search73_3norm gs_mitm Z6xZ3 1200 73202
) > search73_streamA.log 2>&1 &
( ./search73_3norm gs_mitm_sym Z18 900 73211
  ./search73_3norm gs_mitm_sym Z6xZ3 900 73212
  ./search73_3norm gs_sa Z18 300 73213
  ./search73_3norm gs_sa Z6xZ3 300 73214
) > search73_streamB.log 2>&1 &
( ./search73_3norm base_seq 9 700 73221
  ./search73_3norm base_seq 10 600 73222
  ./search73_3norm base_seq 11 600 73223
  ./search73_3norm doubling 500 73224
) > search73_streamC.log 2>&1 &
( ./search73_3norm bicirc_ils Z6xZ6 800 73231
  ./search73_3norm bicirc_ils Z36 800 73232
  ./search73_3norm bicirc_ils Z12xZ3 400 73233
  ./search73_3norm direct 584 400 73234
) > search73_streamD.log 2>&1 &
wait
{
echo "=== n=73 3-normalized search merged log $(date -Is) ==="
echo "Incumbent mu=178 (nu=568). Cap nu<=584; nu near top in {...,552,568,584} (step 16); record needs nu=584 (mu=182), not merely nu>=572."
echo "Main run: 4 parallel streams, ~40min wall (driver73_3norm.sh, seeds 73201-73234). Probes before main run in p_*.log (25-30s each)."
for s in A B C D; do echo "----- stream $s (search73_stream$s.log) -----"; cat search73_stream$s.log; done
echo "=== merged done $(date -Is) ==="
} > search73_3norm.log
echo DRIVER_DONE
