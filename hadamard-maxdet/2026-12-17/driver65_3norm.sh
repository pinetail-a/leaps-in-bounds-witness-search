#!/bin/bash
# n=65 3-normalized search driver. ~35 min wall, 4 parallel streams.
# Logs: search65_stream{A,B,C,D}.log ; merged into search65_3norm.log at end.
set -u
cd "$(dirname "$0")"
echo "=== driver65 start $(date -Is) ==="
(
  ./search65_3norm deterministic 12345
  ./search65_3norm gs_sa Z16 600 31001
  ./search65_3norm gs_mitm Z16 1500 31002
) > search65_streamA.log 2>&1 &
(
  ./search65_3norm doubling 2100 32001
) > search65_streamB.log 2>&1 &
(
  ./search65_3norm gs_mitm Z4xZ4 900 33001
  ./search65_3norm gs_mitm Z8xZ2 600 33002
  ./search65_3norm gs_mitm Z4xZ2xZ2 600 33003
) > search65_streamC.log 2>&1 &
(
  ./search65_3norm base_seq 12 600 34001
  ./search65_3norm base_seq 10 600 34002
  ./search65_3norm gs_sa_sym Z4xZ4 600 34003
  ./search65_3norm direct 496 300 34004
) > search65_streamD.log 2>&1 &
wait
echo "=== driver65 streams done $(date -Is) ==="
{
  echo "=== n=65 3-normalized search merged log $(date -Is) ==="
  echo "Incumbent mu=152 (nu=480). Cap nu<=496; nu near top in {...,448,464,480,496}; record needs nu=496 (mu=156)."
  for s in A B C D; do
    echo "----- stream $s (search65_stream$s.log) -----"
    cat "search65_stream$s.log"
  done
  echo "=== driver65 merged done $(date -Is) ==="
} > search65_3norm.log
echo "=== driver65 done $(date -Is) ==="
grep -E "DONE|best=|WIN|dist:" search65_3norm.log | tail -n 80
