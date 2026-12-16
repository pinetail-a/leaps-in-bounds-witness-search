# Evening check 2026-12-16 ~20:30 JST

## Open PRs (daniel-munro/leaps-in-bounds), checked via GitHub connector
7 open. The 3 old ones (#155, #139, #85) plus 4 new this evening JST:
- #551 18:08 iFrav: Lean proofs of six book Ramsey upper bounds
- #552 18:23 StartupBros: Lean R(9,11)>=622, R(10,12)>=862, witness R(6,15)>=413
- #553 18:42 iFrav: 33 book Ramsey lower bounds (n=13..20)
- #554 19:02 juice-jpg: K3(9,4) >= 15 certificate
No competition for rectilinear crossing n=28 or admissible tuple.

## Admissible tuple probe
Smallest-gap open cell in literature bounds: k=343, 2334..2340 (gap 6); k=344 gap 8.
Existing certificate tuple (Engelsma via Sutherland) diameter 2340, all even offsets.
Probe: scaled by 1/2, search 343-subset of [0,1169] (diameter <=2338) admissible
(no prime p<=343 fully covered), SA swaps from existing tuple with perturbations.
Script: probe.py, best set: best.txt. Result appended below.
Result: 10 trials / 161s, best = diameter <=2338 set with exactly 1 violating prime (p=5,
one residue class has count 1). Exhaustive 1-swap from that set cannot reach 0
(best stays 1, 18801 swaps achieve 1). Weighted SA 90s from it: penalty 40.1 -> 24.5,
still only p=5 violating. No win claimed; feasibility signal only.

## 本格探索 2026-12-17
C++重み付きSA (adm_sa.cpp)、直径2338狙い600秒x6seed + 2336狙い600秒x2seed、計約29.4億イテレーション。
全seed best_viol=1、記録更新なし。
