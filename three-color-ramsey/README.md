# Three-Color Ramsey Witness Search & Independent Exact Verifier

This directory contains the solvers, orbit-extension climbers, GPU bitboard search engine, and standalone independent C++17 exact verifier used to discover and verify new lower bounds for `three-color-ramsey` in [`daniel-munro/leaps-in-bounds`](https://github.com/daniel-munro/leaps-in-bounds).

## New World Records (5 constants, +155 total vertices)

| Constant | Previous LB | New LB | Gain | Construction | Standalone Verification |
|---|---:|---:|---:|---|---|
| `three-color-ramsey-4-7-7` | 1145 | **1225** | **+80** | CRT pure-circulant `Z_12 x GF(101)` Paley-layer base `K_1212` (+68, also passes official Python `verify_certificates.py`) + 12 orbit-symmetric vertices (`<13>`, ord 50, 36 orbits) | `~1.4s` (OpenMP C++17 MCQ) |
| `three-color-ramsey-4-7-10` | 1873 | **1921** | **+48** | CRT pure-circulant `Z_19 x GF(101)` Paley-layer base `K_1919` (+47, also passes official Python `verify_certificates.py`) + 1 orbit-symmetric vertex (`<58>`, ord 25, 95 orbits) | `~11s` (OpenMP C++17 MCQ) |
| `three-color-ramsey-6-6-8` | 2021 | **2036** | **+15** | Atlas v26 circulant `K_2020` + 15 orbit-symmetric vertices (`<279>`, ord 50, 51 orbits) | `~10s` (OpenMP C++17 MCQ) |
| `three-color-ramsey-4-6-10` | 1393 | **1404** | **+11** | `48 x Z_29` block-circulant product `K_1392` + 11 orbit-symmetric vertices (`Z_29` block shift, 48 orbits) | `~9.3s` (OpenMP C++17 MCQ) |
| `three-color-ramsey-6-6-9` | 2930 | **2931** | **+1** | Atlas v26 circulant `K_2929` + 1 orbit-symmetric vertex (`<196>`, ord 70, 63 orbits) | `~7.2s` (OpenMP C++17 MCQ) |

## Standalone Exact Verification (`ramsey3_verify.cpp`)

`ramsey3_verify.cpp` is a zero-dependency C++17 exact Tomita–Seki MCQ verifier that reads an upper-triangle `0`/`1`/`2` edge coloring (from file or `stdin` via `xzcat`).

For an extended graph `K_{n_base + k}` with an automorphism group `G_base` on `[0..n_base)`:
1. It constructs the explicit permutation generator(s) on `[0..n_base)` and verifies **all `n_base * (n_base - 1) / 2` edges** are color-preserved by every generator (zero unverified symmetry assumptions).
2. It computes the exact vertex orbits of `<gens>` on `[0..n_base)` and runs exact Tomita–Seki MCQ from **every orbit representative** inside `[0..n_base)`, proving `G[0..n_base)` has no monochromatic `K_r, K_s, K_t`.
3. It runs exact Tomita–Seki MCQ from **every extra vertex** `v in [n_base..N-1]` inside `[0..v]`, proving no monochromatic `K_r, K_s, K_t` touches any extra vertex.

### Build & Run

```bash
g++ -O3 -std=c++17 -fopenmp three-color-ramsey/ramsey3_verify.cpp -o ramsey3_verify

# R(4,7,7) >= 1225 (K_1224 = circulant K_1212 + 12)
xzcat three-color-ramsey/witnesses/three-color-ramsey-4-7-7-lower-1225.txt.xz | ./ramsey3_verify 4 7 7 1224 - 1212

# R(4,7,10) >= 1921 (K_1920 = circulant K_1919 + 1)
xzcat three-color-ramsey/witnesses/three-color-ramsey-4-7-10-lower-1921.txt.xz | ./ramsey3_verify 4 7 10 1920 - 1919

# R(6,6,8) >= 2036 (K_2035 = circulant K_2020 + 15)
xzcat three-color-ramsey/witnesses/three-color-ramsey-6-6-8-lower-2036.txt.xz | ./ramsey3_verify 6 6 8 2035 - 2020

# R(4,6,10) >= 1404 (K_1403 = Z_29-block-circulant K_1392 + 11)
xzcat three-color-ramsey/witnesses/three-color-ramsey-4-6-10-lower-1404.txt.xz | ./ramsey3_verify 4 6 10 1403 - --base 1392 --aut bshift:29

# R(6,6,9) >= 2931 (K_2930 = circulant K_2929 + 1)
xzcat three-color-ramsey/witnesses/three-color-ramsey-6-6-9-lower-2931.txt.xz | ./ramsey3_verify 6 6 9 2930 - 2929
```

## Key Solvers Included

- `ramsey3_paley_blocks.py`: CRT-reindexed cyclic `Z_t x GF(q)` Paley-layer Lazy-SAT solver (CaDiCaL 195 + C++ bitset MCQ).
- `ramsey3_sat_ext.cpp` / `ramsey3_sat_ext.py` / `ramsey3_sat_climb.py`: Incremental clause-cached Lazy-SAT orbit climber for circulants (`Aut_mult` subgroups without `-1`).
- `ramsey3_prod_climb.py` / `ramsey3_aut_climb.py`: Universal automorphism-orbit incremental Lazy-SAT climber for `Z_t x H` block-circulant products and general automorphism groups.
- `ramsey3_twisted_paley.py`: Exact compressed `Z_t` Lazy-SAT solver for 2-color-to-3-color twisted blowups.
- `ramsey3_additive_sat.py`: SAT finder for additive distance templates `(M, J, h)`.
- `ramsey3_l4.cu` / `ramsey3_orchestrator.py`: NVIDIA L4 CUDA shared-memory bitboard WalkSAT/Metropolis/Tabu engine with register-level MCQ coloring bound.
- `ramsey3_verify.cpp`: Standalone C++17 OpenMP exact verifier.
