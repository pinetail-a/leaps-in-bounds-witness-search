# Degree-Diameter Lower Bounds (`degree-diameter/`)

**PR**: [daniel-munro/leaps-in-bounds#393](https://github.com/daniel-munro/leaps-in-bounds/pull/393)

## 達成した新記録

| 定数 | 旧下界 | 新下界 | 改善幅 | 構成 |
|---|---:|---:|---:|---|
| `degree-diameter-20-3` | 2,816 | **2,882** | **+66** (+2.34%) | 既存 $(19,3)$ グラフ（2,783頂点）に CP-SAT 整数計画で False Twin を99頂点追加 |

## 手法の概要

- **CP-SAT による最適 False Twin 追加**: 任意の直径 $D$ のグラフにおいて、既存頂点 $v$ と同じ近傍を持つ非隣接頂点（False Twin）を $c_v$ 個追加しても直径 $D$ は保たれます（$D \ge 2$）。最大次数制約 $\sum_{v \in N(w)} c_v \le \Delta - \deg(w)$（全 $w \in V$）のもとで $\sum_v c_v$ を最大化する整数計画を OR-Tools CP-SAT で解き、`degree-diameter-19-3-lower-2783` から一気に 99 頂点を追加して 2,882 頂点（27,650辺）を達成しました。
- **メタ巡回群 Cayley グラフ探索**: 並行して、メタ巡回群（Metacyclic group）上の Cayley グラフに対して SA・OpenMP 並列探索・パッキング最適化も実装・検証しました。

## 同梱ファイル一覧（7ファイル）

- `metacyclic_search.cpp`, `metacyclic_opt.cpp` — メタ巡回群 Cayley グラフの基本探索・最適化
- `metacyclic_sa.cpp`, `metacyclic_fast_sa.cpp` — 焼きなまし法（SA）による生成集合最適化
- `metacyclic_big.cpp`, `metacyclic_big_omp.cpp` — 大規模位数向け・OpenMP 並列版ソルバー
- `pack_opt.cpp` — 頂点パッキング／近傍被覆最適化
