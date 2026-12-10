# Cage Upper Bounds (`cage/`)

**PR**: [daniel-munro/leaps-in-bounds#391](https://github.com/daniel-munro/leaps-in-bounds/pull/391)

## 達成した新記録

| 定数 | 旧上界 | 新上界 | 削減幅 | 構成 |
|---|---:|---:|---:|---|
| `cage-4-16` | 103,776 | **79,464** | $-24,312$ (-23.4%) | $\mathrm{PGL}(2, 43) \setminus \mathrm{PSL}(2, 43)$ の対合4個 |
| `cage-5-13` | 285,852 | **113,460** | $-172,392$ (-60.3%) | $\mathrm{PSL}(2, 61)$ の逆元対2組＋対合1個 |
| `cage-5-14` | 388,944 | **300,696** | $-88,248$ (-22.7%) | $\mathrm{PGL}(2, 67) \setminus \mathrm{PSL}(2, 67)$ の逆元対2組＋対合1個 |

## 手法の概要

- **Ball-Avoidance 探索（$\mathrm{PSL}(2,p)$ / $\mathrm{PGL}(2,p)$ Cayley グラフ）**: 単位元から半径 $\lfloor (g-1)/2 \rfloor$ の球を構築し、既存生成元の球と衝突しない新しい生成元（対合または逆元対）を追加していくことで、目標内周 $g$ を満たす小位数の $(k, g)$-グラフを高速に探索しました。
- **ハイブリッド生成集合**: 奇数次数（$k=5$）では逆元対2組＋対合1個、偶数次数・偶数内周（$k=4, g=16$）では $\mathrm{PGL}(2,p)\setminus\mathrm{PSL}(2,p)$ の対合4個を用いることで2部グラフ構造と高い内周を両立しています。
- **非存在検証**: `psl_exhaustive_k4.cpp` により、$\mathrm{PGL}(2, 43) \setminus \mathrm{PSL}(2, 43)$ で非対合の逆元対2組による内周16グラフが存在しないことも網羅確認しました。

## 同梱ファイル一覧（14ファイル）

- `psl_ball_search.cpp`, `psl_ball_v2.cpp`, `psl_hybrid_v2.cpp` — 球回避（Ball-Avoidance）による $\mathrm{PSL}/\mathrm{PGL}(2,p)$ 生成集合探索（新記録発見の中核）
- `psl_cayley.cpp`, `psl_fast.cpp` — 高速な $\mathrm{PSL}/\mathrm{PGL}(2,p)$ Cayley グラフ内周計算・探索
- `psl_exhaustive_k4.cpp` — $k=4$ での非対合生成元対の網羅探索
- `frobenius_cayley.cpp`, `frobenius_cayley_v2.cpp` — Frobenius 群上の Cayley グラフ探索
- `search_prds.cpp`, `search_prds_v2.cpp`, `cpsat_prds.py` — Packing / Relative Difference Set (PRDS) 探索（C++ / CP-SAT）
- `girth5_opt.cpp`, `voltage_lift_g56.cpp` — 内周5・6向けの電圧リフト・最適化ソルバー
- `io_helper.py` — グラフ出力・フォーマット変換補助スクリプト
