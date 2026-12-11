# Rectilinear Crossing Number (`rectilinear-crossing`)

完全グラフ $K_n$ の直線交点数 $\overline{\mathrm{cr}}(K_n)$（$n \le 100$）の上界探索ソルバー群と実験記録です。
このソルバー群により **17 件の世界記録上界（総改善 -89 交点）** を更新し、[`daniel-munro/leaps-in-bounds#465`](https://github.com/daniel-munro/leaps-in-bounds/pull/465) として提出しました。

## 収録ファイル

| ファイル | 手法 | 概要 |
| :--- | :--- | :--- |
| `ray_sweep_one.cpp` | **1D Arrangement Ray Sweep** | Lovász–Vesztergombi 公式と `__int128` 厳密外積を用い、1 点を通る直線（＋20% の大域 Remove-and-Reinsert 直線）上の全 $\binom{n-1}{2}$ 個の交点をソートして $O(n^2 \log n)$ で全セルを一括厳密評価。極細セルにも対応。 |
| `rcn_advanced.cpp` | **2-Point Ejection Chain + 射影リマッピング** | Thread 0 で $+2\sim+8$ 交点の上り坂キック＋近傍 12 点の集中 Ray Sweep（Ejection Chain）、Thread 1 で凸包外無限遠直線による射影拡大＋Ray Sweep 研磨を並列実行。 |
| `ray_sweep_sa.cpp` | **Ray-Sweep Simulated Annealing** | 1 回のスイープで見つかる $+1, +2$ 交点セルを確率 $\exp(-\Delta/T)$ で受け入れながら 3 秒周期で加熱・冷却する Ray-Sweep SA。 |
| `rcn_hybrid.cpp` | **ハイブリッド統合ソルバー** | `long double`（80-bit）フィラメント指向 Ray-Sweep SA（近傍点接線 40%・法線 20%・既存辺平行 15%）、近接ペア同時回転・スケーリング（純 2 点移動）、凸包外射影リマッピング、2〜3 点クラスタ Ruin-and-Recreate を統合。 |
| `c3_sym_search.cpp` | **Eisenstein 格子 $C_3$ 対称探索** | 丸め誤差ゼロの整数 $120^\circ$ 回転 $R(a,b)=(-b,a-b)$ による 3 翼対称化＋軌道同時局所探索（$n=63..100$ の $3k, 3k+1$ を検証。$n=63, 75$ は `+558` まで接近する一方、大 $n$ では非対称構造が有利であることを確認）。 |
| `scan_del.cpp` | **Cross-$n$ 最適 1 点削除スキャナ** | $(n+1)$ 点最良配置から全 $n+1$ 通りの 1 点削除交点数を $O(n^3)$ で厳密計算し、次 $n$ へのシード候補を探索。 |

## ビルド・実行例

```bash
g++ -O3 -march=native -fopenmp rcn_hybrid.cpp -o rcn_hybrid
./rcn_hybrid <input.yml_or_pts> <output.pts> <seconds>
```

## 更新した 17 件の上界（PR #465）

すべて `scripts/verify_certificates.py --dry-run`（`17 of 17 certificates passed`）で検証済み。

| $n$ | 旧上界 | 新上界 | 改善幅 |
| :---: | :---: | :---: | :---: |
| 61 | 192,255 | **192,253** | -2 |
| 72 | 380,901 | **380,900** | -1 |
| 80 | 587,264 | **587,261** | -3 |
| 82 | 649,856 | **649,855** | -1 |
| 83 | 682,970 | **682,968** | -2 |
| 85 | 752,967 | **752,965** | -2 |
| 88 | 867,840 | **867,837** | -3 |
| 89 | 908,924 | **908,922** | -2 |
| 90 | 951,367 | **951,363** | -4 |
| 91 | 995,404 | **995,402** | -2 |
| 92 | 1,040,927 | **1,040,921** | -6 |
| 93 | 1,087,855 | **1,087,853** | -2 |
| 94 | 1,136,568 | **1,136,563** | -5 |
| 95 | 1,186,815 | **1,186,811** | -4 |
| 97 | 1,292,244 | **1,292,238** | -6 |
| 99 | 1,404,522 | **1,404,484** | **-38** |
| 100 | 1,463,326 | **1,463,320** | -6 |
