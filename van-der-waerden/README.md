# Van der Waerden Lower Bounds (`van-der-waerden/`)

**PR**: [daniel-munro/leaps-in-bounds#394](https://github.com/daniel-munro/leaps-in-bounds/pull/394)

## 達成した新記録

| 定数 | 旧最良下界 | 新下界 | 改善幅 | 彩色長 $N$ | 公式検証時間 |
|---|---:|---:|---:|---:|---:|
| `van-der-waerden-9-4` | 31,590 | **32,133** | **+543** | 32,132 | < 1s |
| `van-der-waerden-5-6` | 1,278,031 | **1,278,129** | **+98** | 1,278,128 | 152.3s |
| `van-der-waerden-6-5` | 115,262 | **115,264** | **+2** | 115,263 | 1.5s |
| `van-der-waerden-4-6` | 255,607 | **255,608** | **+1** | 255,607 | 5.2s |

## 手法の概要

- **両端境界拡張＋局所再彩色エンジン (`vdw_extend.cpp`, `vdw_extend_v2.cpp`, `vdw_extend_v3.cpp`)**:
  1. 既存の最良 $r$-彩色に対し、右端・左端（反転による対称処理）への **DFS先読み貪欲拡張**（0競合の色が複数ある場合に最長拡張枝を選択）を適用。
  2. 全色が競合する場合は、最小競合色から開始して **深さ制限付き厳密DFS修復**（深さ3）を試行。
  3. それでも解けない場合は、**競合駆動 WalkSAT＋タブー局所再彩色** で発生した単色 $k$-等差数列の要素を局所的に再彩色して競合数0へ収束。
  4. 特に `W(9, 4)` では局所再彩色が連鎖的に通り、+543（文献下界 `29,335` からは +2,798）の大幅更新を達成しました。
- **代数的探索の検証**:
  - `zipped_rabung.cpp`: Zipped Rabung 構成（`strict_zero=0/1`）の高速探索（既存記録 `W(8,4) >= 14504` の再現確認済み）。
  - `vdw_palette_10_4.cpp`: `W(6,4) >= 9779` 上の幅5パレット積（ランダム剰余類置換・反転＋両端DFS、5,208試行）。

## ビルド・実行例

```bash
g++ -O3 -march=native vdw_extend_v2.cpp -o vdw_extend_v2
./vdw_extend_v2 <r> <k> <input_coloring.txt> <output_coloring.txt> <time_sec> <max_steps> <seed>
```

## 同梱ファイル一覧（5ファイル）

- `vdw_extend.cpp` — 基本の両端拡張＋競合駆動 WalkSAT/タブー局所再彩色ソルバー
- `vdw_extend_v2.cpp` — DFS先読み＋深さ3厳密DFS修復＋高上限 WalkSAT/タブー強化版
- `vdw_extend_v3.cpp` — 大規模彩色（$N > 10^6$）向けに終端全検証をオプション化した版
- `vdw_palette_10_4.cpp` — `W(10, 4)` 向けの幅5パレット積＋両端DFS探索
- `zipped_rabung.cpp` — Zipped Rabung 構成の OpenMP 並列探索
