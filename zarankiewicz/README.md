# Zarankiewicz Lower Bounds (`zarankiewicz/`)

**PR**: [daniel-munro/leaps-in-bounds#397](https://github.com/daniel-munro/leaps-in-bounds/pull/397)

## 達成した新記録

| 定数 | 旧最良下界 | 新下界 | 改善幅 | 上界 | 構成・構造 |
|---|---:|---:|---:|---:|---|
| `zarankiewicz-18-4` | 193 | **195** | **+2** | 205 | $6 \times 6$ ブロックの $3 \times 3$ 巡回行列（$\mathbb{Z}_3$ 不変、生成変数108個） |
| `zarankiewicz-17-4` | 176 | **177** | **+1** | 185 | $4 \times 4$ ブロックの $4 \times 4$ 巡回行列＋固定縁1行1列（$\mathbb{Z}_4$ 不変、軌道変数73個） |

## 手法の概要

`t = 4` の `n = 14..18` は、先行研究・既存ノートにおいて12スレッドの Kicked Tabu Search や Z3 Exact-SAT LNS でも +1 の改善が出ずに停滞していた領域でした。

- **$\mathbb{Z}_m$ 不変ブロック巡回・縁付きブロック巡回探索 (`zaran_bc_tabu.cpp`, `zaran_zm.cpp`)**:
  - 全体を1つの大きな巡回行列（右1シフト・ループ）にすると1の個数が必ず $n$ の倍数になり制約が強すぎますが、小さな $m \times m$ 巡回ブロック（$m = 3, 4$）を $b \times b$ 個並べる（さらに素数サイズ $n = bm + q$ では固定縁 $q$ 行 $q$ 列を加える）ことで、対称性により変数を圧縮しつつ自由な重みを達成できました。
  - $K_{t,t}$ 違反の厳密個数ではなく線形超過量 $E_{\text{excess}} = \sum \max(0, |R_{i_1} \cap \dots \cap R_{i_t}| - (t-1))$ を目的関数とし、bit-parallel 最急降下タブー探索とペナルティ付き SA で1秒未満に両記録を発見しました。
- **比較検証した他手法**:
  - `zaran_shift.cpp`: 全21個のオープン定数に対する「純粋巡回行列（右1シフト・ループ）」「Toeplitz行列（ループなし右1シフト）」「縁付き巡回行列（+1/+2）」の網羅ベンチマーク。
  - `zaran_t2.cpp`, `zaran_t3.cpp`, `zaran_t4.cpp`: 無制約の bit-parallel Climb & Repair タブー＋SA（$t = 2, 3, 4$）。
  - `zaran_lns_t2.py`, `zaran_block_circ_t2.py`: OR-Tools CP-SAT による大規模近傍探索（LNS）および $t=2$ ブロック巡回厳密モデル。

## ビルド・実行例

```bash
g++ -O3 -march=native -fopenmp zaran_bc_tabu.cpp -o zaran_bc_tabu
./zaran_bc_tabu 6 3 4 193 15   # z(18; 4) > 193 (6x6 blocks of 3x3)

g++ -O3 -march=native -fopenmp zaran_zm.cpp -o zaran_zm
./zaran_zm 4 4 1 4 176 12      # z(17; 4) > 176 (4x4 blocks of 4x4 + 1 border)
```

## 同梱ファイル一覧（9ファイル）

- `zaran_bc_tabu.cpp`, `zaran_bc.cpp` — $b \times b$ ブロック巡回行列のタブー＋SA ソルバー（`z(18; 4) >= 195` を発見）
- `zaran_zm.cpp` — 縁付きブロック巡回（$\mathbb{Z}_m$ 不変）行列の汎用 SA ソルバー（`z(17; 4) >= 177` を発見）
- `zaran_shift.cpp` — 純粋巡回・Toeplitz・縁付き巡回行列の全21定数ベンチマーク
- `zaran_t2.cpp`, `zaran_t3.cpp`, `zaran_t4.cpp` — 無制約 bit-parallel SA / Climb & Repair タブー（$t = 2, 3, 4$）
- `zaran_lns_t2.py`, `zaran_block_circ_t2.py` — OR-Tools CP-SAT LNS / ブロック巡回モデル（$t = 2$）
