# leaps-in-bounds-witness-search

[daniel-munro/leaps-in-bounds](https://github.com/daniel-munro/leaps-in-bounds) における離散数学・組合せ論の **Witness（具体的構成物による界の更新）** 探索で作成した全ソルバー（C++ / Python 計44ファイル）と手法・実験記録をまとめたリポジトリです。

## 達成した新記録一覧（計10件・4本のPR）

| ファミリー | 定数 | 旧最良値 | 新記録 | 改善幅 | 主な手法 | PR |
|---|---|---:|---:|---:|---|---|
| **Cage** | `cage-4-16` | $\le 103,776$ | **$\le 79,464$** | $-24,312$ (-23.4%) | $\mathrm{PGL}(2, 43) \setminus \mathrm{PSL}(2, 43)$ の対合4個によるCayleyグラフ | [#391](https://github.com/daniel-munro/leaps-in-bounds/pull/391) |
| **Cage** | `cage-5-13` | $\le 285,852$ | **$\le 113,460$** | $-172,392$ (-60.3%) | $\mathrm{PSL}(2, 61)$ の逆元対2組＋対合1個によるCayleyグラフ | [#391](https://github.com/daniel-munro/leaps-in-bounds/pull/391) |
| **Cage** | `cage-5-14` | $\le 388,944$ | **$\le 300,696$** | $-88,248$ (-22.7%) | $\mathrm{PGL}(2, 67) \setminus \mathrm{PSL}(2, 67)$ の逆元対2組＋対合1個によるCayleyグラフ | [#391](https://github.com/daniel-munro/leaps-in-bounds/pull/391) |
| **Degree-Diameter** | `degree-diameter-20-3` | $\ge 2,816$ | **$\ge 2,882$** | $+66$ (+2.34%) | 既存 $(19,3)$ グラフ（2,783頂点）への CP-SAT 最適 False Twin 追加（+99頂点） | [#393](https://github.com/daniel-munro/leaps-in-bounds/pull/393) |
| **Van der Waerden** | `van-der-waerden-9-4` | $\ge 31,590$ | **$\ge 32,133$** | $+543$ | 両端境界拡張＋競合駆動 WalkSAT/タブー局所再彩色＋厳密DFS修復 | [#394](https://github.com/daniel-munro/leaps-in-bounds/pull/394) |
| **Van der Waerden** | `van-der-waerden-5-6` | $\ge 1,278,031$ | **$\ge 1,278,129$** | $+98$ | 両端DFS境界拡張＋局所再彩色 | [#394](https://github.com/daniel-munro/leaps-in-bounds/pull/394) |
| **Van der Waerden** | `van-der-waerden-6-5` | $\ge 115,262$ | **$\ge 115,264$** | $+2$ | 境界DFS拡張 | [#394](https://github.com/daniel-munro/leaps-in-bounds/pull/394) |
| **Van der Waerden** | `van-der-waerden-4-6` | $\ge 255,607$ | **$\ge 255,608$** | $+1$ | 境界DFS拡張 | [#394](https://github.com/daniel-munro/leaps-in-bounds/pull/394) |
| **Zarankiewicz** | `zarankiewicz-18-4` | $\ge 193$ | **$\ge 195$** | $+2$ | $6 \times 6$ ブロックの $3 \times 3$ 巡回行列（$\mathbb{Z}_3$ 不変）＋最急降下タブー探索 | [#397](https://github.com/daniel-munro/leaps-in-bounds/pull/397) |
| **Zarankiewicz** | `zarankiewicz-17-4` | $\ge 176$ | **$\ge 177$** | $+1$ | $4 \times 4$ ブロックの $4 \times 4$ 巡回行列＋固定縁1行1列（$\mathbb{Z}_4$ 不変）＋SA | [#397](https://github.com/daniel-munro/leaps-in-bounds/pull/397) |

※ 上記に加え、`ternary-covering-code/` には5種類の手法（Guided SA, Tabu, Matrix法＋3進FFT, Block-Constant SA, Group-Orbit SA）の実装と実験知見を収録しています。

## ディレクトリ構成

- [`cage/`](cage/README.md) — $\mathrm{PSL}(2,p)$ / $\mathrm{PGL}(2,p)$ Cayley グラフ、Frobenius 群、電圧リフト、PRDS 探索（14ファイル）
- [`degree-diameter/`](degree-diameter/README.md) — メタ巡回群 Cayley グラフ探索・最適化、False Twin 拡張（7ファイル）
- [`ternary-covering-code/`](ternary-covering-code/README.md) — 3進被覆符号 $K_3(n, R)$ に対する5手法の C++ ソルバー群（9ファイル）
- [`van-der-waerden/`](van-der-waerden/README.md) — 局所再彩色・両端拡張エンジン、Zipped Rabung 探索、幅5パレット積（5ファイル）
- [`zarankiewicz/`](zarankiewicz/README.md) — $\mathbb{Z}_m$ 不変ブロック巡回・縁付き巡回・Toeplitz・bit-parallel SA/タブー・CP-SAT LNS（9ファイル）

## 実行環境・ビルド方法

- **C++**: `g++ -O3 -march=native -fopenmp <source>.cpp -o <binary>`（GCC / OpenMP 対応環境）
- **Python**: Python 3.10+ および `ortools`（CP-SAT 利用時）

```bash
pip install ortools
```

## 謝辞

すべての探索コード設計・実験・検証は `pinetail-a` と Google Gemini の協働により実施し、提出した全ウィットネスは `daniel-munro/leaps-in-bounds` の公式チェッカー（`scripts/verify_certificates.py --dry-run` および `scripts/check_certificates.py --allow-pending --new`）でローカル検証済みです。
