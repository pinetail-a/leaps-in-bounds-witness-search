# leaps-in-bounds-witness-search

[daniel-munro/leaps-in-bounds](https://github.com/daniel-munro/leaps-in-bounds) における離散数学・組合せ論の **Witness（具体的構成物）および Lean 4 上界証明** 探索で作成したソルバー・解析スクリプト・実験記録をまとめたリポジトリです。

## 達成した新記録一覧（計11件）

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
| **Zarankiewicz** | `zarankiewicz-33-2` | $\le 203$ | **$\le 202$** | $-1$ | 次数6周りの `slackCost` 会計＋重い行2本以上の低次数列共有による $K_{2,2}$ 強制（Lean 4） | [#454](https://github.com/daniel-munro/leaps-in-bounds/pull/454) |
| **Rectilinear Crossing** | `rectilinear-crossing`（17件: $n=61..100$） | 各現行上界 | **計 -89 交点**（最大 $n=99$: -38） | $-89$ | 1D Arrangement Ray Sweep（80-bit `long double` フィラメント指向・周期SA・2点 Ejection Chain・近接ペア同時回転・凸包外射影リマッピング） | [#465](https://github.com/daniel-munro/leaps-in-bounds/pull/465) |
| **Rectilinear Crossing** | `rectilinear-crossing`（35件: $n=42..100$） | 各現行上界（#495後） | **計 -456 交点**（最大 $n=99$: -88） | $-456$ | 256-bit 有理数 1D ラインスウィープ・2D 直交バウンス・2-opt Ejection・Delete-$k$・テレポート掃引・サブ整数自動ズーム・Cross-$n$ カスケード | [#506](https://github.com/daniel-munro/leaps-in-bounds/pull/506) |
| **Rectilinear Crossing** | `rectilinear-crossing`（18件: $n=51..100$） | 各現行上界 | **計 -104 交点** | $-104$ | NVIDIA L4 GPU 並列 1D ラインスウィープ・2-opt/3-opt・Cross-$n$ カスケード | [#905](https://github.com/daniel-munro/leaps-in-bounds/pull/905) |
| **Three-Color Ramsey** | `R(4,7,7)`, `R(4,7,10)`, `R(6,6,8)`, `R(4,6,10)`, `R(6,6,9)`（計5件） | 1145 / 1873 / 2021 / 1393 / 2930 | **1225 / 1921 / 2036 / 1404 / 2931** | **計 +155**（+80, +48, +15, +11, +1） | CRT 純巡回 $\mathbb{Z}_t \times \mathrm{GF}(101)$ Paley 層 Lazy-SAT（CaDiCaL 195 + C++ MCQ）＋自己同型群軌道に対する節キャッシュ付インクリメンタル Lazy-SAT 頂点拡張 | [#909](https://github.com/daniel-munro/leaps-in-bounds/pull/909) |

※ 上記に加え、`ternary-covering-code/` および `matmul-rank/` には各探索手法の実装と実験知見を収録しています。また、既存文献上界の Lean 4 形式化 PR（[#412](https://github.com/daniel-munro/leaps-in-bounds/pull/412) Snake/Coil、[#414](https://github.com/daniel-munro/leaps-in-bounds/pull/414) Kissing Number、[#418](https://github.com/daniel-munro/leaps-in-bounds/pull/418) Tammes、[#445](https://github.com/daniel-munro/leaps-in-bounds/pull/445) Rectilinear Crossing）も並行して提出しています。

## ディレクトリ構成

- [`cage/`](cage/README.md) — $\mathrm{PSL}(2,p)$ / $\mathrm{PGL}(2,p)$ Cayley グラフ、Frobenius 群、電圧リフト、PRDS 探索（14ファイル）
- [`degree-diameter/`](degree-diameter/README.md) — メタ巡回群 Cayley グラフ探索・最適化、False Twin 拡張（7ファイル）
- [`ternary-covering-code/`](ternary-covering-code/README.md) — 3進被覆符号 $K_3(n, R)$ に対する5手法の C++ ソルバー群（9ファイル）
- [`van-der-waerden/`](van-der-waerden/README.md) — 局所再彩色・両端拡張エンジン、Zipped Rabung 探索、幅5パレット積（5ファイル）
- [`zarankiewicz/`](zarankiewicz/README.md) — $\mathbb{Z}_m$ 不変ブロック巡回・縁付き巡回・Toeplitz・bit-parallel SA/タブー・CP-SAT LNS（13ファイル）
- [`zarankiewicz-upper/`](zarankiewicz-upper/README.md) — DGH LP / MILP / 非対称DP / `slackCost` 解析・`z(33; 2) <= 202` 発見記録（11ファイル）
- [`rectilinear-crossing/`](rectilinear-crossing/README.md) — 1D Arrangement Ray Sweep・周期 SA・2-opt Ejection Chain・テレポート掃引・自動ズーム・Cross-$n$ カスケード・$C_3$ 対称探索（12ファイル＋記録）
- [`matmul-rank/`](matmul-rank/README.md) — 行列積テンソルランク `⟨4,6,6⟩` / `⟨4,5,5⟩` に対する Z/F2/F3/SA Flip Graph・Hensel Lifting・行列フリー PCG-LM（R/C/平滑トリプル剪定）ソルバー群（24ファイル＋記録）
- [`three-color-ramsey/`](three-color-ramsey/README.md) — CRT 純巡回 $\mathbb{Z}_t \times \mathrm{GF}(q)$ Paley 層 Lazy-SAT・自己同型群軌道インクリメンタル頂点拡張クライマー・L4 GPU ビットボード SA・独立 C++17 OpenMP 厳密検証器（12ファイル＋ウィットネス）

## 実行環境・ビルド方法

- **C++ / C**: `g++ -O3 -march=native -fopenmp <source>.cpp -o <binary>`（GCC / OpenMP 対応環境）
- **Python**: Python 3.10+ および `ortools`, `scipy`, `numpy`

```bash
pip install ortools scipy numpy
```

## 謝辞

すべての探索コード設計・実験・検証は `pinetail-a` と Google Gemini の協働により実施し、提出した全ウィットネスおよび Lean 4 証明は `daniel-munro/leaps-in-bounds` の公式チェッカー（`scripts/verify_certificates.py --dry-run` および `scripts/check_certificates.py --allow-pending --new`）でローカル検証済みです。
