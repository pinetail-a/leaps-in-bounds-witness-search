# matmul-rank (`⟨4,6,6⟩` / `⟨4,5,5⟩`)

`leapsinbounds.org/constants/#matmul-rank`（行列積テンソルランク上界）における **`⟨4,6,6⟩`**（現行 UB = `105`、LB = `61`）および **`⟨4,5,5⟩`**（現行 UB = `76`、LB = `46`）に対する厳密構成探索・有限体 Flip Graph・Hensel Lifting・行列フリー連続最適化（PCG-LM）ソルバー群および実験知見を収録しています。

---

## テンソル表現とトレース規約

`leaps-in-bounds` の `matmul-rank` 証明書形式では、行列積テンソル $\langle n, m, p \rangle$ をトレース形式で表現します：

$$\langle n, m, p \rangle = \sum_{i=0}^{n-1} \sum_{j=0}^{m-1} \sum_{k=0}^{p-1} a_{i,j} \otimes b_{j,k} \otimes c_{k,i}$$

- **`466/` (`⟨4,6,6⟩`)**: $a = 6i+j$（長さ 24）、$b = 6j+k$（長さ 36）、$c = 4k+i$（長さ 24）
- **`455/` (`⟨4,5,5⟩`)**: $a = 5i+j$（長さ 20）、$b = 5j+k$（長さ 25）、$c = 4k+i$（長さ 20）

各行は `u_0 ... u_{NU-1} ; v_0 ... v_{NV-1} ; w_0 ... w_{NW-1}` の形式で 1 つのランク 1 項を表します。

---

## ディレクトリ・ファイル構成（計 24 ファイル）

### [`466/`](466/) — `⟨4,6,6⟩` 探索（C++ 5本 + Python 4本）

| ファイル | 役割 |
|---|---|
| `466/src/flip_z.cpp` | 12スレッド並列・係数有界 $\mathbb{Z}$ Flip Graph ソルバー |
| `466/src/flip_f2.cpp` | 64bit ビットボード・差分エッジ更新・部分空間線形従属削減・多様性プール・Plus バースト付き $\mathbb{F}_2$ Flip Graph ソルバー |
| `466/src/flip_sym_f2.cpp` | Moosbauer–Poole 流の対称群制約（$G_4 = \langle \tau, \sigma_2 \rangle$, $G_2 = \langle \tau \rangle$）付き $\mathbb{F}_2$ Flip Graph ソルバー |
| `466/src/hensel_lift.cpp` | スパースヤコビアン Hensel Lifting（$\mathbb{F}_2 \to \mathbb{Z}/2^{64}\mathbb{Z} \to \mathbb{Q}$）＋有理数再構成器 |
| `466/src/opt_lm.cpp` | Damped ALS ウォームアップ＋ヤコビ前処理付き行列フリー共役勾配 Levenberg–Marquardt（PCG-LM）連続最適化器（Smirnov 閾値ペナルティ・`--resume` 対応） |
| `466/scripts/verify.py` | `fractions.Fraction` と分母 LCM スケーリングによる `⟨4,6,6⟩` 厳密検証器 |
| `466/scripts/make_starts.py` | クロネッカー積 105 解・ブロック和・標準解などの開始スキーム生成 |
| `466/scripts/make_proj_starts.py` | `⟨5,6,6; 130⟩` からのユニモジュラ射影開始スキーム生成（`proj_drop1` 等） |
| `466/scripts/make_top24_f2_projs.py` | 全 496 通りの $\mathbb{F}_2$ 射影スクリーニングおよび上位 24 スキーム抽出 |

### [`455/`](455/) — `⟨4,5,5⟩` 探索（C++ 11本 + Python 4本）

| ファイル | 役割 |
|---|---|
| `455/src/flip_z.cpp` | 12スレッド並列 $\mathbb{Z}$ Flip Graph ソルバー |
| `455/src/flip_f2.cpp` | 64bit ビットボード・4,096プール・トーナメント選択・Targeted Plus 付き $\mathbb{F}_2$ Flip Graph ソルバー |
| `455/src/flip_sa_f2.cpp` | エッジ数差分 $\Delta E$ に基づく Metropolis SA 採用付き $\mathbb{F}_2$ Flip Graph ソルバー（$\beta \in \{0.15, 0.30, 0.50, 0.80\}$） |
| `455/src/flip_f3.cpp` | ビットスライス `VecF3`・mod-3 部分空間線形従属削減・Targeted Plus 付き $\mathbb{F}_3$ Flip Graph ソルバー |
| `455/src/hensel_lift.cpp` | $\mathbb{F}_2 \to \mathbb{Z}/2^{64}\mathbb{Z} \to \mathbb{Q}$ Hensel Lifting 器 |
| `455/src/hensel_lift_p3.cpp` | $\mathbb{F}_3 \to \mathbb{Z}/3^{38}\mathbb{Z} \to \mathbb{Q}$ Hensel Lifting 器 |
| `455/src/opt_lm_455.cpp` | 実数 $\mathbb{R}$ 行列フリー ALS + Jacobi-PCG LM（Smirnov 境界ペナルティ付き、有限差分勾配・ヘシアン対称性自己テスト内蔵） |
| `455/src/opt_lm_c455.cpp` | 複素数 $\mathbb{C}$ 行列フリー ALS + Jacobi-PCG LM |
| `455/src/opt_prune_455.cpp` | ランク 76 から 1 項 `l_drop` に 5段階 L2 焼きなまし（$\alpha: 0.002 \to 20.0$）を行って除去・仕上げする平滑トリプル剪定（Smooth Triple-Pruning）最適化器 |
| `455/src/opt_resume_455.cpp` | ランク 75 候補の無ペナルティ／Smirnov有界継続およびガウス摂動ベイスンホッピング診断器（`max_triple_norm_prod` 監視付き） |
| `455/src/opt_prune_sweep_455.cpp` | 強有界 Smirnov ペナルティ（$\gamma=0.02, M=1.5$）下での全 76 項系統的剪定掃引器 |
| `455/scripts/verify.py` | `fractions.Fraction` と分母 LCM スケーリングによる `⟨4,5,5⟩` 厳密検証器 |
| `455/scripts/make_starts.py` | `⟨5,5,5; 93⟩`・`⟨4,5,6; 90⟩` からの座標ドロップ整数射影 11 種生成 |
| `455/scripts/make_445_start.py` | `⟨4,4,5; 61⟩ + 20` の厳密ランク 81 開始スキーム生成 |
| `455/scripts/make_top24_455_projs.py` | `⟨4,5,6; 90⟩`（2,016 通り）および `⟨5,5,5; 93⟩`（496 通り）からの $(\alpha, \beta)$ $\mathbb{F}_2$ 射影スクリーニング＆上位 24 種抽出 |

---

## ビルド・実行例

```bash
# C++ ソルバーのビルド（GCC / OpenMP）
g++ -O3 -march=native -funroll-loops -fopenmp -std=c++20 455/src/flip_f2.cpp -o flip_f2
g++ -O3 -march=native -funroll-loops -fopenmp -std=c++20 455/src/opt_prune_455.cpp -o opt_prune_455

# 厳密検証（Python 標準ライブラリのみ）
python 455/scripts/verify.py <scheme.txt>
python 466/scripts/verify.py <scheme.txt>
```

---

## 実験結果と数学的知見（現行記録タイまで到達、新記録は未達成）

### 1. `⟨4,6,6⟩`（現行 UB = `105`、目標 `≤ 104`）
- **既知 105 解の孤立性**: クロネッカー積由来の 105 解は $\mathbb{Z}$ 上・$\mathbb{F}_2$ 上ともにフリップ可能辺が **0 本**。
- **$\mathbb{Z}$ 射影探索**: `⟨5,6,6; 130⟩` からの整数射影 `proj_drop1`（ランク 117）から 0.15 秒で **厳密ランク `112`** まで削減（`EXACT MATCH`）。
- **$\mathbb{F}_2$ Flip Graph**: 上位 24 射影から 180 秒・4.61 億フリップで **$\mathbb{F}_2$ ランク `107`** まで削減（`≤ 104` 未達）。
- **連続最適化（PCG-LM, ランク 104）**: `raw_loss = 0.0043422` まで低下したものの、係数最大値・トリプルノルム積（`48.8 → 84.0`）が単調増大し、境界ランク（border rank）の谷に捕捉。

### 2. `⟨4,5,5⟩`（現行 UB = `76`、目標 `≤ 75`）
- **離散 Flip Graph（計 約 61 億フリップ）**:
  - `flip_z`: 180 秒・`30,608,284` フリップ → **ランク `76`**
  - `flip_f2`: 計 4 ラン・`3,830,123,225` フリップ（`start_76` を除外した 24 射影等から `4.68ms` で `78 → 76` に到達）→ **$\mathbb{F}_2$ ランク `76`**（`candidates_saved = 0`）
  - `flip_sa_f2`: 180 秒・`539,778,281` 提案 / `472,953,435` 受理 → **$\mathbb{F}_2$ ランク `76`**（`candidates_saved = 0`）
  - `flip_f3`: 計 4 ラン・`1,697,987,821` フリップ → **$\mathbb{F}_3$ ランク `76`**（`candidates_saved = 0`）
- **連続最適化（ランク `75` 直接探索）**:
  - $\mathbb{R}$ / $\mathbb{C}$ PCG-LM（`opt_lm_455` / `opt_lm_c455`）: Drop-1 初期化はすべて `raw_loss = 0.5` の鞍点で固定（ランダム初期化最良は $\mathbb{R}$ で `2.077`）。
  - **平滑トリプル剪定（`opt_prune_455`）**: 180 秒・33 試行で初めて `loss = 0.5` の壁を突破し **`raw_loss = 0.01332375522`**（`sigma = 0.1`, `l_drop = 33`, `max|x| = 2.2372`）に到達。
  - **継続診断（`opt_resume_455`）**: 120 秒・20 試行で `raw_loss = 0.00182327938` まで減衰した一方、無ペナルティ継続では `max|x|` が `2.237 → 4.157`、最大トリプルノルム積 `max_triple_norm_prod` が `41.47 → 112.69` へと発散し、**境界ランクの谷**であることを確認。
  - **強有界系統掃引（`opt_prune_sweep_455`）**: Smirnov ペナルティを $(\gamma = 0.02, M = 1.5)$ へ強化して境界ランクを遮断すると、24 試行すべてが `raw_loss ≥ 0.5`（`best_loss = 0.5`, `best_max_abs = 1.5000`）に留まった。
