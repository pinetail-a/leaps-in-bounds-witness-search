# Zarankiewicz Upper Bounds (`zarankiewicz-upper/`)

**PR**: [daniel-munro/leaps-in-bounds#454](https://github.com/daniel-munro/leaps-in-bounds/pull/454)

## 達成した新記録

| 定数 | 旧最良上界 | 新上界 | 改善幅 | 下界 | 主な手法 |
|---|---:|---:|---:|---:|---|
| `zarankiewicz-33-2` | 203 (Roman 1975) | **202** | **-1** | 195 | 次数6周りの `slackCost` 会計＋重い行2本以上の低次数列共有による $K_{2,2}$ 強制（Lean 4 形式化） |

## 手法・実験記録

### 1. $z(33; 2) \le 202$ の構造的証明（新記録）
- 次数 $d$ に対するペナルティ関数 $\mathrm{slackCost}(d) = \binom{d}{2} + 21 - 6d \ge 0$ を導入すると、$\sum_r \binom{\deg(r)}{2} \le \binom{33}{2} = 528$（列側も同様）から、$203$ 個以上の 1 がある $33 \times 33$ 行列では行側・列側ともに $\sum \mathrm{slackCost} \le 3$ に抑えられます。
- これにより次数 $\ge 7$ の重い行が少なくとも 2 本必要になり、一方で行の近傍容量から各重い行は低次数列（$\deg \le 5$）上で不足分 $\sum (6 - \deg(c)) \ge 3$ を抱える必要があります。列側の $\mathrm{slackCost} \le 3$ は低次数列を「すべて次数 5・高々 3 列」に制限するため、異なる 2 本の重い行がその低次数列集合を丸ごと共有して $K_{2,2}$ が生じ矛盾します。
- Lean 4 証明：`formal/LeapsInBounds/Proofs/ZarankiewiczThirtyThree.lean`（標準公理 `[propext, Classical.choice, Quot.sound]` のみ、`scripts/verify_certificates.py zarankiewicz-33-2-upper-202 --dry-run -v` 通過）。

### 2. LP / MILP / DP による網羅的上界監査
- `check_zaran_lp.py`, `check_neigh_lp.py`, `asym_dp.py`, `test_milp_dgh.py`:
  - DGH 不等式・`iterRowDel`・非対称近傍容量 DP（$m, n \le 18, s, t \le 5$）・整数次数列 MILP を組合せ、オープン定数 19 件および文献上界未登録 29 件を一括監査しました。
  - 既存の `33-2 <= 203`・`34-2 <= 211`・`35-2 <= 221`・`15-4 <= 150`・`16-4 <= 167`・`17-4 <= 185`・`18-4 <= 205`・`18-5 <= 238` は次数列 MILP / DP と一致し、単なる次数列 LP/MILP だけでは超えられない（対の交差や構造的障害が必要）ことを確認しました。
- `check_t2_slack.py`, `check_all_slacks.py`, `check_L_vals.py`:
  - $t = 2$（$n = 33..40$）および $t = 4, 5$ に対する `slackCost` 解析。$n = 33$ では $2$ 重い行共有障害が成立する一方、$n = 34..40$ では最大列不足量が大きく同論法が直ちには通らないことを整理しました。
- `check_z14_10.py`, `sa_z14_4_exact.c`, `test_rect_sa.cpp`, `test_upper_bounds.py`:
  - $Z(14, 10; 3, 4) \ge 90$ や $Z(14; 4)$ の $132 \to 131$ 可能性を CP-SAT・SA・MILP で検証。$Z(14; 4)$ については $Z(13, 9; 3, 4) \ge 77$ の存在等から 1 行近傍容量＋DGH だけでは `132` を排除できないことを確認しました。

## 同梱ファイル一覧（11ファイル）

- `check_zaran_lp.py` — DGH LP + `iterRowDel` による全 Zarankiewicz ギャップ監査
- `check_neigh_lp.py` — Roman 近傍容量 LP 監査
- `asym_dp.py` — 非対称 $(m, n; s, t)$ 近傍容量再帰 DP（$m, n \le 18$）
- `test_milp_dgh.py` — DGH + 近傍容量の整数次数列 MILP ソルバー
- `check_t2_slack.py`, `check_all_slacks.py`, `check_L_vals.py` — `slackCost` と $L(d)$ 値の解析スクリプト
- `check_z14_10.py`, `sa_z14_4_exact.c` — $Z(14, 10; 3, 4)$ / $Z(14; 4)$ の CP-SAT・SA 検証
- `test_upper_bounds.py`, `test_rect_sa.cpp` — 矩形・対角上界と SA の補助テスト
