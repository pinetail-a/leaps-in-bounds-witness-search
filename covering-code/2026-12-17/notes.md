# PR #560 covering codes プローブ（2026-12-17朝）

## 新着
- 2026-12-17 09:08 JST、daniel-munro が PR #560「Add binary, quaternary and quinary covering codes」を作成。
  covering-code を q=3 から q=2,4,5 へ拡張（159定数）、93件の上界証明書つき。
  残り66件は notes/covering-code.md に「open for a better search or a published code」と明記。
- 同日 08:56 JST に #559（degree-diameter cubic Lean）も追加。open PRは計10件。
  rectilinear crossing n=28 / admissible tuple への競合はなし。

## プローブ（一般化SA、probe.cpp）
既存 ternary エンジンの考え方を q 一般に拡張し、小さい未到達セルを試した。
ベスト配置は独立に再計算して未被覆数を検証済み。

| セル | 現行範囲（PR #560のbounds表） | 試行 | best未被覆 |
|---|---|---|---|
| K5(4,1) ≤ 51 | 46–51 | 60秒×2 seed | **3** / 625 |
| K5(4,1) ≤ 50（記録更新狙い） | 46–51 | 60秒×1 seed | **6** / 625 |
| K4(6,3) ≤ 14 | 11–14 | 60秒×1 seed | 12 / 4096 |
| K4(7,4) ≤ 10 | 9–10 | 10秒 | 67 / 16384 |
| K2(13,5) ≤ 7 | 7–7（既知の確定値） | 10秒 | 58 / 8192 |

- K5(4,1)≤51 は CP-SAT（変数625・制約625、平行移動対称性で1語固定、SAベストをヒント）でも
  120秒で UNKNOWN。集合被覆としては硬い。
- 51語で未被覆3、50語で未被覆6。51到達は既知上界の証明書化、50到達なら上界の記録更新になる。
- 次にやるなら: VLNS厳密修復（大半を固定して部分集合をCP-SATで解き直す）、
  重み付きguided SAの長時間、文献の構成（Kéri表の出典）の確認。

## ファイル
- probe.cpp / probe: 一般化SA
- cpsat_cover.py / cpsat51.log: CP-SAT判定（UNKNOWN）
- k5-4-1-51-s2.txt, k5-4-1-51-s3.txt, k5-4-1-50-s4.txt, k4-6-3-14-s5.txt: ベスト配置
- log1.txt〜log4.txt: 60秒ランのログ

## 本格探索+VLNS 2026-12-17
- SA: 50語600秒x6seed全て未被覆6/625、51語600秒x2seed両方未被覆3/625。
- VLNS厳密修復: 51語1800秒2476iter未被覆3、50語1800秒2694iter未被覆6。改善なし。
