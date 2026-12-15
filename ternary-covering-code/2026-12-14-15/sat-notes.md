# K3(7,3)<=11 SAT判定攻撃の準備 (2026-12-15)

研究調査トップ5実験のうち未実施は (3) OpenEvolve型プログラム探索 と (5) PB/SAT判定攻撃。
(5) をすぐ回せる形に準備した。

## 符号化 (encode.py -> k3-7-3-le11.cnf)
- 変数: 2187語それぞれ x_w。平行移動対称性で x_0000000=1 を固定。
- 被覆制約: 各語 t について「距離3以内の語のどれかが符号語」= 長さ379の節 ×2187。
  球の大きさ sum_{i=0..3} C(7,i)2^i = 1+14+84+280 = 379。
- 基数制約 sum x_w <= 11: Sinz sequential counter。
- 合計: 26,233変数 / 52,455節 / CNF 4.4MB。

## 検証
- 既存の12語証明書 (ternary-covering-code-7-3-upper-12.yml): 未被覆0を確認。
- SA best の11語配置 (seed-7-3-11.txt.best0): 未被覆ちょうど6を確認。
  つまり符号化は既知の真偽を正しく再現する。
- 注意: ~/workspace/research/ternary/vlns-best-7-3.txt は初期テストの残りで未被覆69。
  現在のbestではない (search3.log の best (6,11) が正)。

## ソルバ
- kissat/cadical バイナリは未導入。python-sat を degree-diameter venv に導入済みで
  Cadical195 / Glucose42 が使える (probe.py)。

## 対称性キューブ案 (cube-and-conquer)
- 0語固定後、座標置換と各座標の1/2入替で第2符号語は重み w の 111..1100..0 に移せる。
- w=1..7 の7キューブ (その語を1に固定) で全解を覆う (重複あり)。
- 各キューブを独立に解けば、SATなら記録更新、全部UNSATなら K3(7,3)=12 と確定。

## 留意
- 節が長く (379) 単位伝播は弱い。CP-SAT単発60秒は過去UNKNOWN。
  まず短時間プローブで衝突/決定数の伸びを見て、長時間に値するか判断する。
- W(9,4)窓LNS実行中はCPU競合を避ける (nice -n 19 で実行)。

## プローブ結果 (2026-12-15 16:09-16:12 JST)
- Cadical195 で45秒制限のつもりが、threading.Timer からの s.interrupt() が効かず
  2分以上走り続けた。W(9,4)窓LNS再実行とCPU競合したため手動でkill。
  45秒時点で決着なし (SAT/UNSATどちらも出ていない)。
- 次回は conf_budget か外部 timeout コマンドで制限すること。
