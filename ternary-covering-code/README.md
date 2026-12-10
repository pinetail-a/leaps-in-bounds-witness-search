# Ternary Covering Codes (`ternary-covering-code/`)

3進被覆符号 $K_3(n, R)$（長さ $n$・被覆半径 $R$ の3進符号の最小符号語数）の上界更新を目指し、5系統の C++ ソルバーを構築して網羅的に検証した実験アーカイブです。

## 試行した5手法と知見

1. **Guided SA (`tcc_sa.cpp`, `tcc_guided_sa.cpp`)**: 未被覆語（uncovered words）に動的重み付けを行う誘導付き焼きなまし法。
2. **Tabu Search (`tcc_tabu.cpp`)**: 未被覆語を直接潰す1文字変更に絞ったタブー探索。
3. **Matrix Method + 厳密3進FFT (`tcc_matrix_sa.cpp`, `tcc_matrix_sa_v3.cpp`, `tcc_m2_exact.cpp`)**: Östergård 流の行列構成法と厳密な3進高速フーリエ変換（Radix-3 FFT）による高速評価＋$U_{\text{other}}$ 最急降下。
4. **Block-Constant SA (`tcc_block_sa.cpp`)**: ブロック定数構造を課した次元削減 SA。
5. **Group-Orbit / Coset Search (`tcc_orbit_search.cpp`, `tcc_fast_coset.cpp`)**: 群軌道およびコセット構造を利用した対称探索。

### 結果まとめ
複数の未解決パラメータで未発見被覆数が極めて小さいニアミス（少数の未被覆語を残す配置）までは到達したものの、`uncov = 0` による厳密な記録更新には至らなかったため、他ファミリー（`van-der-waerden`, `zarankiewicz`）へ切り替えました。各ソルバーは3進ハミング空間での高速評価（ビット/ワード並列・3進FFT・コセット差分更新）のリファレンス実装として保存しています。

## 同梱ファイル一覧（9ファイル）

- `tcc_sa.cpp`, `tcc_guided_sa.cpp` — 標準 SA / 動的重み付け Guided SA
- `tcc_tabu.cpp` — 未被覆語集中型タブー探索
- `tcc_matrix_sa.cpp`, `tcc_matrix_sa_v3.cpp`, `tcc_m2_exact.cpp` — 行列法＋Radix-3 FFT / 厳密評価ソルバー
- `tcc_block_sa.cpp` — ブロック定数 SA
- `tcc_orbit_search.cpp`, `tcc_fast_coset.cpp` — 群軌道・高速コセット探索
