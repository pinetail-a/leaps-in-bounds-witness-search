# n=85 3-normalized
- Incumbent 4509*21^40*2^84, log10=81.82937166. Bordered excess needs S>=776 but S<=84*sqrt(84)=770: impossible.
- OS lift det=2^84*mu*21^41, mu=(168+nu)/4. Record needs nu>=692 (mu>=215).
- Paley I H84 exhaustive triples (95284): nu_max=660.
- Next: Paley II q=41 H84, Williamson/GS m=21 H84 classes, exhaustive triples each.

## 2026-12-17 3-normalized search (search85_3norm.log)
- BOUND: |(Hc)_i| in {4,12,20,...}, sum (Hc)_i^2=84^2 over 81 rows => nu<=684 for ANY H84. nu>=692 impossible; OS lift from H84 cannot beat incumbent (mu max 213 < 215).
- Paley II q=41 (all variants/mult/transpose): nu_max=612. Paley I validation: 660.
- Williamson m=21: exhaustive MITM, only 34 quadruples (up to perm/per-seq sign; SA alone hopeless). Williamson nu in {612,652,660,668,676,684}, 8/34 reach 684; GS(symseq) nu in {668,676,684}, 15/34 reach 684.
- Exhaustive GS relative shifts of all 34 quads (629,748 evals): nu in {668,676,684}; per-quad best 684 for 16/34.
- GS SA 4x1500s: 30,858 solutions, 1,296,036 evals, nu in {668,676,684}, 21.2% at 684.
- Best nu=684 (spectrum 4^36,12^45), mu=213, OS lift det=2^84*213*21^41 verified exact via sympy (verify85_3norm.py, os_lift85.txt), log10=81.82589032 vs incumbent 81.82937166 (ratio 0.992).
