# n=101 3-normalized
- Incumbent 7110*25^48*2^100, log10=101.05598958, Barba 101.15159803.
- OS lift det=2^100*mu*25^49, mu=(200+nu)/4. Record needs mu>=285, nu>=940.
- H100 constructions: Paley II q=49 (GF(49)), Williamson/GS m=25, Sylvester-type/Kronecker H4 x H25? (H25 nonexistent), H100=H10? no. Also Turyn/GS variants.
- Exhaustive triples C(100,3)=161700 per H, C++ feasible.
- Caution from n=85: check theoretical nu cap first (there nu<=684 < needed 692).

## 2026-12-17 3-normalized search (search101_3norm.log)
- BOUND: |(Hc)_i| in {4,12,20,...}, sum (Hc)_i^2=100^2 over 97 rows => nu<=916 for ANY H100 (y=|s|/4 odd, sum y^2=625, y<=(y^2+3)/4). nu>=940 impossible; OS lift from H100 cannot beat incumbent (mu max 279 < 285, ratio <=0.981013). Cap spectrum 4^31,12^66.
- Paley II q=49 GF(49) (mult 1/x/nonsquare, 4 variants, transpose): all nu_max=748.
- Williamson m=25 cyclic: exhaustive MITM, only 65 quadruples (up to perm/per-seq sign; symmetric SA found 0). Williamson/GS(symseq)+transposes nu in {748,844,852,860,868,876,884}, best 884.
- Exhaustive GS relative shifts of all 65 quads (2,031,250 evals): nu in {860,868,876,884}; per-quad best 884 for 5/65.
- GS cyclic SA 2x600s: 2,559 solutions, 107,478 evals, nu in {868,876,884,892}, best 892 (spectrum 4^37,12^57,20^3).
- Williamson Z5xZ5: exhaustive MITM 2,130 quadruples; Williamson5 best 868, GS5(symseq) best 876 (8,520 evals).
- GS Z5xZ5 SA 600s: 1,210 solutions, 50,820 evals, nu in {868,876,884,892,900}, best 900 (GS5^T, spectrum 4^35,12^60,20^2) -- best overall.
- Best nu=900, mu=275, OS lift det=2^100*275*25^49 verified exact via sympy (verify101_3norm.py, os_lift101.txt), log10=101.04139269 vs incumbent 101.05598958 (ratio 0.966948). GS cyclic 892 lift also verified (os_lift101_nu892.txt).
