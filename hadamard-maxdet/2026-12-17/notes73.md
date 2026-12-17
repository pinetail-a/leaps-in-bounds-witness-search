# n=73 3-normalized
- Incumbent mu=178: det=178*18^35*2^72. OS lift det=2^72*mu*18^35, mu=(144+nu)/4.
- Record needs mu>=179, nu>=572. Theoretical cap nu<=584.
- H72 constructions: Paley I q=71, Paley II q=35? no (not prime power), GS/Williamson m=18, Kronecker H8xH9? no, doubling H36, Turyn. Exhaustive triples C(72,3)=59640 each.
- Note n=65 lesson: nu may be quantized; check attainable nu values near cap.

## 2026-12-17 3-normalized search (search73_3norm.log)
- THEORY: row sums s_i multiple of 8, sum s_i^2=72^2 over 69 rows, u=|s|/8,
  sum u^2=81, nu=8*sum u, sum u odd. nu near top {...,552,568,584}; cap 584
  (spectrum |s| 16^4,8^65,0^3 incl triple). Beating mu=178 needs nu=584
  exactly (mu=182), not just nu>=572. nu=568 spectrum 0^6,8^61,16^5.
- No nu=584 found. Best nu=568 (mu=178, incumbent tie) in GS MITM only:
  Z18 336,778 sols, 568^1 (seq in log, best73_gs_mitm_Z18_GS_568.txt);
  Z6xZ3 367,797 sols, 568^4 (best73_gs_mitm_Z6xZ3_GS_568.txt). Both
  independently verified (verify73_3norm.py, sympy det=2^72*178*18^35,
  os_lift73_z18_568.txt / os_lift73_z6x3_568.txt).
- Paley I q=71 (and transpose) nu=456. Kronecker PaleyII36xH2 nu=360.
- Williamson sym MITM: Z18 81,914 sols, Z6xZ3 99,424 sols; GS/Williamson/
  WTquat arrays all best552. GS SA: Z18 36,215 + Z6xZ3 42,444 sols, best552.
- Base seq/Turyn: BS(9,9) 196,538 sols best552; BS(10,8) 24,453 best552;
  BS(11,7) 0 sols in 600s (SA failure, not nonexistence).
- Doubling [[A,B],[A,-B]] 178,307 trials: every H36-pair type nu exactly
  456 (PaleyII/GS9/Will9 ingredients, random equiv); weave 2x36 col 456,
  row 392, 36x2 360. Doubling appears structurally capped at 456.
- Bicirculant-type ILS: Z6xZ6 42 sols best520; Z12xZ3 9 sols best504;
  Z36 0 sols (bestE=16). Direct 3-normalized SA target584: bestE=26256, far.
- Next candidate if continuing: longer GS MITM (568 rate 5/704,575 sols;
  584 existence in GS family unknown), or targeted search around 568 seqs.
