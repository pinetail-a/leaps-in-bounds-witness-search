# n=65 3-normalized
- Incumbent mu=152: det=152*16^31*2^64. OS lift det=2^64*mu*16^31, mu=(128+nu)/4.
- Record needs mu>=153, nu>=484. Theoretical cap nu<=496.
- H64 constructions: Sylvester, GS/Williamson m=16, Kronecker products, Paley-type/twin-prime variants, bent-function Hadamards. Exhaustive triples C(64,3)=41664 each.

## 2026-12-17 3-normalized search (search65_3norm.log)
- THEORY: row sums s_i multiple of 8, sum s_i^2=64^2 over 61 rows, u=|s|/8,
  sum u^2=64, nu=8*sum u. sum u=61 impossible, so nu near top is
  {...,448,464,480,496}; cap 496 (0^3,8^60,16^1). Beating mu=152 needs
  nu=496 exactly (mu=156), not just nu>=484. nu=480 spectrum 0^6,8^56,16^2.
- Driver SIGTERM after ~29.5min (planned ~35min, 4 streams); counts for
  interrupted segments are last progress lines. No nu=496 found; best nu=480
  (mu=152, incumbent tie) in two families, both independently verified
  (verify65_3norm.py, sympy det=2^64*152*16^31, os_lift65.txt from doubling).
- Sylvester64 nu=64. Kronecker: H16xH4 best128 (61 bases), H32xH2 best256
  (Paley32, 64 bases), H8xH8 64.
- Bent MM random pi,g N=20000: nu in {64,128,256}, best256.
  Bent monomial GF64 Tr(a x^d): 582/3906 Hadamard, nu in {64,256}.
- Williamson m=16 exhaustive 1296 quads: Williamson best256, GSsym best320,
  GSsym random relative shifts best384.
- GS Z16 SA 600s: 33,880 sols, nu<=464 (464^40). GS Z16 MITM uniform
  sampling (PAF-vector MITM, 3.64e12 seq quads): 954,939 trials in 1080s
  (interrupted), nu<=464 (464^1220, no 480).
- GS MITM other groups: Z4xZ4 821,538 trials, best480 (480^862;
  DONE dist in log, nu all multiples of 32, no 464 -- cap480 if mod32 holds),
  bestseq +--++----++-+---/+-++-+-+---+----/+------+---+-+++/--+++--+++++-+-+
  (best65_gs_mitm_Z4xZ4_480.txt). Z8xZ2 534,762 trials best448.
  Z4xZ2xZ2 207,031 trials (interrupted) best448. Z2^4 short probe 29,536
  trials best432.
- Doubling [[A,B],[A,-B]] 1,710,708 trials (interrupted at 1740s):
  Paley/PaleyEq 699,031 best464 (464^27924, no 480);
  Paley/GS32Eq 349,393 best480 (480^15); GS32/PaleyEq 348,287 best480
  (480^12, best65_doubling_480.txt); GS32/GS32Eq 174,744 best480 (480^2);
  Paley/Syl, Syl/Paley, Kron/Paley fixed320; Weave32 fixed256.
- Weaving samples N=2000 each: 2x32Paley col best464 (464^67), 8x8 col
  best384, others <=256.
- Base sequences: BS(12,4) SA 600s 5,391 sols best448; BS(10,6) SA 600s
  0 sols (SA failure, not nonexistence); BS(9,7) short probe 0 sols.
- Symmetric SA Z4xZ4 (Williamson/GSsym): short probe 1,888 sols best432;
  main-run segment interrupted at start. Direct 3-normalized SA target496
  short probe: bestE=19504 (E=0 needed), far from solution.
- Next candidates if continuing: families reaching 480 are GS Z4xZ4
  (apparently capped at 480 by mod32) and doubling with GS32+Paley32
  ingredients (480 rate ~4e-5, 496 not seen in 1.7M trials); GS Z16 and
  Paley/Paley doubling appear capped at 464 (no 480 in ~1M / 699k trials).
  A nu=496 example likely needs a less structured construction
  (e.g. Williamson-type blocks, Agaian/weaving with general ingredients,
  or direct search with a better algorithm than plain SA).
