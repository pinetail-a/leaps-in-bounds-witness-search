#!/usr/bin/env python3
"""Independent verification for n=73 3-normalized search (numpy/sympy,
no shared code with the C++ search):
1. Read a 72x72 +/- matrix file, check Hadamard, exhaustive triple nu_max.
2. Build 3-normalized N (excess = nu), Orrick-Solomon Gamma(N) bordering,
   determine border signs by candidate search, verify exact determinant
   |det| = 2^72 * mu * 18^35, mu=(144+nu)/4, with sympy.
Usage: verify73_3norm.py <matrix.txt> [a b c] [out_lift.txt]
Matrix file: 72 lines of 72 chars '+'/'-' (lines starting with '#' ignored).
"""
import itertools, math, sys
import numpy as np

path = sys.argv[1]
rows = []
for line in open(path):
    line = line.strip()
    if not line or line.startswith("#"):
        continue
    assert len(line) == 72 and set(line) <= set("+-"), f"bad row: {line!r}"
    rows.append([1 if ch == "+" else -1 for ch in line])
H = np.array(rows, dtype=int)
assert H.shape == (72, 72), H.shape
assert np.array_equal(H @ H.T, 72 * np.eye(72, dtype=int)), "not Hadamard"
print("Hadamard H72 verified (H H^T = 72 I)")

best, best_t, count = -1, None, 0
for a, b, c in itertools.combinations(range(72), 3):
    count += 1
    col = H[a] * H[b] * H[c]
    nu = int(np.abs(H @ col).sum())
    if nu > best:
        best, best_t = nu, (a, b, c)
print(f"exhaustive triples={count} nu_max={best} best_triple={best_t}")
triple = tuple(int(x) for x in sys.argv[2:5]) if len(sys.argv) >= 5 else best_t
a, b, c = triple
col = H[a] * H[b] * H[c]
s = H @ col
nu = int(np.abs(s).sum())
print(f"given triple={triple} nu={nu} spectrum=" +
      str({int(v): int((np.abs(s) == v).sum()) for v in sorted(set(np.abs(s)))}) )
assert nu == best, "given triple is not optimal"
assert (144 + nu) % 4 == 0
mu = (144 + nu) // 4
print(f"mu=(144+{nu})/4={mu}  (incumbent mu=178, record needs mu>=179, i.e. nu=584, mu=182)")

# 3-normalize: triple rows on top, flip columns by col, flip other row signs
# so row sums are |s_i|; excess of N equals nu.
order = [a, b, c] + [i for i in range(72) if i not in triple]
N = H[order] * col[None, :]
for i in range(3, 72):
    if N[i].sum() < 0:
        N[i] = -N[i]
print("row sums top3:", N[:3].sum(axis=1), "excess:", int(N.sum()))
assert int(N.sum()) == nu
# group columns by top-3 pattern: +++ first, then --+, -+-, +--
pat = [tuple(N[:3, j]) for j in range(72)]
groups = [(1, 1, 1), (-1, -1, 1), (-1, 1, -1), (1, -1, -1)]
cols = []
for g in groups:
    idx = [j for j in range(72) if pat[j] == g]
    print("pattern", g, "count", len(idx))
    assert len(idx) == 18
    cols += idx
N = N[:, cols]
assert int(N.sum()) == nu

# Orrick-Solomon: negate first k=18 columns except top 3 rows, then border.
Np = N.copy()
Np[3:, :18] = -Np[3:, :18]
target = 2**72 * mu * 18**35
log_target = math.log10(target)
found = []
for corner in (1, -1):
    for ubits in itertools.product((1, -1), repeat=4):
        u = np.concatenate([np.full(18, ubits[i]) for i in range(4)])
        for vtop, vrest in itertools.product((1, -1), repeat=2):
            v = np.concatenate([np.full(3, vtop), np.full(69, vrest)])
            G = np.empty((73, 73), dtype=float)
            G[0, 0] = corner; G[0, 1:] = u; G[1:, 0] = v; G[1:, 1:] = Np
            sign, logdet = np.linalg.slogdet(G)
            if abs(logdet / math.log(10) - log_target) < 1e-6:
                found.append((corner, ubits, vtop, vrest))
print("border candidates matching |det| formula (float):", found)
assert found
corner, ubits, vtop, vrest = found[0]
u = np.concatenate([np.full(18, ubits[i]) for i in range(4)])
v = np.concatenate([np.full(3, vtop), np.full(69, vrest)])
G = np.empty((73, 73), dtype=int)
G[0, 0] = corner; G[0, 1:] = u; G[1:, 0] = v; G[1:, 1:] = Np
assert set(np.unique(G)) <= {-1, 1}
out = sys.argv[5] if len(sys.argv) >= 6 else "os_lift73.txt"
np.savetxt(out, G, fmt="%d")
print(f"Gamma(N) saved to {out} corner={corner} u_blocks={ubits} v_top={vtop} v_rest={vrest}")

import sympy
det = sympy.Matrix(G.tolist()).det(method="bareiss")
print("sympy exact det =", det)
print("2^72*mu*18^35   =", target)
print("|det| matches formula:", abs(int(det)) == target)
incumbent = 178 * 18**35 * 2**72
print(f"log10|det|={math.log10(abs(int(det))):.8f} incumbent log10={math.log10(incumbent):.8f} "
      f"ratio={abs(int(det))/incumbent:.6f}")
assert abs(int(det)) == target
print("VERIFIED")
