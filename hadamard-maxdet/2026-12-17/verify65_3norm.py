#!/usr/bin/env python3
"""Independent verification for n=65 3-normalized search (numpy/sympy,
no shared code with the C++ search):
1. Read a 64x64 +/- matrix file, check Hadamard, exhaustive triple nu_max.
2. Build 3-normalized N (excess = nu), Orrick-Solomon Gamma(N) bordering,
   determine border signs by candidate search, verify exact determinant
   |det| = 2^64 * mu * 16^31, mu=(128+nu)/4, with sympy.
Usage: verify65_3norm.py <matrix.txt> [a b c]
Matrix file: 64 lines of 64 chars '+'/'-' (lines starting with '#' ignored).
"""
import itertools, math, sys
import numpy as np

path = sys.argv[1]
rows = []
for line in open(path):
    line = line.strip()
    if not line or line.startswith("#"):
        continue
    assert len(line) == 64 and set(line) <= set("+-"), f"bad row: {line!r}"
    rows.append([1 if ch == "+" else -1 for ch in line])
H = np.array(rows, dtype=int)
assert H.shape == (64, 64), H.shape
assert np.array_equal(H @ H.T, 64 * np.eye(64, dtype=int)), "not Hadamard"
print("Hadamard H64 verified (H H^T = 64 I)")

best, best_t, count = -1, None, 0
for a, b, c in itertools.combinations(range(64), 3):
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
      str({int(v): int((np.abs(s) == v).sum()) for v in sorted(set(np.abs(s)))}))
assert nu == best, "given triple is not optimal"
assert (128 + nu) % 4 == 0
mu = (128 + nu) // 4
print(f"mu=(128+{nu})/4={mu}  (incumbent mu=152, record needs mu>=153, i.e. nu=496)")

# 3-normalize: triple rows on top, flip columns by col, flip other row signs
# so row sums are |s_i|; excess of N equals nu.
order = [a, b, c] + [i for i in range(64) if i not in triple]
N = H[order] * col[None, :]
for i in range(3, 64):
    if N[i].sum() < 0:
        N[i] = -N[i]
print("row sums top3:", N[:3].sum(axis=1), "excess:", int(N.sum()))
assert int(N.sum()) == nu
# group columns by top-3 pattern: +++ first, then --+, -+-, +--
pat = [tuple(N[:3, j]) for j in range(64)]
groups = [(1, 1, 1), (-1, -1, 1), (-1, 1, -1), (1, -1, -1)]
cols = []
for g in groups:
    idx = [j for j in range(64) if pat[j] == g]
    print("pattern", g, "count", len(idx))
    assert len(idx) == 16
    cols += idx
N = N[:, cols]
assert int(N.sum()) == nu

# Orrick-Solomon: negate first k=16 columns except top 3 rows, then border.
Np = N.copy()
Np[3:, :16] = -Np[3:, :16]
target = 2**64 * mu * 16**31
log_target = math.log10(target)
found = []
for corner in (1, -1):
    for ubits in itertools.product((1, -1), repeat=4):
        u = np.concatenate([np.full(16, ubits[i]) for i in range(4)])
        for vtop, vrest in itertools.product((1, -1), repeat=2):
            v = np.concatenate([np.full(3, vtop), np.full(61, vrest)])
            G = np.empty((65, 65), dtype=float)
            G[0, 0] = corner; G[0, 1:] = u; G[1:, 0] = v; G[1:, 1:] = Np
            sign, logdet = np.linalg.slogdet(G)
            if abs(logdet / math.log(10) - log_target) < 1e-6:
                found.append((corner, ubits, vtop, vrest))
print("border candidates matching |det| formula (float):", found)
assert found
corner, ubits, vtop, vrest = found[0]
u = np.concatenate([np.full(16, ubits[i]) for i in range(4)])
v = np.concatenate([np.full(3, vtop), np.full(61, vrest)])
G = np.empty((65, 65), dtype=int)
G[0, 0] = corner; G[0, 1:] = u; G[1:, 0] = v; G[1:, 1:] = Np
assert set(np.unique(G)) <= {-1, 1}
np.savetxt("os_lift65.txt", G, fmt="%d")
print(f"Gamma(N) saved to os_lift65.txt corner={corner} u_blocks={ubits} v_top={vtop} v_rest={vrest}")

import sympy
det = sympy.Matrix(G.tolist()).det(method="bareiss")
print("sympy exact det =", det)
print("2^64*mu*16^31   =", target)
print("|det| matches formula:", abs(int(det)) == target)
incumbent = 152 * 16**31 * 2**64
print(f"log10|det|={math.log10(abs(int(det))):.8f} incumbent log10={math.log10(incumbent):.8f} "
      f"ratio={abs(int(det))/incumbent:.6f}")
assert abs(int(det)) == target
print("VERIFIED")
