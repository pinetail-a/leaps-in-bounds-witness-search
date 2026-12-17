#!/usr/bin/env python3
"""Independent verification (numpy/sympy, no shared code with C++ search):
1. Rebuild H100 from sequences (kind: gs = cyclic Goethals-Seidel,
   gs5t = transpose of Goethals-Seidel over Z5xZ5), check Hadamard,
   exhaustive triple nu_max.
2. Build 3-normalized N (excess = nu), Orrick-Solomon Gamma(N) bordering,
   determine border signs by candidate search, verify exact determinant
   |det| = 2^100 * mu * 25^49 with sympy, mu=(200+nu)/4.
Usage: verify101_3norm.py <kind> <seq> <a> <b> <c>
"""
import itertools, math, sys
import numpy as np

kind = sys.argv[1]
seq_str = sys.argv[2]
triple = tuple(int(x) for x in sys.argv[3:6])
m = 25
seqs = [[1 if ch == '+' else -1 for ch in part] for part in seq_str.split('/')]
assert len(seqs) == 4 and all(len(s) == m for s in seqs)

if kind == 'gs':
    def circ(a):
        return np.array([[a[(j - i) % m] for j in range(m)] for i in range(m)])
    A, B, C, D = (circ(s) for s in seqs)
    R = np.array([[1 if (i + j) % m == 0 else 0 for j in range(m)] for i in range(m)])
elif kind == 'gs5t':
    def add(x, y):
        return 5 * (((x // 5) + (y // 5)) % 5) + (((x % 5) + (y % 5)) % 5)
    def neg(x):
        return 5 * ((5 - (x // 5)) % 5) + ((5 - (x % 5)) % 5)
    def dev(a):
        return np.array([[a[add(h, neg(g))] for h in range(m)] for g in range(m)])
    A, B, C, D = (dev(s) for s in seqs)
    R = np.array([[1 if h == neg(g) else 0 for h in range(m)] for g in range(m)])
else:
    raise SystemExit(f'unknown kind {kind}')

H = np.block([[A, B @ R, C @ R, D @ R],
              [-B @ R, A, -D.T @ R, C.T @ R],
              [-C @ R, D.T @ R, A, -B.T @ R],
              [-D @ R, -C.T @ R, B.T @ R, A]])
if kind == 'gs5t':
    H = H.T
assert H.shape == (100, 100) and set(np.unique(H)) <= {-1, 1}
assert np.array_equal(H @ H.T, 100 * np.eye(100, dtype=int)), "not Hadamard"
print(f"Hadamard H100 verified (kind={kind}, H H^T = 100 I)")

best, best_t, count = -1, None, 0
for a, b, c in itertools.combinations(range(100), 3):
    count += 1
    col = H[a] * H[b] * H[c]
    nu = int(np.abs(H @ col).sum())
    if nu > best:
        best, best_t = nu, (a, b, c)
print(f"exhaustive triples={count} nu_max={best} best_triple={best_t}")
a, b, c = triple
col = H[a] * H[b] * H[c]
s = H @ col
nu = int(np.abs(s).sum())
print(f"given triple={triple} nu={nu} spectrum=" +
      str({int(v): int((np.abs(s) == v).sum()) for v in sorted(set(np.abs(s)))}))
assert nu == best, "given triple is not optimal"
mu = (200 + nu) // 4
assert (200 + nu) % 4 == 0
print(f"mu=(200+{nu})/4={mu} (record needs mu>=285, nu>=940; cap nu<=916, mu<=279)")

# 3-normalize: triple rows on top, flip columns by col, flip other row signs
# so row sums are |s_i|; excess of N equals nu.
order = [a, b, c] + [i for i in range(100) if i not in triple]
N = H[order] * col[None, :]
for i in range(3, 100):
    if N[i].sum() < 0:
        N[i] = -N[i]
print("row sums top3:", N[:3].sum(axis=1), "excess:", int(N.sum()))
assert int(N.sum()) == nu
pat = [tuple(N[:3, j]) for j in range(100)]
groups = [(1, 1, 1), (-1, -1, 1), (-1, 1, -1), (1, -1, -1)]
cols = []
for g in groups:
    idx = [j for j in range(100) if pat[j] == g]
    print("pattern", g, "count", len(idx))
    assert len(idx) == 25
    cols += idx
N = N[:, cols]
assert int(N.sum()) == nu

# Orrick-Solomon: negate first k=25 columns below top 3 rows, then border.
# Border signs by candidate search (u constant on 4 column blocks,
# v constant on top-3/rest, corner +-1), exact check after.
Np = N.copy()
Np[3:, :25] = -Np[3:, :25]
target = 2**100 * mu * 25**49
log_target = math.log10(target)
found = []
for corner in (1, -1):
    for ubits in itertools.product((1, -1), repeat=4):
        u = np.concatenate([np.full(25, ubits[i]) for i in range(4)])
        for vtop, vrest in itertools.product((1, -1), repeat=2):
            v = np.concatenate([np.full(3, vtop), np.full(97, vrest)])
            G = np.empty((101, 101), dtype=float)
            G[0, 0] = corner; G[0, 1:] = u; G[1:, 0] = v; G[1:, 1:] = Np
            sign, logdet = np.linalg.slogdet(G)
            if abs(logdet / math.log(10) - log_target) < 1e-6:
                found.append((corner, ubits, vtop, vrest))
print("border candidates matching |det| formula (float):", found)
assert found
corner, ubits, vtop, vrest = found[0]
u = np.concatenate([np.full(25, ubits[i]) for i in range(4)])
v = np.concatenate([np.full(3, vtop), np.full(97, vrest)])
G = np.empty((101, 101), dtype=int)
G[0, 0] = corner; G[0, 1:] = u; G[1:, 0] = v; G[1:, 1:] = Np
assert set(np.unique(G)) <= {-1, 1}
np.savetxt("os_lift101.txt", G, fmt="%d")
print(f"Gamma(N) saved to os_lift101.txt corner={corner} u_blocks={ubits} v_top={vtop} v_rest={vrest}")

import sympy
det = sympy.Matrix(G.tolist()).det(method="bareiss")
print("sympy exact det =", det)
print("2^100*mu*25^49  =", target)
print("|det| matches formula:", abs(int(det)) == target)
incumbent = 7110 * 25**48 * 2**100
print(f"log10|det|={math.log10(abs(int(det))):.8f} incumbent log10={math.log10(incumbent):.8f} "
      f"ratio={abs(int(det))/incumbent:.6f}")
assert abs(int(det)) == target
print("VERIFIED")
