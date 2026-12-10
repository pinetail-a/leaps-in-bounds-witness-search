import math
from math import comb
from functools import lru_cache
from check_neigh_lp import roman_best, solve_neigh_sq
from check_zaran_lp import solve_dgh_rect

# Let's compute recursive upper bounds for (m, n, s, t) up to m, n <= 18, s, t <= 5
# Using:
# - roman_best
# - dgh_rect (when s == t)
# - row_del / col_del
# - transpose
# - neighSq (when m == n and s == t) and neighRect (LP on column degrees using L(r) = ub(m-1, r, s-1, t))

from scipy.optimize import linprog

ub = {}

def get_ub(m, n, s, t):
    if s == 0 or t == 0:
        return 0
    if m < s or n < t:
        return m * n
    key = (m, n, s, t)
    if key in ub:
        return ub[key]
    return roman_best(m, n, s, t)

# Initialize with roman_best and dgh_rect for s==t==2
for m in range(1, 19):
    for n in range(1, 19):
        for s in range(1, 6):
            for t in range(1, 6):
                ub[(m, n, s, t)] = roman_best(m, n, s, t)

for m in range(2, 19):
    for n in range(2, 19):
        for t in range(2, 6):
            val = solve_dgh_rect(m, n, t)
            if val is not None and val < ub[(m, n, t, t)]:
                ub[(m, n, t, t)] = val

def solve_neigh_rect(m, n, s, t):
    # Column degrees d in 0..m
    # sum x_d = n
    # sum C(d, s) x_d <= (t-1) C(m, s)
    # sum d*(d-1) x_d <= sum_{r=0..n} L(r) y_r, sum y_r = m, sum r y_r = sum d x_d, sum C(r, t) y_r <= (s-1) C(n, t)
    # Also if s == t, we can include DGH constraints on x_d and y_r!
    c = [-float(d) for d in range(m + 1)] + [0.0] * (n + 1)
    A_ub = []
    b_ub = []
    # base col
    A_ub.append([float(comb(d, s)) for d in range(m + 1)] + [0.0] * (n + 1))
    b_ub.append(float((t - 1) * comb(m, s)))
    # base row
    A_ub.append([0.0] * (m + 1) + [float(comb(r, t)) for r in range(n + 1)])
    b_ub.append(float((s - 1) * comb(n, t)))
    # neigh col: sum d(d-1) x_d - sum L_col(r) y_r <= 0
    L_col = [float(ub[(m - 1, r, s - 1, t)] if (m - 1, r, s - 1, t) in ub else roman_best(m - 1, r, s - 1, t)) for r in range(n + 1)]
    A_ub.append([float(d * (d - 1)) for d in range(m + 1)] + [-v for v in L_col])
    b_ub.append(0.0)
    # neigh row: sum r(r-1) y_r - sum L_row(d) x_d <= 0
    L_row = [float(ub[(n - 1, d, t - 1, s)] if (n - 1, d, t - 1, s) in ub else roman_best(n - 1, d, t - 1, s)) for d in range(m + 1)]
    A_ub.append([-v for v in L_row] + [float(r * (r - 1)) for r in range(n + 1)])
    b_ub.append(0.0)

    A_eq = [
        [1.0] * (m + 1) + [0.0] * (n + 1),
        [0.0] * (m + 1) + [1.0] * (n + 1),
        [float(d) for d in range(m + 1)] + [-float(r) for r in range(n + 1)],
    ]
    b_eq = [float(n), float(m), 0.0]
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method='highs')
    if not res.success:
        return None
    return math.floor(-res.fun + 1e-9)

for it in range(5):
    changed = 0
    # transpose + row_del + col_del
    for _ in range(3):
        for m in range(2, 19):
            for n in range(2, 19):
                for s in range(2, 6):
                    for t in range(2, 6):
                        v = ub[(m, n, s, t)]
                        vt = ub[(n, m, t, s)]
                        if vt < v:
                            ub[(m, n, s, t)] = vt
                            v = vt
                            changed += 1
                        if m > 2:
                            vd = (m * ub[(m - 1, n, s, t)]) // (m - 1)
                            if vd < v:
                                ub[(m, n, s, t)] = vd
                                v = vd
                                changed += 1
                        if n > 2:
                            vc = (n * ub[(m, n - 1, s, t)]) // (n - 1)
                            if vc < v:
                                ub[(m, n, s, t)] = vc
                                v = vc
                                changed += 1
    # neigh_rect on (m, n, s, t)
    for m in range(4, 19):
        for n in range(m, 19):
            for s in range(2, 6):
                for t in range(s if m == n else 2, 6):
                    val = solve_neigh_rect(m, n, s, t)
                    if val is not None and val < ub[(m, n, s, t)]:
                        ub[(m, n, s, t)] = val
                        ub[(n, m, t, s)] = min(ub[(n, m, t, s)], val)
                        changed += 1
    print(f"Iter {it}: changed={changed}, z(17,5)={ub[(17,17,5,5)]}, z(18,5)={ub[(18,18,5,5)]}, z(15,4)={ub[(15,15,4,4)]}, z(16,4)={ub[(16,16,4,4)]}, z(17,4)={ub[(17,17,4,4)]}")
    if changed == 0:
        break

for (n, t) in [(9,3), (11,3), (12,3), (9,4), (11,4), (12,4), (13,4), (14,4), (11,5), (12,5), (13,5), (14,5), (17,5), (18,5)]:
    print(f"DP z({n},{t}) <= {ub[(n,n,t,t)]}")
