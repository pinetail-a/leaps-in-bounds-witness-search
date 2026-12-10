import math
from math import comb
from scipy.optimize import linprog
from functools import lru_cache

# Compute best known UpperBoundAsym(m, n, s, t) using:
# 1. base cases (s=1, t=1, trivial)
# 2. Roman bound
# 3. DGH LP (symmetric/rect for s=t)
# 4. row_del / col_del
# 5. neighSq / neighRect

@lru_cache(None)
def roman_best(m, n, s, t):
    b = m * n
    if s == 1:
        b = min(b, m * (t - 1))
    if t == 1:
        b = min(b, n * (s - 1))
    if s >= 2 and t >= 1 and m >= s - 1:
        for k in range(s - 1, m + 1):
            val = ((t - 1) * comb(m, s) + n * ((s - 1) * comb(k + 1, s))) // comb(k, s - 1)
            if val < b:
                b = val
    if t >= 2 and s >= 1 and n >= t - 1:
        for k in range(t - 1, n + 1):
            val = ((s - 1) * comb(n, t) + m * ((t - 1) * comb(k + 1, t))) // comb(k, t - 1)
            if val < b:
                b = val
    return b

# Check what neighSq gives for (n, t) assuming we have L(r) = ub(n-1, r, t-1, t)
# In neighSq: sum_d x_d = n, sum_d C(d, t) x_d <= (t-1) C(n, t),
# sum_d (d*(d-1) - L(d)) x_d <= 0,
# plus DGH constraints!
# Wait: in ZarankiewiczUpperDGH.lean, neighSq does NOT even need DGH constraints, it uses:
# sum d*(d-1) x_d <= sum L(d) x_d!
# Let's check what ZarankiewiczUpperDGH's neighSq + DGH gives for 17-5, 18-5, 9-3, 9-4, 11-5, etc.!

from check_zaran_lp import dgh_coeff_full, dgh_rhs

def solve_neigh_sq(n, t, L_func, use_dgh=True):
    c = [-float(d) for d in range(n + 1)]
    A_ub = []
    b_ub = []
    # base(t)
    A_ub.append([float(comb(d, t)) for d in range(n + 1)])
    b_ub.append(float((t - 1) * comb(n, t)))
    # neighSq: sum (d*(d-1) - L(d)) x_d <= 0
    A_ub.append([float(d * (d - 1) - L_func(d)) for d in range(n + 1)])
    b_ub.append(0.0)
    if use_dgh:
        for v in range(1, t):
            for k in range(t, n + 1):
                A_ub.append([float(dgh_coeff_full(n, t, v, k, d)) for d in range(n + 1)])
                b_ub.append(float(dgh_rhs(n, t, v, k)))
    A_eq = [[1.0] * (n + 1)]
    b_eq = [float(n)]
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method='highs')
    if not res.success:
        return None
    return math.floor(-res.fun + 1e-9)

# Let's test 17-5 with roman_best as L, and also with tighter L!
for (n, t) in [(17, 5), (18, 5), (9, 3), (11, 3), (12, 3), (9, 4), (11, 4), (11, 5), (12, 5), (13, 5), (14, 5)]:
    u_rom = solve_neigh_sq(n, t, lambda d, n=n, t=t: roman_best(n - 1, d, t - 1, t), use_dgh=False)
    u_rom_dgh = solve_neigh_sq(n, t, lambda d, n=n, t=t: roman_best(n - 1, d, t - 1, t), use_dgh=True)
    print(f"z({n:2d},{t}): neighSq(roman)={u_rom}, neighSq(roman)+DGH={u_rom_dgh}")
