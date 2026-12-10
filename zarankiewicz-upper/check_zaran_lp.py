import math
from math import comb
from scipy.optimize import linprog

def dgh_D(t, v, k):
    return comb(k - v, t - v)

def dgh_R(m, t, v):
    return (t - 1) * comb(m - v, t - v)

def dgh_C(m, t, v, k):
    return dgh_R(m, t, v) // dgh_D(t, v, k)

def dgh_alpha(m, t, v, k):
    return dgh_R(m, t, v) % dgh_D(t, v, k)

def dgh_coeff(m, t, v, k, d):
    D = dgh_D(t, v, k)
    alpha = dgh_alpha(m, t, v, k)
    if d < k:
        return (comb(d - v, t - v) if d >= v else 0) - alpha
    else:
        return D - alpha

def dgh_coeff_full(m, t, v, k, d):
    return dgh_coeff(m, t, v, k, d) * comb(d, v)

def dgh_rhs(m, t, v, k):
    D = dgh_D(t, v, k)
    alpha = dgh_alpha(m, t, v, k)
    c0 = dgh_C(m, t, v, k)
    return comb(m, v) * (D - alpha) * c0

def solve_dgh_rect(m, n, t):
    c = [-float(d) for d in range(m + 1)]
    A_ub = []
    b_ub = []
    # base(t)
    A_ub.append([float(comb(d, t)) for d in range(m + 1)])
    b_ub.append(float((t - 1) * comb(m, t)))
    # dgh(t, v, k)
    for v in range(1, t):
        for k in range(t, m + 1):
            row = [float(dgh_coeff_full(m, t, v, k, d)) for d in range(m + 1)]
            rhs = float(dgh_rhs(m, t, v, k))
            A_ub.append(row)
            b_ub.append(rhs)
    A_eq = [[1.0] * (m + 1)]
    b_eq = [float(n)]
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method='highs')
    if not res.success:
        return None
    val = -res.fun
    return math.floor(val + 1e-9)

def iter_row_del(m, s, u):
    for _ in range(s):
        u = ((m + 1) * u) // m
        m += 1
    return u

def best_dgh_with_del(n, t):
    best = 10**9
    best_info = None
    for m in range(t, n + 1):
        u = solve_dgh_rect(m, n, t)
        if u is not None:
            u_del = iter_row_del(m, n - m, u)
            if u_del < best:
                best = u_del
                best_info = (m, u)
    return best, best_info

# Current repo bounds (lb, ub)
repo_bounds = {
    (22, 2): (108, None), (23, 2): (115, None), (24, 2): (122, None),
    (25, 2): (130, None), (26, 2): (138, None), (27, 2): (147, None),
    (32, 2): (189, None),
    (33, 2): (195, 203), (34, 2): (204, 211), (35, 2): (213, 221),
    (36, 2): (221, 230), (37, 2): (228, 239), (38, 2): (238, 247),
    (39, 2): (247, 256), (40, 2): (257, 265),
    (9, 3): (49, None), (11, 3): (69, None), (12, 3): (80, None),
    (16, 3): (128, None), (17, 3): (138, None), (18, 3): (150, None),
    (19, 3): (164, None), (20, 3): (180, None), (21, 3): (193, None),
    (22, 3): (210, None), (23, 3): (225, None), (24, 3): (240, None),
    (25, 3): (252, 265), (26, 3): (268, 282), (27, 3): (287, 300),
    (28, 3): (308, 318), (29, 3): (318, 336), (30, 3): (332, 356),
    (9, 4): (61, None), (11, 4): (86, None), (12, 4): (100, None),
    (13, 4): (117, None), (14, 4): (129, None),
    (15, 4): (145, 150), (16, 4): (160, 167), (17, 4): (176, 185), (18, 4): (193, 205),
    (11, 5): (98, None), (12, 5): (114, None), (13, 5): (132, None),
    (14, 5): (150, None), (17, 5): (209, None), (18, 5): (234, 238),
}

for (n, t), (lb, ub) in sorted(repo_bounds.items(), key=lambda x: (x[0][1], x[0][0])):
    dgh_u, info = best_dgh_with_del(n, t)
    flag = ""
    if ub is None:
        flag = "MISSING_UB"
    elif dgh_u < ub:
        flag = f"IMPROVES_UB({ub}->{dgh_u})!"
    print(f"z({n:2d},{t}): lb={lb:3d}, repo_ub={str(ub):>4s}, dgh_lp={dgh_u:3d} (m={info[0]},u={info[1]}) {flag}")
