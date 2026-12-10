import math
from math import comb
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from asym_dp import ub, roman_best
from check_zaran_lp import dgh_coeff_full, dgh_rhs

def solve_milp_sq(n, t, L_list, use_dgh=True, use_neigh=True):
    # Variables x_0..x_n (integers >= 0)
    # Maximize sum d * x_d  <=> minimize sum (-d) * x_d
    c = np.array([-float(d) for d in range(n + 1)])
    integrality = np.ones(n + 1)
    bounds = Bounds(lb=0, ub=n)
    
    constraints = []
    # sum x_d = n
    constraints.append(LinearConstraint(np.ones((1, n + 1)), lb=n, ub=n))
    # base(t)
    row_base = np.array([[float(comb(d, t)) for d in range(n + 1)]])
    constraints.append(LinearConstraint(row_base, lb=-np.inf, ub=float((t - 1) * comb(n, t))))
    
    if use_neigh:
        row_neigh = np.array([[float(d * (d - 1) - L_list[d]) for d in range(n + 1)]])
        constraints.append(LinearConstraint(row_neigh, lb=-np.inf, ub=0.0))
        
    if use_dgh:
        for v in range(1, t):
            for k in range(t, n + 1):
                row = np.array([[float(dgh_coeff_full(n, t, v, k, d)) for d in range(n + 1)]])
                rhs = float(dgh_rhs(n, t, v, k))
                constraints.append(LinearConstraint(row, lb=-np.inf, ub=rhs))
                
    res = milp(c=c, integrality=integrality, bounds=bounds, constraints=constraints)
    if not res.success:
        return None, None
    val = int(round(-res.fun))
    return val, [int(round(v)) for v in res.x]

print("=== MILP on (n, t) with asym_dp L_list + DGH ===")
for (n, t, repo_ub) in [
    (17, 5, None), (18, 5, 238),
    (15, 4, 150), (16, 4, 167), (17, 4, 185), (18, 4, 205),
    (9, 3, None), (11, 3, None), (12, 3, None),
    (9, 4, None), (11, 4, None), (11, 5, None),
    (33, 2, 203), (34, 2, 211), (35, 2, 221), (36, 2, 230), (37, 2, 239)
]:
    L_list = [ub[(n - 1, d, t - 1, t)] if (n - 1, d, t - 1, t) in ub else roman_best(n - 1, d, t - 1, t) for d in range(n + 1)]
    val, x = solve_milp_sq(n, t, L_list, use_dgh=True, use_neigh=(t >= 3))
    nonzero = [(d, cnt) for d, cnt in enumerate(x) if cnt > 0] if x else None
    print(f"z({n:2d},{t}) repo_ub={str(repo_ub):>4s} -> MILP={val}, degs={nonzero}")
