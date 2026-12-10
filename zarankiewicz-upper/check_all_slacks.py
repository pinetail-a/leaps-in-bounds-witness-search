from math import comb
from asym_dp import ub, roman_best

# Check t=3,4,5 gaps and 17-5 for tight slacks at ub
cases = [
    (25, 3, 265), (26, 3, 282), (27, 3, 300), (28, 3, 318), (29, 3, 336), (30, 3, 356),
    (15, 4, 150), (16, 4, 167), (17, 4, 185), (18, 4, 205),
    (17, 5, 213), (18, 5, 238),
]

for n, t, E in cases:
    q = E // n
    rem = E - n * q
    # Min sum C(d_c, t) for sum d_c = E:
    min_sum_c = (n - rem) * comb(q, t) + rem * comb(q + 1, t)
    rhs = (t - 1) * comb(n, t)
    base_slack = rhs - min_sum_c
    # Also neighSq slack: min sum (d*(d-1) - L(d))?
    L_list = [ub[(n - 1, d, t - 1, t)] if (n - 1, d, t - 1, t) in ub else roman_best(n - 1, d, t - 1, t) for d in range(n + 1)]
    print(f"z({n},{t}) at E={E}: q={q}, rem={rem}, base_slack={base_slack}")
