import math
from math import comb
import numpy as np
from scipy.optimize import linprog


def dgh_coeff(m, s, t, v, k, d):
    D = comb(k - v, s - v)
    R = (t - 1) * comb(m - v, s - v)
    c0 = R // D
    alpha = R % D
    if d < k:
        return (comb(max(0, d - v), s - v) - alpha) * comb(d, v)
    else:
        return (D - alpha) * comb(d, v)


def dgh_rhs(m, s, t, v, k):
    D = comb(k - v, s - v)
    R = (t - 1) * comb(m - v, s - v)
    c0 = R // D
    alpha = R % D
    return comb(m, v) * (D - alpha) * c0


def lp_one_sided_dgh(m, n, s, t):
    """Exact 1-sided LP over column degree histogram nc[0..m] using base s-subset + all asymmetric DGH inequalities."""
    if s == 1:
        return m * (t - 1)
    if t == 1:
        return n * (s - 1)
    if m < s or n < t:
        return m * n

    # Variables: nc[0..m] >= 0, sum nc[d] = n, maximize sum d * nc[d]
    c_obj = [-float(d) for d in range(m + 1)]
    A_eq = [[1.0] * (m + 1)]
    b_eq = [float(n)]

    A_ub = []
    b_ub = []
    # Base s-subset inequality: sum_d comb(d, s) * nc[d] <= (t - 1) * comb(m, s)
    A_ub.append([float(comb(d, s)) for d in range(m + 1)])
    b_ub.append(float((t - 1) * comb(m, s)))

    # All asymmetric DGH inequalities for 1 <= v < s <= k <= m
    for v in range(1, s):
        for k in range(s, m + 1):
            row = [float(dgh_coeff(m, s, t, v, k, d)) for d in range(m + 1)]
            rhs = float(dgh_rhs(m, s, t, v, k))
            A_ub.append(row)
            b_ub.append(rhs)

    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    if res.success:
        return int(math.floor(-res.fun + 1e-7))
    return m * n


def lp_coupled_neighborhood(m, n, s, t, Z):
    """
    Coupled 2-sided LP over row degree histogram mr[0..n] and col degree histogram nc[0..m]:
    - sum mr[d] = m, sum nc[d] = n
    - sum d * mr[d] = sum d * nc[d]
    - Base t-subset on rows: sum comb(d, t) mr[d] <= (s-1)*comb(n, t)
    - Base s-subset on cols: sum comb(d, s) nc[d] <= (t-1)*comb(m, s)
    - Asymmetric DGH on both sides
    - Neighborhood-load on rows (if s >= 2): sum_c d_c*(d_c-1) <= sum_r Z(m-1, d_r, s-1, t)
    - Neighborhood-load on cols (if t >= 2): sum_r d_r*(d_r-1) <= sum_c Z(n-1, d_c, t-1, s)
    """
    # Variables: mr[0..n] (indices 0..n), nc[0..m] (indices n+1 .. n+1+m)
    nr = n + 1
    nc = m + 1
    nvars = nr + nc
    c_obj = [-float(d) for d in range(nr)] + [0.0] * nc

    A_eq = []
    b_eq = []
    # sum mr = m
    row = [0.0] * nvars
    for d in range(nr): row[d] = 1.0
    A_eq.append(row); b_eq.append(float(m))
    # sum nc = n
    row = [0.0] * nvars
    for d in range(nc): row[nr + d] = 1.0
    A_eq.append(row); b_eq.append(float(n))
    # sum d*mr - sum d*nc = 0
    row = [0.0] * nvars
    for d in range(nr): row[d] = float(d)
    for d in range(nc): row[nr + d] = -float(d)
    A_eq.append(row); b_eq.append(0.0)

    A_ub = []
    b_ub = []

    # Base t-subset on rows (K_{t,s}-free transpose)
    row = [0.0] * nvars
    for d in range(nr): row[d] = float(comb(d, t))
    A_ub.append(row); b_ub.append(float((s - 1) * comb(n, t)))

    # Base s-subset on cols
    row = [0.0] * nvars
    for d in range(nc): row[nr + d] = float(comb(d, s))
    A_ub.append(row); b_ub.append(float((t - 1) * comb(m, s)))

    # Asymmetric DGH on cols (K_{s,t}-free)
    for v in range(1, s):
        for k in range(s, m + 1):
            row = [0.0] * nvars
            for d in range(nc): row[nr + d] = float(dgh_coeff(m, s, t, v, k, d))
            A_ub.append(row); b_ub.append(float(dgh_rhs(m, s, t, v, k)))

    # Asymmetric DGH on rows (K_{t,s}-free)
    for v in range(1, t):
        for k in range(t, n + 1):
            row = [0.0] * nvars
            for d in range(nr): row[d] = float(dgh_coeff(n, t, s, v, k, d))
            A_ub.append(row); b_ub.append(float(dgh_rhs(n, t, s, v, k)))

    # Neighborhood-load on rows: sum_c d*(d-1)*nc[d] - sum_r Z(m-1, d, s-1, t)*mr[d] <= 0
    if s >= 2:
        row = [0.0] * nvars
        for d in range(nc): row[nr + d] = float(d * (d - 1))
        for d in range(nr):
            z_val = Z.get((m - 1, d, s - 1, t), (m - 1) * d)
            row[d] = -float(z_val)
        A_ub.append(row); b_ub.append(0.0)

    # Neighborhood-load on cols: sum_r d*(d-1)*mr[d] - sum_c Z(n-1, d, t-1, s)*nc[d] <= 0
    if t >= 2:
        row = [0.0] * nvars
        for d in range(nr): row[d] = float(d * (d - 1))
        for d in range(nc):
            z_val = Z.get((n - 1, d, t - 1, s), (n - 1) * d)
            row[nr + d] = -float(z_val)
        A_ub.append(row); b_ub.append(0.0)

    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    if res.success:
        return int(math.floor(-res.fun + 1e-7)), res
    return m * n, None


def main():
    # Build Z(m, n, s, t) for s,t <= 5, m,n <= 40
    Z = {}

    def getZ(m, n, s, t):
        if m == 0 or n == 0: return 0
        if s == 1: return m * min(n, t - 1)
        if t == 1: return n * min(m, s - 1)
        if m < s or n < t: return m * n
        return Z.get((m, n, s, t), m * n)

    # 1. Populate s=t=2 for m,n <= 40 using DGH + row/col deletion
    print("Building Z(m,n,2,2) for m,n <= 40...", flush=True)
    for m in range(1, 41):
        for n in range(1, 41):
            if m < 2 or n < 2:
                Z[(m, n, 2, 2)] = m * n
                continue
            val = min(lp_one_sided_dgh(m, n, 2, 2), lp_one_sided_dgh(n, m, 2, 2))
            if m > 2:
                val = min(val, (m * Z[(m - 1, n, 2, 2)]) // (m - 1))
            if n > 2:
                val = min(val, (n * Z[(m, n - 1, 2, 2)]) // (n - 1))
            # Known Lean-proved square exact bounds for t=2!
            # z(n;2) exact for n<=17: 14->56, 15->61, 16->67, 17->74
            Z[(m, n, 2, 2)] = val

    # Check t=2, n=33..40 with DGH + deletion!
    cur_t2 = {33:203, 34:211, 35:221, 36:230, 37:239, 38:247, 39:256, 40:265}
    print("\n=== t=2 (DGH + deletion, pure) ===")
    for n, hi in cur_t2.items():
        v = Z[(n, n, 2, 2)]
        mark = " *** IMPROVED!" if v < hi else ""
        print(f"  z({n}; 2): DGH+del = {v} (current hi = {hi}){mark}")

    # Now inject known exact Lean-proved values for t=2 (n<=17) and propagate deletion!
    # Wait: let's check if injecting z(14;2)=56, z(15;2)=61, z(16;2)=67, z(17;2)=74 changes Z(m,n,2,2)
    exact_t2 = {14:56, 15:61, 16:67, 17:74}
    for k, v in exact_t2.items():
        if v < Z[(k, k, 2, 2)]:
            Z[(k, k, 2, 2)] = v
    # Re-propagate deletion on (2,2)
    for _ in range(2):
        for m in range(2, 41):
            for n in range(2, 41):
                v = Z[(m, n, 2, 2)]
                if m > 2: v = min(v, (m * Z[(m - 1, n, 2, 2)]) // (m - 1))
                if n > 2: v = min(v, (n * Z[(m, n - 1, 2, 2)]) // (n - 1))
                Z[(m, n, 2, 2)] = v

    # 2. Build Z(m,n,2,3) and Z(m,n,3,2) for m,n <= 30
    print("\nBuilding Z(m,n,2,3) & Z(m,n,3,2)...", flush=True)
    for m in range(1, 31):
        for n in range(1, 31):
            v, _ = lp_coupled_neighborhood(m, n, 2, 3, Z)
            if m > 2: v = min(v, (m * Z[(m - 1, n, 2, 3)]) // (m - 1))
            if n > 3: v = min(v, (n * Z[(m, n - 1, 2, 3)]) // (n - 1))
            Z[(m, n, 2, 3)] = v
            Z[(n, m, 3, 2)] = v

    # 3. Build Z(m,n,3,3) for m,n <= 30
    print("Building Z(m,n,3,3)...", flush=True)
    for m in range(1, 31):
        for n in range(1, 31):
            v, _ = lp_coupled_neighborhood(m, n, 3, 3, Z)
            if m > 3: v = min(v, (m * Z[(m - 1, n, 3, 3)]) // (m - 1))
            if n > 3: v = min(v, (n * Z[(m, n - 1, 3, 3)]) // (n - 1))
            Z[(m, n, 3, 3)] = v

    cur_t3 = {25:265, 26:282, 27:300, 28:318, 29:336, 30:356}
    print("\n=== t=3 (Asymmetric DGH + Coupled Neighborhood + Deletion) ===")
    for n, hi in cur_t3.items():
        v = Z[(n, n, 3, 3)]
        mark = " *** IMPROVED!" if v < hi else ""
        print(f"  z({n}; 3): bound = {v} (current hi = {hi}){mark}")

    # 4. Build Z(m,n,2,4), Z(m,n,3,4), Z(m,n,4,4) for m,n <= 18
    print("\nBuilding t=4 tables (m,n <= 18)...", flush=True)
    for m in range(1, 19):
        for n in range(1, 19):
            v, _ = lp_coupled_neighborhood(m, n, 2, 4, Z)
            if m > 2: v = min(v, (m * Z[(m - 1, n, 2, 4)]) // (m - 1))
            if n > 4: v = min(v, (n * Z[(m, n - 1, 2, 4)]) // (n - 1))
            Z[(m, n, 2, 4)] = v
            Z[(n, m, 4, 2)] = v
    for m in range(1, 19):
        for n in range(1, 19):
            v, _ = lp_coupled_neighborhood(m, n, 3, 4, Z)
            if m > 3: v = min(v, (m * Z[(m - 1, n, 3, 4)]) // (m - 1))
            if n > 4: v = min(v, (n * Z[(m, n - 1, 3, 4)]) // (n - 1))
            Z[(m, n, 3, 4)] = v
            Z[(n, m, 4, 3)] = v
    for m in range(1, 19):
        for n in range(1, 19):
            v, _ = lp_coupled_neighborhood(m, n, 4, 4, Z)
            if m > 4: v = min(v, (m * Z[(m - 1, n, 4, 4)]) // (m - 1))
            if n > 4: v = min(v, (n * Z[(m, n - 1, 4, 4)]) // (n - 1))
            Z[(m, n, 4, 4)] = v

    cur_t4 = {14:132, 15:150, 16:167, 17:185, 18:205}
    print("\n=== t=4 (Asymmetric DGH + Coupled Neighborhood + Deletion) ===")
    for n, hi in cur_t4.items():
        v = Z[(n, n, 4, 4)]
        mark = " *** IMPROVED!" if v < hi else ""
        print(f"  z({n}; 4): bound = {v} (current hi = {hi}){mark}")

    # 5. Build t=5 tables (m,n <= 18)
    print("\nBuilding t=5 tables (m,n <= 18)...", flush=True)
    for s in [2, 3, 4]:
        for m in range(1, 19):
            for n in range(1, 19):
                v, _ = lp_coupled_neighborhood(m, n, s, 5, Z)
                if m > s: v = min(v, (m * Z[(m - 1, n, s, 5)]) // (m - 1))
                if n > 5: v = min(v, (n * Z[(m, n - 1, s, 5)]) // (n - 1))
                Z[(m, n, s, 5)] = v
                Z[(n, m, 5, s)] = v
    for m in range(1, 19):
        for n in range(1, 19):
            v, _ = lp_coupled_neighborhood(m, n, 5, 5, Z)
            if m > 5: v = min(v, (m * Z[(m - 1, n, 5, 5)]) // (m - 1))
            if n > 5: v = min(v, (n * Z[(m, n - 1, 5, 5)]) // (n - 1))
            Z[(m, n, 5, 5)] = v

    cur_t5 = {17:213, 18:238}
    print("\n=== t=5 (Asymmetric DGH + Coupled Neighborhood + Deletion) ===")
    for n, hi in cur_t5.items():
        v = Z[(n, n, 5, 5)]
        mark = " *** IMPROVED!" if v < hi else ""
        print(f"  z({n}; 5): bound = {v} (current hi = {hi}){mark}")


if __name__ == "__main__":
    main()
