from ortools.sat.python import cp_model
import sys, time

def solve_z_m(m, K, forbid_diffs, time_limit=60.0):
    model = cp_model.CpModel()
    # 0 = b_0 < b_1 < ... < b_{K-1} < m
    b = [model.NewConstant(0)] + [model.NewIntVar(1, m - 1, f"b_{i}") for i in range(1, K)]
    for i in range(K - 1):
        model.Add(b[i] < b[i + 1])

    # Allowed symmetric difference classes d in 1..(m-1)//2 not in forbid_diffs
    # For each pair (i, j) with i < j, diff = b[j] - b[i] in 1..m-1
    # Canonical diff c = min(diff, m - diff) in 1..m//2
    # Wait: if m is even, diff == m//2 is forbidden (since d == -d -> 4-cycle)
    forbid_set = set(forbid_diffs)
    if m % 2 == 0:
        forbid_set.add(m // 2)

    allowed_canon = [d for d in range(1, (m // 2) + 1) if d not in forbid_set and (m - d) not in forbid_set]
    print(f"m={m}, K={K}, pairs={K*(K-1)//2}, allowed_canon={len(allowed_canon)}")

    canon_vars = []
    for i in range(K):
        for j in range(i + 1, K):
            d = model.NewIntVar(1, m - 1, f"d_{i}_{j}")
            model.Add(d == b[j] - b[i])
            c = model.NewIntVarFromDomain(cp_model.Domain.FromValues(allowed_canon), f"c_{i}_{j}")
            # c == min(d, m - d)
            md = model.NewIntVar(1, m - 1, f"md_{i}_{j}")
            model.Add(md == m - d)
            model.AddMinEquality(c, [d, md])
            canon_vars.append(c)

    model.AddAllDifferent(canon_vars)

    # Symmetry breaking: b_1 <= m - b_{K-1}
    model.Add(b[1] <= m - b[K - 1])

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 2
    t0 = time.time()
    status = solver.Solve(model)
    dt = time.time() - t0
    print(f"Status: {solver.StatusName(status)} in {dt:.2f}s")
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        B = [solver.Value(v) for v in b]
        print("FOUND B =", B)
        return B
    return None

if __name__ == "__main__":
    m = int(sys.argv[1])
    K = int(sys.argv[2])
    forbid = [int(x) for x in sys.argv[3].split(",")] if sys.argv[3] else []
    tl = float(sys.argv[4]) if len(sys.argv) > 4 else 60.0
    solve_z_m(m, K, forbid, tl)
