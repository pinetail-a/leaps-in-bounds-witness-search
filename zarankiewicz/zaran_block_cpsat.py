import sys, time
from ortools.sat.python import cp_model

def build_orbits(n, m):
    b = n // m
    r0 = b * m
    orbs = []
    for bi in range(b):
        for bj in range(b):
            for s in range(m):
                orbs.append([(bi*m + k, bj*m + (k+s)%m) for k in range(m)])
    for bi in range(b):
        for j in range(r0, n):
            orbs.append([(bi*m + k, j) for k in range(m)])
    for i in range(r0, n):
        for bj in range(b):
            orbs.append([(i, bj*m + k) for k in range(m)])
    for i in range(r0, n):
        for j in range(r0, n):
            orbs.append([(i, j)])
    return orbs

def solve_block_cpsat(n, t, m, target, time_limit=20.0):
    orbs = build_orbits(n, m)
    model = cp_model.CpModel()
    y = [model.NewBoolVar(f"y_{i}") for i in range(len(orbs))]
    cell_var = [[None]*n for _ in range(n)]
    for oi, cells in enumerate(orbs):
        for r, c in cells:
            cell_var[r][c] = y[oi]

    # Objective / target constraint
    total_ones = sum(len(orbs[oi]) * y[oi] for oi in range(len(orbs)))
    model.Add(total_ones >= target)
    model.Maximize(total_ones)

    # K_{t,t}-free: by Z_m symmetry, for any t-tuple of rows, we only need one representative per Z_m orbit!
    # Specifically, if at least one row is in [0..b*m-1], we can shift so the first such row is at offset k=0 in its block!
    b = n // m
    r0 = b * m
    from itertools import combinations
    count_constraints = 0
    for chosen in combinations(range(n), t):
        # Symmetry reduction: if any row < r0, require the smallest row < r0 to have r % m == 0
        core_rows = [r for r in chosen if r < r0]
        if core_rows and (core_rows[0] % m != 0):
            continue
        both_vars = []
        for c in range(n):
            vs = [cell_var[r][c] for r in chosen]
            # deduplicate variables in vs
            uniq = list(dict.fromkeys(vs))
            if len(uniq) == 1:
                both_vars.append(uniq[0])
            else:
                bvar = model.NewBoolVar(f"k_{count_constraints}_{c}")
                model.AddBoolAnd(uniq).OnlyEnforceIf(bvar)
                model.AddBoolOr([v.Not() for v in uniq]).OnlyEnforceIf(bvar.Not())
                both_vars.append(bvar)
        model.Add(sum(both_vars) <= t - 1)
        count_constraints += 1

    print(f"n={n}, t={t}, m={m}: {len(orbs)} orbit vars, {count_constraints} row-tuple constraints, target>={target}", flush=True)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 2
    status = solver.Solve(model)
    print(f"Status: {solver.StatusName(status)}, time={solver.WallTime():.2f}s", flush=True)
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        val = int(round(solver.ObjectiveValue()))
        print(f"FOUND! ones = {val}")
        M = [[solver.Value(cell_var[r][c]) for c in range(n)] for r in range(n)]
        with open(f"/tmp/cpsat_blk_{n}_{t}_{m}_{val}.txt", "w") as f:
            for row in M:
                f.write("".join(map(str, row)) + "\n")

if __name__ == "__main__":
    n, t, m, target = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    tl = float(sys.argv[5]) if len(sys.argv) > 5 else 20.0
    solve_block_cpsat(n, t, m, target, tl)
