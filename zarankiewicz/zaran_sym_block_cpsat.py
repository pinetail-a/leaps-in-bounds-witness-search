import sys, time
from itertools import combinations
from ortools.sat.python import cp_model

def build_sym_orbits(n, m):
    b = n // m
    r0 = b * m
    orbs = []
    # Diagonal blocks (bi == bj): symmetric circulant has (m // 2) + 1 orbits
    for bi in range(b):
        for s in range(m // 2 + 1):
            cells = set()
            for k in range(m):
                r, c = bi * m + k, bi * m + (k + s) % m
                cells.add((r, c))
                cells.add((c, r))
            orbs.append(sorted(cells))
    # Off-diagonal blocks (bi < bj): each shift s paired with its transpose
    for bi in range(b):
        for bj in range(bi + 1, b):
            for s in range(m):
                cells = set()
                for k in range(m):
                    r, c = bi * m + k, bj * m + (k + s) % m
                    cells.add((r, c))
                    cells.add((c, r))
                orbs.append(sorted(cells))
    # Border blocks (bi < b, j >= r0) paired with (j, bi*m + k)
    for bi in range(b):
        for j in range(r0, n):
            cells = set()
            for k in range(m):
                r, c = bi * m + k, j
                cells.add((r, c))
                cells.add((c, r))
            orbs.append(sorted(cells))
    # Corner (i, j >= r0, i <= j)
    for i in range(r0, n):
        for j in range(i, n):
            if i == j:
                orbs.append([(i, i)])
            else:
                orbs.append([(i, j), (j, i)])
    return orbs

def solve_sym_block_cpsat(n, t, m, target, time_limit=15.0):
    orbs = build_sym_orbits(n, m)
    model = cp_model.CpModel()
    y = [model.NewBoolVar(f"y_{i}") for i in range(len(orbs))]
    cell_var = [[None]*n for _ in range(n)]
    for oi, cells in enumerate(orbs):
        for r, c in cells:
            cell_var[r][c] = y[oi]

    total_ones = sum(len(orbs[oi]) * y[oi] for oi in range(len(orbs)))
    model.Add(total_ones >= target)
    model.Maximize(total_ones)

    b = n // m
    r0 = b * m
    count_constraints = 0
    for chosen in combinations(range(n), t):
        core_rows = [r for r in chosen if r < r0]
        if core_rows and (core_rows[0] % m != 0):
            continue
        both_vars = []
        for c in range(n):
            vs = [cell_var[r][c] for r in chosen]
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

    print(f"SYM n={n}, t={t}, m={m}: {len(orbs)} orbit vars, {count_constraints} constraints, target>={target}", flush=True)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 2
    status = solver.Solve(model)
    print(f"Status: {solver.StatusName(status)}, time={solver.WallTime():.2f}s", flush=True)
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        val = int(round(solver.ObjectiveValue()))
        print(f"FOUND! ones = {val}")
        M = [[solver.Value(cell_var[r][c]) for c in range(n)] for r in range(n)]
        with open(f"/tmp/cpsat_symblk_{n}_{t}_{m}_{val}.txt", "w") as f:
            for row in M:
                f.write("".join(map(str, row)) + "\n")

if __name__ == "__main__":
    n, t, m, target = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    tl = float(sys.argv[5]) if len(sys.argv) > 5 else 15.0
    solve_sym_block_cpsat(n, t, m, target, tl)
