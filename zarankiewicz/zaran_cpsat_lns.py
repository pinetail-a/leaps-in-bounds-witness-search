import sys, time, random, yaml
from itertools import combinations
from ortools.sat.python import cp_model

def load_matrix_yml(path):
    d = yaml.safe_load(open(path))
    rows = [list(map(int, line.strip())) for line in d["witness"]["data"].strip().splitlines() if line.strip()]
    return rows, d["value"]

def verify_ktt(M, t):
    n = len(M)
    row_masks = [sum((1 << c) for c in range(n) if M[r][c]) for r in range(n)]
    def dfs(start, depth, mask):
        if mask.bit_count() < t:
            return True
        if depth == t:
            return False
        for r in range(start, n - (t - depth) + 1):
            if not dfs(r + 1, depth + 1, mask & row_masks[r]):
                return False
        return True
    return dfs(0, 0, (1 << n) - 1)

def solve_lns(M, t, free_rows, free_cols, time_limit=2.0):
    n = len(M)
    free_set = set()
    for r in free_rows:
        for c in range(n):
            free_set.add((r, c))
    for c in free_cols:
        for r in range(n):
            free_set.add((r, c))

    model = cp_model.CpModel()
    X = {}
    for (r, c) in free_set:
        X[(r, c)] = model.NewBoolVar(f"x_{r}_{c}")

    def get_var(r, c):
        return X[(r, c)] if (r, c) in X else M[r][c]

    if t == 2:
        # For every pair of rows r1 < r2 and pair of cols c1 < c2 (at least one free)
        for r1 in range(n):
            for r2 in range(r1 + 1, n):
                if r1 not in free_rows and r2 not in free_rows and not free_cols:
                    continue
                # Find cols where both could be 1
                cand_c = []
                for c in range(n):
                    v1 = get_var(r1, c)
                    v2 = get_var(r2, c)
                    if (isinstance(v1, int) and v1 == 0) or (isinstance(v2, int) and v2 == 0):
                        continue
                    cand_c.append(c)
                if len(cand_c) < 2:
                    continue
                # If neither row is free, only free_cols can vary
                # Actually sum_{c in cand_c} (v1 AND v2) <= 1!
                both_vars = []
                fixed_ones = 0
                for c in cand_c:
                    v1, v2 = get_var(r1, c), get_var(r2, c)
                    if isinstance(v1, int) and isinstance(v2, int):
                        fixed_ones += 1
                    elif isinstance(v1, int):
                        both_vars.append(v2)
                    elif isinstance(v2, int):
                        both_vars.append(v1)
                    else:
                        b = model.NewBoolVar(f"b_{r1}_{r2}_{c}")
                        model.AddBoolAnd([v1, v2]).OnlyEnforceIf(b)
                        model.AddBoolOr([v1.Not(), v2.Not()]).OnlyEnforceIf(b.Not())
                        both_vars.append(b)
                if fixed_ones + len(both_vars) >= 2:
                    model.Add(sum(both_vars) + fixed_ones <= 1)
    else:
        # General t >= 3:
        # First precompute fixed row masks (treating free cells as 1)
        upper_masks = []
        for r in range(n):
            m = 0
            for c in range(n):
                if (r, c) in X or M[r][c] == 1:
                    m |= (1 << c)
            upper_masks.append(m)

        # Enumerate t-tuples of rows whose upper_mask intersection has >= t bits
        # and at least one cell in the intersection is free
        def enum_row_tuples(start, depth, mask, chosen):
            if mask.bit_count() < t:
                return
            if depth == t:
                # Check if any cell in (chosen x cols_in_mask) is free
                cols = [c for c in range(n) if (mask >> c) & 1]
                has_free = any((r, c) in X for r in chosen for c in cols)
                if not has_free:
                    return
                # For each col c in cols, create b_c = AND_{r in chosen} get_var(r, c)
                both_vars = []
                fixed_ones = 0
                for c in cols:
                    vs = [get_var(r, c) for r in chosen]
                    # none is 0 because of upper_masks
                    free_vs = [v for v in vs if not isinstance(v, int)]
                    if not free_vs:
                        fixed_ones += 1
                    elif len(free_vs) == 1:
                        both_vars.append(free_vs[0])
                    else:
                        b = model.NewBoolVar(f"b_{'_'.join(map(str,chosen))}_{c}")
                        model.AddBoolAnd(free_vs).OnlyEnforceIf(b)
                        model.AddBoolOr([v.Not() for v in free_vs]).OnlyEnforceIf(b.Not())
                        both_vars.append(b)
                if fixed_ones + len(both_vars) >= t:
                    model.Add(sum(both_vars) + fixed_ones <= t - 1)
                return
            for r in range(start, n - (t - depth) + 1):
                chosen.append(r)
                enum_row_tuples(r + 1, depth + 1, mask & upper_masks[r], chosen)
                chosen.pop()

        enum_row_tuples(0, 0, (1 << n) - 1, [])

    cur_free_sum = sum(M[r][c] for (r, c) in free_set)
    model.Maximize(sum(X.values()))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 2
    status = solver.Solve(model)
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        new_free_sum = int(round(solver.ObjectiveValue()))
        if new_free_sum > cur_free_sum:
            M_new = [row[:] for row in M]
            for (r, c), var in X.items():
                M_new[r][c] = solver.Value(var)
            return M_new, new_free_sum - cur_free_sum
    return None, 0

if __name__ == "__main__":
    yml_path = sys.argv[1]
    t = int(sys.argv[2])
    total_sec = float(sys.argv[3])
    M, best_val = load_matrix_yml(yml_path)
    n = len(M)
    print(f"Loaded {yml_path}: n={n}, t={t}, val={best_val}, valid={verify_ktt(M, t)}")
    t0 = time.time()
    it = 0
    while time.time() - t0 < total_sec:
        it += 1
        # Randomly unfreeze k_r rows and k_c cols
        if t == 2:
            kr = random.randint(2, 4)
            kc = random.randint(2, 4)
        elif t == 3:
            kr = random.randint(2, 3)
            kc = random.randint(1, 2)
        else:
            kr = random.randint(1, 2)
            kc = random.randint(1, 2)
        fr = set(random.sample(range(n), kr))
        fc = set(random.sample(range(n), kc))
        M_new, gain = solve_lns(M, t, fr, fc, time_limit=1.5)
        if gain > 0:
            assert verify_ktt(M_new, t), "INVALID!"
            M = M_new
            best_val += gain
            print(f"[t={time.time()-t0:.1f}s, it={it}] IMPROVED! +{gain} -> {best_val}", flush=True)
            with open(f"/tmp/cpsat_best_{n}_{t}_{best_val}.txt", "w") as f:
                for row in M:
                    f.write("".join(map(str, row)) + "\n")
    print(f"Done. Final best = {best_val}")
