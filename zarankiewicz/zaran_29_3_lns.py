import sys, time, random
from ortools.sat.python import cp_model

def load_txt(path):
    with open(path) as f:
        rows = [list(map(int, line.strip())) for line in f if line.strip()]
    return rows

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

def solve_lns(M, t, free_rows, free_cols, time_limit=3.0, randomize_ties=True):
    n = len(M)
    free_set = set()
    for r in free_rows:
        for c in range(n):
            free_set.add((r, c))
    for c in free_cols:
        for r in range(n):
            free_set.add((r, c))

    model = cp_model.CpModel()
    X = {(r, c): model.NewBoolVar(f"x_{r}_{c}") for (r, c) in free_set}

    def get_var(r, c):
        return X[(r, c)] if (r, c) in X else M[r][c]

    upper_masks = []
    for r in range(n):
        m = 0
        for c in range(n):
            if (r, c) in X or M[r][c] == 1:
                m |= (1 << c)
        upper_masks.append(m)

    def enum_row_tuples(start, depth, mask, chosen):
        if mask.bit_count() < t:
            return
        if depth == t:
            cols = [c for c in range(n) if (mask >> c) & 1]
            if not any((r, c) in X for r in chosen for c in cols):
                return
            both_vars = []
            fixed_ones = 0
            for c in cols:
                vs = [get_var(r, c) for r in chosen]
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
    total_free = sum(X.values())
    model.Add(total_free >= cur_free_sum)

    if randomize_ties:
        # Primary: maximize total_free (weight 100), Secondary: random tie-breaking to walk plateau
        # Prefer flipping 0->1 or moving 1s out of dense rows/cols
        obj_terms = [1000 * X[(r, c)] for (r, c) in free_set]
        for (r, c) in free_set:
            if M[r][c] == 0:
                obj_terms.append(random.randint(1, 5) * X[(r, c)])
        model.Maximize(sum(obj_terms))
    else:
        model.Maximize(total_free)

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 2
    status = solver.Solve(model)
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        M_new = [row[:] for row in M]
        changed = 0
        new_free_sum = 0
        for (r, c), var in X.items():
            val = solver.Value(var)
            new_free_sum += val
            if val != M[r][c]:
                changed += 1
            M_new[r][c] = val
        return M_new, new_free_sum - cur_free_sum, changed
    return None, 0, 0

if __name__ == "__main__":
    M = load_txt("/tmp/init_29_3.txt")
    n = len(M)
    t = 3
    best_val = sum(sum(r) for r in M)
    print(f"Loaded 29-3: val={best_val}, valid={verify_ktt(M, t)}", flush=True)
    t0 = time.time()
    it = 0
    while time.time() - t0 < 45.0:
        it += 1
        row_sums = [(sum(M[r]), r) for r in range(n)]
        col_sums = [(sum(M[r][c] for r in range(n)), c) for c in range(n)]
        row_sums.sort()
        col_sums.sort()
        # Pick 1-2 low-degree rows/cols + 1-2 random rows/cols
        fr = set([r for _, r in row_sums[:random.randint(1, 2)]])
        while len(fr) < 3:
            fr.add(random.randrange(n))
        fc = set([c for _, c in col_sums[:random.randint(1, 2)]])
        while len(fc) < 3:
            fc.add(random.randrange(n))
        M_new, gain, changed = solve_lns(M, t, fr, fc, time_limit=2.5, randomize_ties=True)
        if M_new is not None and (gain > 0 or changed >= 4):
            assert verify_ktt(M_new, t), "INVALID!"
            M = M_new
            best_val += gain
            if gain > 0:
                print(f"[t={time.time()-t0:.1f}s, it={it}] IMPROVED! +{gain} -> {best_val} (changed={changed})", flush=True)
                with open(f"/tmp/best_29_3_{best_val}.txt", "w") as f:
                    for row in M:
                        f.write("".join(map(str, row)) + "\n")
            elif it % 5 == 0:
                print(f"[t={time.time()-t0:.1f}s, it={it}] plateau walk (changed={changed}), val={best_val}", flush=True)
    print(f"Done. Final best = {best_val}")
