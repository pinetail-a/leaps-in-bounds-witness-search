from ortools.sat.python import cp_model
import itertools

def check_rect_k_st(m, n, s, t, target_ones, timeout=10.0):
    model = cp_model.CpModel()
    M = [[model.NewBoolVar(f"x_{i}_{j}") for j in range(n)] for i in range(m)]
    model.Add(sum(M[i][j] for i in range(m) for j in range(n)) >= target_ones)
    # Row/col symmetry breaking: sort row sums descending, col sums descending
    row_sums = [sum(M[i][j] for j in range(n)) for i in range(m)]
    col_sums = [sum(M[i][j] for i in range(m)) for j in range(n)]
    for i in range(m - 1):
        model.Add(row_sums[i] >= row_sums[i + 1])
    for j in range(n - 1):
        model.Add(col_sums[j] >= col_sums[j + 1])
    # No K_{s,t}: for every s-subset of rows, sum_{j} (prod_{i in S} M[i][j]) <= t - 1
    for rows in itertools.combinations(range(m), s):
        prods = []
        for j in range(n):
            p = model.NewBoolVar(f"p_{'_'.join(map(str, rows))}_{j}")
            for i in rows:
                model.AddImplication(p, M[i][j])
            model.AddBoolOr([M[i][j].Not() for i in rows] + [p])
            prods.append(p)
        model.Add(sum(prods) <= t - 1)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = timeout
    solver.parameters.num_search_workers = 2
    status = solver.Solve(model)
    return solver.StatusName(status)

print("Z(14, 10; 3, 4) >= 90:", check_rect_k_st(14, 10, 3, 4, 90, timeout=10.0))
