import sys
import time
from ortools.sat.python import cp_model


def solve_block_circ_t2(b, m, target_weight, time_limit=15.0, symmetric=False):
    n = b * m
    # Need m * sum(B) >= target_weight
    min_sum = (target_weight + m - 1) // m
    print(f"=== Block-circulant t=2: n={n} ({b}x{b} blocks of {m}x{m}), target_w>={target_weight} (min_sum={min_sum}), sym={symmetric} ===", flush=True)

    model = cp_model.CpModel()
    # x[i][j][k] = entry (0, k) of block (i, j), so entry (r, c) of block (i, j) is x[i][j][(c - r) % m]
    x = [[[model.NewBoolVar(f"x_{i}_{j}_{k}") for k in range(m)] for j in range(b)] for i in range(b)]

    if symmetric:
        # Enforce B[i][j] = B[j][i]^T => x[i][j][k] == x[j][i][(-k) % m]
        for i in range(b):
            for j in range(i, b):
                for k in range(m):
                    k2 = (-k) % m
                    if i == j and k >= k2:
                        continue
                    model.Add(x[i][j][k] == x[j][i][k2])

    # Pairwise row intersection <= 1:
    # Row (i, 0) and Row (i2, s): in column block j, col c has (0, c) -> x[i][j][c] and (s, c) -> x[i2][j][(c - s) % m]
    for i in range(b):
        for i2 in range(i, b):
            s_start = 1 if i == i2 else 0
            s_end = (m // 2 + 1) if i == i2 else m
            for s in range(s_start, s_end):
                and_vars = []
                for j in range(b):
                    for c in range(m):
                        v1 = x[i][j][c]
                        v2 = x[i2][j][(c - s) % m]
                        if v1 == v2:
                            and_vars.append(v1)
                        else:
                            y = model.NewBoolVar("")
                            model.Add(v1 + v2 - 1 <= y)
                            and_vars.append(y)
                model.Add(sum(and_vars) <= 1)

    tot = sum(x[i][j][k] for i in range(b) for j in range(b) for k in range(m))
    model.Add(tot >= min_sum)
    model.Maximize(tot)

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 2
    t0 = time.time()
    status = solver.Solve(model)
    el = time.time() - t0
    sname = solver.StatusName(status)
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        s_val = sum(solver.Value(x[i][j][k]) for i in range(b) for j in range(b) for k in range(m))
        w = s_val * m
        print(f"  *** FOUND! status={sname} in {el:.2f}s | sum={s_val} -> weight={w} (target={target_weight})!", flush=True)
        # Reconstruct full n x n matrix and verify!
        M = [[0] * n for _ in range(n)]
        for i in range(b):
            for j in range(b):
                for r in range(m):
                    for c in range(m):
                        M[i * m + r][j * m + c] = solver.Value(x[i][j][(c - r) % m])
        # Verify K_{2,2}-free
        masks = [sum(M[r][c] << c for c in range(n)) for r in range(n)]
        for r1 in range(n):
            for r2 in range(r1 + 1, n):
                assert (masks[r1] & masks[r2]).bit_count() <= 1, "Verification FAILED!"
        out_path = f"block_circ_{n}_2_{w}.txt"
        with open(out_path, "w") as f:
            for row in M:
                f.write("".join("1" if v else "0" for v in row) + "\n")
        print(f"  Verified & saved to {out_path}!", flush=True)
        return w
    else:
        print(f"  status={sname} in {el:.2f}s (no solution >= {min_sum})", flush=True)
        return 0


if __name__ == "__main__":
    cases = [
        (3, 11, 196, 12.0, False),  # z(33;2) > 195
        (3, 11, 196, 8.0, True),
        (5, 7, 214, 15.0, False),   # z(35;2) > 213
        (4, 9, 222, 15.0, False),   # z(36;2) > 221
        (2, 19, 239, 10.0, False),  # z(38;2) > 238
        (4, 10, 258, 15.0, False),  # z(40;2) > 257
    ]
    for b, m, tw, tl, sym in cases:
        solve_block_circ_t2(b, m, tw, tl, sym)
