import random
import sys
import time
from ortools.sat.python import cp_model


def load_mat(path):
    rows = [line.strip() for line in open(path) if line.strip()]
    n = len(rows)
    return [[1 if ch == "1" else 0 for ch in r] for r in rows]


def save_mat(path, M):
    with open(path, "w") as f:
        for r in M:
            f.write("".join("1" if x else "0" for x in r) + "\n")


def verify_t2(M):
    n = len(M)
    masks = [sum(M[r][c] << c for c in range(n)) for r in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if (masks[i] & masks[j]).bit_count() >= 2:
                return False
    return True


def transpose(M):
    n = len(M)
    return [[M[r][c] for r in range(n)] for c in range(n)]


def downlift_best(M_big):
    n = len(M_big)
    rdeg = [sum(M_big[r]) for r in range(n)]
    cdeg = [sum(M_big[r][c] for r in range(n)) for c in range(n)]
    tot = sum(rdeg)
    best = (-1, 0, 0)
    for r in range(n):
        for c in range(n):
            w = tot - rdeg[r] - cdeg[c] + M_big[r][c]
            if w > best[0]:
                best = (w, r, c)
    _, br, bc = best
    res = []
    for r in range(n):
        if r == br:
            continue
        res.append([M_big[r][c] for c in range(n) if c != bc])
    return res, best[0]


def cpsat_reconstruct_rows(M, free_rows, time_limit=1.5, target_min=None, diversify_from=None):
    n = len(M)
    free_set = set(free_rows)
    fixed_rows = [r for r in range(n) if r not in free_set]
    k = len(free_rows)

    model = cp_model.CpModel()
    x = [[model.NewBoolVar(f"x_{i}_{c}") for c in range(n)] for i in range(k)]

    # 1. Intersection with every fixed row <= 1
    for r_fix in fixed_rows:
        cols = [c for c in range(n) if M[r_fix][c]]
        if len(cols) >= 2:
            for i in range(k):
                model.Add(sum(x[i][c] for c in cols) <= 1)

    # 2. Pairwise intersection among free rows <= 1
    for i in range(k):
        for j in range(i + 1, k):
            y = []
            for c in range(n):
                yc = model.NewBoolVar(f"y_{i}_{j}_{c}")
                model.Add(x[i][c] + x[j][c] - 1 <= yc)
                y.append(yc)
            model.Add(sum(y) <= 1)

    # 3. Also enforce column pairs already covered by fixed rows cannot be covered by any free row
    # (already implied by constraint 1!)

    total_free = sum(x[i][c] for i in range(k) for c in range(n))
    cur_free = sum(M[r][c] for r in free_rows for c in range(n))

    if target_min is not None:
        model.Add(total_free >= target_min)
        if diversify_from is not None:
            # Maximize Hamming distance while maintaining weight >= target_min
            ham = []
            for i, r in enumerate(free_rows):
                for c in range(n):
                    if M[r][c] == 1:
                        ham.append(1 - x[i][c])
                    else:
                        ham.append(x[i][c])
            model.Maximize(1000 * total_free + sum(ham))
        else:
            model.Maximize(total_free)
    else:
        model.Maximize(total_free)

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 2
    status = solver.Solve(model)
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        new_w = sum(solver.Value(x[i][c]) for i in range(k) for c in range(n))
        new_M = [row[:] for row in M]
        for i, r in enumerate(free_rows):
            for c in range(n):
                new_M[r][c] = solver.Value(x[i][c])
        return new_M, new_w - cur_free, (status == cp_model.OPTIMAL)
    return None, -999, False


def main():
    n = int(sys.argv[1])
    seed_path = sys.argv[2]
    out_path = sys.argv[3]
    total_time = float(sys.argv[4])
    dl_path = sys.argv[5] if len(sys.argv) > 5 else None

    M = load_mat(seed_path)
    orig_w = sum(sum(r) for r in M)
    best_w = orig_w
    best_M = [r[:] for r in M]

    if dl_path:
        M_dl, w_dl = downlift_best(load_mat(dl_path))
        print(f"Downlift from {dl_path} gave weight {w_dl} (vs orig {orig_w})", flush=True)
        if w_dl >= orig_w - 1:
            M = M_dl

    rng = random.Random(20261210 + n)
    t0 = time.time()
    it = 0
    cur_w = sum(sum(r) for r in M)
    print(f"CP-SAT LNS for z({n}; 2) > {orig_w} (start={cur_w}, time={total_time}s)", flush=True)

    while time.time() - t0 < total_time:
        it += 1
        # Alternate rows and columns via transpose
        if it % 2 == 0:
            M = transpose(M)

        k = rng.choice([5, 6, 7, 8])
        # Bias toward lower-degree rows half the time
        if rng.random() < 0.5:
            degs = sorted(range(n), key=lambda r: (sum(M[r]), rng.random()))
            free_rows = degs[:k]
        else:
            free_rows = rng.sample(range(n), k)

        cur_free = sum(sum(M[r]) for r in free_rows)
        # Try to improve or diversify at same weight
        new_M, gain, opt = cpsat_reconstruct_rows(
            M, free_rows, time_limit=1.2, target_min=cur_free, diversify_from=True
        )
        if new_M is not None:
            M = new_M
            cur_w += gain
            if cur_w > best_w:
                assert verify_t2(M)
                best_w = cur_w
                best_M = [r[:] for r in M]
                save_mat(out_path, best_M)
                print(
                    f"  [{time.time()-t0:.1f}s it={it} k={k}] *** NEW RECORD z({n}; 2) >= {best_w} (+{best_w - orig_w})!",
                    flush=True,
                )

    print(f"Done z({n}; 2) after {it} LNS iters: best={best_w} (orig={orig_w})", flush=True)


if __name__ == "__main__":
    main()
