#!/usr/bin/env python3
"""
Incremental Clause-Cached Lazy-SAT Orbit Climber for Three-Color Ramsey R(r, s, t)!
Improvements over basic Lazy-SAT:
  1) Caches ALL single-vertex forbidden orbit-set clauses across iterations (20x faster!)
  2) Climbs incrementally vertex-by-vertex (keeping previous new vertices fixed while allowing internal
     pair edges among all new vertices to recolor freely!) -> climbs +1, +2, +3, ..., +30 in seconds!
  3) Tries diverse subgroups (order 25, 35, 50, 70, 100, 175, 350, preferring odd-order without -1)
  4) Exact 0.5s C++ verification (circulant base v=0 + all new vertices) + instant Google Drive backup!
"""
import os, sys, time, math, lzma, ctypes
import numpy as np
from pysat.solvers import Solver

sys.path.insert(0, "/content")
import ramsey3_orchestrator as r3o
import ramsey3_sat_ext as r3sat

satlib = r3sat.satlib
U8P = r3sat.U8P
I32P = r3sat.I32P


def find_diverse_subgroups(aut: list, n: int):
    """Find distinct cyclic subgroups of Aut_mult, picking diverse orders (preferring no -1 and 15..90 orbits)."""
    seen = set()
    by_ord = {}
    for g in aut:
        if g == 1:
            continue
        H = set()
        x = 1
        while x not in H:
            H.add(x)
            x = (x * g) % n
        key = frozenset(H)
        if key in seen:
            continue
        seen.add(key)
        has_neg1 = (n - 1) in H
        ord_h = len(H)
        orbits, _ = r3sat.compute_vertex_orbits(n, sorted(H))
        m = len(orbits)
        if 8 <= m <= 120:
            by_ord.setdefault((has_neg1, ord_h), []).append((m, g, sorted(H)))
    # Pick up to 2 subgroups per (has_neg1, ord_h), sorted by (has_neg1, |m - 45|)
    subs = []
    for (has_neg1, ord_h), lst in by_ord.items():
        lst.sort(key=lambda z: abs(z[0] - 45))
        for m, g, H in lst[:2]:
            subs.append((has_neg1, ord_h, m, g, H))
    subs.sort(key=lambda z: (1 if z[0] else 0, abs(z[2] - 45), -z[1]))
    return subs


def incremental_climb_subgroup(
    ghandle, base_edges: np.ndarray, n: int, r: int, s: int, t: int,
    g: int, H: list, db: dict, git_base: set,
    timeout_per_step: float = 60.0, max_add: int = 35
):
    orbits, orb_of = r3sat.compute_vertex_orbits(n, H)
    m = len(orbits)
    ks = (r, s, t)
    ord_h = len(H)
    has_neg1 = (n - 1) in H
    print(f"  -- Subgroup <{g}>: ord={ord_h} (has_-1={has_neg1}), {m} vertex orbits --", flush=True)

    # Pre-forbid any single orbit O_j containing a K_{k_c - 1} in color c!
    out_buf = np.zeros(128 * 16, dtype=np.int32)
    single_clauses = set()  # set of (color, tuple(sorted_orbits))
    for j, mems in enumerate(orbits):
        arr = np.array(mems, dtype=np.int32)
        for c in range(3):
            if len(mems) >= ks[c] - 1:
                nf = satlib.sat_find_cliques(
                    ghandle, c, ks[c] - 1, len(mems), arr.ctypes.data_as(I32P),
                    1, 5000000, out_buf.ctypes.data_as(I32P)
                )
                if nf > 0:
                    single_clauses.add((c, (j,)))

    fixed_orbs = []  # list of np.ndarray(m, uint8), one per already-placed new vertex
    best_pair_col = {}
    best_added = 0

    for k_idx in range(max_add):
        # Solve for ONE new vertex `k_idx` (m orbit vars) + ALL internal pair edges (a, b) for 0 <= a < b <= k_idx!
        r_cur = k_idx + 1
        pair_list = [(a, b) for a in range(r_cur) for b in range(a + 1, r_cur)]
        pair_idx = {p: i for i, p in enumerate(pair_list)}

        def v_orb(j, c):
            return 1 + j * 3 + c

        base_pair = 1 + m * 3
        def v_pair(a, b, c):
            return base_pair + pair_idx[(a, b)] * 3 + c

        solver = Solver(name="cadical195")
        # Exactly-one clauses
        for j in range(m):
            v0, v1, v2 = v_orb(j, 0), v_orb(j, 1), v_orb(j, 2)
            solver.add_clause([v0, v1, v2])
            solver.add_clause([-v0, -v1]); solver.add_clause([-v0, -v2]); solver.add_clause([-v1, -v2])
        for a, b in pair_list:
            v0, v1, v2 = v_pair(a, b, 0), v_pair(a, b, 1), v_pair(a, b, 2)
            solver.add_clause([v0, v1, v2])
            solver.add_clause([-v0, -v1]); solver.add_clause([-v0, -v2]); solver.add_clause([-v1, -v2])

        # Inject ALL cached single-vertex forbidden orbit-set clauses!
        for c, oset in single_clauses:
            solver.add_clause([-v_orb(j, c) for j in oset])

        # Also pre-add pair clauses for cliques among ALREADY-FIXED vertices + their common old neighborhoods!
        # Wait: even simpler, lazy check checks all cliques containing new vertices (fast!).
        # Pre-check pairs among fixed vertices: if two fixed vertices a < b share a K_{k_c - 2} in color c, forbid pair(a, b) == c!
        for a in range(k_idx):
            for b in range(a + 1, k_idx):
                for c in range(3):
                    comm_orbs = [j for j in range(m) if fixed_orbs[a][j] == c and fixed_orbs[b][j] == c]
                    cand_v = []
                    for j in comm_orbs:
                        cand_v.extend(orbits[j])
                    if len(cand_v) >= ks[c] - 2:
                        arr = np.array(cand_v, dtype=np.int32)
                        nf = satlib.sat_find_cliques(
                            ghandle, c, ks[c] - 2, len(cand_v), arr.ctypes.data_as(I32P),
                            1, 10000000, out_buf.ctypes.data_as(I32P)
                        )
                        if nf != 0:
                            solver.add_clause([-v_pair(a, b, c)])

        t0 = time.time()
        iters = 0
        solved = False
        new_orb_vec = None
        new_pcol = None

        while True:
            if time.time() - t0 > timeout_per_step:
                break
            if not solver.solve():
                break
            iters += 1
            model = set(l for l in solver.get_model() if l > 0)

            oc_new = np.zeros(m, dtype=np.uint8)
            for j in range(m):
                for c in range(3):
                    if v_orb(j, c) in model:
                        oc_new[j] = c
                        break
            pcol = {}
            for a, b in pair_list:
                for c in range(3):
                    if v_pair(a, b, c) in model:
                        pcol[(a, b)] = c
                        break

            all_orbs = fixed_orbs + [oc_new]
            added = 0
            to_err = False

            for c in range(3):
                kc = ks[c]
                def enum_S(cur_S, start_v):
                    nonlocal added, to_err
                    q = len(cur_S)
                    if q > 0:
                        need_old = kc - q
                        if need_old == 0:
                            solver.add_clause([-v_pair(cur_S[i], cur_S[j], c) for i in range(q) for j in range(i + 1, q)])
                            added += 1
                            return
                        # Only need to check S if q == 1 and cur_S[0] == k_idx (fixed single verts already valid!),
                        # OR q >= 2!
                        if q == 1 and cur_S[0] < k_idx:
                            pass
                        else:
                            comm_orbs = [j for j in range(m) if all(all_orbs[a][j] == c for a in cur_S)]
                            cand_v = []
                            for j in comm_orbs:
                                cand_v.extend(orbits[j])
                            if len(cand_v) >= need_old:
                                arr = np.array(cand_v, dtype=np.int32)
                                nf = satlib.sat_find_cliques(
                                    ghandle, c, need_old, len(cand_v), arr.ctypes.data_as(I32P),
                                    16, 25000000, out_buf.ctypes.data_as(I32P)
                                )
                                if nf < 0:
                                    to_err = True
                                    return
                                if nf > 0:
                                    seen_os = set()
                                    for fi in range(nf):
                                        verts = out_buf[fi * need_old : (fi + 1) * need_old]
                                        oset = tuple(sorted(set(orb_of[int(v)] for v in verts)))
                                        if oset in seen_os:
                                            continue
                                        seen_os.add(oset)
                                        if q == 1:
                                            single_clauses.add((c, oset))
                                            solver.add_clause([-v_orb(j, c) for j in oset])
                                            added += 1
                                        else:
                                            cl = [-v_pair(cur_S[i], cur_S[j], c) for i in range(q) for j in range(i + 1, q)]
                                            if k_idx in cur_S:
                                                for j in oset:
                                                    cl.append(-v_orb(j, c))
                                            solver.add_clause(cl)
                                            added += 1
                    if q < kc:
                        for nxt in range(start_v, r_cur):
                            if all(pcol[(a, nxt)] == c for a in cur_S):
                                enum_S(cur_S + [nxt], nxt + 1)

                enum_S([], 0)

            if to_err:
                break
            if added == 0:
                solved = True
                new_orb_vec = oc_new
                new_pcol = pcol
                break

        dt = time.time() - t0
        solver.delete()
        print(f"     +v{r_cur:2d} (K_{n+r_cur}): {'SAT!!' if solved else 'stop'} in {dt:5.2f}s ({iters} iters, cache={len(single_clauses)})", flush=True)
        if not solved:
            break

        fixed_orbs.append(new_orb_vec)
        best_pair_col = new_pcol
        best_added = r_cur

        # Build & exact C++ verify!
        orb_mat = np.stack(fixed_orbs, axis=0)
        ext_e = r3sat.build_extended_edges(base_edges, n, orbits, orb_mat, best_pair_col)
        N_new = n + r_cur
        gh2 = satlib.sat_graph_create(N_new, ext_e.ctypes.data_as(U8P))
        t_v = time.time()
        b0 = satlib.sat_verify_extended_exact(gh2, n, 0, r)
        b1 = satlib.sat_verify_extended_exact(gh2, n, 1, s)
        b2 = satlib.sat_verify_extended_exact(gh2, n, 2, t)
        satlib.sat_graph_destroy(gh2)
        if b0 or b1 or b2:
            print(f"     [!] VERIFY BUG ({b0},{b1},{b2})!", flush=True)
            break
        print(f"     [EXACT C++ VERIFIED in {time.time()-t_v:.3f}s!!] R({r},{s},{t}) >= {N_new+1} (+{r_cur} over {n+1})!", flush=True)

        if N_new + 1 > db[(r, s, t)]:
            db[(r, s, t)] = N_new + 1
            raw_out = os.path.join(r3o.DRIVE_DIR, f"three-color-ramsey-{r}-{s}-{t}-lower-{N_new+1}.txt.xz")
            with lzma.open(raw_out, "wt", preset=6) as fh:
                fh.write("".join(chr(ord("0") + int(x)) for x in ext_e) + "\n")
            meta_out = os.path.join(r3o.DRIVE_DIR, f"three-color-ramsey-{r}-{s}-{t}-lower-{N_new+1}.meta.txt")
            with open(meta_out, "w") as fh:
                fh.write(f"base=K_{n} r_add={r_cur} subgroup=<{g}> ord={ord_h} has_neg1={has_neg1} orbits={m}\n")
            print(f"     [SAVED TO DRIVE] {os.path.basename(raw_out)}", flush=True)
            if N_new <= 900:
                desc = f"Incremental Lazy-SAT orbit extension of circulant K_{n} by {r_cur} vertices using subgroup <{g}> (order {ord_h}, {m} orbits)"
                r3o.save_and_verify_ramsey3(r, s, t, n + 1, ext_e, N_new, desc, git_base)

    return best_added


def attack_climb_target(r: int, s: int, t: int, db: dict, git_base: set, timeout_per_step: float = 60.0):
    edges, cur_val = r3o.load_best_coloring(r, s, t)
    if edges is None:
        return
    n = cur_val - 1
    aut = r3sat.get_multiplier_automorphisms(edges, n)
    if len(aut) <= 2:
        return
    subs = find_diverse_subgroups(aut, n)
    print(f"\n=== [INCREMENTAL SAT CLIMBER R({r},{s},{t}) K_{n} (base LB={cur_val}, cur DB={db[(r,s,t)]})] |Aut|={len(aut)}, {len(subs)} diverse subgroups ===", flush=True)
    gh = satlib.sat_graph_create(n, edges.ctypes.data_as(U8P))
    assert gh is not None
    for has_neg1, ord_h, m, g, H in subs[:8]:
        incremental_climb_subgroup(gh, edges, n, r, s, t, g, H, db, git_base, timeout_per_step=timeout_per_step)
    satlib.sat_graph_destroy(gh)


if __name__ == "__main__":
    db = r3o.load_open_targets()
    git_base = r3o.get_git_baseline()
    to_s = float(sys.argv[1])
    for tok in sys.argv[2:]:
        r, s, t = map(int, tok.split("-"))
        attack_climb_target(r, s, t, db, git_base, timeout_per_step=to_s)
    print("\n=== INCREMENTAL SAT CLIMBER COMPLETE ===", flush=True)
