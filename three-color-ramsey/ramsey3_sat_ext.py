#!/usr/bin/env python3
"""
Lazy-SAT Multiplier-Subgroup Orbit Vertex Extension for Three-Color Ramsey R(r, s, t)!
Takes any circulant witness G on K_n with multiplier automorphism group Aut_mult(G),
enumerates subgroups H <= Aut_mult(G) (prioritizing ODD-order subgroups that omit -1!),
and uses PySAT (CaDiCaL 195 / Glucose4) + C++ Bitset MCQ clique finder (libramsey3_sat.so)
to add r = 1, 2, 3, ... new vertices with exact verification!
"""
import os, sys, time, math, ctypes, itertools
import numpy as np
from pysat.solvers import Solver

sys.path.insert(0, "/content")
import ramsey3_orchestrator as r3o

satlib = ctypes.CDLL("/content/libramsey3_sat.so")
U8P = ctypes.POINTER(ctypes.c_uint8)
I32P = ctypes.POINTER(ctypes.c_int)
satlib.sat_graph_create.argtypes = [ctypes.c_int, U8P]
satlib.sat_graph_create.restype = ctypes.c_void_p
satlib.sat_graph_destroy.argtypes = [ctypes.c_void_p]
satlib.sat_graph_destroy.restype = None
satlib.sat_find_cliques.argtypes = [
    ctypes.c_void_p, ctypes.c_int, ctypes.c_int,
    ctypes.c_int, I32P, ctypes.c_int, ctypes.c_longlong, I32P
]
satlib.sat_find_cliques.restype = ctypes.c_int
satlib.sat_verify_color_free.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_int]
satlib.sat_verify_color_free.restype = ctypes.c_int
satlib.sat_verify_extended_exact.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_int, ctypes.c_int]
satlib.sat_verify_extended_exact.restype = ctypes.c_int


def get_multiplier_automorphisms(edges: np.ndarray, n: int):
    row0 = edges[:n - 1]
    # Verify circulant
    M = r3o.edges_to_mat(edges, n)
    # Check first 10 rows
    for u in range(min(10, n)):
        for v in range(u + 1, n):
            if M[u, v] != row0[v - u - 1]:
                return []
    dc = np.empty(n, dtype=np.uint8)
    dc[0] = 3
    dc[1:] = row0
    aut = [1]
    for g in range(2, n):
        if math.gcd(g, n) != 1:
            continue
        ok = True
        for x in range(1, n):
            if dc[(g * x) % n] != dc[x]:
                ok = False
                break
        if ok:
            aut.append(g)
    return aut


def find_subgroups_prioritized(aut: list, n: int):
    """Find distinct cyclic subgroups <g> of Aut_mult, prioritizing odd-order subgroups (no -1!) of order 5..350."""
    seen = set()
    subs = []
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
        if 3 <= ord_h <= 400:
            subs.append((has_neg1, ord_h, g, sorted(H)))
    # Prioritize: no -1 first, then moderate orders (15..60 best, then higher, then lower)
    def score(item):
        has_neg1, ord_h, _, _ = item
        # Prefer odd order (no -1), and orbit count around 15..55
        n_est = n / ord_h
        dist = abs(n_est - 32.0)
        return (1 if has_neg1 else 0, dist, -ord_h)
    subs.sort(key=score)
    return subs


def compute_vertex_orbits(n: int, H: list):
    """Partition {0, ..., n-1} into orbits under x -> h*x (mod n) for h in H."""
    orb_of = [-1] * n
    orbits = []
    for v in range(n):
        if orb_of[v] != -1:
            continue
        oid = len(orbits)
        members = sorted(set((h * v) % n for h in H))
        for m in members:
            orb_of[m] = oid
        orbits.append(members)
    return orbits, orb_of


def solve_orbit_extension(
    ghandle, n: int, r: int, s: int, t: int,
    orbits: list, orb_of: list, r_add: int,
    timeout_s: float = 45.0, solver_name: str = "cadical195"
):
    """
    Lazy-SAT search for coloring edges from `r_add` new vertices to `m` orbits + internal new edges.
    Returns (sat_ok, new_orb_colors, new_pair_colors, iters, dt) or (False, ...).
    """
    m = len(orbits)
    ks = (r, s, t)
    # Map decision variables:
    # var_id(a, j, c) for a in [0..r_add-1], j in [0..m-1], c in {0,1,2} -> 1-based SAT var
    def v_orb(a, j, c):
        return 1 + (a * m + j) * 3 + c

    pair_list = [(a, b) for a in range(r_add) for b in range(a + 1, r_add)]
    pair_idx = {p: i for i, p in enumerate(pair_list)}
    base_pair = 1 + r_add * m * 3

    def v_pair(a, b, c):
        return base_pair + pair_idx[(a, b)] * 3 + c

    try:
        solver = Solver(name=solver_name)
    except Exception:
        solver = Solver(name="g4")

    # Exactly-one color clauses
    for a in range(r_add):
        for j in range(m):
            v0, v1, v2 = v_orb(a, j, 0), v_orb(a, j, 1), v_orb(a, j, 2)
            solver.add_clause([v0, v1, v2])
            solver.add_clause([-v0, -v1])
            solver.add_clause([-v0, -v2])
            solver.add_clause([-v1, -v2])
    for a, b in pair_list:
        v0, v1, v2 = v_pair(a, b, 0), v_pair(a, b, 1), v_pair(a, b, 2)
        solver.add_clause([v0, v1, v2])
        solver.add_clause([-v0, -v1])
        solver.add_clause([-v0, -v2])
        solver.add_clause([-v1, -v2])

    # Pre-forbid any SINGLE orbit O_j that ALREADY contains a K_{k_c - 1} in color c!
    out_buf = np.zeros(128 * 16, dtype=np.int32)
    for j, mems in enumerate(orbits):
        arr = np.array(mems, dtype=np.int32)
        for c in range(3):
            if len(mems) >= ks[c] - 1:
                nf = satlib.sat_find_cliques(
                    ghandle, c, ks[c] - 1, len(mems), arr.ctypes.data_as(I32P),
                    1, 5000000, out_buf.ctypes.data_as(I32P)
                )
                if nf > 0:
                    for a in range(r_add):
                        solver.add_clause([-v_orb(a, j, c)])

    # Pre-forbid cliques purely inside the new vertices (if r_add >= k_c)
    for c in range(3):
        if r_add >= ks[c]:
            for comb in itertools.combinations(range(r_add), ks[c]):
                clause = [-v_pair(comb[i], comb[j], c) for i in range(len(comb)) for j in range(i + 1, len(comb))]
                solver.add_clause(clause)

    t0 = time.time()
    iters = 0
    while True:
        if time.time() - t0 > timeout_s:
            solver.delete()
            return False, None, None, iters, time.time() - t0
        if not solver.solve():
            solver.delete()
            return False, None, None, iters, time.time() - t0
        iters += 1
        model = set(l for l in solver.get_model() if l > 0)

        # Decode assignment
        orb_col = np.zeros((r_add, m), dtype=np.uint8)
        for a in range(r_add):
            for j in range(m):
                for c in range(3):
                    if v_orb(a, j, c) in model:
                        orb_col[a, j] = c
                        break
        pair_col = {}
        for a, b in pair_list:
            for c in range(3):
                if v_pair(a, b, c) in model:
                    pair_col[(a, b)] = c
                    break

        # Check all non-empty monochromatic cliques S among new vertices!
        # Enumerate S by color c = 0, 1, 2
        added_clauses = 0
        timed_out_check = False

        for c in range(3):
            kc = ks[c]
            # Find all monochromatic cliques S in color c among [0..r_add-1] (size 1 .. kc-1)
            # Recursive DFS on new vertices
            def enum_S(cur_S, start_v):
                nonlocal added_clauses, timed_out_check
                q = len(cur_S)
                if q > 0:
                    need_old = kc - q
                    if need_old == 0:
                        # Pure new-vertex clique!
                        cl = [-v_pair(cur_S[i], cur_S[j], c) for i in range(q) for j in range(i + 1, q)]
                        solver.add_clause(cl)
                        added_clauses += 1
                        return
                    # Common old orbits connected to ALL vertices of cur_S in color c!
                    comm_orbs = [j for j in range(m) if all(orb_col[a, j] == c for a in cur_S)]
                    cand_verts = []
                    for j in comm_orbs:
                        cand_verts.extend(orbits[j])
                    if len(cand_verts) >= need_old:
                        arr = np.array(cand_verts, dtype=np.int32)
                        nf = satlib.sat_find_cliques(
                            ghandle, c, need_old, len(cand_verts), arr.ctypes.data_as(I32P),
                            16, 20000000, out_buf.ctypes.data_as(I32P)
                        )
                        if nf < 0:
                            timed_out_check = True
                            return
                        if nf > 0:
                            seen_osets = set()
                            for fi in range(nf):
                                verts = out_buf[fi * need_old : (fi + 1) * need_old]
                                oset = tuple(sorted(set(orb_of[int(v)] for v in verts)))
                                if oset in seen_osets:
                                    continue
                                seen_osets.add(oset)
                                # Add conflict clause!
                                # If q == 1, add for EVERY new vertex a (total symmetry!)
                                if q == 1:
                                    for a_all in range(r_add):
                                        solver.add_clause([-v_orb(a_all, j, c) for j in oset])
                                        added_clauses += 1
                                else:
                                    cl = [-v_pair(cur_S[i], cur_S[j], c) for i in range(q) for j in range(i + 1, q)]
                                    for a in cur_S:
                                        for j in oset:
                                            cl.append(-v_orb(a, j, c))
                                    solver.add_clause(cl)
                                    added_clauses += 1
                            # Even if we found cliques for cur_S, don't recurse deeper on cur_S unless needed
                if q < kc - 1:
                    for nxt in range(start_v, r_add):
                        if all(pair_col[(a, nxt)] == c for a in cur_S):
                            enum_S(cur_S + [nxt], nxt + 1)

            enum_S([], 0)

        if timed_out_check:
            solver.delete()
            return False, None, None, iters, time.time() - t0
        if added_clauses == 0:
            solver.delete()
            return True, orb_col, pair_col, iters, time.time() - t0


def build_extended_edges(old_edges: np.ndarray, n: int, orbits: list, orb_col: np.ndarray, pair_col: dict) -> np.ndarray:
    r_add = orb_col.shape[0]
    N_new = n + r_add
    M_old = r3o.edges_to_mat(old_edges, n)
    M = np.zeros((N_new, N_new), dtype=np.uint8)
    M[:n, :n] = M_old
    for a in range(r_add):
        va = n + a
        for j, mems in enumerate(orbits):
            c = orb_col[a, j]
            for u in mems:
                M[u, va] = M[va, u] = c
    for (a, b), c in pair_col.items():
        M[n + a, n + b] = M[n + b, n + a] = c
    return r3o.mat_to_edges(M)


def attack_sat_target(r: int, s: int, t: int, db: dict, git_base: set, timeout_per_r: float = 40.0):
    edges, cur_val = r3o.load_best_coloring(r, s, t)
    if edges is None:
        return 0
    n = cur_val - 1
    aut = get_multiplier_automorphisms(edges, n)
    if len(aut) <= 2:
        print(f"  [skip R({r},{s},{t}) K_{n}]: |Aut_mult|={len(aut)}", flush=True)
        return 0
    subs = find_subgroups_prioritized(aut, n)
    print(f"\n=== [LAZY-SAT ORBIT EXT R({r},{s},{t}) K_{n} (LB={cur_val})] |Aut|={len(aut)}, trying {min(5, len(subs))} subgroups ===", flush=True)

    gh = satlib.sat_graph_create(n, edges.ctypes.data_as(U8P))
    assert gh is not None
    best_r_add = 0
    best_edges = None
    best_info = ""

    for has_neg1, ord_h, g, H in subs[:12]:
        orbits, orb_of = compute_vertex_orbits(n, H)
        m = len(orbits)
        if m > 105:
            continue
        print(f"  -- Subgroup <{g}>: order={ord_h} (has_-1={has_neg1}), {m} vertex orbits --", flush=True)
        r_start = max(1, best_r_add + 1)
        for r_add in range(r_start, 40):
            ok, ocol, pcol, iters, dt = solve_orbit_extension(
                gh, n, r, s, t, orbits, orb_of, r_add, timeout_s=timeout_per_r
            )
            print(f"     r_add={r_add:2d} (K_{n+r_add}): {'SAT!!' if ok else 'unsat/to'} in {dt:5.2f}s ({iters} SAT iters)", flush=True)
            if ok:
                ext_e = build_extended_edges(edges, n, orbits, ocol, pcol)
                # Fast 100% EXACT C++ verification: circulant base (v=0) + ALL new vertices!
                N_new = n + r_add
                gh_new = satlib.sat_graph_create(N_new, ext_e.ctypes.data_as(U8P))
                t_v = time.time()
                bad0 = satlib.sat_verify_extended_exact(gh_new, n, 0, r)
                bad1 = satlib.sat_verify_extended_exact(gh_new, n, 1, s)
                bad2 = satlib.sat_verify_extended_exact(gh_new, n, 2, t)
                satlib.sat_graph_destroy(gh_new)
                if bad0 or bad1 or bad2:
                    print(f"     [!] C++ EXACT VERIFY FOUND CLIQUE ({bad0},{bad1},{bad2})!! Bug!", flush=True)
                    break
                print(f"     [C++ EXACT VERIFIED 0 CLIQUES in {time.time()-t_v:.3f}s!!] R({r},{s},{t}) >= {N_new + 1} (+{r_add})!", flush=True)
                best_r_add = r_add
                best_edges = ext_e
                best_info = f"Lazy-SAT orbit extension of circulant K_{n} by {r_add} vertices using multiplier subgroup <{g}> of order {ord_h} ({m} vertex orbits)"
                # Save intermediate witness to Drive immediately!
                import lzma
                raw_out = os.path.join(r3o.DRIVE_DIR, f"three-color-ramsey-{r}-{s}-{t}-lower-{N_new+1}.txt.xz")
                with lzma.open(raw_out, "wt", preset=6) as fh:
                    fh.write("".join(chr(ord("0") + int(x)) for x in ext_e) + "\n")
                print(f"     [BACKED UP TO DRIVE] {raw_out}", flush=True)
                db[(r, s, t)] = max(db[(r, s, t)], N_new + 1)
            else:
                break

    satlib.sat_graph_destroy(gh)
    if best_r_add > 0 and best_edges is not None:
        N_best = n + best_r_add
        print(f"  >>> FINAL BEST FOR R({r},{s},{t}): K_{N_best} (LB={N_best+1}, +{best_r_add}) — {best_info}", flush=True)
        if N_best <= 900:
            r3o.save_and_verify_ramsey3(r, s, t, cur_val, best_edges, N_best, best_info, git_base)
    return best_r_add


if __name__ == "__main__":
    db = r3o.load_open_targets()
    git_base = r3o.get_git_baseline()
    timeout_s = float(sys.argv[1])
    wins = []
    for tok in sys.argv[2:]:
        r, s, t = map(int, tok.split("-"))
        old = db[(r, s, t)]
        added = attack_sat_target(r, s, t, db, git_base, timeout_per_r=timeout_s)
        if db[(r, s, t)] > old:
            wins.append((r, s, t, old, db[(r, s, t)]))
    print(f"\n=== LAZY-SAT ORBIT EXTENSION COMPLETE: {len(wins)} NEW WORLD RECORDS ===", flush=True)
    for r, s, t, o, nw in wins:
        print(f"  R({r},{s},{t}): {o} -> {nw} (+{nw - o})", flush=True)
