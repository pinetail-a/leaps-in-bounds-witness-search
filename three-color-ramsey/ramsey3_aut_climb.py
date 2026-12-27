#!/usr/bin/env python3
"""
Universal Automorphism-Orbit Incremental Clause-Cached Lazy-SAT Climber!
Given ANY verified base K_{N_base} and ANY list of exact automorphism generators `gens`
(each a permutation of 0..N_base-1), computes the exact vertex orbits of <gens>,
verifies every generator preserves all edge colors of K_{N_base}, and incrementally
climbs +v1, +v2, ..., +v_k with exact C++ MCQ verification at every step!
"""
import os, sys, time, lzma, math, ctypes
import numpy as np
from pysat.solvers import Cadical195

sys.path.insert(0, "/content")
import ramsey3_orchestrator as r3o
import ramsey3_sat_ext as r3sat

I32P = ctypes.POINTER(ctypes.c_int32)
U8P = ctypes.POINTER(ctypes.c_uint8)


def load_cert_edges(r: int, s: int, t: int, cur_lb: int):
    cdir = "/content/leaps-in-bounds/certificates/three-color-ramsey"
    N = cur_lb - 1
    xz = os.path.join(cdir, f"three-color-ramsey-{r}-{s}-{t}-lower-{cur_lb}.txt.xz")
    txt = os.path.join(cdir, f"three-color-ramsey-{r}-{s}-{t}-lower-{cur_lb}.txt")
    if os.path.exists(xz):
        raw = lzma.open(xz, "rt").read()
    elif os.path.exists(txt):
        raw = open(txt).read()
    else:
        raise FileNotFoundError(xz)
    sc = "".join(ch for ch in raw if ch in "012")
    assert len(sc) == N * (N - 1) // 2
    return np.frombuffer(sc.encode("ascii"), dtype=np.uint8) - ord("0"), N


def verify_perm_exact(M: np.ndarray, perm: np.ndarray) -> bool:
    N = M.shape[0]
    for u in range(0, N, max(1, N // 25)):
        if not np.array_equal(M[perm[u]][perm], M[u]):
            return False
    for u in range(N):
        if not np.array_equal(M[perm[u]][perm], M[u]):
            return False
    return True


def compute_orbits_from_gens(N: int, gens: list):
    parent = list(range(N))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            if ra < rb:
                parent[rb] = ra
            else:
                parent[ra] = rb
    for g in gens:
        for v in range(N):
            union(v, int(g[v]))
    by_root = {}
    for v in range(N):
        by_root.setdefault(find(v), []).append(v)
    orbits = [by_root[k] for k in sorted(by_root.keys())]
    orb_id = np.empty(N, dtype=np.int32)
    for oi, orb in enumerate(orbits):
        for v in orb:
            orb_id[v] = oi
    return orbits, orb_id


def verify_new_vertices_exact(edges_full, N_base: int, N_full: int, ks):
    """Exact C++ MCQ check for all new vertices v in [N_base..N_full-1] (plus v=0)."""
    gh = r3sat.satlib.sat_graph_create(N_full, edges_full.ctypes.data_as(U8P))
    bad = False
    for c, kc in enumerate(ks):
        if r3sat.satlib.sat_verify_extended_exact(gh, N_base, c, kc) != 0:
            bad = True
            break
    r3sat.satlib.sat_graph_destroy(gh)
    return not bad


def climb_with_gens(r: int, s: int, t: int, cur_lb: int, gen_specs: list, timeout_per_v: float = 90.0, max_add: int = 25):
    edges_base, N_base = load_cert_edges(r, s, t, cur_lb)
    M_base = r3o.edges_to_mat(edges_base, N_base)
    gh_base = r3sat.satlib.sat_graph_create(N_base, edges_base.ctypes.data_as(U8P))
    ks = (r, s, t)
    best_lb = cur_lb
    out_buf = np.zeros(64 * 16, dtype=np.int32)

    print(f"\n=== [AUT-ORBIT SAT CLIMBER R({r},{s},{t}) K_{N_base} (cur={cur_lb})] ===", flush=True)
    for label, gens in gen_specs:
        ok_all = True
        for gi, g in enumerate(gens):
            if not verify_perm_exact(M_base, g):
                print(f"  [!] Generator {gi} of '{label}' is NOT an exact aut! Skipping.", flush=True)
                ok_all = False
                break
        if not ok_all:
            continue
        orbits, orb_id = compute_orbits_from_gens(N_base, gens)
        O = len(orbits)
        print(f"  -- Group '{label}': {O} vertex orbits (sizes {min(len(x) for x in orbits)}..{max(len(x) for x in orbits)}) --", flush=True)

        single_cache = set()
        for oi, orb in enumerate(orbits):
            arr = np.array(orb, dtype=np.int32)
            for c, kc in enumerate(ks):
                if len(orb) >= kc - 1:
                    nf = r3sat.satlib.sat_find_cliques(
                        gh_base, c, kc - 1, len(orb), arr.ctypes.data_as(I32P),
                        1, 5000000, out_buf.ctypes.data_as(I32P)
                    )
                    if nf > 0:
                        single_cache.add((c, (oi,)))

        fixed_cols = []
        cur_pair = {}
        for r_add in range(1, max_add + 1):
            t0 = time.time()
            solver = Cadical195()
            for oi in range(O):
                v0, v1, v2 = 3 * oi + 1, 3 * oi + 2, 3 * oi + 3
                solver.add_clause([v0, v1, v2])
                solver.add_clause([-v0, -v1]); solver.add_clause([-v0, -v2]); solver.add_clause([-v1, -v2])
            for (c, orbs_t) in single_cache:
                solver.add_clause([-(3 * oi + 1 + c) for oi in orbs_t])

            pair_base = 3 * O
            pair_var = {}
            nxt = pair_base + 1
            for a in range(r_add):
                for b in range(a + 1, r_add):
                    v0, v1, v2 = nxt, nxt + 1, nxt + 2
                    nxt += 3
                    pair_var[(a, b)] = (v0, v1, v2)
                    solver.add_clause([v0, v1, v2])
                    solver.add_clause([-v0, -v1]); solver.add_clause([-v0, -v2]); solver.add_clause([-v1, -v2])

            sat_ok = False
            iters = 0
            while True:
                if time.time() - t0 > timeout_per_v:
                    break
                if not solver.solve():
                    break
                iters += 1
                model = set(solver.get_model())
                new_col = np.empty(O, dtype=np.int32)
                for oi in range(O):
                    for c in range(3):
                        if (3 * oi + 1 + c) in model:
                            new_col[oi] = c
                            break
                all_cols = fixed_cols + [new_col]
                pair_c = {}
                for (a, b), (v0, v1, v2) in pair_var.items():
                    for c, vv in enumerate((v0, v1, v2)):
                        if vv in model:
                            pair_c[(a, b)] = c
                            break

                added = 0
                for c, kc in enumerate(ks):
                    verts = [v for oi in range(O) if new_col[oi] == c for v in orbits[oi]]
                    if len(verts) < kc - 1:
                        continue
                    arr = np.array(verts, dtype=np.int32)
                    nf = r3sat.satlib.sat_find_cliques(
                        gh_base, c, kc - 1, len(verts), arr.ctypes.data_as(I32P),
                        64, 5000000, out_buf.ctypes.data_as(I32P)
                    )
                    if nf > 0:
                        k1 = kc - 1
                        for ci_f in range(nf):
                            orbs_hit = tuple(sorted(set(int(orb_id[out_buf[ci_f * k1 + j]]) for j in range(k1))))
                            if (c, orbs_hit) not in single_cache:
                                single_cache.add((c, orbs_hit))
                            solver.add_clause([-(3 * oi + 1 + c) for oi in orbs_hit])
                            added += 1
                if added > 0:
                    continue

                for c, kc in enumerate(ks):
                    bad_S = None
                    def enum_S(S, start_idx):
                        nonlocal bad_S
                        if bad_S is not None:
                            return
                        q = len(S)
                        if q >= 2:
                            need_old = kc - q
                            if need_old == 0:
                                bad_S = (S[:], ())
                                return
                            verts = [v for oi in range(O) if all(all_cols[a][oi] == c for a in S) for v in orbits[oi]]
                            if len(verts) >= need_old:
                                arr = np.array(verts, dtype=np.int32)
                                nf = r3sat.satlib.sat_find_cliques(
                                    gh_base, c, need_old, len(verts), arr.ctypes.data_as(I32P),
                                    1, 5000000, out_buf.ctypes.data_as(I32P)
                                )
                                if nf > 0:
                                    orbs_hit = tuple(sorted(set(int(orb_id[out_buf[j]]) for j in range(need_old))))
                                    bad_S = (S[:], orbs_hit)
                                    return
                        if q < kc:
                            for nxt_a in range(start_idx, r_add):
                                if all(pair_c[(min(a, nxt_a), max(a, nxt_a))] == c for a in S):
                                    S.append(nxt_a)
                                    enum_S(S, nxt_a + 1)
                                    S.pop()
                                    if bad_S is not None:
                                        return
                    for a0 in range(r_add):
                        enum_S([a0], a0 + 1)
                        if bad_S is not None:
                            break
                    if bad_S is not None:
                        S, orbs_hit = bad_S
                        lits = []
                        for i in range(len(S)):
                            for j in range(i + 1, len(S)):
                                aa, bb = min(S[i], S[j]), max(S[i], S[j])
                                lits.append(-pair_var[(aa, bb)][c])
                        if (r_add - 1) in S:
                            for oi in orbs_hit:
                                lits.append(-(3 * oi + 1 + c))
                        solver.add_clause(list(set(lits)))
                        added += 1
                if added == 0:
                    sat_ok = True
                    fixed_cols.append(new_col)
                    cur_pair = pair_c
                    break

            dt = time.time() - t0
            solver.delete()
            if not sat_ok:
                print(f"     +v{r_add:2d} (K_{N_base+r_add}): stop in {dt:5.2f}s ({iters} iters, cache={len(single_cache)})", flush=True)
                break

            print(f"     +v{r_add:2d} (K_{N_base+r_add}): SAT!! in {dt:5.2f}s ({iters} iters, cache={len(single_cache)})", flush=True)
            N_full = N_base + r_add
            M_full = np.zeros((N_full, N_full), dtype=np.uint8)
            M_full[:N_base, :N_base] = M_base
            for a in range(r_add):
                u = N_base + a
                for oi, orb in enumerate(orbits):
                    col_v = int(fixed_cols[a][oi])
                    for v in orb:
                        M_full[u, v] = M_full[v, u] = col_v
            for (a, b), col_v in cur_pair.items():
                M_full[N_base + a, N_base + b] = M_full[N_base + b, N_base + a] = col_v
            edges_full = r3o.mat_to_edges(M_full)

            t_v = time.time()
            ok_v = verify_new_vertices_exact(edges_full, N_base, N_full, ks)
            dt_v = time.time() - t_v
            if not ok_v:
                print(f"     [!] EXACT C++ VERIFY FAILED on K_{N_full}!!", flush=True)
                fixed_cols.pop()
                break
            new_lb = N_full + 1
            print(f"     [EXACT C++ VERIFIED in {dt_v:.3f}s!!] R({r},{s},{t}) >= {new_lb} (+{new_lb-cur_lb} over {cur_lb})!", flush=True)
            if new_lb > best_lb:
                best_lb = new_lb
                raw_out = os.path.join(r3o.DRIVE_DIR, f"three-color-ramsey-{r}-{s}-{t}-lower-{new_lb}.txt.xz")
                with lzma.open(raw_out, "wt", preset=6) as fh:
                    fh.write("".join(chr(ord("0") + int(x)) for x in edges_full) + "\n")
                meta_out = os.path.join(r3o.DRIVE_DIR, f"three-color-ramsey-{r}-{s}-{t}-lower-{new_lb}.meta.txt")
                with open(meta_out, "w") as fh:
                    fh.write(f"aut_sat_climb base={N_base} add={r_add} group='{label}' orbits={O}\n")
                print(f"     [SAVED TO DRIVE] {os.path.basename(raw_out)}", flush=True)

    r3sat.satlib.sat_graph_destroy(gh_base)
    return best_lb
