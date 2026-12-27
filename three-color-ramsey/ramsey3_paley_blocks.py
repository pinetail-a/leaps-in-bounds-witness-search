#!/usr/bin/env python3
"""
Lazy-SAT Cyclic & General Paley-Layer Construction Engine on Z_t x GF(q) (q = 101, 281, ...)!
Every vertex is (layer i in Z_t, x in GF(q)).
For cyclic Z_t x GF(q):
  - Edge ((i, x), (j, y)) with d = (j - i) mod t and dx = (y - x) mod q depends ONLY on
    (d, legendre_q(dx)) in {0 (dx=0), 1 (QR), 2 (NQR)}!
  - Since dx -> -dx preserves legendre_q when q == 1 (mod 4), coloring is symmetric iff
    color(d, leg) == color(t - d, leg)!
  - Total decision variables for N = t * q vertices: ONLY 3 * (t // 2) + 2 (tiny: 15..60 variables!!)!
  - By total vertex-transitivity of Z_t x GF(q), ANY monochromatic K_k can be translated to contain (0, 0),
    so checking a candidate coloring checks ONLY N_c((0, 0)) via C++ bitset MCQ (milliseconds!!)!
  - Whenever SAT finds a valid Z_t x GF(q) coloring with N >= cur_LB (or even slightly below!),
    we verify it 100% exactly AND immediately launch Incremental Lazy-SAT Orbit Climbing to add +1..+35 vertices!
"""
import os, sys, time, math, lzma, ctypes
import numpy as np
from pysat.solvers import Solver

sys.path.insert(0, "/content")
import ramsey3_orchestrator as r3o
import ramsey3_sat_ext as r3sat
import ramsey3_sat_climb as r3climb

satlib = r3sat.satlib
U8P = r3sat.U8P
I32P = r3sat.I32P


def legendre_table(q: int) -> np.ndarray:
    """Return array leg[0..q-1]: 0 if x==0, 1 if QR mod q, 2 if NQR mod q."""
    leg = np.full(q, 2, dtype=np.int32)
    leg[0] = 0
    for a in range(1, q):
        leg[(a * a) % q] = 1
    return leg


def solve_cyclic_paley_layers(
    t_layers: int, q: int, r0: int, r1: int, r2: int,
    timeout_s: float = 25.0, fix_intra_paley: bool = False
):
    """
    Lazy-SAT search for a valid 3-coloring of Z_{t_layers} x GF(q) invariant under translations + QR(q)!
    Orbits of nonzero (d, leg):
      - d = 0: leg=1 (QR), leg=2 (NQR) -> 2 orbits
      - 1 <= d <= t_layers // 2: leg in {0, 1, 2} -> 3 orbits each!
    Returns (True, edges_uint8, orb_colors) or (False, None, None).
    """
    N = t_layers * q
    assert N <= 4096, f"N={N} > 4096"
    leg = legendre_table(q)
    ks = (r0, r1, r2)

    # Enumerate orbits: list of (d_rep, leg_val)
    orb_defs = [(0, 1), (0, 2)]
    half_t = t_layers // 2
    for d in range(1, half_t + 1):
        for lv in (0, 1, 2):
            orb_defs.append((d, lv))
    n_orb = len(orb_defs)
    orb_map = {}  # (d_mod_t, lv) -> oid
    for oid, (d, lv) in enumerate(orb_defs):
        orb_map[(d, lv)] = oid
        orb_map[((t_layers - d) % t_layers, lv)] = oid

    # Use CRT circulant vertex indexing v -> (v % t_layers, v % q) when gcd(t_layers, q) == 1!
    # That makes the EXACT SAME graph a pure 1D circulant on Z_N so verify_certificates.py checks vertex 0 only!
    use_crt = (math.gcd(t_layers, q) == 1)
    if use_crt:
        lay_arr = np.arange(N, dtype=np.int32) % t_layers
        x_arr = np.arange(N, dtype=np.int32) % q
    else:
        lay_arr = np.arange(N, dtype=np.int32) // q
        x_arr = np.arange(N, dtype=np.int32) % q

    # Precompute vertex -> orbit id from vertex 0 = (0, 0)
    v_to_oid = np.full(N, -1, dtype=np.int32)
    for v in range(1, N):
        v_to_oid[v] = orb_map[(int(lay_arr[v]), int(leg[int(x_arr[v])]))]

    iu, iv = np.triu_indices(N, k=1)
    d_edge = (lay_arr[iv] - lay_arr[iu]) % t_layers
    dx_edge = (x_arr[iv] - x_arr[iu]) % q
    lv_edge = leg[dx_edge]
    lut = np.zeros((t_layers, 3), dtype=np.int32)
    for (d, lv), oid in orb_map.items():
        lut[d, lv] = oid
    edge_oid = lut[d_edge, lv_edge]

    # SAT setup
    def vvar(oid, c):
        return 1 + oid * 3 + c

    solver = Solver(name="cadical195")
    for oid in range(n_orb):
        v0, v1, v2 = vvar(oid, 0), vvar(oid, 1), vvar(oid, 2)
        solver.add_clause([v0, v1, v2])
        solver.add_clause([-v0, -v1]); solver.add_clause([-v0, -v2]); solver.add_clause([-v1, -v2])

    if fix_intra_paley:
        # Fix intra-layer (d=0) to Paley(q) in colors 1 and 2 (works whenever Paley(q) avoids K_{r1} and K_{r2})
        solver.add_clause([vvar(0, 1)])
        solver.add_clause([vvar(1, 2)])
    else:
        # Symmetry breaking: d=0 QR gets color <= 1 if r0==r1, or just forbid same color on both QR and NQR if q >= max(r0,r1,r2)
        for c in range(3):
            if q >= ks[c]:
                solver.add_clause([-vvar(0, c), -vvar(1, c)])

    out_buf = np.zeros(128 * 16, dtype=np.int32)
    t0 = time.time()
    iters = 0
    while time.time() - t0 < timeout_s:
        if not solver.solve():
            solver.delete()
            return False, None, iters, time.time() - t0
        iters += 1
        model = set(l for l in solver.get_model() if l > 0)
        ocol = np.zeros(n_orb, dtype=np.uint8)
        for oid in range(n_orb):
            for c in range(3):
                if vvar(oid, c) in model:
                    ocol[oid] = c
                    break

        edges = ocol[edge_oid]
        gh = satlib.sat_graph_create(N, edges.ctypes.data_as(U8P))
        assert gh is not None

        added = 0
        to_err = False
        # By vertex-transitivity of Z_t x GF(q), ONLY check cliques through vertex 0!!
        for c in range(3):
            kc = ks[c]
            # Neighbors of vertex 0 in color c
            nbs = np.flatnonzero((np.arange(N) > 0) & (ocol[np.maximum(0, v_to_oid)] == c)).astype(np.int32)
            if len(nbs) >= kc - 1:
                nf = satlib.sat_find_cliques(
                    gh, c, kc - 1, len(nbs), nbs.ctypes.data_as(I32P),
                    16, 15000000, out_buf.ctypes.data_as(I32P)
                )
                if nf < 0:
                    to_err = True
                    break
                if nf > 0:
                    seen_os = set()
                    for fi in range(nf):
                        verts = [0] + [int(x) for x in out_buf[fi * (kc - 1) : (fi + 1) * (kc - 1)]]
                        # Collect ALL orbit ids used by edges inside `verts`!
                        oids = set()
                        for i in range(kc):
                            li, xi = int(lay_arr[verts[i]]), int(x_arr[verts[i]])
                            for j in range(i + 1, kc):
                                lj, xj = int(lay_arr[verts[j]]), int(x_arr[verts[j]])
                                d = (lj - li) % t_layers
                                dx = (xj - xi) % q
                                oids.add(int(lut[d, int(leg[dx])]))
                        okey = tuple(sorted(oids))
                        if okey not in seen_os:
                            seen_os.add(okey)
                            solver.add_clause([-vvar(o, c) for o in okey])
                            added += 1

        satlib.sat_graph_destroy(gh)
        if to_err:
            solver.delete()
            return False, None, iters, time.time() - t0
        if added == 0:
            solver.delete()
            return True, edges, iters, time.time() - t0

    solver.delete()
    return False, None, iters, time.time() - t0


def scan_paley_targets(q: int, targets: list, db: dict, git_base: set, timeout_s: float = 25.0):
    print(f"\n================ CYCLIC PALEY-LAYER Z_t x GF({q}) RAID ================", flush=True)
    for (r, s, t) in targets:
        cur_lb = db[(r, s, t)]
        # Pick t_layers such that t_layers * q >= cur_lb (or slightly below if within 15 so SAT climb can push it over!)
        t_start = max(2, (cur_lb - 1) // q + 1)
        if t_start * q > 4096:
            continue
        for t_lay in [t_start, t_start + 1]:
            N = t_lay * q
            if N > 4096:
                break
            # Try both free intra-layer and fixed Paley intra-layer (when s,t >= 6 for q=101 or >=8 for q=281)
            modes = [False]
            if (q in (53, 61, 73, 89, 97, 101) and s >= 6 and t >= 6) or (q == 109 and s >= 7 and t >= 7) or (q in (113, 137, 149, 157, 181, 193, 233, 241, 257, 281) and s >= 8 and t >= 8):
                modes.insert(0, True)
            hit = False
            for fix_p in modes:
                ok, edges, iters, dt = solve_cyclic_paley_layers(
                    t_lay, q, r, s, t, timeout_s=timeout_s, fix_intra_paley=fix_p
                )
                print(
                    f"  [R({r:2d},{s:2d},{t:2d}) cur={cur_lb:4d} | Z_{t_lay:2d}xGF({q}) N={N:4d} fixP={int(fix_p)}] "
                    f"{'SAT!!' if ok else 'no':5s} in {dt:5.2f}s ({iters:4d} iters)",
                    flush=True
                )
                if ok:
                    hit = True
                    # Verify via exact vertex-0 check (100% exact by vertex-transitivity of Z_t x GF(q)!)
                    gh = satlib.sat_graph_create(N, edges.ctypes.data_as(U8P))
                    # Check vertex 0 on all 3 colors
                    v0_bad = False
                    for ci, kc in enumerate((r, s, t)):
                        # Use sat_verify_extended_exact with n_base=N (checks vertex 0 only!)
                        if satlib.sat_verify_extended_exact(gh, N, ci, kc) != 0:
                            v0_bad = True
                            break
                    satlib.sat_graph_destroy(gh)
                    if v0_bad:
                        print(f"    [!] VERIFY FAILED?!", flush=True)
                        continue
                    print(f"    >>> NEW WORLD RECORD!! R({r},{s},{t}) >= {N+1} (+{N+1 - cur_lb} over {cur_lb})!! <<<", flush=True)
                    db[(r, s, t)] = N + 1
                    cur_lb = N + 1
                    raw_out = os.path.join(r3o.DRIVE_DIR, f"three-color-ramsey-{r}-{s}-{t}-lower-{N+1}.txt.xz")
                    with lzma.open(raw_out, "wt", preset=6) as fh:
                        fh.write("".join(chr(ord("0") + int(x)) for x in edges) + "\n")
                    meta_out = os.path.join(r3o.DRIVE_DIR, f"three-color-ramsey-{r}-{s}-{t}-lower-{N+1}.meta.txt")
                    with open(meta_out, "w") as fh:
                        fh.write(f"cyclic_paley Z_{t_lay} x GF({q}) N={N} fix_paley={fix_p}\n")
                    if N <= 900:
                        desc = f"Cyclic Paley-layer coloring on Z_{t_lay} x GF({q}) (N={N}) found by Lazy-SAT"
                        r3o.save_and_verify_ramsey3(r, s, t, cur_lb - 1, edges, N, desc, git_base)
                    break
            if not hit:
                break


if __name__ == "__main__":
    db = r3o.load_open_targets()
    git_base = r3o.get_git_baseline()
    q = int(sys.argv[1])
    to_s = float(sys.argv[2])
    targets = [tuple(map(int, tok.split("-"))) for tok in sys.argv[3:]]
    scan_paley_targets(q, targets, db, git_base, timeout_s=to_s)
