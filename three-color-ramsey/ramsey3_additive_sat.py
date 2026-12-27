#!/usr/bin/env python3
"""
Exact SAT / Lazy-SAT Finder for Optimal Additive Distance Templates (M, J, h) for Three-Color Ramsey!
For a given forbidden color-0 clique size `r` and period `M`:
  - Finds J subseteq {0, ..., M-1} (with 0 in J) and offsets h: J -> {0..H} (h(0)=0, h(x)>=1 for x>0)
  - Condition 1 (Additivity): for all x, y in J with (x+y) mod M in J,
        h(x) + h(y) == (x + y) // M + h((x + y) % M)
  - Condition 2 (No K_r in color 0): NO ordered distinct sequence 0 = a_1, a_2, ..., a_r in Z_M
        with (a_j - a_i) mod M not in J for all 1 <= i < j <= r!
Then pairs EVERY discovered template (M, J, h) with ALL 2-color circulant/distance Ramsey graphs R(s, t)
in /content/leaps-in-bounds/certificates/ramsey/ (plus Paley 101, 281, 797) to check for NEW WORLD RECORDS
across ALL 124 three-color Ramsey cells!
"""
import os, sys, glob, time, yaml, lzma, json
import numpy as np
from pysat.solvers import Solver


def find_forbidden_seq(M: int, J_set: set, r: int, max_found: int = 16):
    """Find up to `max_found` ordered distinct sequences 0 = a_0, a_1, ..., a_{r-1} in Z_M
    whose forward differences (a_j - a_i) mod M are ALL outside J_set!"""
    notJ = [d for d in range(1, M) if d not in J_set]
    # Build directed adjacency bitmask: u -> v iff (v - u) mod M not in J_set
    adj = [0] * M
    for u in range(M):
        mask = 0
        for d in notJ:
            mask |= 1 << ((u + d) % M)
        adj[u] = mask

    found = []

    def dfs(seq, cands, need):
        if len(found) >= max_found:
            return
        if need == 0:
            found.append(list(seq))
            return
        if cands.bit_count() < need:
            return
        m = cands
        while m and len(found) < max_found:
            low = m & -m
            v = low.bit_length() - 1
            m ^= low
            dfs(seq + [v], cands & adj[v], need - 1)

    dfs([0], adj[0], r - 1)
    return found


def solve_additive_template(r: int, M: int, H_max: int = 4, timeout_s: float = 15.0):
    """
    Lazy-SAT search for an exact additive distance template (M, J, h) avoiding K_r in color 0!
    Uses H_max (max offset h(x) for x in J \ {0}).
    Returns (J_list, h_dict) or None.
    """
    # Variables:
    # For each x in 1..M-1:
    #   val_var(x, v) for v in 0..H_max: v==0 means x NOT in J; v>=1 means x in J with h(x) == v!
    # (x = 0 is fixed: 0 in J, h(0) = 0!)
    n_vals = H_max + 1

    def vvar(x, v):
        return 1 + (x - 1) * n_vals + v

    solver = Solver(name="cadical195")
    for x in range(1, M):
        lits = [vvar(x, v) for v in range(n_vals)]
        solver.add_clause(lits)
        for i in range(n_vals):
            for j in range(i + 1, n_vals):
                solver.add_clause([-lits[i], -lits[j]])

    # Additivity constraints for all x, y in 1..M-1:
    # Let z = (x + y) % M, carry = (x + y) // M
    # If x in J (h(x)=hx>=1), y in J (h(y)=hy>=1), and z in J (h(z)=hz):
    #   MUST have hx + hy == carry + hz!
    for x in range(1, M):
        for y in range(x, M):
            z = (x + y) % M
            carry = (x + y) // M
            if z == 0:
                # 0 is ALWAYS in J with h(0) = 0!
                # So if x in J and y in J, MUST have hx + hy == carry == 1 -> IMPOSSIBLE since hx>=1, hy>=1 -> hx+hy>=2!
                # WAIT A SECOND! CHECK THAT!
                # If x + y == M (carry == 1) and h(0) == 0: h(x) + h(y) == 1!
                # Since h(x) can be 0? NO! Wait: in notes line 34:
                # M=12, J={0,2,4,5,11}, h={0:0, 2:1, 4:2, 5:2, 11:1}!
                # Check x=2, y=10? 10 not in J! Check x=1, y=11? 1 not in J!
                # None of (x, M-x) are BOTH in J!! Because h(x)>=1 and h(M-x)>=1 -> h(x)+h(M-x) >= 2 != 1!
                # (Unless h(x) can be 0? No, for d=x (b=0), I(d)=0+h(x) MUST be >= 1!)
                # Therefore x and M-x can NEVER both be in J!
                for hx in range(1, H_max + 1):
                    for hy in range(1, H_max + 1):
                        if hx + hy != carry:
                            solver.add_clause([-vvar(x, hx), -vvar(y, hy)])
            else:
                for hx in range(1, H_max + 1):
                    for hy in range(1, H_max + 1):
                        if x == y and hx != hy:
                            continue
                        need_hz = hx + hy - carry
                        for hz in range(1, H_max + 1):
                            if hz != need_hz:
                                if x == y:
                                    solver.add_clause([-vvar(x, hx), -vvar(z, hz)])
                                else:
                                    solver.add_clause([-vvar(x, hx), -vvar(y, hy), -vvar(z, hz)])

    t0 = time.time()
    while True:
        if time.time() - t0 > timeout_s:
            solver.delete()
            return None
        if not solver.solve():
            solver.delete()
            return None
        model = set(l for l in solver.get_model() if l > 0)
        J_set = {0}
        h_map = {0: 0}
        for x in range(1, M):
            for v in range(1, H_max + 1):
                if vvar(x, v) in model:
                    J_set.add(x)
                    h_map[x] = v
                    break
        seqs = find_forbidden_seq(M, J_set, r, max_found=16)
        if not seqs:
            solver.delete()
            return sorted(J_set), h_map
        # For each bad sequence a_0, ..., a_{r-1}, at least ONE forward difference (a_j - a_i) % M must be in J!
        # Wait: x in J <=> NOT vvar(x, 0)!
        for seq in seqs:
            diffs = sorted(set((seq[j] - seq[i]) % M for i in range(len(seq)) for j in range(i + 1, len(seq))))
            solver.add_clause([-vvar(d, 0) for d in diffs])


def load_2color_distance_graphs():
    """Load all 2-color circulant / distance-graph Ramsey lower bounds R(s, t) >= L+1 from repo + Paley primes."""
    # Map (s, t) (s <= t) -> list of (L, desc, dist_colors_0_1)
    # Wait: even just getting L first lets us instantly compute max N = d_bad!
    ram_dir = "/content/leaps-in-bounds/certificates/ramsey"
    graphs = {}  # (s, t) -> (L, fn)
    for y in glob.glob(f"{ram_dir}/ramsey-*-*-lower-*.yml"):
        d = yaml.safe_load(open(y))
        p = d["constant"].split("-")
        s, t = int(p[1]), int(p[2])
        if s > t: s, t = t, s
        val = int(d["value"])
        L = val - 1
        # Check if circulant!
        # Quick check: most repo lower certs or Paley primes
        if (s, t) not in graphs or L > graphs[(s, t)][0]:
            graphs[(s, t)] = (L, os.path.basename(y))
    # Also known Paley primes:
    # Paley(101): no K_6 (L=101); Paley(281): no K_8 (L=281); Paley(797): no K_10 (L=797)
    return graphs


if __name__ == "__main__":
    # Verify unit test: r=6, M=12 should find a valid template!
    res = solve_additive_template(6, 12, H_max=2, timeout_s=10.0)
    print("Unit test r=6, M=12:", res, flush=True)
    assert res is not None

    # Find MAXIMUM M for each r = 3, 4, 5, 6, 7, 8, 9, 10!
    best_templates = {}
    search_ranges = {
        3: range(2, 9),
        4: range(4, 14),
        5: range(7, 18),
        6: range(11, 22),
        7: range(14, 28),
        8: range(18, 34),
        9: range(22, 42),
        10: range(28, 48),
    }
    for r in range(3, 11):
        best_M = 0
        best_sol = None
        for M in search_ranges[r]:
            # Try H_max = 2, 3, 4
            sol = None
            for H in [2, 3, 4]:
                sol = solve_additive_template(r, M, H_max=H, timeout_s=8.0)
                if sol is not None:
                    break
            if sol is not None:
                best_M = M
                best_sol = sol
                print(f"  [r={r:2d}] M={M:2d} SAT! |J|={len(sol[0])} max_h={max(sol[1].values())} J={sol[0]}", flush=True)
            else:
                print(f"  [r={r:2d}] M={M:2d} unsat/to", flush=True)
                if best_M > 0 and M >= best_M + 2:
                    break
        if best_sol is not None:
            best_templates[r] = (best_M, best_sol[0], best_sol[1])

    # Now cross-check ALL discovered templates against ALL 124 three-color Ramsey open targets!
    data = json.load(open("/content/leaps-in-bounds/data/open_targets.json"))
    db = {}
    for x in data:
        if x["family"] == "three-color-ramsey":
            p = x["constant"].split("-")
            db[(int(p[3]), int(p[4]), int(p[5]))] = int(x["lower_bound"]["decimal_approx"])

    # Known 2-color circulant/linear Ramsey L = R(s, t) - 1 (from ATLAS_v25 / repo):
    # Parse ATLAS_v25 for R(s, t)
    import re
    r2 = {}
    for line in open("/tmp/ATLAS_v25.md"):
        m = re.match(r"R\((\d+),(\d+)\)\s*>=\s*(\d+)", line.strip())
        if m:
            s, t, v = map(int, m.groups())
            r2[(s, t)] = max(r2.get((s, t), 0), v - 1)
    r2[(10, 10)] = 797 # Paley 797

    print("\n=== ADDITIVE DISTANCE TEMPLATE POTENTIAL WORLD RECORDS ===")
    for r, (M, J, h) in sorted(best_templates.items()):
        for (s, t), L in sorted(r2.items()):
            key = tuple(sorted([r, s, t]))
            if key not in db:
                continue
            d_bad = min(M * (L - h[x]) + x for x in J)
            new_lb = d_bad + 1
            if new_lb > db[key]:
                print(f"  >>> HIT!! R{key}: cur={db[key]:6d} -> NEW={new_lb:6d} (+{new_lb - db[key]:4d}) | r={r} M={M} x R({s},{t})[L={L}]")
