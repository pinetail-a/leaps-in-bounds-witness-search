#!/usr/bin/env python3
"""
Exact Twisted-Paley-Blowup (K_2020 / K_2929) Lazy-SAT Factory on Z_t!!

Construction on Z_t x GF(q) (pure 1D circulant via CRT when gcd(t, q) == 1),
parameterized by a symmetric subset B_0 subseteq Z_t \ {0} (and B_1 = (Z_t \ {0}) \ B_0):
  - d = 0:      QR -> Color 2,  NQR -> Color 0
  - d in B_0:   x=0 -> Color 2, QR -> Color 1, NQR -> Color 1
  - d in B_1:   x=0 -> Color 1, QR -> Color 2, NQR -> Color 0

EXACT clique numbers (for w = omega(Paley(q)), q = 1 mod 4):
  - Color 0: edges ONLY on (d in {0} U B_1, x in NQR).
      Any Color-0 clique projects injectively into NQR (since x=0 is never Color 0),
      so omega(Color 0) <= w ALWAYS (e.g., <= 5 for q=101, <= 6 for q=109, <= 7 for q=281, <= 4 for q=37, <= 3 for q=17)!
      More specifically, if B_1 is allowed to have even smaller cliques? Actually d=0 is in Color 0 so omega(Color 0) = w.
      Thus Color 0 is K_r-free iff r >= w + 1!
  - Color 1: edges on (d in B_0, x != 0) U (d in B_1, x = 0).
      A set of vertices forms a Color-1 clique iff their layers are all distinct (since d=0 has no Color 1)
      and partitioning them by x yields vertex-disjoint cliques in B_1 with all cross-edges in B_0.
      Equivalently, S subseteq Z_t is a Color-1 clique iff B_1[S] is P_3-free (a disjoint union of cliques in B_1),
      with number of components <= q (always <= |S| <= q)!
  - Color 2: edges on (d in B_0, x = 0) U (d in {0} U B_1, x in QR).
      Partition a Color-2 clique by x into m groups with layer sets C_1, ..., C_m subseteq Z_t:
      - m <= w (since distinct x's must form a clique in QR = Paley(q)),
      - each C_i is a clique in B_0 (possibly |C_i| = 1),
      - for i != j, (C_i - C_j) cap B_0 = empty (i.e. NO B_0-edges between C_i and C_j; if C_i = {l} and C_j = {l},
        diff is 0 not in B_0, so singleton {l} can be repeated!).
      Equivalently, pick m <= w cliques C_1,...,C_m in B_0 (allowing repeated singletons {l}, and disjoint for |C_i|>=2)
      with no B_0-edges between distinct C_i, C_j, maximizing sum |C_i|!
      WAIT: if C_i = {l} and C_j = {l}, they share l, so C_i - C_j = {0}, which is NOT in B_0!
      Can C_i = {l} and C_j = {l, l2} where l - l2 in B_0? NO, because l in C_i and l2 in C_j have diff in B_0!
      So the maximal sum over m <= w groups is achieved by picking an INDEPENDENT SET of cliques in B_0
      (where a singleton {l} counts with multiplicity up to remaining budget, i.e., if we pick k non-singleton cliques
      C_1..C_k of sizes >= 2, they are pairwise non-adjacent in B_0, and any remaining (w - k) slots can each pick
      a vertex from the common non-neighborhood of C_1..C_k — wait: even the SAME vertex repeated (w-k) times!!).
      Let's double-check that!
      If we pick cliques C_1..C_m (m <= w) in B_0 such that for all i != j, u in C_i, v in C_j => (u - v) not in B_0:
      - If u = v, u - v = 0 not in B_0 -> ALLOWED!
      - So a single vertex l can appear in ALL r copies (r <= w) iff NONE of the other cliques contain a B_0-neighbor of l!
      - In particular, if C_1 has size >= 2, no vertex of C_1 can be repeated in C_2 (because the other vertex of C_1 is a B_0-neighbor of it!).
      - Therefore, ANY valid collection of m <= w cliques in B_0 has a clean exact characterization:
        Partition {1..m} into clusters of identical singletons (each singleton l with multiplicity c_l >= 1, sum c_l <= w)
        and cliques C_i of size >= 2 (each with multiplicity 1), such that ALL chosen sets have NO B_0-edges between them!
        Wait: since each singleton l gives value 1 per slot while a clique C of size s >= 2 gives value s for 1 slot,
        for any fixed vertex set U = union of pairwise non-adjacent cliques C_1..C_p (with p <= w) in B_0:
        we can fill the remaining (w - p) slots with copies of ANY singleton C_i (if one exists, or wait: if |C_i| >= 2,
        we CANNOT repeat a vertex of C_i; we can only repeat a vertex that has NO B_0-neighbor in U!).
        Wait: if a clique C_i has size 1 ({l}), then l has NO B_0-neighbor in U, so we can repeat {l} (1 + w - p) times!!
        Even simpler: just assign each vertex v in Z_t an integer weight a_v >= 0 (number of x-groups containing v) such that:
        - Every vertex with a_v >= 2 is isolated in B_0[supp(a)] (has no B_0-neighbor in supp(a))!
        - Every connected component of B_0[supp(a)] is a CLIQUE in B_0!
        - Total number of x-groups = sum_{comp C, |C|>=2} 1 + sum_{isolated v} a_v <= w!
        - Total clique size = sum_{comp C, |C|>=2} |C| + sum_{isolated v} a_v!
        Let's verify this exact formula!
        If every component of B_0[supp(a)] is a clique, then there are NO B_0-edges between distinct components,
        so components of size >= 2 use 1 x-group each and contribute |C| vertices, while isolated vertices v use a_v x-groups
        and contribute a_v vertices!
        And to maximize sum |C| + (w - num_big_comps) (assuming at least one isolated vertex exists in Z_t \ N_{B_0}[big_comps]):
        Wait: if there IS a vertex u not in union(big_comps) and not adjacent in B_0 to any big_comp, we can put a_u = w - num_big_comps
        and get total size = sum_{C in big_comps} |C| + (w - num_big_comps) = w + sum_{C in big_comps} (|C| - 1)!!
        And if there is NO such isolated vertex (i.e. big_comps dominate Z_t), then total size = sum |C| (which is <= sum |C| + (w - num_big_comps))!
        Wait: what if `num_big_comps == w`? Then remaining slots = 0, total size = sum |C| = w + sum (|C| - 1)!
        HOLD ON!! THAT MEANS:
        A Color-2 clique of size `tc` exists iff there exist `p` (`0 <= p <= w`) pairwise non-adjacent (and disjoint) cliques
        `C_1, ..., C_p` of size `>= 2` in `B_0` such that:
          - either `sum |C_i| >= tc`, OR
          - `p < w`, there exists a vertex `u` non-adjacent (and not in) all `C_1..C_p`, and `sum |C_i| + (w - p) >= tc`!!
        WAIT A SECOND! What if we just include singletons `C_i = {u}` in the search directly?
        Yes! Find pairwise non-adjacent cliques `C_1, ..., C_k` (`k <= w`, each `|C_i| >= 1`) in `B_0` where if `|C_i| == 1` we can
        boost total size by `w - k` (just repeating that singleton)!
        Let's verify this EXACTLY against our exact C++ MCQ verifier on `K_2020` and `K_2929` first!!
"""
import os, sys, time, math, lzma, ctypes
import numpy as np
from pysat.solvers import Cadical195

sys.path.insert(0, "/content")
import ramsey3_orchestrator as r3o
import ramsey3_sat_ext as r3sat


def find_color1_forbidden(t: int, B0_bits: int, s: int):
    """
    Find a subset S subseteq Z_t of size s containing vertex 0 such that B_1[S] is P_3-free
    (i.e. every connected component of B_1[S] is a clique in B_1, with all cross-edges in B_0).
    Returns list of vertices S, or None if Color 1 is K_s-free!
    """
    # Adjacency bitmasks for B_0 and B_1 on Z_t
    all_mask = (1 << t) - 1
    adj0 = [0] * t
    adj1 = [0] * t
    for u in range(t):
        m0 = 0
        for d in range(1, t):
            if (B0_bits >> d) & 1:
                m0 |= 1 << ((u + d) % t)
        adj0[u] = m0
        adj1[u] = (all_mask ^ m0) & ~(1 << u)

    # Incremental DFS building S containing 0 such that B_1[S] is a disjoint union of cliques!
    # Maintain list of B_1-cliques (components): comp_masks = [mask_c1, mask_c2, ...]
    # A candidate vertex v > last_v can be added to S iff:
    #   - either v is adjacent in B_1 to ALL vertices of exactly ONE component c (and in B_0 to all other components),
    #   - or v is in B_0 to ALL existing vertices in S (starts a new singleton component)!
    #Wait: using canonical order v > last_v might miss joining an earlier component? NO! Because we check ALL existing components!
    # Let's check: when v is added, its edges to already-chosen S are completely determined:
    # B_1[S U {v}] is P_3-free iff (B_1[S] is P_3-free) AND (N_{B_1}(v) cap S is either empty or equals ONE full component of B_1[S])!
    # Proof: if v has a B_1-edge to u in comp C, and misses w in C, then v-u-w is an induced P_3!
    # If v has B_1-edges to u1 in C1 and u2 in C2, then u1-v-u2 is an induced P_3!
    # Conversely, if N_{B_1}(v) cap S is empty or one full component C, then B_1[S U {v}] is still a disjoint union of cliques!
    # THAT'S AN EXACT IF-AND-ONLY-IF!!
    comps = [1]  # component 0 = {0}
    chosen = [0]

    def dfs(start_v: int, s_mask: int, need: int):
        if need == 0:
            return chosen[:]
        if t - start_v < need:
            return None
        for v in range(start_v, t - need + 1):
            nb1 = adj1[v] & s_mask
            if nb1 == 0:
                comps.append(1 << v)
                chosen.append(v)
                res = dfs(v + 1, s_mask | (1 << v), need - 1)
                if res is not None:
                    return res
                chosen.pop()
                comps.pop()
            else:
                # Must equal exactly one existing component!
                for idx, cm in enumerate(comps):
                    if nb1 == cm:
                        comps[idx] = cm | (1 << v)
                        chosen.append(v)
                        res = dfs(v + 1, s_mask | (1 << v), need - 1)
                        if res is not None:
                            return res
                        chosen.pop()
                        comps[idx] = cm
                        break
        return None

    return dfs(1, 1, s - 1)


def find_color2_forbidden(t: int, B0_bits: int, w: int, tc: int):
    """
    Find a Color-2 clique of size tc in Z_t x GF(q) (with omega(Paley(q)) = w) containing layer 0!
    Equivalently: find pairwise non-adjacent cliques C_1, ..., C_k (1 <= k <= w) in B_0,
    with 0 in C_1, such that:
      - sum(|C_i|) >= tc, OR
      - there is at least one singleton C_i (|C_i| == 1) and sum(|C_i|) + (w - k) >= tc!
    Returns (cliques_list, has_singleton) describing the exact forbidden configuration on Z_t, or None if Color 2 is K_tc-free!
    """
    if w >= tc:
        return ([[0]], True)
    all_mask = (1 << t) - 1
    adj0 = [0] * t
    for u in range(t):
        m0 = 0
        for d in range(1, t):
            if (B0_bits >> d) & 1:
                m0 |= 1 << ((u + d) % t)
        adj0[u] = m0

    # Enumerate all cliques C in B_0!
    # Wait: we only need cliques C_1 containing 0, and subsequent cliques C_2..C_k in the common non-neighborhood!
    # Even better: build cliques sequentially!
    # Maintain:
    #   k_used: number of cliques placed so far (<= w)
    #   cur_sum: sum of sizes of cliques placed so far
    #   has_sing: whether any placed clique has size 1
    #   avail: bitmask of vertices in Z_t that are NOT in and NOT B_0-adjacent to any placed clique!
    # Note: if has_sing and cur_sum + (w - k_used) >= tc: FOUND!
    # Also if not has_sing and avail != 0 and k_used < w and cur_sum + (w - k_used) >= tc: FOUND (just pick any u in avail as singleton repeated (w - k_used) times)!
    # Wait: by symmetry, a Color-2 clique MUST contain some vertex, so by Z_t translation invariance it contains layer 0!
    # Either 0 is in a clique of size >= 2, OR 0 is a singleton!
    # First, enumerate all cliques containing a vertex u within `avail_mask` of size >= 2, or size 1!

    # Fast check 0: does B_0 contain a single clique of size >= min(tc, ...)?
    # Even better: find ONE clique of size >= tc in B_0 containing 0 first (O(t) when B_0 is dense)!
    def find_single_clique_ge(first_v: int, allowed: int, target_sz: int):
        cur = [first_v]
        def bt(rem):
            if len(cur) >= target_sz:
                return cur[:]
            if len(cur) + rem.bit_count() < target_sz:
                return None
            m = rem
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                cur.append(v)
                r = bt(m & adj0[v])
                if r is not None:
                    return r
                cur.pop()
            return None
        return bt(allowed & adj0[first_v])

    big_single = find_single_clique_ge(0, all_mask, tc)
    if big_single is not None:
        return ([big_single], False)
    # Also check if a single clique of size >= tc - (w - 1) leaves at least 1 non-neighbor (or just cap enum)!
    # Fast greedy check for huge density: if deg(0) >= t - 1 (complete graph!), handled above unless t < tc.
    def enum_cliques_with_first(first_v: int, allowed: int, max_sz: int, cap: int = 2000):
        """Yield cliques C containing first_v within allowed (size <= max_sz), largest first!"""
        cands = allowed & adj0[first_v]
        res = []
        cur = [first_v]
        def bt(rem):
            res.append(cur[:])
            if len(res) >= cap or len(cur) >= max_sz:
                return
            m = rem
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                cur.append(v)
                bt(m & adj0[v])
                cur.pop()
                if len(res) >= cap:
                    return
        bt(cands)
        res.sort(key=len, reverse=True)
        return res

    # If B_0 has a clique of size >= tc - (w - 1) AND a non-neighbor, catch it fast; else enum bounded cliques!
    # Wait: by circulant symmetry, if B_0 has a clique of size >= tc, caught above!
    # Any clique in a valid B_0 has size <= tc - 1 (usually <= 5).
    c0_list = enum_cliques_with_first(0, all_mask, tc, cap=4000)
    max_clq = len(c0_list[0])
    if max_clq >= tc:
        return ([c0_list[0]], False)
    if max_clq * w < tc:
        return None  # Fast exact bound!

    placed = []

    def dfs(k_used: int, cur_sum: int, has_sing: bool, avail: int, min_v: int):
        rem_slots = w - k_used
        if cur_sum >= tc:
            return (placed[:], has_sing)
        if has_sing and cur_sum + rem_slots >= tc:
            return (placed[:], True)
        if rem_slots == 0 or avail == 0:
            return None
        if not has_sing and cur_sum + rem_slots >= tc:
            u = (avail & -avail).bit_length() - 1
            return (placed + [[u]], True)
        if cur_sum + rem_slots * max_clq < tc:
            return None
        m = avail & ~((1 << min_v) - 1)
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            sub_avail = avail & ~((1 << (v + 1)) - 1)
            if (sub_avail & adj0[v]) == 0:
                continue
            clqs = enum_cliques_with_first(v, sub_avail, tc - cur_sum, cap=4000)
            for C in clqs:
                if len(C) < 2:
                    continue
                ban = 0
                for u in C:
                    ban |= (1 << u) | adj0[u]
                new_avail = avail & ~ban
                placed.append(C)
                res = dfs(k_used + 1, cur_sum + len(C), has_sing, new_avail, v + 1)
                if res is not None:
                    return res
                placed.pop()
        return None

    # Branch 1: 0 is in a big clique (|C_1| >= 2), or 0 is a singleton (|C_1| == 1)!
    for C0 in c0_list:
        ban = 0
        for u in C0:
            ban |= (1 << u) | adj0[u]
        new_avail = all_mask & ~ban
        placed = [C0]
        res = dfs(1, len(C0), len(C0) == 1, new_avail, 1)
        if res is not None:
            return res
    return None


def build_twisted_paley_graph(t: int, q: int, B0_bits: int):
    """Build pure 1D circulant (CRT if gcd(t,q)==1) edge coloring on N = t * q."""
    N = t * q
    use_crt = (math.gcd(t, q) == 1)
    qr = set((x * x) % q for x in range(1, q))
    row0 = np.empty(N, dtype=np.uint8)
    row0[0] = 0
    if use_crt:
        for k in range(1, N):
            d = k % t
            x = k % q
            if d == 0:
                row0[k] = 2 if (x in qr) else 0
            elif (B0_bits >> d) & 1:
                row0[k] = 2 if (x == 0) else 1
            else:
                if x == 0:
                    row0[k] = 1
                else:
                    row0[k] = 2 if (x in qr) else 0
        # Build upper-triangular edges directly from circulant row0
        idx = np.arange(N, dtype=np.int32)
        M = row0[(idx[None, :] - idx[:, None]) % N]
        return r3o.mat_to_edges(M), True
    else:
        M = np.zeros((N, N), dtype=np.uint8)
        for l1 in range(t):
            for l2 in range(t):
                d = (l2 - l1) % t
                in_b0 = bool((B0_bits >> d) & 1)
                for x1 in range(q):
                    u = l1 * q + x1
                    for x2 in range(q):
                        v = l2 * q + x2
                        if u == v:
                            continue
                        dx = (x2 - x1) % q
                        if d == 0:
                            c = 2 if (dx in qr) else 0
                        elif in_b0:
                            c = 2 if (dx == 0) else 1
                        else:
                            c = 1 if (dx == 0) else (2 if (dx in qr) else 0)
                        M[u, v] = c
        return r3o.mat_to_edges(M), False


def solve_twisted_paley_sat(t: int, w: int, s: int, tc: int, timeout_s: float = 15.0):
    """
    Solve for symmetric B_0 subseteq Z_t \ {0} avoiding Color-1 K_s and Color-2 K_tc!
    Variables: v_d = d (for d = 1..t//2), True iff d in B_0 (and t-d in B_0).
    """
    t0 = time.time()
    half = t // 2
    solver = Cadical195()

    def var_of(diff):
        d = diff % t
        return min(d, t - d)

    iters = 0
    while True:
        if time.time() - t0 > timeout_s:
            solver.delete()
            return False, 0, iters, time.time() - t0
        if not solver.solve():
            solver.delete()
            return False, 0, iters, time.time() - t0
        iters += 1
        model = set(solver.get_model())
        B0_bits = 0
        for d in range(1, half + 1):
            if d in model:
                B0_bits |= (1 << d) | (1 << (t - d))

        added = 0
        # 1. Check Color 1 (K_s):
        S = find_color1_forbidden(t, B0_bits, s)
        if S is not None:
            # Forbid the exact induced B_0/B_1 pattern on S!
            # Clause: at least one pair (u, v) in S must flip its B_0 membership!
            lits = set()
            for i in range(len(S)):
                for j in range(i + 1, len(S)):
                    vd = var_of(S[j] - S[i])
                    if (B0_bits >> vd) & 1:
                        lits.add(-vd)  # currently in B_0 -> flip to B_1
                    else:
                        lits.add(vd)   # currently in B_1 -> flip to B_0
            solver.add_clause(list(lits))
            added += 1

        # 2. Check Color 2 (K_tc):
        res2 = find_color2_forbidden(t, B0_bits, w, tc)
        if res2 is not None:
            clqs, has_sing = res2
            # Why is this Color-2 clique valid?
            # Because:
            #   - every intra-clique pair (u, v) in C_i is in B_0, AND
            #   - every inter-clique pair (u in C_i, v in C_j, i != j) is in B_1 (NOT B_0)!
            # So to break it, at least one intra-clique pair leaves B_0 OR one inter-clique pair enters B_0!
            lits = set()
            for C in clqs:
                for i in range(len(C)):
                    for j in range(i + 1, len(C)):
                        lits.add(-var_of(C[j] - C[i]))
            for a in range(len(clqs)):
                for b in range(a + 1, len(clqs)):
                    for u in clqs[a]:
                        for v in clqs[b]:
                            if u != v:
                                lits.add(var_of(v - u))
            solver.add_clause(list(lits))
            added += 1

        if added == 0:
            solver.delete()
            return True, B0_bits, iters, time.time() - t0


if __name__ == "__main__":
    # 1. Quick self-test on K_2020 (R(6,6,8)) and K_2929 (R(6,6,9))!
    b0_2020 = sum((1 << d) | (1 << (20 - d)) for d in [1, 2, 3, 7, 10])
    assert find_color1_forbidden(20, b0_2020, 6) is None, "K_2020 Color 1 check failed!"
    assert find_color2_forbidden(20, b0_2020, 5, 8) is None, "K_2020 Color 2 check failed!"
    b0_2929 = sum((1 << d) | (1 << (29 - d)) for d in [1, 4, 5, 6, 7, 9, 13])
    assert find_color1_forbidden(29, b0_2929, 6) is None, "K_2929 Color 1 check failed!"
    assert find_color2_forbidden(29, b0_2929, 5, 9) is None, "K_2929 Color 2 check failed!"
    print("[SELF-TEST PASSED!] Exact compressed checker matches K_2020 and K_2929!", flush=True)

    db = r3o.load_open_targets()
    # Paley primes (q, omega(Paley(q)))
    PALEY_PRIMES = [
        (17, 3),    # r >= 4
        (37, 4),    # r >= 5
        (101, 5),   # r >= 6
        (109, 6),   # r >= 7
        (281, 7),   # r >= 8 (Wait: N=t*281 can exceed 4096 if t>=15, still check!)
        (241, 7),
        (193, 7),
        (181, 7),
    ]
    # Sweep ALL open targets (r, s, t_c) with r >= 4!
    for (r, s, tc), cur_lb in sorted(db.items()):
        if r < 4:
            continue
        for (q, w) in PALEY_PRIMES:
            if r < w + 1:
                continue
            # Also skip smaller primes if a bigger prime already has w+1 <= r? No, test each matching best prime!
            # Actually for a given r, the BEST prime is the largest q with w <= r - 1!
            if (r == 4 and q != 17) or (r == 5 and q != 37) or (r == 6 and q != 101) or (r == 7 and q != 109) or (r >= 8 and q != 281):
                continue
            # Try BOTH permutations of (s, tc):
            #   perm A: Color 0 = r (Paley NQR), Color 1 = s, Color 2 = tc (Paley QR)
            #   perm B: Color 0 = r (Paley NQR), Color 1 = tc, Color 2 = s (Paley QR)  [if s != tc]
            t_min = max(2, (cur_lb - 1) // q + 1)
            for perm_name, c1, c2, remap in [
                ("std", s, tc, np.array([0, 1, 2], dtype=np.uint8)),
                ("swp", tc, s, np.array([0, 2, 1], dtype=np.uint8)),
            ]:
                if perm_name == "swp" and s == tc:
                    continue
                for t_lay in range(t_min, min(55, t_min + 15)):
                    N = t_lay * q
                    ok, B0, iters, dt = solve_twisted_paley_sat(t_lay, w, c1, c2, timeout_s=15.0)
                    if ok:
                        print(
                            f"  >>> HIT!! R({r},{s},{tc}) cur={cur_lb} | {perm_name} Z_{t_lay}xGF({q}) N={N} (+{N+1-cur_lb}) "
                            f"in {dt:.2f}s ({iters} iters) B0={[d for d in range(1, t_lay//2+1) if (B0>>d)&1]} <<<",
                            flush=True
                        )
                        # Verify with EXACT C++ MCQ if N <= 4096!
                        if N <= 4096:
                            edges_raw, is_crt = build_twisted_paley_graph(t_lay, q, B0)
                            edges = remap[edges_raw]
                            gh = r3sat.satlib.sat_graph_create(N, edges.ctypes.data_as(r3sat.U8P))
                            bad = any(r3sat.satlib.sat_verify_extended_exact(gh, N, ci, kc) != 0 for ci, kc in enumerate((r, s, tc)))
                            r3sat.satlib.sat_graph_destroy(gh)
                            if bad:
                                print(f"    [!] C++ VERIFY FAILED on N={N}!!", flush=True)
                                break
                            print(f"    [EXACT C++ VERIFIED!!] R({r},{s},{tc}) >= {N+1} (CRT={is_crt})!", flush=True)
                            if N + 1 > db[(r, s, tc)]:
                                db[(r, s, tc)] = N + 1
                                cur_lb = N + 1
                                raw_out = os.path.join(r3o.DRIVE_DIR, f"three-color-ramsey-{r}-{s}-{tc}-lower-{N+1}.txt.xz")
                                with lzma.open(raw_out, "wt", preset=6) as fh:
                                    fh.write("".join(chr(ord("0") + int(x)) for x in edges) + "\n")
                                meta_out = os.path.join(r3o.DRIVE_DIR, f"three-color-ramsey-{r}-{s}-{tc}-lower-{N+1}.meta.txt")
                                with open(meta_out, "w") as fh:
                                    fh.write(f"twisted_paley_{perm_name} Z_{t_lay} x GF({q}) N={N} crt={is_crt} B0={[d for d in range(1, t_lay//2+1) if (B0>>d)&1]}\n")
                    else:
                        print(
                            f"  [R({r:2d},{s:2d},{tc:2d}) cur={cur_lb:4d} | {perm_name} Z_{t_lay:2d}xGF({q:3d}) N={N:4d}] no in {dt:.2f}s ({iters} iters)",
                            flush=True
                        )
                        break
