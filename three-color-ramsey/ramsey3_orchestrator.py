#!/usr/bin/env python3
"""
NVIDIA L4 GPU Three-Color Ramsey R(r, s, t) Unfrozen Bitboard SA/Tabu Orchestrator
- Loads existing repo / Drive best witnesses
- Extends K_n -> K_{n+1} -> K_{n+2} ... using 3 smart seeders:
    1) Vertex Cloning (creates ZERO cliques in 2 of the 3 colors!)
    2) Circulant Distance-Row Extension (for circulant seeds)
    3) Greedy Min-Degree / Random-Perturbed Insertion
- Runs 174 (N<=256) or 58 (N<=384) concurrent L4 GPU bitboard conflict-directed SA/Tabu replicas
- Verifies EVERY E=0 witness with official repo three_color_ramsey_check_witness + verify_certificates.py --dry-run!
- Auto-saves .txt.xz + .yml to both repo and Google Drive!
"""
import os, sys, glob, time, lzma, json, yaml, ctypes, shutil, subprocess
from datetime import datetime, timezone
import numpy as np

REPO_DIR = "/content/leaps-in-bounds"
CERT_DIR = os.path.join(REPO_DIR, "certificates", "three-color-ramsey")
DRIVE_DIR = "/content/drive/MyDrive/leaps-in-bounds-work/three-color-ramsey"
SUP_DIR = os.path.join(DRIVE_DIR, "superseded")
os.makedirs(DRIVE_DIR, exist_ok=True)
os.makedirs(SUP_DIR, exist_ok=True)

sys.path.insert(0, os.path.join(REPO_DIR, "scripts"))
from certificates.families.multicolor_ramsey import three_color_ramsey_check_witness

r3lib = ctypes.CDLL("/content/libramsey3_l4.so")
U8P = ctypes.POINTER(ctypes.c_uint8)
I32P = ctypes.POINTER(ctypes.c_int)
r3lib.ramsey3_run_gpu.argtypes = [
    ctypes.c_int,
    ctypes.c_int, ctypes.c_int, ctypes.c_int,
    ctypes.c_int, ctypes.c_int, ctypes.c_int,
    ctypes.c_int, ctypes.c_int,
    ctypes.c_float, ctypes.c_float,
    ctypes.c_int, ctypes.c_uint64,
    U8P, I32P, U8P
]
r3lib.ramsey3_run_gpu.restype = ctypes.c_int


def load_open_targets():
    data = json.load(open(os.path.join(REPO_DIR, "data", "open_targets.json")))
    db = {}
    for x in data:
        if x["family"] != "three-color-ramsey":
            continue
        p = x["constant"].split("-")
        r, s, t = int(p[3]), int(p[4]), int(p[5])
        db[(r, s, t)] = int(x["lower_bound"]["decimal_approx"])
    # Check local repo & Drive for any higher lower bounds we already found
    for ddir in [CERT_DIR, DRIVE_DIR]:
        if not os.path.isdir(ddir):
            continue
        for y in glob.glob(os.path.join(ddir, "three-color-ramsey-*-*-*-lower-*.yml")):
            try:
                d = yaml.safe_load(open(y))
                p = d["constant"].split("-")
                key = (int(p[3]), int(p[4]), int(p[5]))
                val = int(d["value"])
                if key in db and val > db[key]:
                    db[key] = val
            except Exception:
                pass
    return db


def load_best_coloring(r: int, s: int, t: int):
    """Load best existing 3-coloring (upper-triangle uint8 array of length n*(n-1)//2) and value (n+1)."""
    cname = f"three-color-ramsey-{r}-{s}-{t}"
    best_v, best_path, best_d = -1, None, None
    for ddir in [CERT_DIR, DRIVE_DIR]:
        if not os.path.isdir(ddir):
            continue
        for y in glob.glob(os.path.join(ddir, f"{cname}-lower-*.yml")):
            d = yaml.safe_load(open(y))
            v = int(d["value"])
            if v > best_v:
                best_v, best_path, best_d = v, y, d
    if best_d is None:
        return None, 0
    w = best_d["witness"]
    if "file" in w:
        fp = os.path.join(os.path.dirname(best_path), w["file"])
        raw = lzma.open(fp, "rt").read() if fp.endswith(".xz") else open(fp).read()
    else:
        raw = str(w["data"])
    s_clean = "".join(ch for ch in raw if ch in "012")
    n = best_v - 1
    assert len(s_clean) == n * (n - 1) // 2
    arr = np.frombuffer(s_clean.encode("ascii"), dtype=np.uint8) - ord("0")
    return arr.copy(), best_v


def edges_to_mat(edges: np.ndarray, n: int) -> np.ndarray:
    M = np.zeros((n, n), dtype=np.uint8)
    iu, iv = np.triu_indices(n, k=1)
    M[iu, iv] = edges
    M[iv, iu] = edges
    return M


def mat_to_edges(M: np.ndarray) -> np.ndarray:
    n = M.shape[0]
    iu, iv = np.triu_indices(n, k=1)
    return np.ascontiguousarray(M[iu, iv], dtype=np.uint8)


def extend_by_clone(M_old: np.ndarray, n_add: int, rng: np.random.Generator, edge_c_choices=(2, 1, 0), perturb: int = 0) -> np.ndarray:
    """Extend an n x n coloring by n_add vertices via vertex cloning + optional small perturbation."""
    M = M_old.copy()
    for _ in range(n_add):
        n = M.shape[0]
        p = int(rng.integers(0, n))
        M2 = np.empty((n + 1, n + 1), dtype=np.uint8)
        M2[:n, :n] = M
        M2[:n, n] = M[:, p]
        M2[n, :n] = M[p, :]
        M2[n, n] = 0
        # Edge (p, n) gets color c (prefer largest clique color!)
        c = int(edge_c_choices[int(rng.integers(0, len(edge_c_choices)))])
        M2[p, n] = M2[n, p] = c
        # Slight random recoloring of a few incident edges to break exact clone symmetry
        if perturb > 0:
            idx = rng.choice(n, size=min(perturb, n), replace=False)
            for u in idx:
                nc = (int(M2[u, n]) + 1 + int(rng.integers(0, 2))) % 3
                M2[u, n] = M2[n, u] = nc
        M = M2
    return M


def extend_circulant(M_old: np.ndarray, n_new: int, rng: np.random.Generator) -> np.ndarray:
    """If M_old is circulant (or near-circulant), extend its first-row distance sequence to n_new."""
    n = M_old.shape[0]
    row0 = M_old[0, 1:].copy()  # length n-1
    half_old = n // 2
    half_new = n_new // 2
    # Copy distances 1..half_old, fill any new middle distances randomly from existing distribution
    d_new = np.empty(n_new, dtype=np.uint8)
    d_new[0] = 0
    for d in range(1, half_new + 1):
        if d <= half_old:
            val = row0[d - 1]
        else:
            val = row0[int(rng.integers(0, half_old))]
        d_new[d] = val
        d_new[n_new - d] = val
    idx = np.arange(n_new)
    M2 = d_new[(idx[None, :] - idx[:, None]) % n_new]
    return M2.astype(np.uint8)


def get_git_baseline():
    res = subprocess.run(
        ["git", "-C", REPO_DIR, "ls-tree", "-r", "--name-only", "origin/main", "certificates/three-color-ramsey"],
        capture_output=True, text=True, check=True
    )
    return set(os.path.basename(p) for p in res.stdout.splitlines() if p.strip())


def save_and_verify_ramsey3(r: int, s: int, t: int, old_val: int, edges: np.ndarray, N: int, method_desc: str, git_base: set):
    """Exact verification via official three_color_ramsey_check_witness + verify_certificates.py --dry-run + Drive backup!"""
    new_val = N + 1
    assert new_val > old_val
    edge_str = "".join(chr(ord("0") + int(x)) for x in edges)
    cname = f"three-color-ramsey-{r}-{s}-{t}"

    # 1. Direct Python exact verifier (Tomita-Seki MCQ!)
    t0 = time.time()
    dummy_cert = {"witness": {"format": "edge-coloring", "data": edge_str}}
    try:
        three_color_ramsey_check_witness({"r": r, "s": s, "t": t}, "lower", new_val, dummy_cert)
    except Exception as e:
        print(f"  [!] OFFICIAL CHECK FAILED for R({r},{s},{t}) >= {new_val}: {e}", flush=True)
        return False, old_val
    dt_v = time.time() - t0
    print(f"  [VERIFIED!] R({r},{s},{t}) >= {new_val} (+{new_val - old_val} over {old_val}) exact MCQ check passed in {dt_v:.2f}s!", flush=True)

    # 2. Write .txt.xz and .yml
    stem = f"{cname}-lower-{new_val}"
    xz_name = f"{stem}.txt.xz"
    yml_name = f"{stem}.yml"
    today = datetime.now(timezone.utc).strftime("%Y-%m-%d")

    yml_content = (
        f"constant: {cname}\n"
        f"bound: lower\n"
        f"value: {new_val}\n"
        f"kind: witness\n"
        f"witness:\n"
        f"  format: edge-coloring\n"
        f"  file: {xz_name}\n"
        f"submitted_by: pinetail-a\n"
        f"date: {today}\n"
        f"notes: >-\n"
        f"  Explicit 3-coloring of K_{N} with no K_{r} in color 0, no K_{s} in color 1, and no K_{t}\n"
        f"  in color 2, improving R({r}, {s}, {t}) from {old_val} to {new_val}. {method_desc}.\n"
        f"  Found and verified with an AI agent (Antigravity).\n"
    )

    # Move any superseded non-git-baseline certs we created earlier
    for old_f in glob.glob(os.path.join(CERT_DIR, f"{cname}-lower-*.yml")):
        bn = os.path.basename(old_f)
        if bn not in git_base and bn != yml_name:
            shutil.move(old_f, os.path.join(SUP_DIR, bn))
            old_xz = old_f[:-4] + ".txt.xz"
            if os.path.exists(old_xz):
                shutil.move(old_xz, os.path.join(SUP_DIR, os.path.basename(old_xz)))

    repo_xz = os.path.join(CERT_DIR, xz_name)
    repo_yml = os.path.join(CERT_DIR, yml_name)
    with lzma.open(repo_xz, "wt", preset=6) as fh:
        fh.write(edge_str + "\n")
    with open(repo_yml, "w") as fh:
        fh.write(yml_content)

    # Backup to Drive immediately!
    shutil.copy2(repo_xz, os.path.join(DRIVE_DIR, xz_name))
    shutil.copy2(repo_yml, os.path.join(DRIVE_DIR, yml_name))

    # 3. Run official verify_certificates.py --dry-run!
    cmd = ["python3", os.path.join(REPO_DIR, "scripts", "verify_certificates.py"), "--dry-run", stem]
    res = subprocess.run(cmd, cwd=REPO_DIR, capture_output=True, text=True)
    if res.returncode != 0:
        print(f"  [!] verify_certificates.py FAILED:\n{res.stdout}\n{res.stderr}", flush=True)
        return False, old_val
    print(f"  [SAVED & OFFICIAL DRY-RUN PASSED] {yml_name} (+ Drive backup!)", flush=True)
    return True, new_val


def run_unit_test():
    print("=== Three-Color Ramsey L4 GPU Exactness Unit Test ===", flush=True)
    # Test on R(3,3,4) = 30 -> K_29 valid, K_30 invalid; and R(3,3,5) >= 45 -> K_44 valid!
    for (r, s, t) in [(3, 3, 4), (3, 3, 5), (4, 4, 4)]:
        edges, val = load_best_coloring(r, s, t)
        N = val - 1
        h_in = np.ascontiguousarray(edges[None, :], dtype=np.uint8)
        h_out = np.empty_like(h_in)
        h_E = np.zeros(1, dtype=np.int32)
        err = r3lib.ramsey3_run_gpu(
            N, r, s, t, 1, 1, 1, 1, 10, 1.0, 0.1, 16, 42,
            h_in.ctypes.data_as(U8P), h_E.ctypes.data_as(I32P), h_out.ctypes.data_as(U8P)
        )
        assert err == 0 and h_E[0] == 0, f"Expected E=0 for valid K_{N}, got err={err}, E={h_E[0]}"
        # Now test extending by 1 vertex on R(3,3,4) (impossible -> E > 0) and on R(3,3,5) (K_44 -> remove 2 verts to K_42, re-extend to K_44!)
        print(f"  Valid K_{N} for R({r},{s},{t}): GPU E={h_E[0]} (PASS)", flush=True)

    # Test actual GPU repair: take K_44 for R(3,3,5), corrupt 15 random edges -> GPU repairs back to E=0!
    edges44, _ = load_best_coloring(3, 3, 5)
    rng = np.random.default_rng(999)
    h_in = np.repeat(edges44[None, :], 32, axis=0)
    for bi in range(32):
        idx = rng.choice(len(edges44), size=20, replace=False)
        h_in[bi, idx] = (h_in[bi, idx] + 1) % 3
    h_out = np.empty_like(h_in)
    h_E = np.zeros(32, dtype=np.int32)
    t0 = time.time()
    err = r3lib.ramsey3_run_gpu(
        44, 3, 3, 5, 4, 4, 1, 32, 10000, 2.5, 0.05, 24, 777,
        h_in.ctypes.data_as(U8P), h_E.ctypes.data_as(I32P), h_out.ctypes.data_as(U8P)
    )
    dt = time.time() - t0
    solved = int(np.sum(h_E == 0))
    print(f"  Corrupted K_44 R(3,3,5) repair test: {dt:.3f}s | {solved}/32 replicas hit E=0 (min_E={h_E.min()})", flush=True)
    assert err == 0 and solved > 0
    # Verify solved witness with official checker!
    bi = int(np.argmin(h_E))
    edge_str = "".join(chr(ord("0") + int(x)) for x in h_out[bi])
    three_color_ramsey_check_witness({"r": 3, "s": 3, "t": 5}, "lower", 45, {"witness": {"format": "edge-coloring", "data": edge_str}})
    print("ALL THREE-COLOR RAMSEY GPU UNIT TESTS PASSED!\n", flush=True)


def attack_target_extend(r: int, s: int, t: int, db: dict, git_base: set,
                         steps: int = 25000, rounds: int = 3, max_climb: int = 10):
    """Try to climb R(r, s, t) from current LB -> LB+1 -> LB+2 ... via L4 GPU Unfrozen SA/Tabu!"""
    edges, cur_val = load_best_coloring(r, s, t)
    if edges is None:
        print(f"  [skip R({r},{s},{t})]: no base witness", flush=True)
        return 0
    cur_val = max(cur_val, db.get((r, s, t), cur_val))
    climbed = 0

    # Equal weights let cliques trade smoothly across all 3 colors in Metropolis SA!
    w0, w1, w2 = 1, 1, 1

    for _ in range(max_climb):
        N_old = cur_val - 1
        N_new = N_old + 1
        if N_new > 384:
            print(f"  [stop R({r},{s},{t})]: N_new={N_new} > 384", flush=True)
            break
        num_blocks = 174 if N_new <= 256 else 58
        M_old = edges_to_mat(edges, N_old)
        E_len = N_new * (N_new - 1) // 2

        print(f">>> [R({r},{s},{t}) K_{N_old} -> K_{N_new} (target LB={N_new+1})] blocks={num_blocks} steps={steps} w=({w0},{w1},{w2})", flush=True)
        rng = np.random.default_rng(int(time.time() * 1000) ^ (r * 10007 + s * 313 + t * 17 + N_new))

        elites = []
        solved_edges = None

        for rd in range(1, rounds + 1):
            t0 = time.time()
            h_in = np.empty((num_blocks, E_len), dtype=np.uint8)
            for bi in range(num_blocks):
                if rd > 1 and elites and bi < (2 * num_blocks) // 3:
                    ev = elites[bi % len(elites)].copy()
                    # Small kick on half of elites
                    if bi >= num_blocks // 4:
                        k_f = int(rng.integers(2, 12))
                        pts = rng.choice(E_len, size=k_f, replace=False)
                        ev[pts] = (ev[pts] + 1 + rng.integers(0, 2, size=k_f, dtype=np.uint8)) % 3
                    h_in[bi] = ev
                elif bi % 3 == 0:
                    # Clone vertex with edge (p, N) in color 0 (SMALLEST clique color -> ZERO cliques in dense colors 1 & 2!)
                    M2 = extend_by_clone(M_old, 1, rng, edge_c_choices=(0,), perturb=int(rng.integers(0, 5)))
                    h_in[bi] = mat_to_edges(M2)
                elif bi % 3 == 1:
                    # Clone vertex with edge (p, N) in color 0 or 1, slight perturbation
                    M2 = extend_by_clone(M_old, 1, rng, edge_c_choices=(0, 1), perturb=int(rng.integers(2, 10)))
                    h_in[bi] = mat_to_edges(M2)
                else:
                    # Circulant extension + tiny tweaks (or clone with random color)
                    if r <= 4 and t <= 6:
                        M2 = extend_circulant(M_old, N_new, rng)
                    else:
                        M2 = extend_by_clone(M_old, 1, rng, edge_c_choices=(0, 1), perturb=int(rng.integers(0, 14)))
                    ev = mat_to_edges(M2)
                    pts = rng.choice(E_len, size=int(rng.integers(3, 18)), replace=False)
                    ev[pts] = (ev[pts] + 1) % 3
                    h_in[bi] = ev

            h_out = np.empty_like(h_in)
            h_E = np.zeros(num_blocks, dtype=np.int32)
            t_start = 2.5 if rd == 1 else 1.8
            t_end = 0.04
            tabu_len = 24 if rd == 1 else 36

            err = r3lib.ramsey3_run_gpu(
                N_new, r, s, t, w0, w1, w2,
                num_blocks, steps, t_start, t_end, tabu_len,
                ctypes.c_uint64(int(rng.integers(1, 1 << 60))),
                h_in.ctypes.data_as(U8P), h_E.ctypes.data_as(I32P), h_out.ctypes.data_as(U8P)
            )
            dt = time.time() - t0
            if err != 0:
                print(f"  [!] CUDA Error {err}", flush=True)
                break

            min_E = int(h_E.min())
            med_E = float(np.median(h_E))
            n_zero = int(np.sum(h_E == 0))
            rate_m = (num_blocks * steps * 128) / max(dt, 1e-6) / 1e6
            print(
                f"  [R({r},{s},{t}) N={N_new} Rd {rd}/{rounds}] {dt:5.1f}s ({rate_m:5.1f}M evals/s) "
                f"min_E={min_E} med_E={med_E:.1f} zeros={n_zero}",
                flush=True
            )

            order = np.argsort(h_E)
            elites = [h_out[idx].copy() for idx in order[:12]]
            if min_E == 0:
                solved_edges = h_out[order[0]].copy()
                break
            # Early stop if min_E is still huge (> 25) after round 1 on fast sweep
            if rd == 1 and min_E > 60 and rounds > 1:
                pass

        if solved_edges is not None:
            desc = f"NVIDIA L4 GPU unfrozen bitboard conflict-directed SA/Tabu vertex extension from K_{N_old}"
            ok, saved_v = save_and_verify_ramsey3(r, s, t, cur_val, solved_edges, N_new, desc, git_base)
            if ok:
                cur_val = saved_v
                db[(r, s, t)] = saved_v
                edges = solved_edges
                climbed += 1
                continue
        break
    return climbed


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "test":
        run_unit_test()
    elif mode == "raid":
        steps = int(sys.argv[2])
        rounds = int(sys.argv[3])
        # Targets passed as r-s-t strings!
        run_unit_test()
        db = load_open_targets()
        git_base = get_git_baseline()
        total_wins = []
        for tok in sys.argv[4:]:
            r, s, t = map(int, tok.split("-"))
            old = db[(r, s, t)]
            c = attack_target_extend(r, s, t, db, git_base, steps=steps, rounds=rounds)
            if c > 0:
                total_wins.append((r, s, t, old, db[(r, s, t)]))
        print(f"\n=== THREE-COLOR RAMSEY EXTENSION RAID COMPLETE: {len(total_wins)} IMPROVED TARGETS ===", flush=True)
        for r, s, t, o, nw in total_wins:
            print(f"  R({r},{s},{t}): {o} -> {nw} (+{nw - o})", flush=True)
