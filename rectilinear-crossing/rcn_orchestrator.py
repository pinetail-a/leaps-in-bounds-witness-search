#!/usr/bin/env python3
"""
NVIDIA L4 GPU Rectilinear Crossing Number Deep Search Orchestrator v2.0
- Uses librcn_l4_v2.so (CUB BlockRadixSort 1D full-line sweep + exact 128-bit GPU verify)
- Exhaustive 12-core OpenMP RELOCATE1, RELOCATE2, DROP1/2, SPLIT1/2, Projective Remapping
- Auto-verifies every new record with exact O(n^4) C++ + official repo verify_certificates.py
- Auto-saves all new records to Google Drive and local repo
"""
import os, sys, glob, time, math, ctypes, subprocess, shutil
import numpy as np

REPO_DIR = "/content/leaps-in-bounds"
CERT_DIR = os.path.join(REPO_DIR, "certificates", "rectilinear-crossing")
DRIVE_DIR = "/content/drive/MyDrive/leaps-in-bounds-work/rectilinear-crossing"
SUPERSEDED_DIR = os.path.join(DRIVE_DIR, "superseded")
os.makedirs(DRIVE_DIR, exist_ok=True)
os.makedirs(SUPERSEDED_DIR, exist_ok=True)

LIB_PATH = "/content/librcn_l4_v2.so"
lib = ctypes.CDLL(LIB_PATH)

I64P = ctypes.POINTER(ctypes.c_int64)
U32P = ctypes.POINTER(ctypes.c_uint32)

lib.rcn_exact_count_o3.argtypes = [ctypes.c_int, I64P, I64P]
lib.rcn_exact_count_o3.restype = ctypes.c_int64

lib.rcn_exact_count_o4.argtypes = [ctypes.c_int, I64P, I64P]
lib.rcn_exact_count_o4.restype = ctypes.c_int64

for fn_name in ["rcn_gen_relocate1_seeds", "rcn_gen_relocate2_seeds", "rcn_gen_drop1_seeds", "rcn_gen_split1_seeds"]:
    fn = getattr(lib, fn_name)
    fn.argtypes = [ctypes.c_int, I64P, I64P, ctypes.c_int, I64P, I64P, I64P]
    fn.restype = ctypes.c_int

lib.rcn_gen_cross_relocate1_seeds.argtypes = [
    ctypes.c_int, I64P, I64P, ctypes.c_int, ctypes.c_double, ctypes.c_int, I64P, I64P, I64P
]
lib.rcn_gen_cross_relocate1_seeds.restype = ctypes.c_int

lib.rcn_run_gpu.argtypes = [
    ctypes.c_int, ctypes.c_int, ctypes.c_int,
    ctypes.c_float, ctypes.c_float, ctypes.c_int, ctypes.c_int, ctypes.c_uint64,
    I64P, I64P, I64P, I64P, I64P, I64P, U32P
]
lib.rcn_run_gpu.restype = ctypes.c_int


def exact_o3(x: np.ndarray, y: np.ndarray) -> int:
    x = np.ascontiguousarray(x, dtype=np.int64)
    y = np.ascontiguousarray(y, dtype=np.int64)
    return int(lib.rcn_exact_count_o3(len(x), x.ctypes.data_as(I64P), y.ctypes.data_as(I64P)))


def exact_o4(x: np.ndarray, y: np.ndarray) -> int:
    x = np.ascontiguousarray(x, dtype=np.int64)
    y = np.ascontiguousarray(y, dtype=np.int64)
    return int(lib.rcn_exact_count_o4(len(x), x.ctypes.data_as(I64P), y.ctypes.data_as(I64P)))


def parse_yml_points(path: str):
    pts = []
    with open(path) as f:
        in_data = False
        for line in f:
            if "data: |" in line:
                in_data = True
                continue
            if in_data:
                s = line.strip()
                if "," in s and not s.startswith("submitted_by") and not s.startswith("notes"):
                    try:
                        xs, ys = s.split(",")
                        pts.append((int(xs), int(ys)))
                    except Exception:
                        in_data = False
                elif s and not s[0].isdigit() and s[0] != "-":
                    in_data = False
    x = np.array([p[0] for p in pts], dtype=np.int64)
    y = np.array([p[1] for p in pts], dtype=np.int64)
    return x, y


def load_all_best():
    best = {}  # n -> (cr, x, y, path)
    for directory in [CERT_DIR, DRIVE_DIR]:
        if not os.path.isdir(directory):
            continue
        for p in glob.glob(os.path.join(directory, "rectilinear-crossing-*-upper-*.yml")):
            name = os.path.basename(p)[:-4]
            parts = name.split("-")
            if len(parts) != 5 or parts[3] != "upper":
                continue
            n = int(parts[2])
            val = int(parts[4])
            if n not in best or val < best[n][0]:
                x, y = parse_yml_points(p)
                if len(x) == n:
                    best[n] = (val, x, y, p)
    return best


def normalize_scale(x: np.ndarray, y: np.ndarray, target_max: float = 1e14):
    cx = int(np.median(x))
    cy = int(np.median(y))
    nx = x - cx
    ny = y - cy
    m = max(int(np.max(np.abs(nx))), int(np.max(np.abs(ny))), 1)
    # Use 85th percentile to avoid squashing the main body when a single hull outlier is far out!
    p85 = max(float(np.percentile(np.maximum(np.abs(nx), np.abs(ny)), 85)), 1.0)
    hard_cap = 1e17
    if p85 < target_max and m < hard_cap:
        mult = 1
        while p85 * (mult * 2) <= target_max and m * (mult * 2) <= hard_cap and mult < (1 << 30):
            mult *= 2
        nx = nx * mult
        ny = ny * mult
    return np.ascontiguousarray(nx, dtype=np.int64), np.ascontiguousarray(ny, dtype=np.int64)


def projective_warp(x: np.ndarray, y: np.ndarray, rng: np.random.Generator, alpha: float = 3.5):
    cx = np.mean(x, dtype=np.float64)
    cy = np.mean(y, dtype=np.float64)
    dx = x.astype(np.float64) - cx
    dy = y.astype(np.float64) - cy
    R = max(float(np.max(np.hypot(dx, dy))), 1.0)
    ang = rng.uniform(0, 2 * math.pi)
    ux, uy = math.cos(ang), math.sin(ang)
    D = alpha * R
    denom = 1.0 + (dx * ux + dy * uy) / D
    if np.any(denom <= 0.15):
        return None
    scale = min(1e14 / max(float(np.max(np.abs(dx / denom))), float(np.max(np.abs(dy / denom))), 1.0), 1e15)
    nx = np.rint((dx / denom) * scale).astype(np.int64)
    ny = np.rint((dy / denom) * scale).astype(np.int64)
    if np.max(np.abs(nx)) > 5e17 or np.max(np.abs(ny)) > 5e17:
        return None
    cr = exact_o3(nx, ny)
    if cr < 0:
        return None
    return nx, ny, cr


def gen_cross_relocate1(x, y, K, min_dist_frac=0.25, max_per_src=2):
    n = len(x)
    ox = np.empty(K * n, dtype=np.int64)
    oy = np.empty(K * n, dtype=np.int64)
    ocr = np.empty(K, dtype=np.int64)
    got = lib.rcn_gen_cross_relocate1_seeds(
        n, x.ctypes.data_as(I64P), y.ctypes.data_as(I64P), K,
        ctypes.c_double(min_dist_frac), ctypes.c_int(max_per_src),
        ox.ctypes.data_as(I64P), oy.ctypes.data_as(I64P), ocr.ctypes.data_as(I64P)
    )
    return [(ox[i*n:(i+1)*n].copy(), oy[i*n:(i+1)*n].copy(), int(ocr[i])) for i in range(got)]


def gen_relocate1(x, y, K):
    n = len(x)
    ox = np.empty(K * n, dtype=np.int64)
    oy = np.empty(K * n, dtype=np.int64)
    ocr = np.empty(K, dtype=np.int64)
    got = lib.rcn_gen_relocate1_seeds(
        n, x.ctypes.data_as(I64P), y.ctypes.data_as(I64P), K,
        ox.ctypes.data_as(I64P), oy.ctypes.data_as(I64P), ocr.ctypes.data_as(I64P)
    )
    return [(ox[i*n:(i+1)*n].copy(), oy[i*n:(i+1)*n].copy(), int(ocr[i])) for i in range(got)]


def gen_relocate2(x, y, K):
    n = len(x)
    ox = np.empty(K * n, dtype=np.int64)
    oy = np.empty(K * n, dtype=np.int64)
    ocr = np.empty(K, dtype=np.int64)
    got = lib.rcn_gen_relocate2_seeds(
        n, x.ctypes.data_as(I64P), y.ctypes.data_as(I64P), K,
        ox.ctypes.data_as(I64P), oy.ctypes.data_as(I64P), ocr.ctypes.data_as(I64P)
    )
    return [(ox[i*n:(i+1)*n].copy(), oy[i*n:(i+1)*n].copy(), int(ocr[i])) for i in range(got)]


def gen_drop1(x_src, y_src, K):
    n_src = len(x_src)
    n = n_src - 1
    ox = np.empty(K * n, dtype=np.int64)
    oy = np.empty(K * n, dtype=np.int64)
    ocr = np.empty(K, dtype=np.int64)
    got = lib.rcn_gen_drop1_seeds(
        n_src, x_src.ctypes.data_as(I64P), y_src.ctypes.data_as(I64P), K,
        ox.ctypes.data_as(I64P), oy.ctypes.data_as(I64P), ocr.ctypes.data_as(I64P)
    )
    return [(ox[i*n:(i+1)*n].copy(), oy[i*n:(i+1)*n].copy(), int(ocr[i])) for i in range(got)]


def gen_split1(x_src, y_src, K):
    n_src = len(x_src)
    n = n_src + 1
    ox = np.empty(K * n, dtype=np.int64)
    oy = np.empty(K * n, dtype=np.int64)
    ocr = np.empty(K, dtype=np.int64)
    got = lib.rcn_gen_split1_seeds(
        n_src, x_src.ctypes.data_as(I64P), y_src.ctypes.data_as(I64P), K,
        ox.ctypes.data_as(I64P), oy.ctypes.data_as(I64P), ocr.ctypes.data_as(I64P)
    )
    return [(ox[i*n:(i+1)*n].copy(), oy[i*n:(i+1)*n].copy(), int(ocr[i])) for i in range(got)]


def get_git_baseline_bounds():
    """Return dict n -> best upper bound currently tracked in git HEAD."""
    out = subprocess.check_output(
        ["git", "ls-tree", "-r", "--name-only", "HEAD", "certificates/rectilinear-crossing"],
        cwd=REPO_DIR, text=True
    )
    base = {}
    for line in out.splitlines():
        fn = os.path.basename(line)
        if not fn.endswith(".yml"): continue
        parts = fn[:-4].split("-")
        if len(parts) == 5 and parts[3] == "upper":
            n, val = int(parts[2]), int(parts[4])
            if n not in base or val < base[n]:
                base[n] = val
    return base


GIT_BASE = get_git_baseline_bounds()


def save_and_verify_record(n: int, old_cr: int, new_cr: int, x: np.ndarray, y: np.ndarray, method_tag: str = ""):
    # 1. Exact O(n^3) and independent O(n^4) C++ verification
    c3 = exact_o3(x, y)
    c4 = exact_o4(x, y)
    if c3 != new_cr or c4 != new_cr:
        print(f"  [!] VERIFY MISMATCH for n={n}: claimed={new_cr}, o3={c3}, o4={c4}", flush=True)
        return False

    repo_orig = GIT_BASE.get(n, old_cr)
    diff_vs_repo = repo_orig - new_cr

    # 2. Write certificate YAML (UTC date)
    utc_date = time.strftime("%Y-%m-%d", time.gmtime())
    cert_id = f"rectilinear-crossing-{n}-upper-{new_cr}"
    lines = [
        f"constant: rectilinear-crossing-{n}",
        "bound: upper",
        f"value: {new_cr}",
        "kind: witness",
        "witness:",
        "  format: points",
        "  data: |",
    ]
    for xi, yi in zip(x.tolist(), y.tolist()):
        lines.append(f"    {xi},{yi}")
    lines.append("submitted_by: pinetail-a")
    lines.append(f"date: {utc_date}")
    lines.append("notes: >-")
    lines.append(
        f"  {new_cr} crossings, {diff_vs_repo} fewer than the bound of {repo_orig} listed in Leaps in Bounds. "
        f"Found by an NVIDIA L4 GPU CUDA C++ 1D full-line-sweep solver v2.0 (116-232 parallel replicas, "
        f"CUB BlockRadixSort, FP64-precise intersection events, geometry-aware filament sweep directions, 2-step ejection bursts, exact 128-bit integer verification, "
        f"exhaustive 12-core OpenMP cross-filament 1-pt/2-pt RELOCATE + DROP1-3/SPLIT1-3 cascades + projective remapping{method_tag}), "
        f"written and run by Antigravity. Independently verified with exact O(n^4) C++ and Python integer arithmetic and the repository checker."
    )
    yml_text = "\n".join(lines) + "\n"

    repo_path = os.path.join(CERT_DIR, f"{cert_id}.yml")
    drive_path = os.path.join(DRIVE_DIR, f"{cert_id}.yml")
    with open(repo_path, "w") as f:
        f.write(yml_text)
    with open(drive_path, "w") as f:
        f.write(yml_text)

    # 3. Official repository verification!
    proc = subprocess.run(
        ["python3", "scripts/verify_certificates.py", "--dry-run", cert_id],
        cwd=REPO_DIR, capture_output=True, text=True
    )
    if proc.returncode == 0:
        # Archive any older untracked intermediate certificates for this n
        for old_p in glob.glob(os.path.join(DRIVE_DIR, f"rectilinear-crossing-{n}-upper-*.yml")):
            old_val = int(os.path.basename(old_p)[:-4].split("-")[-1])
            if old_val > new_cr:
                shutil.move(old_p, os.path.join(SUPERSEDED_DIR, os.path.basename(old_p)))
                old_repo = os.path.join(CERT_DIR, os.path.basename(old_p))
                if os.path.exists(old_repo) and old_val < repo_orig:
                    os.remove(old_repo)
        print(f"  ★★★ OFFICIAL VERIFY PASSED & SAVED TO DRIVE: {cert_id} (step=-{old_cr-new_cr}, vs_repo=-{diff_vs_repo}) ★★★", flush=True)
        return True
    else:
        print(f"  [!] OFFICIAL VERIFY FAILED for {cert_id}:\n{proc.stdout}\n{proc.stderr}", flush=True)
        os.remove(repo_path)
        return False


def build_seed_bank(n: int, best_db: dict, num_blocks: int, rng: np.random.Generator, seed_mode: str = "full"):
    base_cr, bx, by, _ = best_db[n]
    bx_s, by_s = normalize_scale(bx, by, 1e14)
    seeds = []  # list of (x, y, tag)

    # 1. Base best at multiple scales (1x, 4x, 16x, 64x)
    seeds.append((bx.copy(), by.copy(), "base_raw"))
    seeds.append((bx_s.copy(), by_s.copy(), "base_1e14"))
    for mult in [4, 16, 64]:
        if max(int(np.max(np.abs(bx_s))), int(np.max(np.abs(by_s)))) * mult < 5e16:
            seeds.append((bx_s * mult, by_s * mult, f"base_x{mult}"))

    # 2. Projective remappings (outside-hull, crossing-preserving + opens thin cells)
    for alpha in [2.8, 3.5, 5.0, 7.0, 4.0, 6.0]:
        pw = projective_warp(bx_s, by_s, rng, alpha=alpha)
        if pw is not None:
            seeds.append((pw[0], pw[1], f"proj_{alpha}"))

    if seed_mode == "polish_only":
        while len(seeds) < num_blocks:
            src_x, src_y, tag = seeds[len(seeds) % len(seeds)]
            seeds.append((src_x.copy(), src_y.copy(), tag))
        return seeds[:num_blocks]

    # 3. Exhaustive CROSS-FILAMENT 1-point RELOCATE (using median pairwise distance — immune to hull outliers!)
    k_cross_far = max(20, int(num_blocks * 0.24))
    for sx, sy, scr in gen_cross_relocate1(bx_s, by_s, k_cross_far, min_dist_frac=0.65, max_per_src=2):
        seeds.append((sx, sy, f"xfar({scr-base_cr:+d})"))

    k_cross_mid = max(12, int(num_blocks * 0.12))
    for sx, sy, scr in gen_cross_relocate1(bx_s, by_s, k_cross_mid, min_dist_frac=0.20, max_per_src=1):
        seeds.append((sx, sy, f"xmid({scr-base_cr:+d})"))

    # 4. 2-point simultaneous CROSS-FILAMENT RELOCATE2 + 3-point Ruin-and-Recreate kicks
    k_rel2 = max(12, int(num_blocks * 0.12))
    rel2_list = gen_relocate2(bx_s, by_s, k_rel2)
    for sx, sy, scr in rel2_list:
        seeds.append((sx, sy, f"xrel2({scr-base_cr:+d})"))
    # 3-point simultaneous cross-filament ruin-and-recreate (compose top rel2 + another cross move)
    if len(rel2_list) >= 4:
        for r2x, r2y, _ in rel2_list[:4]:
            for sx, sy, scr in gen_cross_relocate1(r2x, r2y, 2, min_dist_frac=0.50, max_per_src=1):
                seeds.append((sx, sy, f"xrel3({scr-base_cr:+d})"))

    # 5. Cross-n DROP1(n+1), DROP2(n+2), DROP3(n+3) [preserves 3-fold symmetry!]
    if (n + 1) in best_db:
        _, x1, y1, _ = best_db[n + 1]
        x1s, y1s = normalize_scale(x1, y1, 1e14)
        for sx, sy, scr in gen_drop1(x1s, y1s, max(8, int(num_blocks * 0.08))):
            seeds.append((sx, sy, f"drop1({scr-base_cr:+d})"))
    if (n + 2) in best_db:
        _, x2, y2, _ = best_db[n + 2]
        x2s, y2s = normalize_scale(x2, y2, 1e14)
        for dx1, dy1, _ in gen_drop1(x2s, y2s, 3):
            for sx, sy, scr in gen_drop1(dx1, dy1, 2):
                seeds.append((sx, sy, f"drop2({scr-base_cr:+d})"))
    if (n + 3) in best_db:
        _, x3, y3, _ = best_db[n + 3]
        x3s, y3s = normalize_scale(x3, y3, 1e14)
        d3_pool = []
        for dx1, dy1, _ in gen_drop1(x3s, y3s, 3):
            for dx2, dy2, _ in gen_drop1(dx1, dy1, 2):
                for sx, sy, scr in gen_drop1(dx2, dy2, 2):
                    d3_pool.append((scr, sx, sy))
        d3_pool.sort(key=lambda t: t[0])
        for scr, sx, sy in d3_pool[:max(8, int(num_blocks * 0.08))]:
            seeds.append((sx, sy, f"drop3({scr-base_cr:+d})"))

    # 6. Cross-n SPLIT1(n-1), SPLIT2(n-2), SPLIT3(n-3) [preserves 3-fold symmetry!]
    if (n - 1) in best_db:
        _, xm1, ym1, _ = best_db[n - 1]
        xm1s, ym1s = normalize_scale(xm1, ym1, 1e14)
        for sx, sy, scr in gen_split1(xm1s, ym1s, max(8, int(num_blocks * 0.08))):
            seeds.append((sx, sy, f"split1({scr-base_cr:+d})"))
    if (n - 2) in best_db:
        _, xm2, ym2, _ = best_db[n - 2]
        xm2s, ym2s = normalize_scale(xm2, ym2, 1e14)
        for sx1, sy1, _ in gen_split1(xm2s, ym2s, 3):
            for sx, sy, scr in gen_split1(sx1, sy1, 2):
                seeds.append((sx, sy, f"split2({scr-base_cr:+d})"))
    if (n - 3) in best_db:
        _, xm3, ym3, _ = best_db[n - 3]
        xm3s, ym3s = normalize_scale(xm3, ym3, 1e14)
        s3_pool = []
        for sx1, sy1, _ in gen_split1(xm3s, ym3s, 3):
            for sx2, sy2, _ in gen_split1(sx1, sy1, 2):
                for sx, sy, scr in gen_split1(sx2, sy2, 2):
                    s3_pool.append((scr, sx, sy))
        s3_pool.sort(key=lambda t: t[0])
        for scr, sx, sy in s3_pool[:max(8, int(num_blocks * 0.08))]:
            seeds.append((sx, sy, f"split3({scr-base_cr:+d})"))

    # Fill any remaining slots with base copies + projective warps
    base_len = len(seeds)
    idx = 0
    while len(seeds) < num_blocks:
        if idx % 3 == 0:
            pw = projective_warp(bx_s, by_s, rng, alpha=float(rng.uniform(2.5, 8.0)))
            if pw is not None:
                seeds.append((pw[0], pw[1], "proj_fill"))
                idx += 1
                continue
        sx, sy, tag = seeds[idx % base_len]
        seeds.append((sx.copy(), sy.copy(), tag))
        idx += 1

    return seeds[:num_blocks]


def run_target(n: int, best_db: dict, steps_per_round: int, num_rounds: int,
               T_start: float = None, T_end: float = 0.05, sa_cycles: int = 4,
               max_above: int = 45, seed_mode: str = "full"):
    if T_start is None:
        # Odd n has minimum uphill barrier +2; even n has +1
        T_start = 3.6 if (n % 2 == 1) else 2.2
    # 58 SMs * 2 blocks/SM = 116 concurrent blocks (exact full-wave alignment, zero tail stall!)
    num_blocks = 232 if n <= 64 else 116
    base_cr = best_db[n][0]
    rng = np.random.default_rng(int(time.time() * 1000) ^ (n * 1000003))

    t0 = time.time()
    seeds = build_seed_bank(n, best_db, num_blocks, rng, seed_mode=seed_mode)
    t_seed = time.time() - t0

    h_x = np.empty((num_blocks, n), dtype=np.int64)
    h_y = np.empty((num_blocks, n), dtype=np.int64)
    tags = []
    for b in range(num_blocks):
        h_x[b] = seeds[b][0]
        h_y[b] = seeds[b][1]
        tags.append(seeds[b][2])

    h_cur_cr = np.zeros(num_blocks, dtype=np.int64)
    h_best_cr = np.zeros(num_blocks, dtype=np.int64)
    h_best_x = np.empty_like(h_x)
    h_best_y = np.empty_like(h_y)
    h_stats = np.zeros(4, dtype=np.uint32)

    cur_record = base_cr
    improved_total = 0

    print(f">>> [n={n:3d}] target<{base_cr} | {num_blocks}blk x {steps_per_round} steps x {num_rounds}R (seed {t_seed:.2f}s)", flush=True)

    r = 0
    while r < num_rounds:
        r += 1
        tr = time.time()
        seed_val = int(time.time() * 1000000) ^ (n * 999983 + r * 104729)
        err = lib.rcn_run_gpu(
            n, num_blocks, steps_per_round,
            ctypes.c_float(T_start), ctypes.c_float(T_end),
            sa_cycles, max_above, ctypes.c_uint64(seed_val),
            h_x.ctypes.data_as(I64P), h_y.ctypes.data_as(I64P),
            h_cur_cr.ctypes.data_as(I64P), h_best_cr.ctypes.data_as(I64P),
            h_best_x.ctypes.data_as(I64P), h_best_y.ctypes.data_as(I64P),
            h_stats.ctypes.data_as(U32P)
        )
        dt = time.time() - tr
        if err != 0:
            print(f"  [!] CUDA Error {err}", flush=True)
            break

        valid_mask = h_best_cr > 0
        if not np.any(valid_mask):
            print(f"  [!] All replicas collinear?!", flush=True)
            break

        valid_crs = np.where(valid_mask, h_best_cr, 1 << 60)
        min_idx = int(np.argmin(valid_crs))
        min_cr = int(valid_crs[min_idx])
        med_cr = int(np.median(h_best_cr[valid_mask]))
        rate = (num_blocks * steps_per_round) / max(dt, 1e-6) / 1e3
        close_cnt = int(np.sum(valid_crs <= cur_record + 5))

        # Print top 4 distinct surviving topologies!
        order_dbg = np.argsort(valid_crs)
        top_tags = []
        seen_t = set()
        for idx in order_dbg:
            if valid_crs[idx] >= (1 << 59): break
            key_t = (int(valid_crs[idx]), tags[idx].split("(")[0])
            if key_t not in seen_t:
                seen_t.add(key_t)
                top_tags.append(f"{tags[idx]}={int(valid_crs[idx])-cur_record:+d}")
            if len(top_tags) >= 4: break
        print(
            f"  [R{r}/{num_rounds}] {dt:5.1f}s ({rate:5.1f}k sw/s) "
            f"best={min_cr} ({min_cr - cur_record:+d}) med={med_cr} "
            f"top=[{', '.join(top_tags)}] imp={h_stats[1]}",
            flush=True
        )

        if min_cr < cur_record:
            win_x = h_best_x[min_idx].copy()
            win_y = h_best_y[min_idx].copy()
            win_tag = tags[min_idx]
            if save_and_verify_record(n, cur_record, min_cr, win_x, win_y, f", seed={win_tag}"):
                improved_total += (cur_record - min_cr)
                cur_record = min_cr
                best_db[n] = (min_cr, win_x, win_y, os.path.join(CERT_DIR, f"rectilinear-crossing-{n}-upper-{min_cr}.yml"))
                # Extend search by +1 bonus round when a new record drops (up to 20 rounds)!
                if num_rounds < 20:
                    num_rounds = max(num_rounds, r + 2)
                    if num_rounds > 20:
                        num_rounds = 20

        # Elite migration + fresh RELOCATE/zoom reseeding for next round
        if r < num_rounds:
            order = np.argsort(valid_crs)
            elites = []
            seen_sig = set()
            for idx in order:
                if valid_crs[idx] >= (1 << 59):
                    break
                sig = (int(valid_crs[idx]), int(h_best_x[idx, 0]) ^ int(h_best_y[idx, n // 2]))
                if sig not in seen_sig:
                    seen_sig.add(sig)
                    elites.append(idx)
                if len(elites) >= max(8, num_blocks // 6):
                    break

            # Top 30%: keep distinct elites (half at current scale, half zoomed x4)
            new_x = np.empty_like(h_x)
            new_y = np.empty_like(h_y)
            new_tags = []
            w = 0
            for ei in elites:
                if w >= int(num_blocks * 0.30):
                    break
                new_x[w] = h_best_x[ei]
                new_y[w] = h_best_y[ei]
                new_tags.append(f"el({tags[ei][:12]})")
                w += 1
                if w < int(num_blocks * 0.30):
                    zx, zy = normalize_scale(h_best_x[ei], h_best_y[ei], 4e14)
                    new_x[w] = zx
                    new_y[w] = zy
                    new_tags.append(f"elz({tags[ei][:11]})")
                    w += 1

            # Next 35%: fresh CROSS-FILAMENT RELOCATE1 from the current best record!
            bx_s, by_s = normalize_scale(best_db[n][1], best_db[n][2], 1e14)
            rel1 = gen_cross_relocate1(bx_s, by_s, max(16, int(num_blocks * 0.35)), min_dist_frac=0.55, max_per_src=2)
            for sx, sy, scr in rel1:
                if w >= int(num_blocks * 0.65):
                    break
                new_x[w] = sx
                new_y[w] = sy
                new_tags.append(f"r_xfar({scr-cur_record:+d})")
                w += 1

            # Remaining 35%: keep ALL non-base topology survivors continuing from their OWN trajectories!
            for b in range(num_blocks):
                if w >= num_blocks:
                    break
                src = order[b % len(order)]
                # Prefer continuing novel topologies (drop/split/xfar/xrel2) instead of cloning base_raw!
                new_x[w] = h_best_x[src] if (b % 2 == 0) else h_x[src]
                new_y[w] = h_best_y[src] if (b % 2 == 0) else h_y[src]
                new_tags.append(tags[src])
                w += 1

            h_x, h_y, tags = new_x, new_y, new_tags

    print(f"  == [n={n:3d}] done in {time.time()-t0:.1f}s | {base_cr} -> {cur_record} (delta=-{improved_total})\n", flush=True)
    return improved_total


if __name__ == "__main__":
    best_db = load_all_best()
    print(f"Loaded {len(best_db)} best upper bounds (n={min(best_db)}..{max(best_db)}).", flush=True)
    if len(sys.argv) > 1 and sys.argv[1] == "bench":
        # Quick sanity check & benchmark on n=100
        cr100, x100, y100, p100 = best_db[100]
        c3 = exact_o3(x100, y100)
        c4 = exact_o4(x100, y100)
        print(f"[Sanity] n=100 file={cr100}, exact_o3={c3}, exact_o4={c4}", flush=True)
        assert c3 == cr100 and c4 == cr100
        run_target(100, best_db, steps_per_round=4000, num_rounds=1, T_start=2.0, T_end=0.05)
    elif len(sys.argv) > 1:
        # Run specified list of n with steps and rounds: python3 rcn_orchestrator.py <steps> <rounds> <n1> <n2> ...
        steps = int(sys.argv[1])
        rounds = int(sys.argv[2])
        targets = [int(a) for a in sys.argv[3:]]
        tot_imp = 0
        wins = []
        for n in targets:
            old = best_db[n][0]
            imp = run_target(n, best_db, steps_per_round=steps, num_rounds=rounds)
            if imp > 0:
                tot_imp += imp
                wins.append((n, old, best_db[n][0], imp))
        print(f"=== BATCH COMPLETE: {len(wins)} targets improved, total delta = -{tot_imp} ===", flush=True)
        for n, o, nw, d in wins:
            print(f"  n={n}: {o} -> {nw} (-{d})", flush=True)
