#!/usr/bin/env python3
"""
Wave 4 Deep Global-Topology Sniper for the toughest remaining rectilinear-crossing anomalies:
- 3-Arm Rotational Cloning (cloning each arm 3x at 0/120/240 deg to transfer best sub-arm topology!)
- Wide-beam randomized DROP1/2/3 (from n+1, n+2, n+3) and SPLIT1/2/3 (from n-1, n-2, n-3)
- Multi-point k=2,3,4 cross-filament ruin-and-recreate
- Long 120,000-step isolated relaxation (13.9M full-line sweeps per target) + auto polish cascade on hit!
"""
import os, sys, time, math, ctypes
import numpy as np

sys.path.insert(0, "/content")
import rcn_orchestrator as ro


def make_3arm_clones(n: int, best_db: dict, rng: np.random.Generator):
    """Build 3-fold rotationally symmetric (or 3k +- 1 adjusted) seeds by cloning each single arm 3x."""
    clones = []
    # Source sizes whose arms are near n/3
    k_target = n // 3
    rem = n % 3
    for src_n in [n, n - 1, n + 1, n - 3, n + 3]:
        if src_n not in best_db:
            continue
        _, bx, by, _ = best_db[src_n]
        xs, ys = ro.normalize_scale(bx, by, 1e13)
        # Split into 3 angular arms by finding the 3 largest angular gaps around median
        fx = xs.astype(np.float64)
        fy = ys.astype(np.float64)
        ang = np.arctan2(fy, fx)
        order = np.argsort(ang)
        sa = ang[order]
        gaps = np.diff(np.concatenate([sa, [sa[0] + 2 * math.pi]]))
        cuts = np.sort(np.argsort(gaps)[-3:])
        arms = [
            order[cuts[0] + 1 : cuts[1] + 1],
            order[cuts[1] + 1 : cuts[2] + 1],
            np.concatenate([order[cuts[2] + 1 :], order[: cuts[0] + 1]]),
        ]
        for arm_idx, idxs in enumerate(arms):
            if len(idxs) < max(5, k_target - 3) or len(idxs) > k_target + 3:
                continue
            ax = fx[idxs].copy()
            ay = fy[idxs].copy()
            # Adjust arm size to k_target if needed
            while len(ax) > k_target:
                drop_i = int(rng.integers(0, len(ax)))
                ax = np.delete(ax, drop_i)
                ay = np.delete(ay, drop_i)
            while len(ax) < k_target:
                dup_i = int(rng.integers(0, len(ax)))
                ang_j = rng.uniform(0, 2 * math.pi)
                ax = np.append(ax, ax[dup_i] + 5e9 * math.cos(ang_j))
                ay = np.append(ay, ay[dup_i] + 5e9 * math.sin(ang_j))
            # Rotate this arm by 0, 120, 240 degrees (plus slight scale to 1e14)
            all_x, all_y = [], []
            for rot_i in range(3):
                th = rot_i * (2.0 * math.pi / 3.0)
                c, s = math.cos(th), math.sin(th)
                rx = ax * c - ay * s
                ry = ax * s + ay * c
                all_x.append(rx)
                all_y.append(ry)
            cx = np.concatenate(all_x)
            cy = np.concatenate(all_y)
            # If n % 3 != 0, add 1 or 2 extra points near existing arm points
            for _ in range(rem):
                dup_i = int(rng.integers(0, len(cx)))
                ang_j = rng.uniform(0, 2 * math.pi)
                cx = np.append(cx, cx[dup_i] + 5e9 * math.cos(ang_j))
                cy = np.append(cy, cy[dup_i] + 5e9 * math.sin(ang_j))
            # Tiny jitter to guarantee general position (no 3 collinear)
            cx += rng.integers(-50000, 50001, size=len(cx))
            cy += rng.integers(-50000, 50001, size=len(cy))
            ix = np.rint(cx).astype(np.int64)
            iy = np.rint(cy).astype(np.int64)
            ix, iy = ro.normalize_scale(ix, iy, 1e14)
            cr = ro.exact_o3(ix, iy)
            if cr > 0:
                clones.append((ix, iy, cr, f"3arm({src_n}a{arm_idx})"))
    clones.sort(key=lambda t: t[2])
    return clones


def wide_drop_seeds(n: int, best_db: dict, rng: np.random.Generator, count_per_k=(14, 14, 14)):
    seeds = []
    # DROP1 from n+1
    if (n + 1) in best_db:
        _, x1, y1, _ = best_db[n + 1]
        x1s, y1s = ro.normalize_scale(x1, y1, 1e14)
        for sx, sy, scr in ro.gen_drop1(x1s, y1s, count_per_k[0]):
            seeds.append((sx, sy, scr, "wdrop1"))
    # Wide DROP2 from n+2 (top 12 -> top 4 each)
    if (n + 2) in best_db:
        _, x2, y2, _ = best_db[n + 2]
        x2s, y2s = ro.normalize_scale(x2, y2, 1e14)
        pool2 = []
        for dx1, dy1, _ in ro.gen_drop1(x2s, y2s, 10):
            for sx, sy, scr in ro.gen_drop1(dx1, dy1, 3):
                pool2.append((scr, sx, sy))
        pool2.sort(key=lambda t: t[0])
        seen = set()
        for scr, sx, sy in pool2:
            sig = (scr, int(sx.sum()) ^ int(sy.sum()))
            if sig in seen: continue
            seen.add(sig)
            seeds.append((sx, sy, scr, "wdrop2"))
            if len(seen) >= count_per_k[1]: break
    # Wide DROP3 from n+3 (top 8 -> top 3 -> top 2)
    if (n + 3) in best_db:
        _, x3, y3, _ = best_db[n + 3]
        x3s, y3s = ro.normalize_scale(x3, y3, 1e14)
        pool3 = []
        for dx1, dy1, _ in ro.gen_drop1(x3s, y3s, 6):
            for dx2, dy2, _ in ro.gen_drop1(dx1, dy1, 3):
                for sx, sy, scr in ro.gen_drop1(dx2, dy2, 2):
                    pool3.append((scr, sx, sy))
        pool3.sort(key=lambda t: t[0])
        seen = set()
        for scr, sx, sy in pool3:
            sig = (scr, int(sx.sum()) ^ int(sy.sum()))
            if sig in seen: continue
            seen.add(sig)
            seeds.append((sx, sy, scr, "wdrop3"))
            if len(seen) >= count_per_k[2]: break
    return seeds


def wide_split_seeds(n: int, best_db: dict, rng: np.random.Generator, count_per_k=(14, 14, 14)):
    seeds = []
    if (n - 1) in best_db:
        _, xm1, ym1, _ = best_db[n - 1]
        xm1s, ym1s = ro.normalize_scale(xm1, ym1, 1e14)
        for sx, sy, scr in ro.gen_split1(xm1s, ym1s, count_per_k[0]):
            seeds.append((sx, sy, scr, "wsplit1"))
    if (n - 2) in best_db:
        _, xm2, ym2, _ = best_db[n - 2]
        xm2s, ym2s = ro.normalize_scale(xm2, ym2, 1e14)
        pool2 = []
        for sx1, sy1, _ in ro.gen_split1(xm2s, ym2s, 10):
            for sx, sy, scr in ro.gen_split1(sx1, sy1, 3):
                pool2.append((scr, sx, sy))
        pool2.sort(key=lambda t: t[0])
        seen = set()
        for scr, sx, sy in pool2:
            sig = (scr, int(sx.sum()) ^ int(sy.sum()))
            if sig in seen: continue
            seen.add(sig)
            seeds.append((sx, sy, scr, "wsplit2"))
            if len(seen) >= count_per_k[1]: break
    if (n - 3) in best_db:
        _, xm3, ym3, _ = best_db[n - 3]
        xm3s, ym3s = ro.normalize_scale(xm3, ym3, 1e14)
        pool3 = []
        for sx1, sy1, _ in ro.gen_split1(xm3s, ym3s, 6):
            for sx2, sy2, _ in ro.gen_split1(sx1, sy1, 3):
                for sx, sy, scr in ro.gen_split1(sx2, sy2, 2):
                    pool3.append((scr, sx, sy))
        pool3.sort(key=lambda t: t[0])
        seen = set()
        for scr, sx, sy in pool3:
            sig = (scr, int(sx.sum()) ^ int(sy.sum()))
            if sig in seen: continue
            seen.add(sig)
            seeds.append((sx, sy, scr, "wsplit3"))
            if len(seen) >= count_per_k[2]: break
    return seeds


def snipe_target(n: int, best_db: dict, steps: int = 120000):
    num_blocks = 116
    base_cr, bx, by, _ = best_db[n]
    bx_s, by_s = ro.normalize_scale(bx, by, 1e14)
    rng = np.random.default_rng(int(time.time() * 1000) ^ (n * 7777777))

    t0 = time.time()
    seeds = []  # (x, y, tag)

    # 1. 3-Arm Rotational Clones (up to 12 best)
    clones = make_3arm_clones(n, best_db, rng)
    for ix, iy, cr, tag in clones[:12]:
        seeds.append((ix, iy, f"{tag}({cr-base_cr:+d})"))

    # 2. Wide-beam DROP1/2/3 (up to 42)
    for sx, sy, scr, tag in wide_drop_seeds(n, best_db, rng, (14, 14, 14)):
        seeds.append((sx, sy, f"{tag}({scr-base_cr:+d})"))

    # 3. Wide-beam SPLIT1/2/3 (up to 42)
    for sx, sy, scr, tag in wide_split_seeds(n, best_db, rng, (14, 14, 14)):
        seeds.append((sx, sy, f"{tag}({scr-base_cr:+d})"))

    # 4. Multi-point k=2,3,4 cross-filament ruin-and-recreate (rest of 116)
    rel2 = ro.gen_relocate2(bx_s, by_s, 10)
    for sx, sy, scr in rel2:
        seeds.append((sx, sy, f"xrel2({scr-base_cr:+d})"))
    for r2x, r2y, _ in rel2[:5]:
        for sx, sy, scr in ro.gen_cross_relocate1(r2x, r2y, 2, min_dist_frac=0.55, max_per_src=1):
            seeds.append((sx, sy, f"xrel3({scr-base_cr:+d})"))

    while len(seeds) < num_blocks:
        pw = ro.projective_warp(bx_s, by_s, rng, alpha=float(rng.uniform(2.2, 6.0)))
        if pw is not None:
            seeds.append((pw[0], pw[1], f"proj({pw[2]-base_cr:+d})"))
        else:
            seeds.append((bx_s.copy(), by_s.copy(), "base"))

    seeds = seeds[:num_blocks]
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

    T_start = 4.5 if (n % 2 == 1) else 3.0
    print(f">>> [SNIPE n={n:3d}] target<{base_cr} | 116blk x {steps} steps (seed {t_seed:.2f}s, clones={len(clones)})", flush=True)
    tr = time.time()
    seed_val = int(time.time() * 1000000) ^ (n * 1234567)
    err = ro.lib.rcn_run_gpu(
        n, num_blocks, steps,
        ctypes.c_float(T_start), ctypes.c_float(0.05),
        6, 65, ctypes.c_uint64(seed_val),
        h_x.ctypes.data_as(ro.I64P), h_y.ctypes.data_as(ro.I64P),
        h_cur_cr.ctypes.data_as(ro.I64P), h_best_cr.ctypes.data_as(ro.I64P),
        h_best_x.ctypes.data_as(ro.I64P), h_best_y.ctypes.data_as(ro.I64P),
        h_stats.ctypes.data_as(ro.U32P)
    )
    dt = time.time() - tr
    if err != 0:
        print(f"  [!] CUDA Error {err}", flush=True)
        return 0

    valid_mask = h_best_cr > 0
    valid_crs = np.where(valid_mask, h_best_cr, 1 << 60)
    order = np.argsort(valid_crs)
    min_idx = int(order[0])
    min_cr = int(valid_crs[min_idx])
    rate = (num_blocks * steps) / max(dt, 1e-6) / 1e3
    top5 = [f"{tags[i]}={int(valid_crs[i])-base_cr:+d}" for i in order[:5] if valid_crs[i] < (1 << 59)]
    print(f"  [SNIPE] {dt:5.1f}s ({rate:5.1f}k sw/s) best={min_cr} ({min_cr-base_cr:+d}) top5=[{', '.join(top5)}]", flush=True)

    tot_imp = 0
    if min_cr < base_cr:
        wx, wy = h_best_x[min_idx].copy(), h_best_y[min_idx].copy()
        if ro.save_and_verify_record(n, base_cr, min_cr, wx, wy, f", wave4={tags[min_idx]}"):
            tot_imp += (base_cr - min_cr)
            best_db[n] = (min_cr, wx, wy, os.path.join(ro.CERT_DIR, f"rectilinear-crossing-{n}-upper-{min_cr}.yml"))
            # Immediately run polish/cascade rounds to bleed every last crossing!
            tot_imp += ro.run_target(n, best_db, steps_per_round=50000, num_rounds=3)
    return tot_imp


if __name__ == "__main__":
    best_db = ro.load_all_best()
    targets = [int(a) for a in sys.argv[1:]]
    tot = 0
    wins = []
    for n in targets:
        old = best_db[n][0]
        imp = snipe_target(n, best_db, steps=120000)
        if imp > 0:
            tot += imp
            wins.append((n, old, best_db[n][0], imp))
    print(f"\n=== WAVE 4 SNIPER COMPLETE: {len(wins)} improved, total delta = -{tot} ===", flush=True)
    for n, o, nw, d in wins:
        print(f"  n={n}: {o} -> {nw} (-{d})", flush=True)
