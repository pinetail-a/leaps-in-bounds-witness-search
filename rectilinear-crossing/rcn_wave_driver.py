import argparse
import concurrent.futures
import json
import os
import subprocess
import sys
import threading
import time
from pathlib import Path

BASE_DIR = Path(r"c:\antigravity_test\Unsolved_problem\rcn-search")
V2_SEEDS = BASE_DIR / "v2_seeds"
V2_BEST = BASE_DIR / "v2_best"
V2_LOGS = BASE_DIR / "v2_logs"
XSEED_DIR = V2_LOGS / "xseeds"
SWEEP_EXE = BASE_DIR / "rcn_teleport_sweep.exe"
XSEED_EXE = BASE_DIR / "rcn_xseed.exe"

sys.path.insert(0, str(BASE_DIR))
from harvest_upstream import exact_verify_fast, load_pts, save_pts


class BestManager:
    def __init__(self, baseline: dict):
        self.baseline = baseline
        self.lock = threading.Lock()
        self.best_cr: dict[int, int] = {}
        self.best_file: dict[int, Path] = {}
        V2_BEST.mkdir(parents=True, exist_ok=True)
        for k, info in baseline.items():
            n = int(k)
            bf = V2_BEST / f"n{n:03d}_best.txt"
            if bf.exists():
                pts = load_pts(bf)
                cr = exact_verify_fast(pts)
                if cr is not None and cr <= info["upstream_ub"]:
                    self.best_cr[n] = cr
                    self.best_file[n] = bf
                    continue
            pts = load_pts(Path(info["seed_file"]))
            save_pts(bf, pts)
            self.best_cr[n] = info["upstream_ub"]
            self.best_file[n] = bf

    def maybe_update(self, n: int, cand_path: Path, source: str) -> tuple[bool, int, int]:
        if not cand_path.exists():
            return False, self.best_cr[n], -1
        pts = load_pts(cand_path)
        if len(pts) != n:
            return False, self.best_cr[n], -1
        cr = exact_verify_fast(pts)
        if cr is None:
            return False, self.best_cr[n], -1
        with self.lock:
            old = self.best_cr[n]
            if cr < old:
                self.best_cr[n] = cr
                tmp_bf = self.best_file[n].with_suffix(".tmp")
                save_pts(tmp_bf, pts)
                os.replace(tmp_bf, self.best_file[n])
                up = self.baseline[str(n)]["upstream_ub"]
                ev_line = json.dumps({
                    "ts": time.strftime("%Y-%m-%d %H:%M:%S"),
                    "n": n,
                    "upstream_ub": up,
                    "old_cr": old,
                    "new_cr": cr,
                    "total_gain": up - cr,
                    "source": source,
                })
                with open(V2_LOGS / "improvements.jsonl", "a", encoding="utf-8") as f:
                    f.write(ev_line + "\n")
                return True, old, cr
            return False, old, cr

    def snapshot_input(self, n: int, tag: str) -> Path:
        with self.lock:
            pts = load_pts(self.best_file[n])
        snap = V2_LOGS / f"in_n{n:03d}_{tag}.txt"
        save_pts(snap, pts)
        return snap


def run_sweep_job(mgr: BestManager, job: tuple[int, Path | None, float, int, int, int, str]) -> dict:
    n, explicit_in, sec, seed, mode, init_scale, tag = job
    cleanup_in = False
    if explicit_in is None:
        in_path = mgr.snapshot_input(n, f"{tag}_s{seed}")
        cleanup_in = True
    else:
        in_path = explicit_in
    out_path = V2_LOGS / f"out_n{n:03d}_{tag}_m{mode}_s{seed}.txt"
    cmd = [
        str(SWEEP_EXE),
        str(in_path),
        str(out_path),
        str(sec),
        str(seed),
        str(mode),
        str(init_scale),
    ]
    t0 = time.time()
    res = subprocess.run(cmd, capture_output=True, text=True)
    dt = time.time() - t0
    improved = False
    old_cr = mgr.best_cr[n]
    new_cr = -1
    if res.returncode == 0 and out_path.exists():
        improved, old_cr, new_cr = mgr.maybe_update(n, out_path, f"{tag}_m{mode}_s{seed}")
    if out_path.exists():
        out_path.unlink()
    if cleanup_in and in_path.exists():
        in_path.unlink()
    return {
        "n": n,
        "mode": mode,
        "seed": seed,
        "tag": tag,
        "rc": res.returncode,
        "stdout": res.stdout.strip(),
        "stderr": res.stderr.strip(),
        "elapsed": dt,
        "improved": improved,
        "old_cr": old_cr,
        "new_cr": new_cr,
    }


def run_batch(mgr: BestManager, jobs: list, workers: int, label: str) -> list[tuple[int, int, int]]:
    print(f"\n=== {label}: {len(jobs)} jobs on {workers} workers ===", flush=True)
    wins = []
    t_start = time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(run_sweep_job, mgr, j) for j in jobs]
        for idx, fut in enumerate(concurrent.futures.as_completed(futs), 1):
            r = fut.result()
            n = r["n"]
            up = mgr.baseline[str(n)]["upstream_ub"]
            if r["rc"] != 0:
                print(f"  [ERR] ({idx}/{len(jobs)}) n={n} m={r['mode']} rc={r['rc']} err={r['stderr']}", flush=True)
                continue
            if r["improved"]:
                msg = f"*** NEW RECORD! {r['old_cr']} -> {r['new_cr']} (vs upstream {up}: -{up - r['new_cr']}) ***"
                wins.append((n, r["old_cr"], r["new_cr"]))
            else:
                msg = f"best={mgr.best_cr[n]} (run={r['new_cr']}, up={up})"
            print(f"  [{idx:3d}/{len(jobs):3d}] n={n:3d} m={r['mode']} {r['tag']} ({r['elapsed']:.1f}s): {r['stdout']} | {msg}", flush=True)
    print(f"=== {label} finished in {time.time() - t_start:.1f}s: {len(wins)} improvements ===", flush=True)
    return wins


def generate_xseeds_for_targets(mgr: BestManager, targets: list[int], workers: int, ins_lines: int = 240, proj_out: int = 4, seed_offset: int = 0) -> dict[int, list[tuple[str, Path, int]]]:
    XSEED_DIR.mkdir(parents=True, exist_ok=True)
    cands: dict[int, list[tuple[str, Path, int]]] = {n: [] for n in targets}

    def worker_n(n: int):
        local_list = []
        # 1) del1 from n+1 -> n
        if (n + 1) in mgr.best_file:
            in_p1 = mgr.snapshot_input(n + 1, f"xdel_{n}")
            pref = XSEED_DIR / f"n{n:03d}_del1"
            r = subprocess.run([str(XSEED_EXE), "del1", str(in_p1), str(pref), "2"], capture_output=True, text=True)
            in_p1.unlink(missing_ok=True)
            if r.returncode == 0:
                for k in range(2):
                    fp = Path(f"{pref}_{k}.txt")
                    if fp.exists():
                        cr = exact_verify_fast(load_pts(fp))
                        if cr is not None:
                            local_list.append((f"del1_{k}", fp, cr))
                            mgr.maybe_update(n, fp, f"xseed_del1_{k}")
        # 2) ins1 from n-1 -> n
        if (n - 1) in mgr.best_file:
            in_m1 = mgr.snapshot_input(n - 1, f"xins_{n}")
            out_ins = XSEED_DIR / f"n{n:03d}_ins1.txt"
            r = subprocess.run([str(XSEED_EXE), "ins1", str(in_m1), str(out_ins), str(ins_lines), str(7000 + seed_offset + n)], capture_output=True, text=True)
            in_m1.unlink(missing_ok=True)
            if r.returncode == 0 and out_ins.exists():
                cr = exact_verify_fast(load_pts(out_ins))
                if cr is not None:
                    local_list.append(("ins1", out_ins, cr))
                    mgr.maybe_update(n, out_ins, "xseed_ins1")
        # 3) proj on n
        in_self = mgr.snapshot_input(n, f"xproj_{n}")
        pref_p = XSEED_DIR / f"n{n:03d}_proj"
        r = subprocess.run([str(XSEED_EXE), "proj", str(in_self), str(pref_p), str(proj_out), str(8000 + n)], capture_output=True, text=True)
        in_self.unlink(missing_ok=True)
        if r.returncode == 0:
            cut_p = Path(f"{pref_p}_cut.txt")
            if cut_p.exists():
                cr = exact_verify_fast(load_pts(cut_p))
                if cr is not None:
                    local_list.append(("proj_cut", cut_p, cr))
                    mgr.maybe_update(n, cut_p, "xseed_proj_cut")
            for k in range(proj_out):
                op = Path(f"{pref_p}_out{k}.txt")
                if op.exists():
                    cr = exact_verify_fast(load_pts(op))
                    if cr is not None:
                        local_list.append((f"proj_out{k}", op, cr))
        return n, local_list

    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        for n, lst in ex.map(worker_n, targets):
            cands[n] = lst
    return cands


def print_summary(mgr: BestManager):
    print("\n=== SUMMARY OF CURRENT IMPROVEMENTS VS UPSTREAM/MAIN ===", flush=True)
    improved = []
    for n in range(26, 101):
        up = mgr.baseline[str(n)]["upstream_ub"]
        cur = mgr.best_cr[n]
        if cur < up:
            improved.append((n, up, cur, up - cur))
    total_gain = sum(g for _, _, _, g in improved)
    for n, up, cur, g in improved:
        print(f"  n={n:3d}: {up:>8} -> {cur:>8} (-{g})", flush=True)
    print(f"Total improved n: {len(improved)} | Total crossings saved: -{total_gain}", flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage", required=True, choices=[
        "xseed", "wave1a", "wave1b", "wave1c", "cascade", "wave2a", "wave2b", "wave3", "summary"
    ])
    parser.add_argument("--workers", type=int, default=10)
    parser.add_argument("--sec", type=float, default=0.0, help="Override duration per job if > 0")
    parser.add_argument("--seed-offset", type=int, default=0, help="Offset added to worker seeds")
    parser.add_argument("--targets", type=str, default="", help="Optional comma-separated target n list")
    args = parser.parse_args()
    soff = args.seed_offset
    explicit_targets = [int(x.strip()) for x in args.targets.split(",") if x.strip()] if args.targets else []

    V2_LOGS.mkdir(parents=True, exist_ok=True)
    baseline = json.loads((V2_SEEDS / "baseline_v2.json").read_text(encoding="utf-8"))
    mgr = BestManager(baseline)

    if args.stage == "summary":
        print_summary(mgr)
        return

    if args.stage == "xseed":
        targets = [28, 29] + list(range(31, 101))
        print(f"Generating cross-n (del1/ins1) and projective seeds for {len(targets)} open targets...", flush=True)
        cands = generate_xseeds_for_targets(mgr, targets, args.workers, ins_lines=220, proj_out=4)
        promising = []
        recent_neighbors = {65, 66, 67, 68, 69, 71, 72, 73, 74, 75, 76, 77, 78, 80, 81, 86, 87, 88, 91, 92, 93, 94, 95, 96, 97, 98, 99, 100}
        print("\n--- Cross-n gap table (del1 / ins1 vs upstream_ub) ---")
        for n in targets:
            up = baseline[str(n)]["upstream_ub"]
            best_del = min((c for c in cands[n] if c[0].startswith("del1")), key=lambda x: x[2], default=None)
            best_ins = min((c for c in cands[n] if c[0] == "ins1"), key=lambda x: x[2], default=None)
            d_gap = (best_del[2] - up) if best_del else 999999
            i_gap = (best_ins[2] - up) if best_ins else 999999
            if min(d_gap, i_gap) <= 120 or n in recent_neighbors:
                print(f"  n={n:3d} up={up:>8}: del1_gap={d_gap:+6d}  ins1_gap={i_gap:+6d}")
            if best_del and (d_gap <= 80 or n in {75, 86, 98, 72, 67, 91, 93, 96}):
                promising.append((n, best_del[1], d_gap))
            if best_ins and (i_gap <= 80 or n in {77, 88, 100, 74, 69, 93, 95, 98}):
                promising.append((n, best_ins[1], i_gap))

        # Sort by smallest gap and take top 24 for 90s sweep
        promising.sort(key=lambda x: x[2])
        promising = promising[:24]
        sec = args.sec if args.sec > 0 else 90.0
        jobs = [(n, fp, sec, 10000 + idx, 0, 1, f"xseed_{fp.stem}") for idx, (n, fp, _) in enumerate(promising)]
        run_batch(mgr, jobs, args.workers, "XSEED Top Promising Cross-n Sweeps")

    elif args.stage == "wave1a":
        targets = [64, 65, 69, 70, 71, 74, 75, 78, 81, 84, 86, 96, 98]
        sec = args.sec if args.sec > 0 else 240.0
        jobs = []
        for n in targets:
            jobs.append((n, None, sec, 20000 + n, 0, 1, "w1a"))
            jobs.append((n, None, sec, 21000 + n, 1, 1, "w1a"))
        run_batch(mgr, jobs, args.workers, "WAVE 1A (Priority Untouched High-n)")

    elif args.stage == "wave1b":
        targets = [66, 67, 68, 72, 73, 76, 77, 79, 80, 82, 83, 85, 87, 88, 89, 90, 91, 92, 93, 94, 95, 97, 99, 100]
        sec0 = args.sec if args.sec > 0 else 240.0
        sec1 = args.sec if args.sec > 0 else 180.0
        jobs = []
        for n in targets:
            jobs.append((n, None, sec0, 30000 + n, 0, 1, "w1b"))
            jobs.append((n, None, sec1, 31000 + n, 1, 1, "w1b"))
        run_batch(mgr, jobs, args.workers, "WAVE 1B (Active High-n)")

    elif args.stage == "wave1c":
        targets = list(range(40, 64))
        sec = args.sec if args.sec > 0 else 180.0
        jobs = []
        for n in targets:
            jobs.append((n, None, sec, 40000 + n, 0, 1, "w1c"))
            jobs.append((n, None, sec, 41000 + n, 1, 1, "w1c"))
            p0 = XSEED_DIR / f"n{n:03d}_proj_out0.txt"
            if p0.exists():
                jobs.append((n, p0, sec * 0.85, 42000 + n, 0, 1, "w1c_proj"))
        run_batch(mgr, jobs, args.workers, "WAVE 1C (Mid-n 40..63 + Projective)")

    elif args.stage == "cascade":
        if explicit_targets:
            neighbors = sorted({m for m in explicit_targets if 28 <= m <= 100 and m != 30})
        else:
            winners = [n for n in range(28, 101) if mgr.best_cr[n] < baseline[str(n)]["upstream_ub"]]
            neighbors = sorted({m for n in winners for m in (n - 1, n + 1) if 28 <= m <= 100 and m != 30})
        if not neighbors:
            print("No improvements yet to cascade.", flush=True)
            return
        print(f"Cascading del1/ins1 to {len(neighbors)} neighbors: {neighbors}", flush=True)
        cands = generate_xseeds_for_targets(mgr, neighbors, args.workers, ins_lines=250, proj_out=0, seed_offset=soff)
        sec = args.sec if args.sec > 0 else 180.0
        jobs = []
        for n in neighbors:
            up = baseline[str(n)]["upstream_ub"]
            for tag, fp, cr in cands[n]:
                if cr <= up + max(130, 3 * n):
                    jobs.append((n, fp, sec, 50000 + soff + n, 0, 1, f"casc_{tag}"))
        if jobs:
            run_batch(mgr, jobs, args.workers, "CASCADE Cross-n Sweeps")

    elif args.stage == "wave2a":
        # Deep 600s escalation on high-n >= 64 + any mid-n winner
        mid_winners = [n for n in range(40, 64) if mgr.best_cr[n] < baseline[str(n)]["upstream_ub"]]
        targets = sorted(set(list(range(64, 101)) + mid_winners))
        sec = args.sec if args.sec > 0 else 600.0
        jobs = []
        for n in targets:
            jobs.append((n, None, sec, 60000 + n, 0, 1, "w2a"))
            jobs.append((n, None, sec * 0.75, 61000 + n, 1, 1, "w2a"))
            # Also try projective remapped seed if available
            p1 = XSEED_DIR / f"n{n:03d}_proj_out1.txt"
            if not p1.exists():
                p1 = XSEED_DIR / f"n{n:03d}_proj_out0.txt"
            if p1.exists():
                jobs.append((n, p1, sec * 0.6, 62000 + n, 0, 1, "w2a_proj"))
        run_batch(mgr, jobs, args.workers, "WAVE 2A (Deep 600s Multi-Seed High-n + Winners)")

    elif args.stage == "wave2b":
        # Prestige literature records + small n
        lit_targets = [42, 44, 45, 47, 49, 50, 51, 52, 53, 54, 55, 56, 58, 59, 62, 71, 75]
        small_targets = [28, 29] + list(range(31, 40))
        sec_lit = args.sec if args.sec > 0 else 420.0
        sec_sm = args.sec if args.sec > 0 else 150.0
        jobs = []
        for n in lit_targets:
            jobs.append((n, None, sec_lit, 70000 + n, 1, 1, "w2b_lit"))
            jobs.append((n, None, sec_lit * 0.75, 71000 + n, 0, 1, "w2b_lit"))
            for k in (1, 2):
                pk = XSEED_DIR / f"n{n:03d}_proj_out{k}.txt"
                if pk.exists():
                    jobs.append((n, pk, sec_lit * 0.6, 72000 + k * 200 + n, 1, 1, f"w2b_p{k}"))
        for n in small_targets:
            jobs.append((n, None, sec_sm, 73000 + n, 1, 1, "w2b_sm"))
            p0 = XSEED_DIR / f"n{n:03d}_proj_out0.txt"
            if p0.exists():
                jobs.append((n, p0, sec_sm, 74000 + n, 1, 1, "w2b_sm_p0"))
        run_batch(mgr, jobs, args.workers, "WAVE 2B (Prestige Literature Targets & Small n)")

    elif args.stage == "wave3":
        winners = [n for n in range(28, 101) if mgr.best_cr[n] < baseline[str(n)]["upstream_ub"]]
        if not winners:
            print("No winners to polish.", flush=True)
            return
        sec = args.sec if args.sec > 0 else 240.0
        jobs = []
        for n in winners:
            jobs.append((n, None, sec, 80000 + n, 2, 1, "w3_pol"))
            jobs.append((n, None, sec, 81000 + n, 0, 1, "w3_sa"))
        run_batch(mgr, jobs, args.workers, "WAVE 3 (Final Exhaustive Polish on All Winners)")

    print_summary(mgr)


if __name__ == "__main__":
    main()
