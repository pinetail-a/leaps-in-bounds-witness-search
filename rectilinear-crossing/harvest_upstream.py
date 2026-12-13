import functools
import json
import math
import re
import subprocess
from pathlib import Path

LEAPS_DIR = Path(r"c:\antigravity_test\Unsolved_problem\leaps-in-bounds")
BASE_DIR = Path(r"c:\antigravity_test\Unsolved_problem\rcn-search")
V2_SEEDS_DIR = BASE_DIR / "v2_seeds"
V2_BEST_DIR = BASE_DIR / "v2_best"


def load_pts(path: Path) -> list[tuple[int, int]]:
    lines = path.read_text(encoding="utf-8").strip().splitlines()
    n = int(lines[0].strip())
    pts = []
    for line in lines[1 : n + 1]:
        x, y = map(int, line.split())
        pts.append((x, y))
    assert len(pts) == n
    return pts


def save_pts(path: Path, pts: list[tuple[int, int]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        f.write(f"{len(pts)}\n")
        for x, y in pts:
            f.write(f"{x} {y}\n")


def read_integer_points(data: str) -> list[tuple[int, int]]:
    points = []
    for word in data.split():
        match = re.fullmatch(r"(-?\d+),(-?\d+)", word)
        if not match:
            raise ValueError(f"Bad point {word!r}")
        points.append((int(match.group(1)), int(match.group(2))))
    return points


def exact_verify_fast(pts: list[tuple[int, int]]) -> int | None:
    """Exact O(n^2 log n) general-position check and rectilinear crossing count in Python arbitrary-precision ints."""
    n = len(pts)
    if len(set(pts)) != n:
        return None
    sum_lr = 0
    for i in range(n):
        xi, yi = pts[i]
        dirs = []
        for j in range(n):
            if i == j:
                continue
            dx = pts[j][0] - xi
            dy = pts[j][1] - yi
            if dy < 0 or (dy == 0 and dx < 0):
                dirs.append((-dx, -dy, -1, j))
            else:
                dirs.append((dx, dy, 1, j))

        def cmp_dir(a, b):
            det = a[0] * b[1] - a[1] * b[0]
            if det > 0:
                return -1
            if det < 0:
                return 1
            return 0

        dirs.sort(key=functools.cmp_to_key(cmp_dir))
        for k in range(len(dirs) - 1):
            if dirs[k][0] * dirs[k + 1][1] == dirs[k][1] * dirs[k + 1][0]:
                return None

        m = len(dirs)
        tot_pos = sum(1 for d in dirs if d[2] > 0)
        tot_neg = m - tot_pos
        pref_pos = 0
        pref_neg = 0
        for dx, dy, s, j in dirs:
            suf_pos = tot_pos - pref_pos - (1 if s > 0 else 0)
            suf_neg = tot_neg - pref_neg - (1 if s < 0 else 0)
            lcnt = (suf_pos + pref_neg) if s > 0 else (suf_neg + pref_pos)
            if i < j:
                sum_lr += lcnt * ((n - 2) - lcnt)
            if s > 0:
                pref_pos += 1
            else:
                pref_neg += 1

    return 3 * math.comb(n, 4) - sum_lr


def git_show(ref_path: str) -> str:
    res = subprocess.run(
        ["git", "-C", str(LEAPS_DIR), "show", f"upstream/main:{ref_path}"],
        capture_output=True,
        text=True,
        encoding="utf-8",
        check=True,
    )
    return res.stdout


def main() -> None:
    V2_SEEDS_DIR.mkdir(parents=True, exist_ok=True)
    V2_BEST_DIR.mkdir(parents=True, exist_ok=True)

    ls_res = subprocess.run(
        [
            "git",
            "-C",
            str(LEAPS_DIR),
            "ls-tree",
            "--name-only",
            "upstream/main:certificates/rectilinear-crossing",
        ],
        capture_output=True,
        text=True,
        encoding="utf-8",
        check=True,
    )

    cert_best: dict[int, tuple[int, str]] = {}
    for name in ls_res.stdout.splitlines():
        name = name.strip()
        m = re.fullmatch(r"rectilinear-crossing-(\d+)-upper-(\d+)\.yml", name)
        if not m:
            continue
        n, val = int(m.group(1)), int(m.group(2))
        if n not in cert_best or val < cert_best[n][0]:
            cert_best[n] = (val, name)

    baseline = {}
    for n in range(26, 101):
        if n not in cert_best:
            raise RuntimeError(f"Missing certificate for n={n} in upstream/main")
        ub, cert_name = cert_best[n]
        yml_txt = git_show(f"certificates/rectilinear-crossing/{cert_name}")
        m_data = re.search(r"data:\s*\|\r?\n((?:[ \t]+-?\d+,-?\d+\r?\n?)+)", yml_txt)
        if not m_data:
            raise RuntimeError(f"Failed to parse witness data in {cert_name}")
        pts = read_integer_points(m_data.group(1))
        if len(pts) != n:
            raise RuntimeError(f"Point count mismatch for {cert_name}: {len(pts)} != {n}")

        cr = exact_verify_fast(pts)
        if cr is None:
            raise RuntimeError(f"Collinear/duplicate points in {cert_name}")
        if cr != ub:
            raise RuntimeError(f"Crossing count mismatch for {cert_name}: {cr} != {ub}")

        seed_file = V2_SEEDS_DIR / f"n{n:03d}.txt"
        save_pts(seed_file, pts)

        best_file = V2_BEST_DIR / f"n{n:03d}_best.txt"
        keep_existing = False
        if best_file.exists():
            old_pts = load_pts(best_file)
            if len(old_pts) == n:
                old_cr = exact_verify_fast(old_pts)
                if old_cr is not None and old_cr < ub:
                    keep_existing = True
        if not keep_existing:
            save_pts(best_file, pts)

        baseline[str(n)] = {
            "n": n,
            "upstream_ub": ub,
            "cert_file": cert_name,
            "seed_file": str(seed_file),
        }

    baseline_path = V2_SEEDS_DIR / "baseline_v2.json"
    baseline_path.write_text(json.dumps(baseline, indent=2) + "\n", encoding="utf-8")

    spot = [26, 28, 30, 46, 61, 66, 67, 68, 72, 73, 76, 77, 79, 87, 99, 100]
    print(f"Harvested {len(baseline)} upstream certificates (n=26..100).")
    for n in spot:
        info = baseline[str(n)]
        print(f"  n={n:3d}: upstream_ub={info['upstream_ub']:>8} ({info['cert_file']})")


if __name__ == "__main__":
    main()
