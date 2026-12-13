import datetime
import json
import re
import subprocess
import sys
from pathlib import Path

BASE_DIR = Path(r"c:\antigravity_test\Unsolved_problem\rcn-search")
LEAPS_DIR = Path(r"c:\antigravity_test\Unsolved_problem\leaps-in-bounds")
V2_SEEDS = BASE_DIR / "v2_seeds"
V2_BEST = BASE_DIR / "v2_best"

sys.path.insert(0, str(BASE_DIR))
from harvest_seeds import no_three_collinear, rectilinear_crossings
from harvest_upstream import load_pts


def live_upstream_ub() -> dict[int, int]:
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
    best: dict[int, int] = {}
    for name in ls_res.stdout.splitlines():
        m = re.fullmatch(r"rectilinear-crossing-(\d+)-upper-(\d+)\.yml", name.strip())
        if not m:
            continue
        n, val = int(m.group(1)), int(m.group(2))
        if n not in best or val < best[n]:
            best[n] = val
    return best


def main() -> None:
    upstream_ub = live_upstream_ub()
    today_utc = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d")
    cert_dir = LEAPS_DIR / "certificates" / "rectilinear-crossing"

    exported = []
    total_saved = 0
    for n in range(26, 101):
        bf = V2_BEST / f"n{n:03d}_best.txt"
        if not bf.exists():
            continue
        pts = load_pts(bf)
        assert len(pts) == n, f"Point count mismatch for {bf}"
        prev_best = upstream_ub[n]

        # Only run exact O(n^4) check on candidate winners (or quick pre-check first)
        cr = rectilinear_crossings(pts)
        if cr < prev_best:
            assert no_three_collinear(pts), f"Collinear points in {bf}"
            diff = prev_best - cr
            total_saved += diff
            out_name = f"rectilinear-crossing-{n}-upper-{cr}.yml"
            out_path = cert_dir / out_name
            lines = [
                f"constant: rectilinear-crossing-{n}",
                "bound: upper",
                f"value: {cr}",
                "kind: witness",
                "witness:",
                "  format: points",
                "  data: |",
            ]
            for x, y in pts:
                lines.append(f"    {x},{y}")
            lines.extend([
                "submitted_by: pinetail-a",
                f"date: {today_utc}",
                "notes: >-",
                "  Found by an AI agent (Antigravity) using a C++20 1D line-sweep and",
                "  2-opt ejection search (exact __int128 orientations, 256-bit rational",
                "  sweep ordering, 2D orthogonal bounces, delete-k ruin-and-recreate,",
                "  teleport sweeps, sub-integer thin-cell auto-zoom, and cross-n",
                f"  del1/ins1 cascades) starting from the previous best ({prev_best}, -{diff}).",
            ])
            with open(out_path, "w", encoding="utf-8", newline="\n") as f:
                f.write("\n".join(lines) + "\n")
            exported.append((n, prev_best, cr, diff, out_name))
            print(f"EXPORTED {out_name}: {prev_best} -> {cr} (-{diff})", flush=True)

    manifest = {
        "date_utc": today_utc,
        "count": len(exported),
        "total_saved": total_saved,
        "certificates": [
            {"n": n, "prev_ub": prev, "new_ub": cr, "gain": diff, "file": fname}
            for n, prev, cr, diff, fname in exported
        ],
    }
    (BASE_DIR / "v2_logs" / "exported_v2.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    print(f"\nTotal exported certificates: {len(exported)} (total crossings saved: -{total_saved})")


if __name__ == "__main__":
    main()
