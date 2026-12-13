"""Exact verifier for <4,6,6> matrix multiplication tensor decompositions.

Convention (trace(A B C)):
  a = i * 6 + j   (i in 0..3, j in 0..5)  -> length 24
  b = j * 6 + k   (j in 0..5, k in 0..5)  -> length 36
  c = k * 4 + i   (k in 0..5, i in 0..3)  -> length 24
"""

from __future__ import annotations

import math
import sys
from fractions import Fraction
from pathlib import Path


def lcm_list(nums: list[int]) -> int:
    res = 1
    for n in nums:
        res = math.lcm(res, n)
    return res


def load_scheme(path: Path) -> tuple[list[list[Fraction]], list[list[Fraction]], list[list[Fraction]]]:
    U: list[list[Fraction]] = []
    V: list[list[Fraction]] = []
    W: list[list[Fraction]] = []
    for line_no, raw in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = [p.strip().split() for p in line.split(";")]
        if len(parts) != 3:
            raise ValueError(f"Line {line_no}: expected 3 semicolon-separated parts, got {len(parts)}")
        u_str, v_str, w_str = parts
        if len(u_str) != 24 or len(v_str) != 36 or len(w_str) != 24:
            raise ValueError(
                f"Line {line_no}: expected lengths (24, 36, 24), got ({len(u_str)}, {len(v_str)}, {len(w_str)})"
            )
        U.append([Fraction(x) for x in u_str])
        V.append([Fraction(x) for x in v_str])
        W.append([Fraction(x) for x in w_str])
    return U, V, W


def verify_scheme(path: Path) -> tuple[bool, int, int]:
    U, V, W = load_scheme(path)
    rank = len(U)

    # Exact integer scaling via per-slot LCM of denominators
    lcm_u = lcm_list([x.denominator for row in U for x in row])
    lcm_v = lcm_list([x.denominator for row in V for x in row])
    lcm_w = lcm_list([x.denominator for row in W for x in row])
    scale = lcm_u * lcm_v * lcm_w

    Ui = [[int(x * lcm_u) for x in row] for row in U]
    Vi = [[int(x * lcm_v) for x in row] for row in V]
    Wi = [[int(x * lcm_w) for x in row] for row in W]

    # Accumulate T[a][b][c] = sum_l Ui[l][a] * Vi[l][b] * Wi[l][c]
    T = [[[0] * 24 for _ in range(36)] for _ in range(24)]
    for l in range(rank):
        ul, vl, wl = Ui[l], Vi[l], Wi[l]
        nz_u = [(a, ua) for a, ua in enumerate(ul) if ua != 0]
        nz_v = [(b, vb) for b, vb in enumerate(vl) if vb != 0]
        nz_w = [(c, wc) for c, wc in enumerate(wl) if wc != 0]
        for a, ua in nz_u:
            Ta = T[a]
            for b, vb in nz_v:
                uavb = ua * vb
                Tab = Ta[b]
                for c, wc in nz_w:
                    Tab[c] += uavb * wc

    # Compare against exact <4,6,6> tensor scaled by `scale`
    diffs = 0
    for a in range(24):
        i, j = divmod(a, 6)
        for b in range(36):
            j2, k = divmod(b, 6)
            for c in range(24):
                k2, i2 = divmod(c, 4)
                expected = scale if (i == i2 and j == j2 and k == k2) else 0
                if T[a][b][c] != expected:
                    diffs += 1
    return diffs == 0, rank, diffs


def main() -> int:
    if len(sys.argv) < 2:
        print("Usage: python scripts/verify.py <scheme.txt> [...]", file=sys.stderr)
        return 2
    all_ok = True
    for arg in sys.argv[1:]:
        p = Path(arg)
        ok, rank, diffs = verify_scheme(p)
        status = "EXACT MATCH" if ok else f"MISMATCH ({diffs} diffs)"
        print(f"{p}: {status}, rank={rank}")
        if not ok:
            all_ok = False
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
