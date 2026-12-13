"""Screen 2016 F2 projections of <4,5,6; 90> and 496 F2 projections of <5,5,5; 93> for <4,5,5>,
saving top 12 distinct reduced schemes from each (24 total) into data/f2_projs_455/.
"""

from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
OUT_DIR = DATA_DIR / "f2_projs_455"


def build_lr_f2(dim: int, alpha: int, beta: int) -> tuple[list[list[int]], list[list[int]]]:
    p = (alpha & beta & -(alpha & beta)).bit_length() - 1
    others = [i for i in range(dim) if i != p]
    L = [[0] * (dim - 1) for _ in range(dim)]
    for idx, o in enumerate(others):
        L[o][idx] = 1
        if (alpha >> o) & 1:
            L[p][idx] = 1
    Q = [[0] * dim for _ in range(dim)]
    for r in range(dim):
        for c in range(dim - 1):
            Q[r][c] = L[r][c]
        Q[r][dim - 1] = (beta >> r) & 1
    aug = [Q[r][:] + [1 if r == c else 0 for c in range(dim)] for r in range(dim)]
    for col in range(dim):
        piv = next(r for r in range(col, dim) if aug[r][col])
        aug[col], aug[piv] = aug[piv], aug[col]
        for r in range(dim):
            if r != col and aug[r][col]:
                for c in range(2 * dim):
                    aug[r][c] ^= aug[col][c]
    R = [aug[r][dim:] for r in range(dim - 1)]
    return L, R


def quick_reduce_f2(triples: list[tuple[int, int, int]]) -> list[tuple[int, int, int]]:
    s = list(triples)
    while True:
        s = [t for t in s if t[0] and t[1] and t[2]]
        changed = False
        for slot in (2, 1, 0):
            seen: dict[tuple[int, int], int] = {}
            a_i, b_i = (0, 1) if slot == 2 else ((0, 2) if slot == 1 else (1, 2))
            for i, t in enumerate(s):
                k = (t[a_i], t[b_i])
                if k in seen:
                    j = seen[k]
                    lst = list(s[j])
                    lst[slot] ^= t[slot]
                    s[j] = (lst[0], lst[1], lst[2])
                    s.pop(i)
                    changed = True
                    break
                seen[k] = i
            if changed:
                break
        if not changed:
            break
    return s


def verify_f2_455(triples: list[tuple[int, int, int]]) -> bool:
    T = [0] * (20 * 25)
    for u, v, w in triples:
        um = u
        while um:
            lsb = um & -um
            a = lsb.bit_length() - 1
            um ^= lsb
            vm = v
            while vm:
                vsb = vm & -vm
                b = vsb.bit_length() - 1
                vm ^= vsb
                T[a * 25 + b] ^= w
    for a in range(20):
        i, j = divmod(a, 5)
        for b in range(25):
            j2, k = divmod(b, 5)
            expected = (1 << (k * 4 + i)) if j == j2 else 0
            if T[a * 25 + b] != expected:
                return False
    return True


def save_f2(path: Path, triples: list[tuple[int, int, int]]) -> None:
    lines = []
    for u, v, w in triples:
        us = " ".join(str((u >> a) & 1) for a in range(20))
        vs = " ".join(str((v >> b) & 1) for b in range(25))
        ws = " ".join(str((w >> c) & 1) for c in range(20))
        lines.append(f"{us} ; {vs} ; {ws}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Screen <4,5,6; 90> (2016 pairs, project k: 6 -> 5)
    lines_456 = [l.strip() for l in (DATA_DIR / "raw_456_90.txt").read_text(encoding="utf-8").splitlines() if l.strip()]
    U456, V456, W456 = [], [], []
    V_cols, W_rows = [], []
    for l in lines_456:
        a, b, c = [[int(x) & 1 for x in p.split()] for p in l.split(";")]
        U456.append(sum(a[idx] << idx for idx in range(20)))
        V456.append(b)
        W456.append(c)
        vc = []
        for j in range(5):
            m = 0
            for k in range(6):
                if b[j * 6 + k]:
                    m |= 1 << k
            if m:
                vc.append(m)
        wr = []
        for i in range(4):
            m = 0
            for k in range(6):
                if c[k * 4 + i]:
                    m |= 1 << k
            if m:
                wr.append(m)
        V_cols.append(vc)
        W_rows.append(wr)

    raw_456_cands = []
    for alpha in range(1, 64):
        for beta in range(1, 64):
            if bin(alpha & beta).count("1") % 2 == 0:
                continue
            nz = 0
            for idx in range(len(lines_456)):
                if all(m == beta for m in V_cols[idx]) or all(m == alpha for m in W_rows[idx]):
                    continue
                nz += 1
            raw_456_cands.append((nz, alpha, beta))
    raw_456_cands.sort()

    cands_456 = []
    for _, alpha, beta in raw_456_cands[:120]:
        L, R = build_lr_f2(6, alpha, beta)
        triples = []
        for idx in range(len(lines_456)):
            um, v, w = U456[idx], V456[idx], W456[idx]
            vm = 0
            for j in range(5):
                for k5 in range(5):
                    bit = 0
                    for k6 in range(6):
                        if R[k5][k6] and v[j * 6 + k6]:
                            bit ^= 1
                    if bit:
                        vm |= 1 << (j * 5 + k5)
            if not vm:
                continue
            wm = 0
            for k5 in range(5):
                for i in range(4):
                    bit = 0
                    for k6 in range(6):
                        if L[k6][k5] and w[k6 * 4 + i]:
                            bit ^= 1
                    if bit:
                        wm |= 1 << (k5 * 4 + i)
            if not wm:
                continue
            triples.append((um, vm, wm))
        red = quick_reduce_f2(triples)
        cands_456.append((len(red), len(triples), alpha, beta, red))
    cands_456.sort(key=lambda x: (x[0], x[1]))

    # 2. Screen <5,5,5; 93> (496 pairs, project i: 5 -> 4)
    lines_555 = [l.strip() for l in (DATA_DIR / "raw_555_93.txt").read_text(encoding="utf-8").splitlines() if l.strip()]
    U555, V555, W555 = [], [], []
    for l in lines_555:
        a, b, c = [[int(x) & 1 for x in p.split()] for p in l.split(";")]
        U555.append(a)
        V555.append(sum(b[idx] << idx for idx in range(25)))
        W555.append(c)

    cands_555 = []
    for alpha in range(1, 32):
        for beta in range(1, 32):
            if bin(alpha & beta).count("1") % 2 == 0:
                continue
            L, R = build_lr_f2(5, alpha, beta)
            triples = []
            for idx in range(len(lines_555)):
                u, vm, w = U555[idx], V555[idx], W555[idx]
                um = 0
                for i4 in range(4):
                    for j in range(5):
                        bit = 0
                        for i5 in range(5):
                            if L[i5][i4] and u[i5 * 5 + j]:
                                bit ^= 1
                        if bit:
                            um |= 1 << (i4 * 5 + j)
                if not um:
                    continue
                wm = 0
                for k in range(5):
                    for i4 in range(4):
                        bit = 0
                        for i5 in range(5):
                            if R[i4][i5] and w[k * 5 + i5]:
                                bit ^= 1
                        if bit:
                            wm |= 1 << (k * 4 + i4)
                if not wm:
                    continue
                triples.append((um, vm, wm))
            red = quick_reduce_f2(triples)
            cands_555.append((len(red), len(triples), alpha, beta, red))
    cands_555.sort(key=lambda x: (x[0], x[1]))

    seen: set[tuple[tuple[int, int, int], ...]] = set()
    saved = 0
    for src_name, pool in [("456", cands_456), ("555", cands_555)]:
        cnt = 0
        for r_red, r_raw, alpha, beta, red in pool:
            key = tuple(sorted(red))
            if key in seen:
                continue
            seen.add(key)
            assert verify_f2_455(red), f"Verify failed on {src_name} alpha={alpha} beta={beta}"
            p = OUT_DIR / f"p{saved:02d}.txt"
            save_f2(p, red)
            print(f"{p.name} ({src_name}): F2_rank={r_red} (raw={r_raw}, alpha={alpha:b}, beta={beta:b})")
            saved += 1
            cnt += 1
            if cnt >= 12:
                break


if __name__ == "__main__":
    main()
