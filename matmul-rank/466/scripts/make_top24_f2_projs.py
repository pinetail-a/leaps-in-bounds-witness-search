"""Screen all 496 (alpha, beta) F2 projections of <5,6,6; 130> and save the top 24 distinct reduced schemes."""

from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RAW_566 = ROOT / "data" / "raw_566_130.txt"
OUT_DIR = ROOT / "data" / "f2_projs"


def build_lr_f2(alpha: int, beta: int) -> tuple[list[list[int]], list[list[int]]]:
    p = (alpha & beta & -(alpha & beta)).bit_length() - 1
    others = [i for i in range(5) if i != p]
    L = [[0] * 4 for _ in range(5)]
    for idx, o in enumerate(others):
        L[o][idx] = 1
        if (alpha >> o) & 1:
            L[p][idx] = 1
    Q = [[0] * 5 for _ in range(5)]
    for r in range(5):
        for c in range(4):
            Q[r][c] = L[r][c]
        Q[r][4] = (beta >> r) & 1
    aug = [Q[r][:] + [1 if r == c else 0 for c in range(5)] for r in range(5)]
    for col in range(5):
        piv = next(r for r in range(col, 5) if aug[r][col])
        aug[col], aug[piv] = aug[piv], aug[col]
        for r in range(5):
            if r != col and aug[r][col]:
                for c in range(10):
                    aug[r][c] ^= aug[col][c]
    R = [aug[r][5:] for r in range(4)]
    return L, R


def quick_reduce_f2(triples: list[tuple[int, int, int]]) -> list[tuple[int, int, int]]:
    s = list(triples)
    while True:
        s = [t for t in s if t[0] and t[1] and t[2]]
        changed = False
        seen_uv: dict[tuple[int, int], int] = {}
        for i, (u, v, w) in enumerate(s):
            k = (u, v)
            if k in seen_uv:
                j = seen_uv[k]
                s[j] = (u, v, s[j][2] ^ w)
                s.pop(i)
                changed = True
                break
            seen_uv[k] = i
        if changed:
            continue
        seen_uw: dict[tuple[int, int], int] = {}
        for i, (u, v, w) in enumerate(s):
            k = (u, w)
            if k in seen_uw:
                j = seen_uw[k]
                s[j] = (u, s[j][1] ^ v, w)
                s.pop(i)
                changed = True
                break
            seen_uw[k] = i
        if changed:
            continue
        seen_vw: dict[tuple[int, int], int] = {}
        for i, (u, v, w) in enumerate(s):
            k = (v, w)
            if k in seen_vw:
                j = seen_vw[k]
                s[j] = (s[j][0] ^ u, v, w)
                s.pop(i)
                changed = True
                break
            seen_vw[k] = i
        if not changed:
            break
    return s


def verify_f2_466(triples: list[tuple[int, int, int]]) -> bool:
    T = [0] * (24 * 36)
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
                T[a * 36 + b] ^= w
    for a in range(24):
        i, j = divmod(a, 6)
        for b in range(36):
            j2, k = divmod(b, 6)
            expected = (1 << (k * 4 + i)) if j == j2 else 0
            if T[a * 36 + b] != expected:
                return False
    return True


def save_f2(path: Path, triples: list[tuple[int, int, int]]) -> None:
    lines = []
    for u, v, w in triples:
        us = " ".join(str((u >> a) & 1) for a in range(24))
        vs = " ".join(str((v >> b) & 1) for b in range(36))
        ws = " ".join(str((w >> c) & 1) for c in range(24))
        lines.append(f"{us} ; {vs} ; {ws}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    lines = [l.strip() for l in RAW_566.read_text(encoding="utf-8").splitlines() if l.strip()]
    U, V_mask, W = [], [], []
    for l in lines:
        a, b, c = [[int(x) & 1 for x in p.split()] for p in l.split(";")]
        U.append(a)
        V_mask.append(sum(b[idx] << idx for idx in range(36)))
        W.append(c)

    candidates = []
    for alpha in range(1, 32):
        for beta in range(1, 32):
            if bin(alpha & beta).count("1") % 2 == 0:
                continue
            L, R = build_lr_f2(alpha, beta)
            triples = []
            for idx in range(130):
                u, vm, w = U[idx], V_mask[idx], W[idx]
                um = 0
                for i4 in range(4):
                    for j in range(6):
                        bit = 0
                        for i5 in range(5):
                            if L[i5][i4] and u[i5 * 6 + j]:
                                bit ^= 1
                        if bit:
                            um |= 1 << (i4 * 6 + j)
                if not um:
                    continue
                wm = 0
                for k in range(6):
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
            candidates.append((len(red), len(triples), alpha, beta, red))

    candidates.sort(key=lambda x: (x[0], x[1]))
    seen_keys: set[tuple[tuple[int, int, int], ...]] = set()
    saved = 0
    for r_red, r_raw, alpha, beta, red in candidates:
        key = tuple(sorted(red))
        if key in seen_keys:
            continue
        seen_keys.add(key)
        assert verify_f2_466(red), f"Failed verify on alpha={alpha:05b}, beta={beta:05b}"
        out_path = OUT_DIR / f"p{saved:02d}.txt"
        save_f2(out_path, red)
        print(f"p{saved:02d}.txt: F2_rank={r_red} (raw={r_raw}, alpha={alpha:05b}, beta={beta:05b})")
        saved += 1
        if saved >= 24:
            break


if __name__ == "__main__":
    main()
