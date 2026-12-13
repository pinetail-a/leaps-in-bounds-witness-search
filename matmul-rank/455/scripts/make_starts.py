"""Generate 11 exact <4,5,5> starting schemes over Z by projecting <5,5,5; 93> and <4,5,6; 90>."""

from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"


def parse_scheme(path: Path, nu: int, nv: int, nw: int) -> list[tuple[list[int], list[int], list[int]]]:
    triples = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        parts = [p.strip().split() for p in line.split(";")]
        assert len(parts) == 3
        u = [int(x) for x in parts[0]]
        v = [int(x) for x in parts[1]]
        w = [int(x) for x in parts[2]]
        assert len(u) == nu and len(v) == nv and len(w) == nw
        triples.append((u, v, w))
    return triples


def write_scheme(path: Path, triples: list[tuple[list[int], list[int], list[int]]]) -> None:
    lines = [
        " ".join(map(str, u)) + " ; " + " ".join(map(str, v)) + " ; " + " ".join(map(str, w))
        for u, v, w in triples
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Wrote {path} (rank={len(lines)})")


def main() -> None:
    # 1. Project <5,5,5; 93> by dropping row/col d in 0..4
    t_555 = parse_scheme(DATA_DIR / "raw_555_93.txt", 25, 25, 25)
    for d in range(5):
        out = []
        for u, v, w in t_555:
            u4 = [u[i * 5 + j] for i in range(5) if i != d for j in range(5)]
            w4 = [w[k * 5 + i] for k in range(5) for i in range(5) if i != d]
            if any(u4) and any(v) and any(w4):
                out.append((u4, v, w4))
        write_scheme(DATA_DIR / f"proj_555_d{d}.txt", out)

    # 2. Project <4,5,6; 90> by dropping col/row d in 0..5
    t_456 = parse_scheme(DATA_DIR / "raw_456_90.txt", 20, 30, 24)
    for d in range(6):
        out = []
        for u, v, w in t_456:
            v5 = [v[j * 6 + k] for j in range(5) for k in range(6) if k != d]
            w5 = [w[k * 4 + i] for k in range(6) if k != d for i in range(4)]
            if any(u) and any(v5) and any(w5):
                out.append((u, v5, w5))
        write_scheme(DATA_DIR / f"proj_456_d{d}.txt", out)


if __name__ == "__main__":
    main()
