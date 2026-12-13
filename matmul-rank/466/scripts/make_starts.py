"""Build high-connectivity starting schemes for <4,6,6>:
1. data/start_112.txt: two copies of <2,6,6; 56> along i in {0,1} and {2,3}
2. data/start_114.txt: <4,5,6; 90> for j in {0..4} + 24 schoolbook triples for j = 5
3. data/start_144.txt: standard schoolbook <4,6,6; 144>
"""

from __future__ import annotations

import urllib.request
from pathlib import Path

DATA_DIR = Path(__file__).resolve().parent.parent / "data"


def parse_scheme(text: str, nu: int, nv: int, nw: int) -> list[tuple[list[int], list[int], list[int]]]:
    triples = []
    for raw in text.splitlines():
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
    lines = []
    for u, v, w in triples:
        lines.append(
            " ".join(map(str, u)) + " ; " + " ".join(map(str, v)) + " ; " + " ".join(map(str, w))
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)

    # 1. <2,6,6; 56> -> start_112.txt
    url_266 = "https://raw.githubusercontent.com/daniel-munro/leaps-in-bounds/main/certificates/matmul-rank/matmul-rank-2-6-6-upper-56.txt"
    txt_266 = urllib.request.urlopen(url_266).read().decode("utf-8")
    t_266 = parse_scheme(txt_266, 12, 36, 12)
    assert len(t_266) == 56

    s112 = []
    for copy_idx in (0, 1):
        i_off = copy_idx * 2
        for u, v, w in t_266:
            u466 = [0] * 24
            v466 = list(v)
            w466 = [0] * 24
            for i in range(2):
                for j in range(6):
                    u466[(i + i_off) * 6 + j] = u[i * 6 + j]
            for k in range(6):
                for i in range(2):
                    w466[k * 4 + (i + i_off)] = w[k * 2 + i]
            s112.append((u466, v466, w466))
    write_scheme(DATA_DIR / "start_112.txt", s112)
    print(f"Wrote {DATA_DIR / 'start_112.txt'} (rank={len(s112)})")

    # 2. <4,5,6; 90> + 24 -> start_114.txt
    url_456 = "https://raw.githubusercontent.com/daniel-munro/leaps-in-bounds/main/certificates/matmul-rank/matmul-rank-4-5-6-upper-90.txt"
    txt_456 = urllib.request.urlopen(url_456).read().decode("utf-8")
    t_456 = parse_scheme(txt_456, 20, 30, 24)
    assert len(t_456) == 90

    s114 = []
    for u, v, w in t_456:
        u466 = [0] * 24
        v466 = [0] * 36
        w466 = list(w)
        for i in range(4):
            for j in range(5):
                u466[i * 6 + j] = u[i * 5 + j]
        for j in range(5):
            for k in range(6):
                v466[j * 6 + k] = v[j * 6 + k]
        s114.append((u466, v466, w466))
    for i in range(4):
        for k in range(6):
            u466 = [0] * 24
            v466 = [0] * 36
            w466 = [0] * 24
            u466[i * 6 + 5] = 1
            v466[5 * 6 + k] = 1
            w466[k * 4 + i] = 1
            s114.append((u466, v466, w466))
    write_scheme(DATA_DIR / "start_114.txt", s114)
    print(f"Wrote {DATA_DIR / 'start_114.txt'} (rank={len(s114)})")

    # 3. Schoolbook <4,6,6; 144> -> start_144.txt
    s144 = []
    for i in range(4):
        for j in range(6):
            for k in range(6):
                u466 = [0] * 24
                v466 = [0] * 36
                w466 = [0] * 24
                u466[i * 6 + j] = 1
                v466[j * 6 + k] = 1
                w466[k * 4 + i] = 1
                s144.append((u466, v466, w466))
    write_scheme(DATA_DIR / "start_144.txt", s144)
    print(f"Wrote {DATA_DIR / 'start_144.txt'} (rank={len(s144)})")


if __name__ == "__main__":
    main()
