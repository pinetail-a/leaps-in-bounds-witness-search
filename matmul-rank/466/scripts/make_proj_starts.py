"""Generate exact <4,6,6> starting schemes over Z by projecting <5,6,6; 130> (Kauers & Wood 2025).

Using L in Z^{5x4} and R in Z^{4x5} with R @ L = I_4:
  u' = L^T u  (4x6)
  v' = v      (6x6)
  w' = w R^T  (6x4)
"""

from __future__ import annotations

import urllib.request
from pathlib import Path

import numpy as np

DATA_DIR = Path(__file__).resolve().parent.parent / "data"


def parse_566(text: str) -> list[tuple[np.ndarray, np.ndarray, np.ndarray]]:
    triples = []
    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        parts = [p.strip().split() for p in line.split(";")]
        assert len(parts) == 3
        u = np.array([int(x) for x in parts[0]], dtype=np.int64).reshape(5, 6)
        v = np.array([int(x) for x in parts[1]], dtype=np.int64).reshape(6, 6)
        w = np.array([int(x) for x in parts[2]], dtype=np.int64).reshape(6, 5)
        triples.append((u, v, w))
    assert len(triples) == 130
    return triples


def project_and_save(
    triples: list[tuple[np.ndarray, np.ndarray, np.ndarray]],
    L: np.ndarray,
    R: np.ndarray,
    out_path: Path,
) -> int:
    assert L.shape == (5, 4) and R.shape == (4, 5)
    assert np.array_equal(R @ L, np.eye(4, dtype=np.int64))
    lines = []
    for u, v, w in triples:
        u4 = (L.T @ u).reshape(-1)
        v4 = v.reshape(-1)
        w4 = (w @ R.T).reshape(-1)
        if np.any(u4) and np.any(v4) and np.any(w4):
            lines.append(
                " ".join(map(str, u4.tolist()))
                + " ; "
                + " ".join(map(str, v4.tolist()))
                + " ; "
                + " ".join(map(str, w4.tolist()))
            )
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} (rank={len(lines)})")
    return len(lines)


def drop_matrix(drop_idx: int) -> tuple[np.ndarray, np.ndarray]:
    cols = [i for i in range(5) if i != drop_idx]
    L = np.zeros((5, 4), dtype=np.int64)
    R = np.zeros((4, 5), dtype=np.int64)
    for idx, c in enumerate(cols):
        L[c, idx] = 1
        R[idx, c] = 1
    return L, R


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    raw_path = DATA_DIR / "raw_566_130.txt"
    if not raw_path.exists():
        url = "https://raw.githubusercontent.com/daniel-munro/leaps-in-bounds/main/certificates/matmul-rank/matmul-rank-5-6-6-upper-130.txt"
        raw_path.write_text(urllib.request.urlopen(url).read().decode("utf-8"), encoding="utf-8")
    triples = parse_566(raw_path.read_text(encoding="utf-8"))

    # Direct row/col drops
    for d in (1, 2, 4):
        L, R = drop_matrix(d)
        project_and_save(triples, L, R, DATA_DIR / f"proj_drop{d}.txt")

    # 116a: alpha=(0,0,0,0,1), beta=(1,1,0,0,1)
    L_a = np.array(
        [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [0, 0, 0, 0]],
        dtype=np.int64,
    )
    R_a = np.array(
        [[1, 0, 0, 0, -1], [0, 1, 0, 0, -1], [0, 0, 1, 0, 0], [0, 0, 0, 1, 0]],
        dtype=np.int64,
    )
    project_and_save(triples, L_a, R_a, DATA_DIR / "proj_116a.txt")

    # 116b: alpha=(0,0,1,0,0), beta=(0,0,1,0,1)
    L_b = np.array(
        [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]],
        dtype=np.int64,
    )
    R_b = np.array(
        [[1, 0, 0, 0, 0], [0, 1, 0, 0, 0], [0, 0, 0, 1, 0], [0, 0, -1, 0, 1]],
        dtype=np.int64,
    )
    project_and_save(triples, L_b, R_b, DATA_DIR / "proj_116b.txt")

    # 116c: alpha=(1,1,0,0,0), beta=(0,1,0,1,0)
    L_c = np.array(
        [[1, 0, 0, 0], [-1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]],
        dtype=np.int64,
    )
    R_c = np.array(
        [[1, 0, 0, 0, 0], [0, 0, 1, 0, 0], [-1, -1, 0, 1, 0], [0, 0, 0, 0, 1]],
        dtype=np.int64,
    )
    project_and_save(triples, L_c, R_c, DATA_DIR / "proj_116c.txt")


if __name__ == "__main__":
    main()
