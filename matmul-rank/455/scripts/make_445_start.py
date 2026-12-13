"""Generate <4,5,5> starting scheme of rank 81 from <4,4,5; 61> + 20 schoolbook terms."""

from __future__ import annotations

import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"


def main() -> None:
    raw_path = DATA_DIR / "raw_445_61.txt"
    if not raw_path.exists():
        url = "https://raw.githubusercontent.com/daniel-munro/leaps-in-bounds/main/certificates/matmul-rank/matmul-rank-4-4-5-upper-61.txt"
        raw_path.write_text(urllib.request.urlopen(url).read().decode("utf-8"), encoding="utf-8")

    out_lines: list[str] = []
    for raw in raw_path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        parts = [p.strip().split() for p in line.split(";")]
        assert len(parts) == 3 and len(parts[0]) == 16 and len(parts[1]) == 20 and len(parts[2]) == 20
        u445 = [int(x) for x in parts[0]]
        v445 = [int(x) for x in parts[1]]
        w445 = [int(x) for x in parts[2]]

        u455 = [0] * 20
        v455 = [0] * 25
        for i in range(4):
            for j in range(4):
                u455[i * 5 + j] = u445[i * 4 + j]
        for j in range(4):
            for k in range(5):
                v455[j * 5 + k] = v445[j * 5 + k]
        out_lines.append(
            " ".join(map(str, u455)) + " ; " + " ".join(map(str, v455)) + " ; " + " ".join(map(str, w445))
        )

    for i in range(4):
        for k in range(5):
            u455 = [0] * 20
            v455 = [0] * 25
            w455 = [0] * 20
            u455[i * 5 + 4] = 1
            v455[4 * 5 + k] = 1
            w455[k * 4 + i] = 1
            out_lines.append(
                " ".join(map(str, u455)) + " ; " + " ".join(map(str, v455)) + " ; " + " ".join(map(str, w455))
            )

    out_path = DATA_DIR / "start_81_445.txt"
    out_path.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} (rank={len(out_lines)})")


if __name__ == "__main__":
    main()
