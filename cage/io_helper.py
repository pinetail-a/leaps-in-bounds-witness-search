import sys
import os
sys.path.insert(0, "/working_dir/c_236368a2a388cc0f/repo/scripts")
import yaml
from certificates.graphs import read_graph_edges, girth

def export_cert_to_edges(cert_path, out_path):
    with open(cert_path) as f:
        cert = yaml.safe_load(f)
    # read_graph_edges resolves relative file paths from cert's directory if path is set
    cert["path"] = cert_path
    n, u, v = read_graph_edges(cert)
    deg = [0] * n
    for a, b in zip(u, v):
        deg[a] += 1
        deg[b] += 1
    k = deg[0]
    assert all(d == k for d in deg), f"Not regular: {set(deg)}"
    with open(out_path, "w") as out:
        out.write(f"{n} {k}\n")
        for a, b in zip(u, v):
            out.write(f"{int(a)} {int(b)}\n")
    print(f"Exported {cert_path} -> {out_path} (n={n}, k={k}, m={len(u)})")

def edges_to_sparse6(edges_path):
    with open(edges_path) as f:
        n, k = map(int, f.readline().split())
        adj = [[] for _ in range(n)]
        for line in f:
            u, v = map(int, line.split())
            if u < v:
                adj[v].append(u)
            else:
                adj[u].append(v)
    # Encode sparse6
    # Header ':'
    res = [':']
    if n <= 62:
        res.append(chr(n + 63))
    elif n <= 258047:
        res.append(chr(126))
        for shift in (12, 6, 0):
            res.append(chr(((n >> shift) & 63) + 63))
    else:
        raise ValueError("n too large")

    kbits = (n - 1).bit_length() if n > 1 else 1
    bits = []
    cur_v = 0
    for v in range(n):
        adj[v].sort()
        for u in adj[v]:
            if v == cur_v:
                bits.append(0)
            elif v == cur_v + 1:
                bits.append(1)
                cur_v = v
            else:
                bits.append(1)
                for b in range(kbits - 1, -1, -1):
                    bits.append((v >> b) & 1)
                bits.append(0)
                cur_v = v
            for b in range(kbits - 1, -1, -1):
                bits.append((u >> b) & 1)
    # Pad with 1s to multiple of 6 (with sparse6 rule)
    while len(bits) % 6 != 0:
        bits.append(1)
    for i in range(0, len(bits), 6):
        val = 0
        for j in range(6):
            val = (val << 1) | bits[i + j]
        res.append(chr(val + 63))
    return "".join(res)

if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "export":
        export_cert_to_edges(sys.argv[2], sys.argv[3])
    elif cmd == "to_s6":
        print(edges_to_sparse6(sys.argv[2]))
