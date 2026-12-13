#!/usr/bin/env python3
"""Independent verifier for PSL(2,p) Cayley-graph cage candidates.

Deliberately does not reuse the C++ solver's code or its exact_girth.
Generators are given as matrices (a,b,c,d) mod p in the solver's
normalised form (a=1, or a=0 and b=1); each must have square determinant
(PSL, not just PGL).

Check for girth >= 2r+1 (here r=6, girth>=13): all reduced words of
length <= r in the generators must give distinct group elements.
A cycle of length L <= 2r through the identity splits into two reduced
words of lengths <= r with the same value, so distinctness up to r is
equivalent to girth >= 2r+1 for a Cayley graph (vertex-transitive).

Usage:
  verify_independent.py <p> <r> "(a,b,c,d) (a,b,c,d) ..."
Exit 0 = verified girth >= 2r+1; exit 1 = failed / invalid input.
"""
import re
import sys


def norm(m, p):
    a, b, c, d = (x % p for x in m)
    if a != 0:
        iv = pow(a, -1, p)
        return (1, b * iv % p, c * iv % p, d * iv % p)
    iv = pow(b, -1, p)
    return (0, 1, c * iv % p, d * iv % p)


def mul(m, n, p):
    a, b, c, d = m
    e, f, g, h = n
    return norm((a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h), p)


def inv(m, p):
    a, b, c, d = m
    return norm((d, -b, -c, a), p)


def main():
    p, r = int(sys.argv[1]), int(sys.argv[2])
    gens = [norm(tuple(int(x) for x in t), p)
            for t in re.findall(r"\((\d+),(\d+),(\d+),(\d+)\)", sys.argv[3])]
    k = len(gens)
    ident = (1, 0, 0, 1)
    squares = {x * x % p for x in range(1, p)}

    assert k >= 3, "need at least 3 generators"
    assert len(set(gens)) == k, "generators not distinct"
    assert ident not in gens, "identity among generators"
    for g in gens:
        det = (g[0] * g[3] - g[1] * g[2]) % p
        assert det in squares, f"generator {g} det {det} not a square: not in PSL(2,{p})"
        assert inv(g, p) in gens, f"generator {g} inverse missing: not inverse-closed"

    # Guard against the known mis-call for the (5,15) search: the second
    # argument is the ball radius r (girth >= 2r+1), not the degree.
    # r=5 would only prove girth >= 11; girth >= 15 needs r=7.
    if r == 5 and k == 5:
        print("WARNING: r=5 only proves girth>=11, not girth>=15; "
              "upgrading to r=7 for this 5-generator check", file=sys.stderr)
        r = 7

    inv_idx = [gens.index(inv(g, p)) for g in gens]
    seen = {ident}
    frontier = [(ident, -1)]
    total = 1
    for depth in range(1, r + 1):
        nxt = []
        for elem, last in frontier:
            for i, g in enumerate(gens):
                if last >= 0 and i == inv_idx[last]:
                    continue
                v = mul(elem, g, p)
                if v in seen:
                    print(f"FAIL: collision at word length {depth} -> girth <= {2 * r}")
                    return 1
                seen.add(v)
                nxt.append((v, i))
        total += len(nxt)
        frontier = nxt

    moore = 1 + k * sum((k - 1) ** i for i in range(r))
    assert total == moore, f"ball size {total} != Moore bound {moore}"
    order = p * (p * p - 1) // 2
    print(f"VERIFIED: PSL(2,{p}) order={order} degree={k} girth>={2 * r + 1} "
          f"(ball radius {r} has {total} distinct elements = Moore bound)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
