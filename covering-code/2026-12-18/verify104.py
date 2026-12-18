#!/usr/bin/env python3
"""Independent recount for search104.log: parse completed (seed,best,cols,S)
cases, enumerate codewords directly, recount uncovered syndromes and
uncovered words over all 32768 words."""
import itertools, re, pathlib
log = pathlib.Path(__file__).with_name("search104.log").read_text()
cases = []
cur_seed = None
lines = log.splitlines()
for i, ln in enumerate(lines):
    m = re.match(r"=== r=12 M=13 seed=(\d+) ", ln)
    if m: cur_seed = int(m.group(1))
    m = re.match(r"done iters (\d+) best (\d+) size (\d+)", ln)
    if m:
        cols = [int(x) for x in lines[i+1].split(":")[1].split()]
        S = [int(x) for x in lines[i+2].split(":")[1].split()]
        cases.append((cur_seed, int(m.group(1)), int(m.group(2)), int(m.group(3)), cols, S))
assert [c[0] for c in cases] == list(range(41, 49)), [c[0] for c in cases]
n, r, M = 15, 12, 13
flips = [0]
for k in (1,2,3):
    for idx in itertools.combinations(range(n), k):
        v = 0
        for i in idx: v |= 1 << i
        flips.append(v)
for seed, iters, best, size, cols, S in cases:
    def syndrome(c):
        s = 0
        for i in range(n):
            if c >> i & 1: s ^= cols[i]
        return s
    Sset = set(S)
    code = [c for c in range(1 << n) if syndrome(c) in Sset]
    ball = {0}
    for k in (1,2,3):
        for idx in itertools.combinations(range(n), k):
            v = 0
            for i in idx: v ^= cols[i]
            ball.add(v)
    cov = {s ^ b for s in S for b in ball}
    unc_syn = (1 << r) - len(cov)
    covered = bytearray(1 << n)
    for c in code:
        for f in flips: covered[c ^ f] = 1
    unc_words = (1 << n) - sum(covered)
    print(f"seed={seed} iters={iters} size={len(code)} reported_best={best} "
          f"recount_uncovered_syndromes={unc_syn} uncovered_words_direct={unc_words}")
    assert len(code) == size == 104
    assert unc_syn == best
    assert unc_words == unc_syn * (1 << (n - r))
print(f"BEST uncovered={min(c[2] for c in cases)} seed={min(cases, key=lambda c: c[2])[0]}")
print("ALL CHECKS PASSED")
