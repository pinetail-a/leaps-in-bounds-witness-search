#!/usr/bin/env python3
"""Independent verification: enumerate codewords directly from (cols, S)
and check every word in F2^15 is within Hamming distance 3 of a codeword.
Code = {c : syndrome(c) in S}, syndrome(c) = XOR of cols[i] for bits i of c.
Also recount uncovered syndromes for non-zero cases."""
import itertools, sys

CASES = [
    # (r, M, seed, reported_best, cols, S)
    (11, 7, 31, 0,
     [1,2,4,8,16,32,64,128,256,512,1024,949,2046,1699,159],
     [1307,707,1411,11,1869,725,133]),
    (11, 7, 32, 0,
     [1,2,4,8,16,32,64,128,256,512,1024,726,1919,945,237],
     [1408,1167,710,1509,250,972,405]),
    (12, 13, 33, 101,
     [1,2,4,8,16,32,64,128,256,512,1024,2048,3481,474,3526],
     [3611,1314,3759,3001,3964,2177,1092,2829,495,3479,2762,338,1522]),
    (12, 13, 34, 64,
     [1,2,4,8,16,32,64,128,256,512,1024,2048,1431,2656,1183],
     [2971,1621,1159,829,2642,2724,2040,3435,2291,3072,334,2537,1470]),
    (11, 6, 35, 48,
     [1,2,4,8,16,32,64,128,256,512,1024,1301,1931,371,1513],
     [105,150,1397,1593,545,1742]),
    (12, 12, 36, 98,
     [1,2,4,8,16,32,64,128,256,512,1024,2048,17,3115,980],
     [1524,3139,2576,4089,1868,149,638,2985,2330,1679,295,3298]),
]

def syndrome(c, cols):
    s = 0
    i = 0
    while c:
        if c & 1:
            s ^= cols[i]
        c >>= 1
        i += 1
    return s

for r, M, seed, reported, cols, S in CASES:
    n = 15
    Sset = set(S)
    code = [c for c in range(1 << n) if syndrome(c, cols) in Sset]
    # uncovered syndromes (recount)
    ball = {0}
    for k in (1, 2, 3):
        for idx in itertools.combinations(range(n), k):
            v = 0
            for i in idx:
                v ^= cols[i]
            ball.add(v)
    cov = {s ^ b for s in S for b in ball}
    unc_syn = (1 << r) - len(cov)
    # direct covering check over all 32768 words
    covered = bytearray(1 << n)
    flips = [0]
    for k in (1, 2, 3):
        for idx in itertools.combinations(range(n), k):
            v = 0
            for i in idx:
                v |= 1 << i
            flips.append(v)
    for c in code:
        for f in flips:
            covered[c ^ f] = 1
    unc_words = (1 << n) - sum(covered)
    print(f"r={r} M={M} seed={seed} size={len(code)} (expected {M*(1<<(n-r))}) "
          f"reported_best={reported} recount_uncovered_syndromes={unc_syn} "
          f"uncovered_words_direct={unc_words}")
    assert len(code) == M * (1 << (n - r))
    assert unc_syn == reported
    if reported == 0:
        assert unc_words == 0, "FAIL: not a covering code"
print("ALL CHECKS PASSED")
