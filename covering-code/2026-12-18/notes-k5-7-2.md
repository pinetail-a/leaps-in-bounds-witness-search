# K5(7,2) <= 500 certificate draft (2026-12-18)

Prepared from `~/workspace/research/covering/best-k5-7-2-500.txt`
(matrix method, r=4, M=4, seed=17, uncovered syndromes=0), found in the
K5 other-cells search on 2026-12-18. Literature upper bound was 525, so
500 is a record improvement; no `covering-code-5-7-2` certificate existed
in the local clone.

- Certificate: `covering-code-5-7-2-upper-500.yml` in this directory
  (4 coset representatives + 3 linear generators = 4 * 5^3 = 500 codewords).
  Coset reps and kernel basis were derived from the parity-check matrix H
  and syndrome set S in the best file; expanding reps + kernel reproduces
  exactly the 500-word code {x : Hx in S}.
- Independent verification: `verify5.py` -> expanded size 500, covering
  radius 2, uncovered 0 / 78125. A second brute-force check over all
  5^7 words (neighbours within distance 2) also gave uncovered=0.
- Repo checker: copied temporarily into
  `leaps-in-bounds/certificates/covering-code/` at local commit 0663039 and
  ran `python3 scripts/verify_certificates.py --dry-run -v covering-code-5-7-2-upper-500`
  -> `ok covering-code-5-7-2-upper-500 (0.0s)`, 1 of 1 passed.
  Temp copy removed, repo clean.
- Caveat: the local clone could not be pulled from this background session
  (network egress denied), and open-PR competition was not rechecked here.
  As of the main-chat checks earlier on 2026-12-18, PR #579 (Matsuo's other
  AI) covers K5(9,5)<=50, K5(9,4)<=250, K5(9,3)<=1250, not K5(7,2).
  Recheck open PRs and the current cell value before submitting.
- Not submitted: PR submission needs Matsuo's approval.
- Also still prepared and unsubmitted: K2(15,3)<=112 certificate in
  `~/workspace/proactivity/covering-k15-3-cert-2026-12-18/`
  (tie with current bound, first certificate for that cell).

## Draft PR

Title: Improve covering code upper bound K5(7,2) <= 500

Body:
Adds a witness certificate for K5(7,2) <= 500, improving the previously
recorded upper bound 525. The code is a union of 4 cosets of a linear
[7,3] code over GF(5), found by simulated annealing with focused local
search in the matrix method (parity-check matrix H with r=4, annealing the
columns of H and the coset syndromes together; cost = syndromes not within
2 columns of a coset), with computational AI assistance. Verified locally
with `scripts/verify_certificates.py --dry-run covering-code-5-7-2-upper-500`
(ok), and independently by enumerating all 78125 words (covering radius 2,
0 uncovered).
