from asym_dp import ub, roman_best

for (n, t, E) in [(15, 4, 150), (16, 4, 167), (17, 5, 214), (18, 5, 238)]:
    print(f"=== z({n},{t}) at E={E} ===")
    for d in range(t, n + 1):
        val = ub[(n - 1, d, t - 1, t)]
        print(f"  d={d:2d}: d(d-1)={d*(d-1):3d}, L(d)=Z({n-1},{d},{t-1},{t})<={val:3d}, diff={d*(d-1)-val:4d}")
