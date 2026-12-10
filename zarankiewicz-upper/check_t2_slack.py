from math import comb

def test_t2_obstruction(n, E):
    # Test if an n x n K_{2,2}-free matrix with E ones can exist,
    # using:
    # 1) sum C(d_c, 2) <= C(n, 2)
    # 2) sum C(r_i, 2) <= C(n, 2)
    # 3) For every row r with degree k: sum_{c in N(r)} (d_c - 1) <= n - 1
    
    # Let q = E // n, rem = E % n
    q = E // n
    # Identity: C(d, 2) - (q*d - q*(q+1)//2) = (d - q)*(d - q - 1)//2 >= 0 for all integer d!
    slack = comb(n, 2) - (q * E - n * q * (q + 1) // 2)
    if slack < 0:
        return f"E={E}: IMPOSSIBLE by base(2) (slack={slack})"
    
    # Max possible row excess sum_{r_i > q} (r_i - q) >= rem
    # Cost of r_i > q is (r_i - q)*(r_i - q - 1)//2 <= slack
    # Minimum number of rows with r_i >= q + 1:
    # Each row of degree q+1 gives 1 excess at cost 0.
    # Each row of degree q+2 gives 2 excess at cost 1.
    # Each row of degree q+a gives a excess at cost a*(a-1)//2.
    # Actually, let's check if there are at least 2 rows with r_i >= q + 1:
    # Max excess from 1 row: max a s.t. a*(a-1)//2 <= slack.
    max_a = 0
    while max_a * (max_a - 1) // 2 <= slack:
        max_a += 1
    max_a -= 1
    
    # For a row of degree k = q + 1:
    # sum_{c in N(r)} d_c <= n - 1 + k = n + q
    # Deficit below q: sum_{c in N(r)} (q - d_c) >= q*k - (n + q) = q*(q+1) - n - q = q^2 - n
    # Wait: for n=33, q=6: q^2 - n = 36 - 33 = 3!
    deficit_needed = q * (q + 1) - (n - 1 + q + 1) # = q^2 - n
    # Wait: if a row has degree k >= q + 1, sum_{c in N(r)} (q - d_c) >= q*k - (n - 1 + k) = (q-1)*k - (n-1)
    # Since k >= q + 1 and q >= 2, (q-1)*k - (n-1) >= (q-1)*(q+1) - (n-1) = q^2 - n!
    
    # Max total deficit sum_{d_c < q} (q - d_c) over ALL columns:
    # For d_c < q, let b = q - d_c >= 1. Cost is b*(b+1)//2.
    # Wait: b <= b*(b+1)//2, with equality only at b=1 (d_c = q-1).
    # So total deficit over all columns <= slack (and if any b >= 2, even less!).
    
    return {
        "n": n, "E": E, "q": q, "rem": E - n*q, "slack": slack,
        "max_1row_excess": max_a,
        "deficit_needed_per_heavy_row": deficit_needed,
        "max_total_col_deficit": slack,
    }

for n, lb, ub in [(33,195,203), (34,204,211), (35,213,221), (36,221,230), (37,228,239), (38,238,247), (39,247,256), (40,257,265)]:
    info = test_t2_obstruction(n, ub)
    print(f"z({n},2) at E={ub}: {info}")
