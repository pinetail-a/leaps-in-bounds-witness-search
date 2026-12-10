#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <random>
#include <vector>

using namespace std;

// Fast bit-parallel SA for rectangular m x n K_{s,t}-free matrix (m, n <= 30, s in {2,3,4})
inline int eval_E(const uint32_t* row, int m, int s, int t) {
    int E = 0;
    if (s == 2) {
        for (int r1 = 0; r1 < m; ++r1) {
            uint32_t m1 = row[r1];
            if (__builtin_popcount(m1) < t) continue;
            for (int r2 = r1 + 1; r2 < m; ++r2) {
                int c = __builtin_popcount(m1 & row[r2]);
                if (c >= t) E += (c - t + 1);
            }
        }
    } else if (s == 3) {
        for (int r1 = 0; r1 < m; ++r1) {
            uint32_t m1 = row[r1];
            if (__builtin_popcount(m1) < t) continue;
            for (int r2 = r1 + 1; r2 < m; ++r2) {
                uint32_t m12 = m1 & row[r2];
                if (__builtin_popcount(m12) < t) continue;
                for (int r3 = r2 + 1; r3 < m; ++r3) {
                    int c = __builtin_popcount(m12 & row[r3]);
                    if (c >= t) E += (c - t + 1);
                }
            }
        }
    } else if (s == 4) {
        for (int r1 = 0; r1 < m; ++r1) {
            uint32_t m1 = row[r1];
            if (__builtin_popcount(m1) < t) continue;
            for (int r2 = r1 + 1; r2 < m; ++r2) {
                uint32_t m12 = m1 & row[r2];
                if (__builtin_popcount(m12) < t) continue;
                for (int r3 = r2 + 1; r3 < m; ++r3) {
                    uint32_t m123 = m12 & row[r3];
                    if (__builtin_popcount(m123) < t) continue;
                    for (int r4 = r3 + 1; r4 < m; ++r4) {
                        int c = __builtin_popcount(m123 & row[r4]);
                        if (c >= t) E += (c - t + 1);
                    }
                }
            }
        }
    }
    return E;
}

int main(int argc, char** argv) {
    int m = atoi(argv[1]), n = atoi(argv[2]), s = atoi(argv[3]), t = atoi(argv[4]);
    int lp_hi = atoi(argv[5]);
    double tlim = atof(argv[6]);

    mt19937_64 rng(42 + m*31 + n*17 + s*7 + t);
    uint32_t row[32];
    memset(row, 0, sizeof(row));
    int ones = 0, cur_E = 0, best_ones = 0;
    double lam = 1.45, cur_obj = 0.0;
    auto t0 = chrono::steady_clock::now();

    while (chrono::duration<double>(chrono::steady_clock::now() - t0).count() < tlim) {
        for (int step = 0; step < 30000; ++step) {
            double frac = (double)step / 30000.0;
            double T = 1.0 * pow(0.05, frac);
            int r = (int)(rng() % m), c = (int)(rng() % n);
            bool is1 = (row[r] >> c) & 1U;
            row[r] ^= (1U << c);
            int new_ones = ones + (is1 ? -1 : 1);
            int new_E = eval_E(row, m, s, t);
            double new_obj = -(double)new_ones + lam * new_E;
            double dObj = new_obj - cur_obj;
            if (dObj <= 0.0 || exp(-dObj / T) > (rng() * (1.0 / 18446744073709551616.0))) {
                ones = new_ones; cur_E = new_E; cur_obj = new_obj;
                if (cur_E == 0 && ones > best_ones) {
                    best_ones = ones;
                    if (best_ones >= lp_hi) break;
                }
            } else {
                row[r] ^= (1U << c);
            }
        }
        if (best_ones >= lp_hi) break;
    }
    printf("Z(%2d, %2d, %d, %d): LP_hi=%3d | SA_lo=%3d | gap=%2d %s\n",
           m, n, s, t, lp_hi, best_ones, lp_hi - best_ones,
           (best_ones < lp_hi ? "<-- POTENTIAL TIGHTENING!" : "(TIGHT!)"));
    return 0;
}
