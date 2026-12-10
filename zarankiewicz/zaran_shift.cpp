#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <random>
#include <string>
#include <vector>

using namespace std;

// Evaluates K_{t,t} excess E on n x n matrix given by row[0..n-1]
inline int eval_E_full(const uint64_t* row, int n, int t) {
    int E = 0;
    if (t == 2) {
        for (int r1 = 0; r1 < n; ++r1) {
            uint64_t m1 = row[r1];
            if (__builtin_popcountll(m1) < 2) continue;
            for (int r2 = r1 + 1; r2 < n; ++r2) {
                int cnt = __builtin_popcountll(m1 & row[r2]);
                if (cnt >= 2) E += (cnt - 1);
            }
        }
    } else if (t == 3) {
        for (int r1 = 0; r1 < n; ++r1) {
            uint64_t m1 = row[r1];
            if (__builtin_popcountll(m1) < 3) continue;
            for (int r2 = r1 + 1; r2 < n; ++r2) {
                uint64_t m12 = m1 & row[r2];
                if (__builtin_popcountll(m12) < 3) continue;
                for (int r3 = r2 + 1; r3 < n; ++r3) {
                    int cnt = __builtin_popcountll(m12 & row[r3]);
                    if (cnt >= 3) E += (cnt - 2);
                }
            }
        }
    } else if (t == 4) {
        for (int r1 = 0; r1 < n; ++r1) {
            uint64_t m1 = row[r1];
            if (__builtin_popcountll(m1) < 4) continue;
            for (int r2 = r1 + 1; r2 < n; ++r2) {
                uint64_t m12 = m1 & row[r2];
                if (__builtin_popcountll(m12) < 4) continue;
                for (int r3 = r2 + 1; r3 < n; ++r3) {
                    uint64_t m123 = m12 & row[r3];
                    if (__builtin_popcountll(m123) < 4) continue;
                    for (int r4 = r3 + 1; r4 < n; ++r4) {
                        int cnt = __builtin_popcountll(m123 & row[r4]);
                        if (cnt >= 4) E += (cnt - 3);
                    }
                }
            }
        }
    } else if (t == 5) {
        for (int r1 = 0; r1 < n; ++r1) {
            uint64_t m1 = row[r1];
            if (__builtin_popcountll(m1) < 5) continue;
            for (int r2 = r1 + 1; r2 < n; ++r2) {
                uint64_t m12 = m1 & row[r2];
                if (__builtin_popcountll(m12) < 5) continue;
                for (int r3 = r2 + 1; r3 < n; ++r3) {
                    uint64_t m123 = m12 & row[r3];
                    if (__builtin_popcountll(m123) < 5) continue;
                    for (int r4 = r3 + 1; r4 < n; ++r4) {
                        uint64_t m1234 = m123 & row[r4];
                        if (__builtin_popcountll(m1234) < 5) continue;
                        for (int r5 = r4 + 1; r5 < n; ++r5) {
                            int cnt = __builtin_popcountll(m1234 & row[r5]);
                            if (cnt >= 5) E += (cnt - 4);
                        }
                    }
                }
            }
        }
    }
    return E;
}

void save_mat(const string& path, const uint64_t* row, int n) {
    ofstream f(path);
    for (int r = 0; r < n; ++r) {
        for (int c = 0; c < n; ++c) f.put(((row[r] >> c) & 1ULL) ? '1' : '0');
        f.put('\n');
    }
}

// Mode 0: Pure Circulant (looping right-shift by 1, n vars)
// Mode 1: Toeplitz (non-looping right-shift by 1, 2n-1 vars)
// Mode 2: Bordered Circulant ((n-q)x(n-q) looping right-shift + q arbitrary border rows/cols)
int run_mode(int mode, int n, int t, int best_lo, double time_limit, int q = 0) {
    int nv = 0;
    struct Var { int w; vector<pair<int,int>> cells; };
    vector<Var> vars;

    if (mode == 0) {
        // Pure circulant: M[r, (k+r)%n] = v[k]
        for (int k = 0; k < n; ++k) {
            Var v; v.w = n;
            for (int r = 0; r < n; ++r) v.cells.push_back({r, (k + r) % n});
            vars.push_back(std::move(v));
        }
    } else if (mode == 1) {
        // Toeplitz: M[r, c] = v[c - r + n - 1]
        for (int d = -(n - 1); d <= n - 1; ++d) {
            Var v; v.w = 0;
            for (int r = 0; r < n; ++r) {
                int c = r + d;
                if (c >= 0 && c < n) { v.cells.push_back({r, c}); ++v.w; }
            }
            vars.push_back(std::move(v));
        }
    } else if (mode == 2) {
        // Bordered circulant: (n-q)x(n-q) pure circulant + q arbitrary border rows/cols
        int m = n - q;
        for (int k = 0; k < m; ++k) {
            Var v; v.w = m;
            for (int r = 0; r < m; ++r) v.cells.push_back({r, (k + r) % m});
            vars.push_back(std::move(v));
        }
        // Arbitrary border entries (weight 1 each)
        for (int r = m; r < n; ++r)
            for (int c = 0; c < n; ++c)
                vars.push_back({1, {{r, c}}});
        for (int r = 0; r < m; ++r)
            for (int c = m; c < n; ++c)
                vars.push_back({1, {{r, c}}});
    }
    nv = (int)vars.size();

    int global_best = 0;
    uint64_t best_rows[48];
    auto t0 = chrono::steady_clock::now();

    #pragma omp parallel num_threads(2)
    {
        int tid = omp_get_thread_num();
        mt19937_64 rng(20261210ULL + tid * 333331ULL + n * 101 + t * 17 + mode * 7 + q * 3);
        vector<uint8_t> val(nv, 0);
        uint64_t row[48];
        memset(row, 0, sizeof(row));
        int ones = 0;

        auto flip = [&](int vi) {
            val[vi] ^= 1;
            ones += val[vi] ? vars[vi].w : -vars[vi].w;
            for (auto [r, c] : vars[vi].cells) row[r] ^= (1ULL << c);
        };

        int cur_E = 0;
        double lam = (mode == 0) ? (n * 1.4) : (mode == 1 ? (n * 0.9) : (tid == 0 ? 2.5 : 4.0));
        double cur_obj = 0.0;
        int inner = (t == 2) ? 25000 : 5000;
        int restarts = 0;

        while (chrono::duration<double>(chrono::steady_clock::now() - t0).count() < time_limit) {
            for (int step = 0; step < inner; ++step) {
                double frac = (double)step / inner;
                double T0 = (mode == 0) ? (n * 1.5) : (mode == 1 ? (n * 0.8) : 6.0);
                double T = T0 * pow(0.05 / T0, frac);

                int vi = (int)(rng() % nv);
                flip(vi);
                int new_E = eval_E_full(row, n, t);
                double new_obj = -(double)ones + lam * new_E;
                double dObj = new_obj - cur_obj;

                if (dObj <= 0.0 || exp(-dObj / T) > (rng() * (1.0 / 18446744073709551616.0))) {
                    cur_E = new_E;
                    cur_obj = new_obj;
                    if (cur_E == 0 && ones > global_best) {
                        #pragma omp critical
                        {
                            if (ones > global_best && eval_E_full(row, n, t) == 0) {
                                global_best = ones;
                                memcpy(best_rows, row, sizeof(row));
                                if (global_best > best_lo) {
                                    string tag = (mode == 0) ? "circ" : (mode == 1 ? "toep" : ("bcirc" + to_string(q)));
                                    string fn = tag + "_" + to_string(n) + "_" + to_string(t) + "_" + to_string(global_best) + ".txt";
                                    save_mat(fn, best_rows, n);
                                    printf("  *** RECORD [%s] z(%d;%d) >= %d (beat %d by +%d)! Saved %s\n",
                                           tag.c_str(), n, t, global_best, best_lo, global_best - best_lo, fn.c_str());
                                    fflush(stdout);
                                }
                            }
                        }
                    }
                } else {
                    flip(vi);
                }
            }
            ++restarts;
            if (restarts % 3 == 0) {
                for (int k = 0; k < max(3, nv / 8); ++k) flip((int)(rng() % nv));
                cur_E = eval_E_full(row, n, t);
                cur_obj = -(double)ones + lam * cur_E;
            }
        }
    }
    return global_best;
}

int main() {
    struct Target { int n, t, best_lo; };
    vector<Target> targets = {
        {33,2,195},{34,2,204},{35,2,213},{36,2,221},{37,2,228},{38,2,238},{39,2,247},{40,2,257},
        {25,3,252},{26,3,268},{27,3,287},{28,3,308},{29,3,318},{30,3,332},
        {14,4,129},{15,4,145},{16,4,160},{17,4,177},{18,4,195},
        {17,5,209},{18,5,234}
    };
    printf("%-10s | %7s | %6s | %6s | %7s | %7s\n", "Target", "best_lo", "Circ", "Toep", "BCirc+1", "BCirc+2");
    printf("---------------------------------------------------------------\n");
    fflush(stdout);
    for (auto& tg : targets) {
        int c0 = run_mode(0, tg.n, tg.t, tg.best_lo, 1.0);
        int c1 = run_mode(1, tg.n, tg.t, tg.best_lo, 1.5);
        int c2 = run_mode(2, tg.n, tg.t, tg.best_lo, 1.5, 1);
        int c3 = run_mode(2, tg.n, tg.t, tg.best_lo, 1.5, 2);
        printf("z(%2d; %d)   | %7d | %6d | %6d | %7d | %7d\n",
               tg.n, tg.t, tg.best_lo, c0, c1, c2, c3);
        fflush(stdout);
    }
    return 0;
}
