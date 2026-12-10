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

// General Z_m-invariant n x n matrix: b orbits of size m + q fixed rows/cols (n = b*m + q)
struct ZmMat {
    int b, m, q, n, t;
    struct Var {
        int weight; // m or 1
        vector<pair<int, int>> cells;
    };
    vector<Var> vars;
    vector<uint8_t> val;
    uint64_t row[48];
    int ones;

    void init(int b_, int m_, int q_, int t_) {
        b = b_; m = m_; q = q_; n = b * m + q; t = t_;
        vars.clear();
        // 1. Orbit-to-orbit blocks (bi, bj, k)
        for (int bi = 0; bi < b; ++bi) {
            for (int bj = 0; bj < b; ++bj) {
                for (int k = 0; k < m; ++k) {
                    Var v; v.weight = m;
                    for (int r = 0; r < m; ++r) {
                        v.cells.push_back({bi * m + r, bj * m + ((k + r) % m)});
                    }
                    vars.push_back(std::move(v));
                }
            }
        }
        // 2. Fixed row to col-orbit
        for (int fr = 0; fr < q; ++fr) {
            for (int bj = 0; bj < b; ++bj) {
                Var v; v.weight = m;
                for (int c = 0; c < m; ++c) v.cells.push_back({b * m + fr, bj * m + c});
                vars.push_back(std::move(v));
            }
        }
        // 3. Row-orbit to fixed col
        for (int bi = 0; bi < b; ++bi) {
            for (int fc = 0; fc < q; ++fc) {
                Var v; v.weight = m;
                for (int r = 0; r < m; ++r) v.cells.push_back({bi * m + r, b * m + fc});
                vars.push_back(std::move(v));
            }
        }
        // 4. Fixed-to-fixed corner
        for (int fr = 0; fr < q; ++fr) {
            for (int fc = 0; fc < q; ++fc) {
                Var v; v.weight = 1;
                v.cells.push_back({b * m + fr, b * m + fc});
                vars.push_back(std::move(v));
            }
        }
        val.assign(vars.size(), 0);
        memset(row, 0, sizeof(row));
        ones = 0;
    }

    inline void flip_var(int vi) {
        val[vi] ^= 1;
        ones += val[vi] ? vars[vi].weight : -vars[vi].weight;
        for (auto [r, c] : vars[vi].cells) {
            row[r] ^= (1ULL << c);
        }
    }

    // Reduced E_exc using Z_m symmetry:
    // Every t-tuple of rows either:
    //  (a) has its smallest row in some orbit bi -> canonicalize its offset to 0 (r1 = bi*m)
    //  (b) lies entirely in the q fixed rows (r1 >= b*m)
    inline int eval_E() const {
        int E = 0;
        // Build list of canonical first rows: {0, m, 2m, ..., (b-1)m, bm, bm+1, ..., n-1}
        int firsts[48], nf = 0;
        for (int bi = 0; bi < b; ++bi) firsts[nf++] = bi * m;
        for (int fr = 0; fr < q; ++fr) firsts[nf++] = b * m + fr;

        if (t == 2) {
            for (int fi = 0; fi < nf; ++fi) {
                int r1 = firsts[fi];
                uint64_t m1 = row[r1];
                if (__builtin_popcountll(m1) < 2) continue;
                int r2_end = (r1 < b * m) ? (r1 + m / 2 + 1) : n;
                if (r1 < b * m) {
                    for (int r2 = r1 + 1; r2 < r2_end; ++r2) {
                        int cnt = __builtin_popcountll(m1 & row[r2]);
                        if (cnt >= 2) E += (cnt - 1);
                    }
                    for (int r2 = r1 + m; r2 < n; ++r2) {
                        int cnt = __builtin_popcountll(m1 & row[r2]);
                        if (cnt >= 2) E += (cnt - 1);
                    }
                } else {
                    for (int r2 = r1 + 1; r2 < n; ++r2) {
                        int cnt = __builtin_popcountll(m1 & row[r2]);
                        if (cnt >= 2) E += (cnt - 1);
                    }
                }
            }
        } else if (t == 3) {
            for (int fi = 0; fi < nf; ++fi) {
                int r1 = firsts[fi];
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
            for (int fi = 0; fi < nf; ++fi) {
                int r1 = firsts[fi];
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
            for (int fi = 0; fi < nf; ++fi) {
                int r1 = firsts[fi];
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

    bool full_verify_rec(int start, int chosen, uint64_t common) const {
        if (chosen == t) return false;
        for (int r = start; r <= n - (t - chosen); ++r) {
            uint64_t sh = common & row[r];
            if (__builtin_popcountll(sh) >= t) {
                if (!full_verify_rec(r + 1, chosen + 1, sh)) return false;
            }
        }
        return true;
    }

    bool full_verify() const {
        return full_verify_rec(0, 0, (1ULL << n) - 1ULL);
    }

    void save(const string& path) const {
        ofstream f(path);
        for (int r = 0; r < n; ++r) {
            for (int c = 0; c < n; ++c) f.put(((row[r] >> c) & 1ULL) ? '1' : '0');
            f.put('\n');
        }
    }
};

int main(int argc, char** argv) {
    if (argc < 7) {
        cerr << "Usage: " << argv[0] << " b m q t best_lo time_sec\n";
        return 1;
    }
    int b = atoi(argv[1]);
    int m = atoi(argv[2]);
    int q = atoi(argv[3]);
    int t = atoi(argv[4]);
    int best_lo = atoi(argv[5]);
    double time_limit = atof(argv[6]);
    int n = b * m + q;

    ZmMat dummy;
    dummy.init(b, m, q, t);
    printf("Z_%d-invariant z(%d; %d) > %d | %dx%d*%d + %d border (vars=%zu, time=%.1fs)\n",
           m, n, t, best_lo, b, b, m, q, dummy.vars.size(), time_limit);
    fflush(stdout);

    int global_best = best_lo;
    auto t0 = chrono::steady_clock::now();

    #pragma omp parallel num_threads(2)
    {
        int tid = omp_get_thread_num();
        mt19937_64 rng(20261210ULL + tid * 555557ULL + n * 71 + t * 19 + m * 13);
        ZmMat zm;
        zm.init(b, m, q, t);
        int nv = (int)zm.vars.size();

        // Penalized SA minimizing (-ones + lam * E_exc) with cycling temperature
        double lam = (tid == 0) ? (m * 1.35) : (m * 1.75);
        int cur_E = 0;
        double cur_obj = 0.0;

        int inner = (t == 2) ? 60000 : 12000;
        int restarts = 0;
        while (chrono::duration<double>(chrono::steady_clock::now() - t0).count() < time_limit) {
            for (int step = 0; step < inner; ++step) {
                double frac = (double)step / inner;
                double T = (m * 1.4) * pow(0.06 / 1.4, frac);

                int vi = (int)(rng() % nv);
                zm.flip_var(vi);
                int new_E = zm.eval_E();
                double new_obj = -(double)zm.ones + lam * new_E;
                double dObj = new_obj - cur_obj;

                if (dObj <= 0.0 || exp(-dObj / T) > (rng() * (1.0 / 18446744073709551616.0))) {
                    cur_E = new_E;
                    cur_obj = new_obj;
                    if (cur_E == 0 && zm.ones > global_best) {
                        #pragma omp critical
                        {
                            if (zm.ones > global_best && zm.full_verify()) {
                                global_best = zm.ones;
                                double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                                string fname = "zm_" + to_string(n) + "_" + to_string(t) + "_" + to_string(global_best) + ".txt";
                                zm.save(fname);
                                printf("  [T%d %.2fs] *** NEW WORLD RECORD z(%d; %d) >= %d (+%d)! Saved %s\n",
                                       tid, el, n, t, global_best, global_best - best_lo, fname.c_str());
                                fflush(stdout);
                            }
                        }
                    }
                } else {
                    zm.flip_var(vi);
                }
            }
            ++restarts;
            if (restarts % 4 == 0) {
                // Random perturbation
                for (int k = 0; k < max(4, nv / 10); ++k) zm.flip_var((int)(rng() % nv));
                cur_E = zm.eval_E();
                cur_obj = -(double)zm.ones + lam * cur_E;
            }
        }
    }

    printf("  Done Z_%d z(%d;%d): best=%d (orig=%d, gain=+%d)\n", m, n, t, global_best, best_lo, global_best - best_lo);
    return 0;
}
