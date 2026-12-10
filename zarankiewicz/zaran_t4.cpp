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

// Fast bit-parallel Zarankiewicz t=4 solver using E_excess (n <= 24)
struct StateT4 {
    int n;
    uint32_t row[24];
    uint32_t col[24];
    int ones;
    int E_exc;

    void init(const vector<uint32_t>& masks) {
        n = (int)masks.size();
        memset(row, 0, sizeof(row));
        memset(col, 0, sizeof(col));
        ones = 0;
        for (int r = 0; r < n; ++r) {
            row[r] = masks[r];
            ones += __builtin_popcount(row[r]);
            uint32_t m = row[r];
            while (m) {
                int c = __builtin_ctz(m);
                col[c] |= (1U << r);
                m &= m - 1;
            }
        }
        recompute_E();
    }

    void recompute_E() {
        E_exc = 0;
        for (int r1 = 0; r1 < n; ++r1) {
            uint32_t m1 = row[r1];
            if (__builtin_popcount(m1) < 4) continue;
            for (int r2 = r1 + 1; r2 < n; ++r2) {
                uint32_t m12 = m1 & row[r2];
                if (__builtin_popcount(m12) < 4) continue;
                for (int r3 = r2 + 1; r3 < n; ++r3) {
                    uint32_t m123 = m12 & row[r3];
                    if (__builtin_popcount(m123) < 4) continue;
                    for (int r4 = r3 + 1; r4 < n; ++r4) {
                        int cnt = __builtin_popcount(m123 & row[r4]);
                        if (cnt >= 4) E_exc += (cnt - 3);
                    }
                }
            }
        }
    }

    // Delta E_exc if we ADD (r, c) (currently 0 -> 1)
    inline int delta_add(int r, int c) const {
        uint32_t cm = col[c];
        int rc[24], sz = 0;
        while (cm) { rc[sz++] = __builtin_ctz(cm); cm &= cm - 1; }
        uint32_t rr = row[r];
        int d = 0;
        for (int i = 0; i < sz; ++i) {
            uint32_t m1 = rr & row[rc[i]];
            if (__builtin_popcount(m1) < 3) continue;
            for (int j = i + 1; j < sz; ++j) {
                uint32_t m2 = m1 & row[rc[j]];
                if (__builtin_popcount(m2) < 3) continue;
                for (int k = j + 1; k < sz; ++k) {
                    if (__builtin_popcount(m2 & row[rc[k]]) >= 3) ++d;
                }
            }
        }
        return d;
    }

    // Delta E_exc if we REMOVE (r, c) (currently 1 -> 0)
    inline int delta_rem(int r, int c) const {
        uint32_t cm = col[c] & ~(1U << r);
        int rc[24], sz = 0;
        while (cm) { rc[sz++] = __builtin_ctz(cm); cm &= cm - 1; }
        uint32_t rr = row[r];
        int d = 0;
        for (int i = 0; i < sz; ++i) {
            uint32_t m1 = rr & row[rc[i]];
            if (__builtin_popcount(m1) < 4) continue;
            for (int j = i + 1; j < sz; ++j) {
                uint32_t m2 = m1 & row[rc[j]];
                if (__builtin_popcount(m2) < 4) continue;
                for (int k = j + 1; k < sz; ++k) {
                    if (__builtin_popcount(m2 & row[rc[k]]) >= 4) --d;
                }
            }
        }
        return d;
    }

    inline void do_add(int r, int c, int dE) {
        row[r] |= (1U << c);
        col[c] |= (1U << r);
        ++ones;
        E_exc += dE;
    }

    inline void do_rem(int r, int c, int dE) {
        row[r] &= ~(1U << c);
        col[c] &= ~(1U << r);
        --ones;
        E_exc += dE;
    }

    bool verify_zero() const {
        for (int r1 = 0; r1 < n; ++r1) {
            uint32_t m1 = row[r1];
            if (__builtin_popcount(m1) < 4) continue;
            for (int r2 = r1 + 1; r2 < n; ++r2) {
                uint32_t m12 = m1 & row[r2];
                if (__builtin_popcount(m12) < 4) continue;
                for (int r3 = r2 + 1; r3 < n; ++r3) {
                    uint32_t m123 = m12 & row[r3];
                    if (__builtin_popcount(m123) < 4) continue;
                    for (int r4 = r3 + 1; r4 < n; ++r4) {
                        if (__builtin_popcount(m123 & row[r4]) >= 4) return false;
                    }
                }
            }
        }
        return true;
    }
};

vector<uint32_t> load_mat(const string& path, int n) {
    ifstream f(path);
    vector<uint32_t> m(n, 0);
    string line;
    int r = 0;
    while (r < n && f >> line) {
        for (int c = 0; c < n; ++c)
            if (line[c] == '1') m[r] |= (1U << c);
        ++r;
    }
    return m;
}

void save_mat(const string& path, const vector<uint32_t>& m, int n) {
    ofstream f(path);
    for (int r = 0; r < n; ++r) {
        for (int c = 0; c < n; ++c) f.put(((m[r] >> c) & 1U) ? '1' : '0');
        f.put('\n');
    }
}

int main(int argc, char** argv) {
    if (argc < 6) {
        cerr << "Usage: " << argv[0] << " n seed.txt out.txt best_lo time_sec\n";
        return 1;
    }
    int n = atoi(argv[1]);
    string seed_path = argv[2];
    string out_path = argv[3];
    int best_lo = atoi(argv[4]);
    double time_limit = atof(argv[5]);

    vector<uint32_t> seed_mat = load_mat(seed_path, n);
    StateT4 init_st;
    init_st.init(seed_mat);

    printf("Searching z(%d; 4) > %d (seed w=%d E=%d, time=%.1fs)\n", n, best_lo, init_st.ones, init_st.E_exc, time_limit);
    fflush(stdout);

    int global_best = best_lo;
    vector<uint32_t> global_best_mat = seed_mat;
    auto t0 = chrono::steady_clock::now();

    #pragma omp parallel num_threads(2)
    {
        int tid = omp_get_thread_num();
        mt19937_64 rng(20261210ULL + tid * 888887ULL + n * 53ULL);
        StateT4 st;
        st.init(seed_mat);

        if (tid == 0) {
            // Fixed-weight Climb & Repair Tabu
            int target_w = global_best + 1;
            int tabu[24][24];
            memset(tabu, 0, sizeof(tabu));

            auto adjust_weight = [&]() {
                while (st.ones < target_w) {
                    int bd = 1e9, br = -1, bc = -1, ties = 0;
                    for (int r = 0; r < n; ++r)
                        for (int c = 0; c < n; ++c)
                            if (!((st.row[r] >> c) & 1U)) {
                                int d = st.delta_add(r, c);
                                if (d < bd) { bd = d; br = r; bc = c; ties = 1; }
                                else if (d == bd && (int)(rng() % (++ties)) == 0) { br = r; bc = c; }
                            }
                    st.do_add(br, bc, bd);
                }
                while (st.ones > target_w) {
                    int bd = 1e9, br = -1, bc = -1, ties = 0;
                    for (int r = 0; r < n; ++r)
                        for (int c = 0; c < n; ++c)
                            if ((st.row[r] >> c) & 1U) {
                                int d = st.delta_rem(r, c);
                                if (d < bd) { bd = d; br = r; bc = c; ties = 1; }
                                else if (d == bd && (int)(rng() % (++ties)) == 0) { br = r; bc = c; }
                            }
                    st.do_rem(br, bc, bd);
                }
            };
            adjust_weight();

            int step = 0, best_E = st.E_exc, stag = 0;
            while (chrono::duration<double>(chrono::steady_clock::now() - t0).count() < time_limit) {
                ++step;
                if (st.E_exc == 0) {
                    #pragma omp critical
                    {
                        if (st.ones > global_best && st.verify_zero()) {
                            global_best = st.ones;
                            global_best_mat.assign(st.row, st.row + n);
                            double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                            printf("  [T0 %.2fs] *** NEW RECORD z(%d; 4) >= %d (+%d)!\n",
                                   el, n, global_best, global_best - best_lo);
                            fflush(stdout);
                            save_mat(out_path, global_best_mat, n);
                        }
                    }
                    target_w = global_best + 1;
                    adjust_weight();
                    best_E = st.E_exc;
                    stag = 0;
                    continue;
                }

                struct Move { int r, c, d; };
                vector<Move> rems;
                for (int r = 0; r < n; ++r) {
                    uint32_t m = st.row[r];
                    while (m) {
                        int c = __builtin_ctz(m);
                        int d = st.delta_rem(r, c);
                        if (d < 0) rems.push_back({r, c, d});
                        m &= m - 1;
                    }
                }
                if (rems.empty()) { st.recompute_E(); continue; }
                sort(rems.begin(), rems.end(), [](const Move& a, const Move& b) { return a.d < b.d; });
                int rlim = min((int)rems.size(), 10);

                int best_sd = 1e9, br1 = -1, bc1 = -1, br2 = -1, bc2 = -1, bd1 = 0, bd2 = 0, ties = 0;
                for (int ri = 0; ri < rlim; ++ri) {
                    int r1 = rems[ri].r, c1 = rems[ri].c, d1 = rems[ri].d;
                    if (tabu[r1][c1] > step && st.E_exc + d1 > 0) continue;
                    st.do_rem(r1, c1, d1);
                    for (int r2 = 0; r2 < n; ++r2) {
                        uint32_t zm = (~st.row[r2]) & ((1U << n) - 1U);
                        while (zm) {
                            int c2 = __builtin_ctz(zm);
                            zm &= zm - 1;
                            if (r2 == r1 && c2 == c1) continue;
                            int d2 = st.delta_add(r2, c2);
                            if (st.E_exc + d2 == 0) {
                                br1 = r1; bc1 = c1; bd1 = d1;
                                br2 = r2; bc2 = c2; bd2 = d2;
                                best_sd = d1 + d2;
                                st.do_add(r1, c1, -d1);
                                goto apply_s;
                            }
                            if (tabu[r2][c2] > step) continue;
                            int td = d1 + d2;
                            if (td < best_sd) {
                                best_sd = td; br1 = r1; bc1 = c1; bd1 = d1; br2 = r2; bc2 = c2; bd2 = d2; ties = 1;
                            } else if (td == best_sd && (int)(rng() % (++ties)) == 0) {
                                br1 = r1; bc1 = c1; bd1 = d1; br2 = r2; bc2 = c2; bd2 = d2;
                            }
                        }
                    }
                    st.do_add(r1, c1, -d1);
                }

            apply_s:
                if (br1 != -1) {
                    st.do_rem(br1, bc1, bd1);
                    st.do_add(br2, bc2, bd2);
                    int ten = 7 + (int)(rng() % 11);
                    tabu[br1][bc1] = step + ten;
                    tabu[br2][bc2] = step + ten;
                    if (st.E_exc < best_E) { best_E = st.E_exc; stag = 0; }
                    else ++stag;
                } else stag += 10;

                if (stag >= 180) {
                    for (int ks = 0; ks < 4; ++ks) {
                        int r1 = (int)(rng() % n);
                        if (!st.row[r1]) continue;
                        int c1 = (int)(rng() % n);
                        while (!((st.row[r1] >> c1) & 1U)) c1 = (c1 + 1) % n;
                        st.do_rem(r1, c1, st.delta_rem(r1, c1));
                        int r2 = (int)(rng() % n), c2 = (int)(rng() % n);
                        while ((st.row[r2] >> c2) & 1U) c2 = (c2 + 1) % n;
                        st.do_add(r2, c2, st.delta_add(r2, c2));
                    }
                    stag = 0;
                    best_E = st.E_exc;
                }
            }
        } else {
            // Thread 1: Penalized SA on E_exc
            double lam = 1.45;
            while (true) {
                double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                if (el >= time_limit) break;
                double phase = fmod(el * 0.6, 1.0);
                double T = 0.08 + 0.45 * 0.5 * (1.0 - cos(2.0 * M_PI * phase));
                double invT = 1.0 / T;
                for (int step = 0; step < 30000; ++step) {
                    int r = (int)(rng() % n), c = (int)(rng() % n);
                    if ((st.row[r] >> c) & 1U) {
                        int dE = st.delta_rem(r, c);
                        double dObj = 1.0 + lam * dE;
                        if (dObj <= 0.0 || exp(-dObj * invT) > (rng() * (1.0 / 18446744073709551616.0))) {
                            st.do_rem(r, c, dE);
                            if (st.E_exc == 0 && st.ones > global_best) {
                                #pragma omp critical
                                {
                                    if (st.ones > global_best && st.verify_zero()) {
                                        global_best = st.ones;
                                        global_best_mat.assign(st.row, st.row + n);
                                        printf("  [T1 %.2fs] *** NEW RECORD z(%d; 4) >= %d (+%d)!\n",
                                               el, n, global_best, global_best - best_lo);
                                        fflush(stdout);
                                        save_mat(out_path, global_best_mat, n);
                                    }
                                }
                            }
                        }
                    } else {
                        int dE = st.delta_add(r, c);
                        double dObj = -1.0 + lam * dE;
                        if (dObj <= 0.0 || exp(-dObj * invT) > (rng() * (1.0 / 18446744073709551616.0))) {
                            st.do_add(r, c, dE);
                            if (st.E_exc == 0 && st.ones > global_best) {
                                #pragma omp critical
                                {
                                    if (st.ones > global_best && st.verify_zero()) {
                                        global_best = st.ones;
                                        global_best_mat.assign(st.row, st.row + n);
                                        printf("  [T1 %.2fs] *** NEW RECORD z(%d; 4) >= %d (+%d)!\n",
                                               el, n, global_best, global_best - best_lo);
                                        fflush(stdout);
                                        save_mat(out_path, global_best_mat, n);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    printf("Done z(%d; 4): best=%d (orig=%d, gain=+%d)\n", n, global_best, best_lo, global_best - best_lo);
    return 0;
}
