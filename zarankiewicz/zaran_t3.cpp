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

// Fast bit-parallel Zarankiewicz t=3 solver using E_excess (and exact verify)
struct StateT3 {
    int n;
    uint64_t row[40];
    uint64_t col[40];
    int ones;
    int E_exc; // sum_{r1<r2<r3} max(0, popcount(row[r1]&row[r2]&row[r3]) - 2)

    void init(const vector<uint64_t>& masks) {
        n = (int)masks.size();
        memset(row, 0, sizeof(row));
        memset(col, 0, sizeof(col));
        ones = 0;
        for (int r = 0; r < n; ++r) {
            row[r] = masks[r];
            ones += __builtin_popcountll(row[r]);
            uint64_t m = row[r];
            while (m) {
                int c = __builtin_ctzll(m);
                col[c] |= (1ULL << r);
                m &= m - 1;
            }
        }
        recompute_E();
    }

    void recompute_E() {
        E_exc = 0;
        for (int r1 = 0; r1 < n; ++r1) {
            for (int r2 = r1 + 1; r2 < n; ++r2) {
                uint64_t m12 = row[r1] & row[r2];
                if (__builtin_popcountll(m12) < 3) continue;
                for (int r3 = r2 + 1; r3 < n; ++r3) {
                    int cnt = __builtin_popcountll(m12 & row[r3]);
                    if (cnt >= 3) E_exc += (cnt - 2);
                }
            }
        }
    }

    // Delta E_exc if we ADD (r, c) (currently 0 -> 1)
    // A triple (r, r2, r3) increases its intersection by 1 iff both r2, r3 have bit c set.
    // Its excess max(0, cnt - 2) increases by 1 iff BEFORE adding (r,c), cnt >= 2!
    inline int delta_add(int r, int c) const {
        uint64_t cm = col[c]; // r is not in col[c]
        int rows_c[40];
        int sz = 0;
        while (cm) {
            rows_c[sz++] = __builtin_ctzll(cm);
            cm &= cm - 1;
        }
        uint64_t rr = row[r];
        int d = 0;
        for (int i = 0; i < sz; ++i) {
            uint64_t m1 = rr & row[rows_c[i]];
            if (__builtin_popcountll(m1) < 2) continue;
            for (int j = i + 1; j < sz; ++j) {
                if (__builtin_popcountll(m1 & row[rows_c[j]]) >= 2) ++d;
            }
        }
        return d;
    }

    // Delta E_exc if we REMOVE (r, c) (currently 1 -> 0)
    // Excess decreases by 1 iff BEFORE removing (r,c), cnt >= 3!
    inline int delta_rem(int r, int c) const {
        uint64_t cm = col[c] & ~(1ULL << r);
        int rows_c[40];
        int sz = 0;
        while (cm) {
            rows_c[sz++] = __builtin_ctzll(cm);
            cm &= cm - 1;
        }
        uint64_t rr = row[r];
        int d = 0;
        for (int i = 0; i < sz; ++i) {
            uint64_t m1 = rr & row[rows_c[i]];
            if (__builtin_popcountll(m1) < 3) continue;
            for (int j = i + 1; j < sz; ++j) {
                if (__builtin_popcountll(m1 & row[rows_c[j]]) >= 3) --d;
            }
        }
        return d;
    }

    inline void do_add(int r, int c, int dE) {
        row[r] |= (1ULL << c);
        col[c] |= (1ULL << r);
        ++ones;
        E_exc += dE;
    }

    inline void do_rem(int r, int c, int dE) {
        row[r] &= ~(1ULL << c);
        col[c] &= ~(1ULL << r);
        --ones;
        E_exc += dE;
    }

    bool verify_zero() const {
        for (int r1 = 0; r1 < n; ++r1) {
            for (int r2 = r1 + 1; r2 < n; ++r2) {
                uint64_t m12 = row[r1] & row[r2];
                if (__builtin_popcountll(m12) < 3) continue;
                for (int r3 = r2 + 1; r3 < n; ++r3) {
                    if (__builtin_popcountll(m12 & row[r3]) >= 3) return false;
                }
            }
        }
        return true;
    }
};

vector<uint64_t> load_mat(const string& path, int n) {
    ifstream f(path);
    vector<uint64_t> m(n, 0);
    string line;
    int r = 0;
    while (r < n && f >> line) {
        for (int c = 0; c < n; ++c)
            if (line[c] == '1') m[r] |= (1ULL << c);
        ++r;
    }
    return m;
}

void save_mat(const string& path, const vector<uint64_t>& m, int n) {
    ofstream f(path);
    for (int r = 0; r < n; ++r) {
        for (int c = 0; c < n; ++c) f.put(((m[r] >> c) & 1ULL) ? '1' : '0');
        f.put('\n');
    }
}

int main(int argc, char** argv) {
    if (argc < 5) {
        cerr << "Usage: " << argv[0] << " n seed.txt out.txt time_sec\n";
        return 1;
    }
    int n = atoi(argv[1]);
    string seed_path = argv[2];
    string out_path = argv[3];
    double time_limit = atof(argv[4]);

    vector<uint64_t> seed_mat = load_mat(seed_path, n);
    StateT3 init_st;
    init_st.init(seed_mat);
    int orig_ones = init_st.ones;

    printf("Searching z(%d; 3) > %d using E_excess Climb&Repair + SA (time=%.1fs)\n", n, orig_ones, time_limit);
    fflush(stdout);

    int global_best = orig_ones;
    vector<uint64_t> global_best_mat = seed_mat;
    auto t0 = chrono::steady_clock::now();

    #pragma omp parallel num_threads(2)
    {
        int tid = omp_get_thread_num();
        mt19937_64 rng(20261210ULL + tid * 999983ULL + n * 131ULL);
        StateT3 st;
        st.init(seed_mat);

        if (tid == 0) {
            // Thread 0: Fixed-weight Climb & Repair Tabu with kicks on E_exc!
            int target_w = global_best + 1;
            int tabu[40][40];
            memset(tabu, 0, sizeof(tabu));

            // Add 1 best-dE zero to reach target_w
            auto add_one_best = [&]() {
                int best_d = 1e9, br = -1, bc = -1, ties = 0;
                for (int r = 0; r < n; ++r) {
                    for (int c = 0; c < n; ++c) {
                        if ((st.row[r] >> c) & 1ULL) continue;
                        int d = st.delta_add(r, c);
                        if (d < best_d) { best_d = d; br = r; bc = c; ties = 1; }
                        else if (d == best_d && (int)(rng() % (++ties)) == 0) { br = r; bc = c; }
                    }
                }
                st.do_add(br, bc, best_d);
            };
            add_one_best();

            int step = 0;
            int best_E = st.E_exc;
            int stag = 0;
            while (chrono::duration<double>(chrono::steady_clock::now() - t0).count() < time_limit) {
                ++step;
                if (st.E_exc == 0) {
                    #pragma omp critical
                    {
                        if (st.ones > global_best && st.verify_zero()) {
                            global_best = st.ones;
                            global_best_mat.assign(st.row, st.row + n);
                            double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                            printf("  [T0 %.2fs] *** NEW RECORD z(%d; 3) >= %d (+%d)!\n",
                                   el, n, global_best, global_best - orig_ones);
                            fflush(stdout);
                            save_mat(out_path, global_best_mat, n);
                        }
                    }
                    target_w = global_best + 1;
                    while (st.ones < target_w) add_one_best();
                    best_E = st.E_exc;
                    stag = 0;
                    continue;
                }

                // Collect all 1s with delta_rem < 0 (participating in at least one excess)
                struct Move { int r, c, d; };
                vector<Move> rems;
                for (int r = 0; r < n; ++r) {
                    uint64_t m = st.row[r];
                    while (m) {
                        int c = __builtin_ctzll(m);
                        int d = st.delta_rem(r, c);
                        if (d < 0) rems.push_back({r, c, d});
                        m &= m - 1;
                    }
                }
                if (rems.empty()) { st.recompute_E(); continue; }

                // Pick best non-tabu 1-swap (rem from rems, add from best 0s)
                // To keep it super fast, sample up to 16 best rems and find best add for each
                sort(rems.begin(), rems.end(), [](const Move& a, const Move& b) { return a.d < b.d; });
                int rlim = min((int)rems.size(), 10);

                int best_swap_d = 1e9;
                int br1 = -1, bc1 = -1, br2 = -1, bc2 = -1, bd1 = 0, bd2 = 0, ties = 0;

                for (int ri = 0; ri < rlim; ++ri) {
                    int r1 = rems[ri].r, c1 = rems[ri].c, d1 = rems[ri].d;
                    if (tabu[r1][c1] > step && st.E_exc + d1 > 0) continue;
                    st.do_rem(r1, c1, d1);
                    for (int r2 = 0; r2 < n; ++r2) {
                        uint64_t zm = (~st.row[r2]) & ((1ULL << n) - 1ULL);
                        while (zm) {
                            int c2 = __builtin_ctzll(zm);
                            zm &= zm - 1;
                            if (r2 == r1 && c2 == c1) continue;
                            int d2 = st.delta_add(r2, c2);
                            int tot_d = d1 + d2;
                            if (st.E_exc + d2 == 0) {
                                // Instant solve!
                                br1 = r1; bc1 = c1; bd1 = d1;
                                br2 = r2; bc2 = c2; bd2 = d2;
                                best_swap_d = tot_d;
                                st.do_add(r1, c1, -d1);
                                goto do_swap;
                            }
                            if (tabu[r2][c2] > step) continue;
                            if (tot_d < best_swap_d) {
                                best_swap_d = tot_d;
                                br1 = r1; bc1 = c1; bd1 = d1;
                                br2 = r2; bc2 = c2; bd2 = d2;
                                ties = 1;
                            } else if (tot_d == best_swap_d && (int)(rng() % (++ties)) == 0) {
                                br1 = r1; bc1 = c1; bd1 = d1;
                                br2 = r2; bc2 = c2; bd2 = d2;
                            }
                        }
                    }
                    st.do_add(r1, c1, -d1);
                }

            do_swap:
                if (br1 != -1) {
                    st.do_rem(br1, bc1, bd1);
                    st.do_add(br2, bc2, bd2);
                    int ten = 8 + (int)(rng() % 12);
                    tabu[br1][bc1] = step + ten;
                    tabu[br2][bc2] = step + ten;
                    if (st.E_exc < best_E) { best_E = st.E_exc; stag = 0; }
                    else ++stag;
                } else {
                    stag += 10;
                }

                // Kick if stagnated!
                if (stag >= 180) {
                    int k_swaps = 4 + (int)(rng() % 5);
                    for (int ks = 0; ks < k_swaps; ++ks) {
                        // remove random 1, add random 0
                        int r1 = (int)(rng() % n);
                        if (!st.row[r1]) continue;
                        int c1 = (int)(rng() % n);
                        while (!((st.row[r1] >> c1) & 1ULL)) c1 = (c1 + 1) % n;
                        st.do_rem(r1, c1, st.delta_rem(r1, c1));

                        int r2 = (int)(rng() % n);
                        int c2 = (int)(rng() % n);
                        while ((st.row[r2] >> c2) & 1ULL) c2 = (c2 + 1) % n;
                        st.do_add(r2, c2, st.delta_add(r2, c2));
                    }
                    stag = 0;
                    best_E = st.E_exc;
                }
            }
        } else {
            // Thread 1: Penalized SA on E_exc with cycling temperature!
            double lam = 1.45;
            const int CHECK = 50000;
            while (true) {
                double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                if (el >= time_limit) break;
                double phase = fmod(el * 0.5, 1.0);
                double T = 0.08 + 0.42 * 0.5 * (1.0 - cos(2.0 * M_PI * phase));
                double invT = 1.0 / T;

                for (int step = 0; step < CHECK; ++step) {
                    int r = (int)(rng() % n);
                    int c = (int)(rng() % n);
                    if ((st.row[r] >> c) & 1ULL) {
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
                                        printf("  [T1 %.2fs] *** NEW RECORD z(%d; 3) >= %d (+%d)!\n",
                                               el, n, global_best, global_best - orig_ones);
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
                                        printf("  [T1 %.2fs] *** NEW RECORD z(%d; 3) >= %d (+%d)!\n",
                                               el, n, global_best, global_best - orig_ones);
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

    printf("Done z(%d; 3): best=%d (orig=%d, gain=+%d)\n", n, global_best, orig_ones, global_best - orig_ones);
    return 0;
}
