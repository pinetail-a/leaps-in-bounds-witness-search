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

struct BlockCirc {
    int b, m, n, t;
    uint8_t gen[16][16][32];
    uint64_t row[48];
    int sum_bits;

    void init(int b_, int m_, int t_) {
        b = b_; m = m_; n = b * m; t = t_;
        memset(gen, 0, sizeof(gen));
        memset(row, 0, sizeof(row));
        sum_bits = 0;
    }

    inline void flip_bit(int bi, int bj, int k) {
        gen[bi][bj][k] ^= 1;
        sum_bits += gen[bi][bj][k] ? 1 : -1;
        int c_base = bj * m;
        int r_base = bi * m;
        for (int r = 0; r < m; ++r) {
            int c = c_base + ((k + r) % m);
            row[r_base + r] ^= (1ULL << c);
        }
    }

    inline int eval_E() const {
        int E = 0;
        if (t == 2) {
            for (int bi = 0; bi < b; ++bi) {
                uint64_t r1 = row[bi * m];
                for (int s = 1; s <= m / 2; ++s) {
                    int cnt = __builtin_popcountll(r1 & row[bi * m + s]);
                    if (cnt >= 2) E += (cnt - 1);
                }
                for (int r2 = (bi + 1) * m; r2 < n; ++r2) {
                    int cnt = __builtin_popcountll(r1 & row[r2]);
                    if (cnt >= 2) E += (cnt - 1);
                }
            }
        } else if (t == 3) {
            for (int bi = 0; bi < b; ++bi) {
                int r1 = bi * m;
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
            for (int bi = 0; bi < b; ++bi) {
                int r1 = bi * m;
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
            for (int bi = 0; bi < b; ++bi) {
                int r1 = bi * m;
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
    if (argc < 6) {
        cerr << "Usage: " << argv[0] << " b m t best_lo time_sec\n";
        return 1;
    }
    int b = atoi(argv[1]);
    int m = atoi(argv[2]);
    int t = atoi(argv[3]);
    int best_lo = atoi(argv[4]);
    double time_limit = atof(argv[5]);
    int n = b * m;
    int target_sum = (best_lo + m) / m;

    printf("BC-Tabu+SA z(%d; %d) > %d | %dx%d*%d (vars=%d, sum=%d -> w=%d, time=%.1fs)\n",
           n, t, best_lo, b, b, m, b * b * m, target_sum, target_sum * m, time_limit);
    fflush(stdout);

    int global_best_w = best_lo;
    int global_min_E = 1e9;
    auto t0 = chrono::steady_clock::now();

    #pragma omp parallel num_threads(2)
    {
        int tid = omp_get_thread_num();
        mt19937_64 rng(20261210ULL + tid * 1234567ULL + n * 41 + t * 11 + b * 17);
        BlockCirc bc;
        int total_vars = b * b * m;
        vector<int> perm(total_vars);
        for (int i = 0; i < total_vars; ++i) perm[i] = i;

        auto reset_random = [&]() {
            bc.init(b, m, t);
            shuffle(perm.begin(), perm.end(), rng);
            for (int i = 0; i < target_sum; ++i) {
                int v = perm[i];
                int k = v % m; v /= m;
                int bj = v % b; int bi = v / b;
                bc.flip_bit(bi, bj, k);
            }
        };

        auto check_and_save = [&](int cur_E) {
            if (cur_E < global_min_E) {
                #pragma omp critical
                {
                    if (cur_E < global_min_E) {
                        global_min_E = cur_E;
                        if (cur_E <= 3 && cur_E > 0) {
                            string nf = "near_bc_" + to_string(n) + "_" + to_string(t) + "_" + to_string(bc.sum_bits * m) + "_E" + to_string(cur_E) + ".txt";
                            bc.save(nf);
                        }
                    }
                }
            }
            if (cur_E == 0) {
                #pragma omp critical
                {
                    int w = bc.sum_bits * m;
                    if (w > global_best_w && bc.full_verify()) {
                        global_best_w = w;
                        double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                        string fname = "bc_" + to_string(n) + "_" + to_string(t) + "_" + to_string(w) + ".txt";
                        bc.save(fname);
                        printf("  [T%d %.2fs] *** NEW WORLD RECORD z(%d; %d) >= %d (+%d)! Saved %s\n",
                               tid, el, n, t, w, w - best_lo, fname.c_str());
                        fflush(stdout);
                    }
                }
            }
        };

        if (tid == 0) {
            // Thread 0: Steepest-descent Tabu Search with kicks!
            reset_random();
            int cur_E = bc.eval_E();
            check_and_save(cur_E);
            vector<int> tabu(total_vars, 0);
            int step = 0, stag = 0, local_best = cur_E;

            while (chrono::duration<double>(chrono::steady_clock::now() - t0).count() < time_limit) {
                ++step;
                // Find all 1-bits that reduce E when flipped to 0
                vector<pair<int, int>> rem_cands;
                for (int v = 0; v < total_vars; ++v) {
                    int bi = v / (b * m), bj = (v / m) % b, k = v % m;
                    if (!bc.gen[bi][bj][k]) continue;
                    bc.flip_bit(bi, bj, k);
                    int e1 = bc.eval_E();
                    bc.flip_bit(bi, bj, k);
                    if (e1 < cur_E) rem_cands.push_back({e1 - cur_E, v});
                }
                if (rem_cands.empty()) {
                    reset_random(); cur_E = bc.eval_E(); stag = 0; local_best = cur_E;
                    continue;
                }
                sort(rem_cands.begin(), rem_cands.end());
                int rlim = min((int)rem_cands.size(), 8);

                int best_newE = 1e9, bv1 = -1, bv0 = -1, ties = 0;
                for (int ri = 0; ri < rlim; ++ri) {
                    int v1 = rem_cands[ri].second;
                    int bi1 = v1 / (b * m), bj1 = (v1 / m) % b, k1 = v1 % m;
                    bc.flip_bit(bi1, bj1, k1);

                    for (int v0 = 0; v0 < total_vars; ++v0) {
                        if (v0 == v1) continue;
                        int bi0 = v0 / (b * m), bj0 = (v0 / m) % b, k0 = v0 % m;
                        if (bc.gen[bi0][bj0][k0]) continue;
                        bc.flip_bit(bi0, bj0, k0);
                        int e2 = bc.eval_E();
                        bc.flip_bit(bi0, bj0, k0);

                        bool is_tabu = (tabu[v1] > step || tabu[v0] > step);
                        if (e2 == 0 || !is_tabu) {
                            if (e2 < best_newE) {
                                best_newE = e2; bv1 = v1; bv0 = v0; ties = 1;
                                if (e2 == 0) goto apply_tabu;
                            } else if (e2 == best_newE && (int)(rng() % (++ties)) == 0) {
                                bv1 = v1; bv0 = v0;
                            }
                        }
                    }
                    bc.flip_bit(bi1, bj1, k1);
                }

            apply_tabu:
                if (bv1 != -1) {
                    // Check if we jumped via goto while v1 was still flipped
                    int bi1 = bv1 / (b * m), bj1 = (bv1 / m) % b, k1 = bv1 % m;
                    int bi0 = bv0 / (b * m), bj0 = (bv0 / m) % b, k0 = bv0 % m;
                    if (bc.gen[bi1][bj1][k1]) bc.flip_bit(bi1, bj1, k1);
                    bc.flip_bit(bi0, bj0, k0);
                    cur_E = best_newE;
                    int ten = 6 + (int)(rng() % 10);
                    tabu[bv1] = step + ten;
                    tabu[bv0] = step + ten;
                    check_and_save(cur_E);
                    if (cur_E == 0) {
                        target_sum = (global_best_w + m) / m;
                        reset_random(); cur_E = bc.eval_E(); local_best = cur_E; stag = 0;
                        continue;
                    }
                    if (cur_E < local_best) { local_best = cur_E; stag = 0; }
                    else ++stag;
                } else {
                    stag += 15;
                }

                if (stag >= 120) {
                    // Kick 3 random swaps
                    for (int ks = 0; ks < 3; ++ks) {
                        int v1 = (int)(rng() % total_vars);
                        while (!bc.gen[v1 / (b * m)][(v1 / m) % b][v1 % m]) v1 = (v1 + 1) % total_vars;
                        int v0 = (int)(rng() % total_vars);
                        while (bc.gen[v0 / (b * m)][(v0 / m) % b][v0 % m]) v0 = (v0 + 1) % total_vars;
                        bc.flip_bit(v1 / (b * m), (v1 / m) % b, v1 % m);
                        bc.flip_bit(v0 / (b * m), (v0 / m) % b, v0 % m);
                    }
                    cur_E = bc.eval_E();
                    local_best = cur_E;
                    stag = 0;
                }
            }
        } else {
            // Thread 1: Fast SA with geometric cooling + reheating
            reset_random();
            int cur_E = bc.eval_E();
            check_and_save(cur_E);
            int inner = (t == 2) ? 80000 : 15000;
            int restarts = 0;
            while (chrono::duration<double>(chrono::steady_clock::now() - t0).count() < time_limit) {
                for (int step = 0; step < inner; ++step) {
                    double frac = (double)step / inner;
                    double T = 1.6 * pow(0.05 / 1.6, frac);
                    int v1 = (int)(rng() % total_vars);
                    while (!bc.gen[v1 / (b * m)][(v1 / m) % b][v1 % m]) v1 = (v1 + 1) % total_vars;
                    int v0 = (int)(rng() % total_vars);
                    while (bc.gen[v0 / (b * m)][(v0 / m) % b][v0 % m]) v0 = (v0 + 1) % total_vars;

                    int bi1 = v1 / (b * m), bj1 = (v1 / m) % b, k1 = v1 % m;
                    int bi0 = v0 / (b * m), bj0 = (v0 / m) % b, k0 = v0 % m;

                    bc.flip_bit(bi1, bj1, k1);
                    bc.flip_bit(bi0, bj0, k0);
                    int new_E = bc.eval_E();
                    int dE = new_E - cur_E;
                    if (dE <= 0 || exp(-dE / T) > (rng() * (1.0 / 18446744073709551616.0))) {
                        cur_E = new_E;
                        check_and_save(cur_E);
                        if (cur_E == 0) {
                            target_sum = (global_best_w + m) / m;
                            reset_random(); cur_E = bc.eval_E();
                            break;
                        }
                    } else {
                        bc.flip_bit(bi0, bj0, k0);
                        bc.flip_bit(bi1, bj1, k1);
                    }
                }
                ++restarts;
                if (restarts % 4 == 0) { reset_random(); cur_E = bc.eval_E(); }
            }
        }
    }

    printf("  Done z(%d;%d) %dx%d*%d: best_w=%d (orig=%d), min_E_at_target=%d\n",
           n, t, b, b, m, global_best_w, best_lo, global_min_E);
    return 0;
}
