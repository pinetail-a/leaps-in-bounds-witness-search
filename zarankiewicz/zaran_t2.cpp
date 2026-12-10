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

struct State {
    int n;
    uint64_t row[48];
    uint64_t col[48];
    int16_t pc[48][48]; // pair_cnt[c1][c2] = popcount(col[c1] & col[c2])
    int ones;
    int E; // sum_{c1 < c2} pc*(pc-1)/2

    void init_from(const vector<uint64_t>& masks) {
        n = (int)masks.size();
        memset(row, 0, sizeof(row));
        memset(col, 0, sizeof(col));
        memset(pc, 0, sizeof(pc));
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
        E = 0;
        for (int c1 = 0; c1 < n; ++c1) {
            for (int c2 = c1 + 1; c2 < n; ++c2) {
                int cnt = __builtin_popcountll(col[c1] & col[c2]);
                pc[c1][c2] = pc[c2][c1] = (int16_t)cnt;
                if (cnt >= 2) E += cnt * (cnt - 1) / 2;
            }
        }
    }

    // Delta E if we ADD (r, c) (currently 0 -> 1)
    inline int delta_add(int r, int c) const {
        int d = 0;
        uint64_t m = row[r];
        const int16_t* pcc = pc[c];
        while (m) {
            int c2 = __builtin_ctzll(m);
            d += pcc[c2];
            m &= m - 1;
        }
        return d;
    }

    // Delta E if we REMOVE (r, c) (currently 1 -> 0)
    inline int delta_rem(int r, int c) const {
        int d = 0;
        uint64_t m = row[r] & ~(1ULL << c);
        const int16_t* pcc = pc[c];
        while (m) {
            int c2 = __builtin_ctzll(m);
            d -= (pcc[c2] - 1);
            m &= m - 1;
        }
        return d;
    }

    inline void do_add(int r, int c) {
        uint64_t m = row[r];
        int16_t* pcc = pc[c];
        while (m) {
            int c2 = __builtin_ctzll(m);
            E += pcc[c2];
            ++pcc[c2];
            ++pc[c2][c];
            m &= m - 1;
        }
        row[r] |= (1ULL << c);
        col[c] |= (1ULL << r);
        ++ones;
    }

    inline void do_rem(int r, int c) {
        row[r] &= ~(1ULL << c);
        col[c] &= ~(1ULL << r);
        --ones;
        uint64_t m = row[r];
        int16_t* pcc = pc[c];
        while (m) {
            int c2 = __builtin_ctzll(m);
            --pcc[c2];
            --pc[c2][c];
            E -= pcc[c2];
            m &= m - 1;
        }
    }

    void transpose() {
        vector<uint64_t> m(n);
        for (int i = 0; i < n; ++i) m[i] = col[i];
        init_from(m);
    }

    bool verify_zero() const {
        for (int r1 = 0; r1 < n; ++r1)
            for (int r2 = r1 + 1; r2 < n; ++r2)
                if (__builtin_popcountll(row[r1] & row[r2]) >= 2) return false;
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

// Greedy down-lift from (n+1)x(n+1) to nxn by picking best (r, c) to delete
vector<uint64_t> downlift(const vector<uint64_t>& big, int n_big) {
    int best_w = -1;
    int best_r = 0, best_c = 0;
    vector<int> rdeg(n_big, 0), cdeg(n_big, 0);
    int tot = 0;
    for (int r = 0; r < n_big; ++r) {
        rdeg[r] = __builtin_popcountll(big[r]);
        tot += rdeg[r];
        for (int c = 0; c < n_big; ++c)
            if ((big[r] >> c) & 1ULL) ++cdeg[c];
    }
    for (int r = 0; r < n_big; ++r) {
        for (int c = 0; c < n_big; ++c) {
            int w = tot - rdeg[r] - cdeg[c] + (int)((big[r] >> c) & 1ULL);
            if (w > best_w) { best_w = w; best_r = r; best_c = c; }
        }
    }
    vector<uint64_t> res;
    for (int r = 0; r < n_big; ++r) {
        if (r == best_r) continue;
        uint64_t mask = 0;
        int nc = 0;
        for (int c = 0; c < n_big; ++c) {
            if (c == best_c) continue;
            if ((big[r] >> c) & 1ULL) mask |= (1ULL << nc);
            ++nc;
        }
        res.push_back(mask);
    }
    return res;
}

int main(int argc, char** argv) {
    if (argc < 5) {
        cerr << "Usage: " << argv[0] << " n seed.txt out.txt time_sec [downlift_seed.txt]\n";
        return 1;
    }
    int n = atoi(argv[1]);
    string seed_path = argv[2];
    string out_path = argv[3];
    double time_limit = atof(argv[4]);
    string dl_path = (argc > 5) ? argv[5] : "";

    vector<uint64_t> seed_mat = load_mat(seed_path, n);
    State init_st;
    init_st.init_from(seed_mat);
    int orig_ones = init_st.ones;

    vector<uint64_t> dl_mat;
    if (!dl_path.empty()) {
        dl_mat = downlift(load_mat(dl_path, n + 1), n + 1);
    }

    printf("Searching z(%d; 2) > %d (time=%.1fs)\n", n, orig_ones, time_limit);
    fflush(stdout);

    int global_best = orig_ones;
    vector<uint64_t> global_best_mat = seed_mat;
    auto t0 = chrono::steady_clock::now();

    #pragma omp parallel num_threads(2)
    {
        int tid = omp_get_thread_num();
        mt19937_64 rng(20261210ULL + tid * 1000003ULL + n * 97ULL);
        State st;
        if (tid == 1 && !dl_mat.empty()) st.init_from(dl_mat);
        else st.init_from(seed_mat);

        // Greedy fill any 0-conflict 1s first
        for (int r = 0; r < n; ++r)
            for (int c = 0; c < n; ++c)
                if (!((st.row[r] >> c) & 1ULL) && st.delta_add(r, c) == 0)
                    st.do_add(r, c);

        // Penalized SA with cycling temperature + ruin-and-recreate
        // Thread 0: tight lambda (1.25..1.6), Thread 1: wider lambda (1.1..2.0) + periodic ruin
        double lam = (tid == 0) ? 1.35 : 1.50;
        long long iter = 0;
        const int CHECK_EVERY = 200000;

        while (true) {
            double elapsed = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            if (elapsed >= time_limit) break;

            // Cyclic temperature between 0.10 and 0.55
            double phase = fmod(elapsed * (tid == 0 ? 0.45 : 0.7), 1.0);
            double T = 0.10 + 0.45 * 0.5 * (1.0 - cos(2.0 * M_PI * phase));
            double invT = 1.0 / T;

            for (int step = 0; step < CHECK_EVERY; ++step) {
                ++iter;
                int r = (int)(rng() % n);
                int c = (int)(rng() % n);
                bool is_one = (st.row[r] >> c) & 1ULL;

                if (is_one) {
                    int dE = st.delta_rem(r, c); // <= 0
                    // New energy - Old energy = (+1) + lam * dE (minimizing -ones + lam * E)
                    double dObj = 1.0 + lam * dE;
                    if (dObj <= 0.0 || exp(-dObj * invT) > (rng() * (1.0 / 18446744073709551616.0))) {
                        st.do_rem(r, c);
                        if (st.E == 0 && st.ones > global_best) {
                            #pragma omp critical
                            {
                                if (st.ones > global_best && st.verify_zero()) {
                                    global_best = st.ones;
                                    global_best_mat.assign(st.row, st.row + n);
                                    printf("  [T%d %.2fs] *** NEW RECORD z(%d; 2) >= %d (+%d)!\n",
                                           tid, elapsed, n, global_best, global_best - orig_ones);
                                    fflush(stdout);
                                    save_mat(out_path, global_best_mat, n);
                                }
                            }
                        }
                    }
                } else {
                    int dE = st.delta_add(r, c); // >= 0
                    double dObj = -1.0 + lam * dE;
                    if (dObj <= 0.0 || exp(-dObj * invT) > (rng() * (1.0 / 18446744073709551616.0))) {
                        st.do_add(r, c);
                        if (st.E == 0 && st.ones > global_best) {
                            #pragma omp critical
                            {
                                if (st.ones > global_best && st.verify_zero()) {
                                    global_best = st.ones;
                                    global_best_mat.assign(st.row, st.row + n);
                                    printf("  [T%d %.2fs] *** NEW RECORD z(%d; 2) >= %d (+%d)!\n",
                                           tid, elapsed, n, global_best, global_best - orig_ones);
                                    fflush(stdout);
                                    save_mat(out_path, global_best_mat, n);
                                }
                            }
                        }
                    }
                }
            }

            // Periodic ruin-and-recreate kick on Thread 1 if E == 0 and stuck
            if (tid == 1 && (iter % 10000000 == 0)) {
                // Delete 3 random rows and refill greedily
                for (int k = 0; k < 3; ++k) {
                    int rr = (int)(rng() % n);
                    uint64_t m = st.row[rr];
                    while (m) {
                        int cc = __builtin_ctzll(m);
                        st.do_rem(rr, cc);
                        m &= m - 1;
                    }
                }
            }
        }
    }

    printf("Done z(%d; 2): best=%d (orig=%d, gain=+%d)\n", n, global_best, orig_ones, global_best - orig_ones);
    return 0;
}
