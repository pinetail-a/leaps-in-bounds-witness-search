#include <algorithm>
#include <atomic>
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

struct TernarySpace {
    int r, r_hi, r_lo;
    int N, N_hi, N_lo;
    vector<int> hi_part, lo_part;
    vector<int> add_hi, add_lo, sub_hi, sub_lo;
    vector<int> neg_tab;
    vector<uint8_t> hw;
    vector<int> pow3;

    void init(int r_) {
        r = r_;
        r_lo = r / 2;
        r_hi = r - r_lo;
        pow3.resize(r + 1);
        pow3[0] = 1;
        for (int i = 1; i <= r; ++i) pow3[i] = pow3[i - 1] * 3;
        N = pow3[r];
        N_hi = pow3[r_hi];
        N_lo = pow3[r_lo];

        hi_part.resize(N);
        lo_part.resize(N);
        hw.resize(N);
        neg_tab.resize(N);

        for (int x = 0; x < N; ++x) {
            hi_part[x] = x / N_lo;
            lo_part[x] = x % N_lo;
            int tmp = x, w = 0, neg = 0;
            for (int i = 0; i < r; ++i) {
                int d = tmp % 3;
                tmp /= 3;
                if (d != 0) {
                    w++;
                    neg += (3 - d) * pow3[i];
                }
            }
            hw[x] = (uint8_t)w;
            neg_tab[x] = neg;
        }

        auto build_op = [&](int sz, int dim, int mult, bool is_sub, vector<int>& tab) {
            tab.resize(sz * sz);
            for (int a = 0; a < sz; ++a) {
                for (int b = 0; b < sz; ++b) {
                    int ta = a, tb = b, res = 0, p = 1;
                    for (int i = 0; i < dim; ++i) {
                        int da = ta % 3, db = tb % 3;
                        ta /= 3; tb /= 3;
                        int dc = is_sub ? (da - db + 3) % 3 : (da + db) % 3;
                        res += dc * p;
                        p *= 3;
                    }
                    tab[a * sz + b] = res * mult;
                }
            }
        };

        build_op(N_hi, r_hi, N_lo, false, add_hi);
        build_op(N_lo, r_lo, 1, false, add_lo);
        build_op(N_hi, r_hi, N_lo, true, sub_hi);
        build_op(N_lo, r_lo, 1, true, sub_lo);
    }

    inline int add(int a, int b) const {
        return add_hi[hi_part[a] * N_hi + hi_part[b]] + add_lo[lo_part[a] * N_lo + lo_part[b]];
    }

    inline int sub(int a, int b) const {
        return sub_hi[hi_part[a] * N_hi + hi_part[b]] + sub_lo[lo_part[a] * N_lo + lo_part[b]];
    }
};

void compute_ball(const TernarySpace& ts, const vector<int>& cols, int R,
                  vector<uint8_t>& dist, vector<uint8_t>& dist_tmp, vector<int>& ball) {
    int N = ts.N;
    memcpy(dist.data(), ts.hw.data(), N);

    for (int col : cols) {
        if (col == 0) continue;
        int col_neg = ts.neg_tab[col];
        int ch = ts.hi_part[col] * ts.N_hi;
        int cl = ts.lo_part[col] * ts.N_lo;
        int nh = ts.hi_part[col_neg] * ts.N_hi;
        int nl = ts.lo_part[col_neg] * ts.N_lo;
        const int* ah = ts.add_hi.data() + ch;
        const int* al = ts.add_lo.data() + cl;
        const int* ahn = ts.add_hi.data() + nh;
        const int* aln = ts.add_lo.data() + nl;
        const int* hp = ts.hi_part.data();
        const int* lp = ts.lo_part.data();
        const uint8_t* d = dist.data();
        uint8_t* dt = dist_tmp.data();

        for (int x = 0; x < N; ++x) {
            uint8_t v = d[x];
            uint8_t v1 = d[ah[hp[x]] + al[lp[x]]] + 1;
            uint8_t v2 = d[ahn[hp[x]] + aln[lp[x]]] + 1;
            if (v1 < v) v = v1;
            if (v2 < v) v = v2;
            dt[x] = v;
        }
        dist.swap(dist_tmp);
    }

    ball.clear();
    const uint8_t* d = dist.data();
    for (int x = 0; x < N; ++x) {
        if (d[x] <= (uint8_t)R) ball.push_back(x);
    }
}

void save_solution(const string& out_path, const TernarySpace& ts, int n, int R,
                   const vector<int>& cols, const vector<int>& seeds, int uncov) {
    int r = ts.r;
    int k = (int)cols.size();
    long long sz = (long long)seeds.size();
    for (int i = 0; i < k; ++i) sz *= 3;
    ofstream out(out_path);
    out << "# n=" << n << " R=" << R << " r=" << r << " k=" << k
        << " M=" << seeds.size() << " size=" << sz << " uncov=" << uncov << "\n";
    out << "LINEAR\n";
    for (int j = 0; j < k; ++j) {
        string g(n, '0');
        int col = cols[j];
        for (int i = 0; i < r; ++i) {
            int d = col % 3;
            col /= 3;
            g[i] = char('0' + ((3 - d) % 3));
        }
        g[r + j] = '1';
        out << g << "\n";
    }
    out << "SEEDS\n";
    for (int s : seeds) {
        string w(n, '0');
        int tmp = s;
        for (int i = 0; i < r; ++i) {
            w[i] = char('0' + (tmp % 3));
            tmp /= 3;
        }
        out << w << "\n";
    }
    out.close();
}

int main(int argc, char** argv) {
    if (argc < 7) {
        cerr << "Usage: " << argv[0] << " n R r M seconds out_path [threads=2] [mat_prob=0.02] [t_start=15.0] [t_end=0.1]\n";
        return 1;
    }
    int n = atoi(argv[1]);
    int R = atoi(argv[2]);
    int r = atoi(argv[3]);
    int M = atoi(argv[4]);
    double max_sec = atof(argv[5]);
    string out_path = argv[6];
    int threads = (argc > 7) ? atoi(argv[7]) : 2;
    double mat_prob = (argc > 8) ? atof(argv[8]) : 0.02;
    double t_start = (argc > 9) ? atof(argv[9]) : 15.0;
    double t_end = (argc > 10) ? atof(argv[10]) : 0.1;

    int k = n - r;
    TernarySpace ts;
    ts.init(r);
    int N = ts.N;

    long long total_size = M;
    for (int i = 0; i < k; ++i) total_size *= 3;
    printf("Matrix SA v3: n=%d R=%d r=%d k=%d M=%d (size=%lld, N=%d) sec=%.1f mat_prob=%.4f T=%.1f->%.2f\n",
           n, R, r, k, M, total_size, N, max_sec, mat_prob, t_start, t_end);
    fflush(stdout);

    atomic<bool> found(false);
    int global_best_uncov = N + 1;
    vector<int> global_best_cols, global_best_seeds;
    auto t0 = chrono::steady_clock::now();

    #pragma omp parallel num_threads(threads)
    {
        int tid = omp_get_thread_num();
        mt19937_64 rng(7777777ULL + (uint64_t)tid * 987654321ULL +
                       (uint64_t)chrono::high_resolution_clock::now().time_since_epoch().count());

        vector<uint8_t> dist(N), dist_tmp(N);
        vector<int> cols(k), best_cols(k);
        vector<int> ball, new_ball;
        ball.reserve(N);
        new_ball.reserve(N);

        for (int j = 0; j < k; ++j) cols[j] = (int)(rng() % N);
        compute_ball(ts, cols, R, dist, dist_tmp, ball);
        int best_bsize = (int)ball.size();
        if (k > 0) {
            for (int it = 0; it < 300; ++it) {
                int j = (int)(rng() % k);
                int old_c = cols[j];
                int p = (int)(rng() % r);
                int d = (cols[j] / ts.pow3[p]) % 3;
                int nd = (d + 1 + (int)(rng() & 1)) % 3;
                cols[j] += (nd - d) * ts.pow3[p];
                compute_ball(ts, cols, R, dist, dist_tmp, new_ball);
                if ((int)new_ball.size() >= best_bsize) {
                    best_bsize = (int)new_ball.size();
                    ball.swap(new_ball);
                } else {
                    cols[j] = old_c;
                }
            }
        }

        vector<int> seeds(M, 0), best_seeds(M, 0);
        vector<uint16_t> cov(N, 0), new_cov(N, 0);
        vector<int> uncov_list;
        uncov_list.reserve(N);
        vector<int> uncov_pos(N, -1);

        auto rebuild_uncov = [&]() {
            uncov_list.clear();
            for (int x = 0; x < N; ++x) {
                if (cov[x] == 0) {
                    uncov_pos[x] = (int)uncov_list.size();
                    uncov_list.push_back(x);
                } else {
                    uncov_pos[x] = -1;
                }
            }
        };

        auto add_seed_cov = [&](int s, const vector<int>& b) {
            int sh = ts.hi_part[s] * ts.N_hi;
            int sl = ts.lo_part[s] * ts.N_lo;
            const int* ah = ts.add_hi.data() + sh;
            const int* al = ts.add_lo.data() + sl;
            const int* hp = ts.hi_part.data();
            const int* lp = ts.lo_part.data();
            for (int x : b) {
                int idx = ah[hp[x]] + al[lp[x]];
                if (cov[idx] == 0) {
                    int pos = uncov_pos[idx];
                    int last = uncov_list.back();
                    uncov_list[pos] = last;
                    uncov_pos[last] = pos;
                    uncov_list.pop_back();
                    uncov_pos[idx] = -1;
                }
                cov[idx]++;
            }
        };
        auto rem_seed_cov = [&](int s, const vector<int>& b) {
            int sh = ts.hi_part[s] * ts.N_hi;
            int sl = ts.lo_part[s] * ts.N_lo;
            const int* ah = ts.add_hi.data() + sh;
            const int* al = ts.add_lo.data() + sl;
            const int* hp = ts.hi_part.data();
            const int* lp = ts.lo_part.data();
            for (int x : b) {
                int idx = ah[hp[x]] + al[lp[x]];
                cov[idx]--;
                if (cov[idx] == 0) {
                    uncov_pos[idx] = (int)uncov_list.size();
                    uncov_list.push_back(idx);
                }
            }
        };

        rebuild_uncov();
        add_seed_cov(0, ball);
        for (int m = 1; m < M; ++m) {
            int best_s = (int)(rng() % N);
            int best_gain = -1;
            int trials = min(N, 64);
            for (int tr = 0; tr < trials; ++tr) {
                int cand = (int)(rng() % N);
                int gain = 0;
                int sh = ts.hi_part[cand] * ts.N_hi;
                int sl = ts.lo_part[cand] * ts.N_lo;
                const int* ah = ts.add_hi.data() + sh;
                const int* al = ts.add_lo.data() + sl;
                const int* hp = ts.hi_part.data();
                const int* lp = ts.lo_part.data();
                for (int x : ball) if (cov[ah[hp[x]] + al[lp[x]]] == 0) gain++;
                if (gain > best_gain) { best_gain = gain; best_s = cand; }
            }
            seeds[m] = best_s;
            add_seed_cov(best_s, ball);
        }

        int best_uncov = (int)uncov_list.size();
        best_cols = cols;
        best_seeds = seeds;

        uniform_real_distribution<double> u01(0.0, 1.0);
        uint64_t iters = 0;
        double elapsed = 0.0;
        int mat_accepts = 0;

        while (!found.load(memory_order_relaxed) && !uncov_list.empty()) {
            if ((iters & 2047) == 0) {
                elapsed = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                if (elapsed >= max_sec) break;
            }
            iters++;
            double frac = min(1.0, elapsed / max_sec);
            double temp = t_start * pow(t_end / t_start, frac);

            bool do_mat = (k > 0) && (u01(rng) < mat_prob || M == 1);

            if (do_mat) {
                int j = (int)(rng() % k);
                int old_c = cols[j];
                if (rng() % 3 != 0) {
                    int p = (int)(rng() % r);
                    int d = (cols[j] / ts.pow3[p]) % 3;
                    int nd = (d + 1 + (int)(rng() & 1)) % 3;
                    cols[j] += (nd - d) * ts.pow3[p];
                } else {
                    cols[j] = (int)(rng() % N);
                }
                compute_ball(ts, cols, R, dist, dist_tmp, new_ball);
                fill(new_cov.begin(), new_cov.end(), 0);
                int new_uncov = N;
                for (int m = 0; m < M; ++m) {
                    int s = seeds[m];
                    int sh = ts.hi_part[s] * ts.N_hi;
                    int sl = ts.lo_part[s] * ts.N_lo;
                    const int* ah = ts.add_hi.data() + sh;
                    const int* al = ts.add_lo.data() + sl;
                    const int* hp = ts.hi_part.data();
                    const int* lp = ts.lo_part.data();
                    for (int x : new_ball) {
                        int idx = ah[hp[x]] + al[lp[x]];
                        if (new_cov[idx] == 0) new_uncov--;
                        new_cov[idx]++;
                    }
                }
                int delta = new_uncov - (int)uncov_list.size();
                if (delta <= 0 || u01(rng) < exp(-(double)delta / temp)) {
                    mat_accepts++;
                    ball.swap(new_ball);
                    cov.swap(new_cov);
                    rebuild_uncov();
                    if ((int)uncov_list.size() < best_uncov) {
                        best_uncov = (int)uncov_list.size();
                        best_cols = cols;
                        best_seeds = seeds;
                    }
                } else {
                    cols[j] = old_c;
                }
            } else {
                int m = 1 + (int)(rng() % (M - 1));
                int old_s = seeds[m];
                int new_s;
                uint64_t rval = rng();
                if ((rval & 3) != 0) {
                    // 75% guided
                    int u_idx = uncov_list[rng() % uncov_list.size()];
                    int b = ball[rng() % ball.size()];
                    new_s = ts.sub(u_idx, b);
                } else if ((rval & 7) == 0) {
                    int p = (int)(rng() % r);
                    int d = (old_s / ts.pow3[p]) % 3;
                    int nd = (d + 1 + (int)(rng() & 1)) % 3;
                    new_s = old_s + (nd - d) * ts.pow3[p];
                } else {
                    new_s = (int)(rng() % N);
                }
                if (new_s == old_s) continue;

                int old_uncov = (int)uncov_list.size();
                rem_seed_cov(old_s, ball);
                add_seed_cov(new_s, ball);
                int new_uncov = (int)uncov_list.size();
                int delta = new_uncov - old_uncov;

                if (delta <= 0 || u01(rng) < exp(-(double)delta / temp)) {
                    seeds[m] = new_s;
                    if (new_uncov < best_uncov) {
                        best_uncov = new_uncov;
                        best_cols = cols;
                        best_seeds = seeds;
                    }
                } else {
                    rem_seed_cov(new_s, ball);
                    add_seed_cov(old_s, ball);
                }
            }

            if (uncov_list.empty()) {
                bool expected = false;
                if (found.compare_exchange_strong(expected, true)) {
                    save_solution(out_path, ts, n, R, cols, seeds, 0);
                    double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                    printf("[T%d] *** FOUND SOLUTION! *** n=%d R=%d r=%d M=%d size=%lld |B|=%zu time=%.2fs iters=%llu\n",
                           tid, n, R, r, M, total_size, ball.size(), dt, (unsigned long long)iters);
                    fflush(stdout);
                }
                break;
            }
        }

        double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        #pragma omp critical
        {
            if (best_uncov < global_best_uncov) {
                global_best_uncov = best_uncov;
                global_best_cols = best_cols;
                global_best_seeds = best_seeds;
            }
            printf("[T%d] done: best_uncov=%d |B|=%zu mat_acc=%d iters=%llu (%.1fk it/s) time=%.2fs\n",
                   tid, best_uncov, ball.size(), mat_accepts, (unsigned long long)iters, iters / max(dt, 1e-6) / 1000.0, dt);
            fflush(stdout);
        }
    }

    if (!found.load() && global_best_uncov <= N) {
        save_solution(out_path, ts, n, R, global_best_cols, global_best_seeds, global_best_uncov);
    }

    return found.load() ? 0 : 1;
}
