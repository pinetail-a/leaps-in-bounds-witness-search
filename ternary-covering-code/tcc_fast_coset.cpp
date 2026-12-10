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

    inline int sub(int a, int b) const {
        return sub_hi[hi_part[a] * N_hi + hi_part[b]] + sub_lo[lo_part[a] * N_lo + lo_part[b]];
    }
};

void compute_ball(const TernarySpace& ts, const vector<int>& cols, int R,
                  vector<uint8_t>& dist, vector<uint8_t>& dist_tmp,
                  vector<int>& ball, vector<uint8_t>& in_ball) {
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
    in_ball.assign(N, 0);
    const uint8_t* d = dist.data();
    for (int x = 0; x < N; ++x) {
        if (d[x] <= (uint8_t)R) {
            ball.push_back(x);
            in_ball[x] = 1;
        }
    }
}

void save_solution(const string& out_path, const TernarySpace& ts, int n, int R,
                   const vector<int>& cols, const vector<int>& seeds, int uncov) {
    int r = ts.r;
    int k = (int)cols.size();
    long long sz = (long long)seeds.size();
    for (int i = 0; i < k; ++i) sz *= 3;
    ofstream out(out_path);
    out << "# FastCoset: n=" << n << " R=" << R << " r=" << r << " k=" << k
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
        cerr << "Usage: " << argv[0] << " n R r M seconds out_path [threads=2] [cands=128] [t_start=3.0] [t_end=0.1]\n";
        return 1;
    }
    int n = atoi(argv[1]);
    int R = atoi(argv[2]);
    int r = atoi(argv[3]);
    int M = atoi(argv[4]);
    double max_sec = atof(argv[5]);
    string out_path = argv[6];
    int threads = (argc > 7) ? atoi(argv[7]) : 2;
    int num_cands = (argc > 8) ? atoi(argv[8]) : 128;
    double t_start = (argc > 9) ? atof(argv[9]) : 3.0;
    double t_end = (argc > 10) ? atof(argv[10]) : 0.1;

    int k = n - r;
    TernarySpace ts;
    ts.init(r);
    int N = ts.N;

    long long total_size = M;
    for (int i = 0; i < k; ++i) total_size *= 3;
    printf("FastCoset SA: n=%d R=%d r=%d k=%d M=%d (size=%lld, N=%d) sec=%.1f cands=%d\n",
           n, R, r, k, M, total_size, N, max_sec, num_cands);
    fflush(stdout);

    atomic<bool> found(false);
    int global_best = N + 1;
    vector<int> global_cols, global_seeds;
    auto t0 = chrono::steady_clock::now();

    #pragma omp parallel num_threads(threads)
    {
        int tid = omp_get_thread_num();
        mt19937_64 rng(5555555ULL + (uint64_t)tid * 1234567891ULL +
                       (uint64_t)chrono::high_resolution_clock::now().time_since_epoch().count());

        vector<uint8_t> dist(N), dist_tmp(N), in_ball(N), tmp_in_ball(N);
        vector<int> cols(k), ball, tmp_ball;
        ball.reserve(N);
        tmp_ball.reserve(N);

        // Optimize H
        if (k == 1) {
            int w = (argc > 11) ? atoi(argv[11]) : r;
            int c = 0;
            for (int i = 0; i < min(w, r); ++i) c += ts.pow3[i];
            cols[0] = c;
            compute_ball(ts, cols, R, dist, dist_tmp, ball, in_ball);
        } else {
            for (int j = 0; j < k; ++j) cols[j] = (int)(rng() % N);
            compute_ball(ts, cols, R, dist, dist_tmp, ball, in_ball);
            int best_bs = (int)ball.size();
            int h_steps = (N <= 60000) ? 300 : 80;
            for (int it = 0; it < h_steps; ++it) {
                int j = (int)(rng() % k);
                int old_c = cols[j];
                int p = (int)(rng() % r);
                int d = (cols[j] / ts.pow3[p]) % 3;
                int nd = (d + 1 + (int)(rng() & 1)) % 3;
                cols[j] += (nd - d) * ts.pow3[p];
                compute_ball(ts, cols, R, dist, dist_tmp, tmp_ball, tmp_in_ball);
                if ((int)tmp_ball.size() >= best_bs) {
                    best_bs = (int)tmp_ball.size();
                    ball.swap(tmp_ball);
                    in_ball.swap(tmp_in_ball);
                } else {
                    cols[j] = old_c;
                }
            }
        }

        vector<uint16_t> cov(N, 0);
        vector<int> uncov_list;
        uncov_list.reserve(N);
        vector<int> uncov_pos(N, -1);

        for (int x = 0; x < N; ++x) { uncov_list.push_back(x); uncov_pos[x] = x; }

        auto add_seed = [&](int s) {
            int sh = ts.hi_part[s] * ts.N_hi;
            int sl = ts.lo_part[s] * ts.N_lo;
            const int* ah = ts.add_hi.data() + sh;
            const int* al = ts.add_lo.data() + sl;
            const int* hp = ts.hi_part.data();
            const int* lp = ts.lo_part.data();
            for (int x : ball) {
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
        auto rem_seed = [&](int s) {
            int sh = ts.hi_part[s] * ts.N_hi;
            int sl = ts.lo_part[s] * ts.N_lo;
            const int* ah = ts.add_hi.data() + sh;
            const int* al = ts.add_lo.data() + sl;
            const int* hp = ts.hi_part.data();
            const int* lp = ts.lo_part.data();
            for (int x : ball) {
                int idx = ah[hp[x]] + al[lp[x]];
                cov[idx]--;
                if (cov[idx] == 0) {
                    uncov_pos[idx] = (int)uncov_list.size();
                    uncov_list.push_back(idx);
                }
            }
        };

        // Greedy init
        vector<int> seeds(M, 0);
        add_seed(0);
        for (int m = 1; m < M; ++m) {
            int best_s = (int)(rng() % N);
            int best_u = N + 1;
            int trials = 32;
            for (int tr = 0; tr < trials; ++tr) {
                int cand = (!uncov_list.empty() && tr < 24)
                    ? ts.sub(uncov_list[rng() % uncov_list.size()], ball[rng() % ball.size()])
                    : (int)(rng() % N);
                int sh = ts.hi_part[cand] * ts.N_hi;
                int sl = ts.lo_part[cand] * ts.N_lo;
                const int* sh_tab = ts.sub_hi.data();
                const int* sl_tab = ts.sub_lo.data();
                int u_after = 0;
                // Check how many in uncov_list remain uncovered
                int cs_h = ts.hi_part[cand];
                int cs_l = ts.lo_part[cand];
                for (int u : uncov_list) {
                    int diff = sh_tab[ts.hi_part[u] * ts.N_hi + cs_h] + sl_tab[ts.lo_part[u] * ts.N_lo + cs_l];
                    if (!in_ball[diff]) {
                        u_after++;
                        if (u_after >= best_u) break;
                    }
                }
                if (u_after < best_u) { best_u = u_after; best_s = cand; }
            }
            seeds[m] = best_s;
            add_seed(best_s);
        }

        int best_uncov = (int)uncov_list.size();
        vector<int> best_seeds = seeds;

        // Pre-allocated U_other buffer
        vector<int> u_other;
        u_other.reserve(N);
        uniform_real_distribution<double> u01(0.0, 1.0);
        uint64_t steps = 0, cand_evals = 0;
        double elapsed = 0.0;

        const int* sub_hi_d = ts.sub_hi.data();
        const int* sub_lo_d = ts.sub_lo.data();
        const int* hp_d = ts.hi_part.data();
        const int* lp_d = ts.lo_part.data();
        const uint8_t* ib_d = in_ball.data();
        int N_hi = ts.N_hi, N_lo = ts.N_lo;

        while (!found.load(memory_order_relaxed) && !uncov_list.empty()) {
            if ((steps & 31) == 0) {
                elapsed = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                if (elapsed >= max_sec) break;
            }
            steps++;
            double frac = min(1.0, elapsed / max_sec);
            double temp = t_start * pow(t_end / t_start, frac);

            int m = 1 + (int)(rng() % (M - 1));
            int old_s = seeds[m];
            int old_uncov = (int)uncov_list.size();

            // Build U_other = uncov_list U { x in old_s + ball : cov[x] == 1 }
            u_other = uncov_list;
            {
                int sh = hp_d[old_s] * N_hi;
                int sl = lp_d[old_s] * N_lo;
                const int* ah = ts.add_hi.data() + sh;
                const int* al = ts.add_lo.data() + sl;
                for (int x : ball) {
                    int idx = ah[hp_d[x]] + al[lp_d[x]];
                    if (cov[idx] == 1) u_other.push_back(idx);
                }
            }

            // Evaluate num_cands candidates against u_other with early exit!
            int best_cand_s = -1;
            int best_cand_u = N + 1;
            int u_sz = (int)u_other.size();

            for (int c = 0; c < num_cands; ++c) {
                int cand;
                if (c < num_cands - 8 && u_sz > 0) {
                    int u = (c < num_cands / 2 && !uncov_list.empty())
                        ? uncov_list[rng() % uncov_list.size()]
                        : u_other[rng() % u_sz];
                    int b = ball[rng() % ball.size()];
                    cand = ts.sub(u, b);
                } else {
                    cand = (int)(rng() % N);
                }
                if (cand == old_s) continue;
                cand_evals++;

                int ch = hp_d[cand];
                int cl = lp_d[cand];
                int u_after = 0;
                int limit = best_cand_u;
                for (int i = 0; i < u_sz; ++i) {
                    int x = u_other[i];
                    int diff = sub_hi_d[hp_d[x] * N_hi + ch] + sub_lo_d[lp_d[x] * N_lo + cl];
                    if (!ib_d[diff]) {
                        u_after++;
                        if (u_after >= limit) goto next_cand;
                    }
                }
                best_cand_u = u_after;
                best_cand_s = cand;
                if (best_cand_u == 0) break;
                next_cand:;
            }

            if (best_cand_s != -1) {
                int delta = best_cand_u - old_uncov;
                if (delta <= 0 || u01(rng) < exp(-(double)delta / temp)) {
                    rem_seed(old_s);
                    add_seed(best_cand_s);
                    seeds[m] = best_cand_s;
                    if (best_cand_u < best_uncov) {
                        best_uncov = best_cand_u;
                        best_seeds = seeds;
                    }
                }
            }

            if (uncov_list.empty()) {
                bool expected = false;
                if (found.compare_exchange_strong(expected, true)) {
                    save_solution(out_path, ts, n, R, cols, seeds, 0);
                    double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                    printf("[T%d] *** FOUND SOLUTION! *** n=%d R=%d r=%d M=%d size=%lld |B|=%zu time=%.2fs steps=%llu evals=%llu\n",
                           tid, n, R, r, M, total_size, ball.size(), dt, (unsigned long long)steps, (unsigned long long)cand_evals);
                    fflush(stdout);
                }
                break;
            }
        }

        double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        #pragma omp critical
        {
            if (best_uncov < global_best) {
                global_best = best_uncov;
                global_cols = cols;
                global_seeds = best_seeds;
            }
            printf("[T%d] done: best_uncov=%d |B|=%zu steps=%llu evals=%llu (%.1fk eval/s) time=%.2fs\n",
                   tid, best_uncov, ball.size(), (unsigned long long)steps, (unsigned long long)cand_evals,
                   cand_evals / max(dt, 1e-6) / 1000.0, dt);
            fflush(stdout);
        }
    }

    if (!found.load() && global_best <= N) {
        save_solution(out_path, ts, n, R, global_cols, global_seeds, global_best);
    }

    return found.load() ? 0 : 1;
}
