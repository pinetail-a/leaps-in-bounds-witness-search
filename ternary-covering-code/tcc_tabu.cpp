#include <algorithm>
#include <atomic>
#include <chrono>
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

struct TernaryHamming {
    int n, R, N;
    int n_hi, n_lo, N_hi, N_lo;
    vector<int> pow3, hi_part, lo_part, add_hi, add_lo;
    vector<vector<int>> shell_R;
    vector<int> full_ball;

    void init(int n_, int R_) {
        n = n_; R = R_;
        n_lo = n / 2;
        n_hi = n - n_lo;
        pow3.resize(n + 1);
        pow3[0] = 1;
        for (int i = 1; i <= n; ++i) pow3[i] = pow3[i - 1] * 3;
        N = pow3[n];
        N_hi = pow3[n_hi];
        N_lo = pow3[n_lo];

        hi_part.resize(N);
        lo_part.resize(N);
        for (int x = 0; x < N; ++x) {
            hi_part[x] = x / N_lo;
            lo_part[x] = x % N_lo;
        }

        auto build_add = [&](int sz, int dim, int mult, vector<int>& tab) {
            tab.resize(sz * sz);
            for (int a = 0; a < sz; ++a) {
                for (int b = 0; b < sz; ++b) {
                    int ta = a, tb = b, res = 0, p = 1;
                    for (int i = 0; i < dim; ++i) {
                        res += ((ta % 3 + tb % 3) % 3) * p;
                        ta /= 3; tb /= 3; p *= 3;
                    }
                    tab[a * sz + b] = res * mult;
                }
            }
        };
        build_add(N_hi, n_hi, N_lo, add_hi);
        build_add(N_lo, n_lo, 1, add_lo);

        shell_R.resize(n);
        for (int x = 0; x < N; ++x) {
            int tmp = x, w = 0;
            for (int i = 0; i < n; ++i) { if (tmp % 3 != 0) w++; tmp /= 3; }
            if (w <= R) full_ball.push_back(x);
            if (w == R) {
                tmp = x;
                for (int i = 0; i < n; ++i) {
                    if (tmp % 3 == 0) shell_R[i].push_back(x);
                    tmp /= 3;
                }
            }
        }
    }

    inline int dist(int a, int b) const {
        int d = 0;
        for (int i = 0; i < n; ++i) {
            if ((a % 3) != (b % 3)) d++;
            a /= 3; b /= 3;
        }
        return d;
    }

    string to_str(int x) const {
        string s(n, '0');
        for (int i = 0; i < n; ++i) { s[i] = char('0' + (x % 3)); x /= 3; }
        return s;
    }
};

int main(int argc, char** argv) {
    if (argc < 6) {
        cerr << "Usage: " << argv[0] << " n R K seconds out_path [threads=2] [tabu_min=15] [tabu_max=35]\n";
        return 1;
    }
    int n = atoi(argv[1]);
    int R = atoi(argv[2]);
    int K = atoi(argv[3]);
    double max_sec = atof(argv[4]);
    string out_path = argv[5];
    int threads = (argc > 6) ? atoi(argv[6]) : 2;
    int tabu_min = (argc > 7) ? atoi(argv[7]) : 15;
    int tabu_max = (argc > 8) ? atoi(argv[8]) : 35;

    TernaryHamming sp;
    sp.init(n, R);
    int N = sp.N;

    printf("Tabu Search: n=%d R=%d K=%d N=%d |ball|=%zu |shell_R|=%zu sec=%.1f tabu=[%d,%d]\n",
           n, R, K, N, sp.full_ball.size(), sp.shell_R[0].size(), max_sec, tabu_min, tabu_max);
    fflush(stdout);

    atomic<bool> found(false);
    auto t0 = chrono::steady_clock::now();

    #pragma omp parallel num_threads(threads)
    {
        int tid = omp_get_thread_num();
        mt19937_64 rng(8888888ULL + (uint64_t)tid * 1234567891ULL +
                       (uint64_t)chrono::high_resolution_clock::now().time_since_epoch().count());

        vector<uint16_t> cov(N, 0);
        vector<int> uncov_list;
        uncov_list.reserve(N);
        vector<int> uncov_pos(N, -1);

        auto inc_idx = [&](int idx) {
            if (cov[idx] == 0) {
                int pos = uncov_pos[idx];
                int last = uncov_list.back();
                uncov_list[pos] = last;
                uncov_pos[last] = pos;
                uncov_list.pop_back();
                uncov_pos[idx] = -1;
            }
            cov[idx]++;
        };
        auto dec_idx = [&](int idx) {
            cov[idx]--;
            if (cov[idx] == 0) {
                uncov_pos[idx] = (int)uncov_list.size();
                uncov_list.push_back(idx);
            }
        };

        auto add_full = [&](int w) {
            int wh = sp.hi_part[w] * sp.N_hi;
            int wl = sp.lo_part[w] * sp.N_lo;
            const int* ah = sp.add_hi.data() + wh;
            const int* al = sp.add_lo.data() + wl;
            const int* hp = sp.hi_part.data();
            const int* lp = sp.lo_part.data();
            for (int b : sp.full_ball) inc_idx(ah[hp[b]] + al[lp[b]]);
        };

        auto eval_flip_delta = [&](int old_w, int new_w, int j) -> int {
            int oh = sp.hi_part[old_w] * sp.N_hi;
            int ol = sp.lo_part[old_w] * sp.N_lo;
            int nh = sp.hi_part[new_w] * sp.N_hi;
            int nl = sp.lo_part[new_w] * sp.N_lo;
            const int* aoh = sp.add_hi.data() + oh;
            const int* aol = sp.add_lo.data() + ol;
            const int* anh = sp.add_hi.data() + nh;
            const int* anl = sp.add_lo.data() + nl;
            const int* hp = sp.hi_part.data();
            const int* lp = sp.lo_part.data();
            const uint16_t* c = cov.data();
            int delta = 0;
            for (int b : sp.shell_R[j]) {
                if (c[aoh[hp[b]] + aol[lp[b]]] == 1) delta++;
                if (c[anh[hp[b]] + anl[lp[b]]] == 0) delta--;
            }
            return delta;
        };

        auto apply_flip = [&](int old_w, int new_w, int j) {
            int oh = sp.hi_part[old_w] * sp.N_hi;
            int ol = sp.lo_part[old_w] * sp.N_lo;
            int nh = sp.hi_part[new_w] * sp.N_hi;
            int nl = sp.lo_part[new_w] * sp.N_lo;
            const int* aoh = sp.add_hi.data() + oh;
            const int* aol = sp.add_lo.data() + ol;
            const int* anh = sp.add_hi.data() + nh;
            const int* anl = sp.add_lo.data() + nl;
            const int* hp = sp.hi_part.data();
            const int* lp = sp.lo_part.data();
            for (int b : sp.shell_R[j]) {
                dec_idx(aoh[hp[b]] + aol[lp[b]]);
                inc_idx(anh[hp[b]] + anl[lp[b]]);
            }
        };

        int tid_best = N + 1;
        uint64_t total_steps = 0;
        vector<int> code(K);
        vector<uint64_t> tabu(K * n * 3, 0);
        vector<int> cand_k;
        cand_k.reserve(K);

        int restart_id = 0;
        while (!found.load(memory_order_relaxed)) {
            double now = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            if (now >= max_sec) break;
            restart_id++;

            fill(cov.begin(), cov.end(), 0);
            uncov_list.resize(N);
            for (int x = 0; x < N; ++x) { uncov_list[x] = x; uncov_pos[x] = x; }
            fill(tabu.begin(), tabu.end(), 0);

            for (int k = 0; k < K; ++k) {
                code[k] = (int)(rng() % N);
                add_full(code[k]);
            }

            int r_best = (int)uncov_list.size();
            uint64_t iter = 0, last_impr = 0;
            uint64_t stall_limit = 50000;

            while (!found.load(memory_order_relaxed) && !uncov_list.empty()) {
                if ((iter & 255) == 0) {
                    if (chrono::duration<double>(chrono::steady_clock::now() - t0).count() >= max_sec) break;
                }
                if (iter - last_impr > stall_limit) break; // restart!
                iter++;
                total_steps++;

                int u = uncov_list[rng() % uncov_list.size()];
                int min_d = n + 1;
                cand_k.clear();
                for (int k = 0; k < K; ++k) {
                    int d = sp.dist(code[k], u);
                    if (d < min_d) { min_d = d; cand_k.clear(); cand_k.push_back(k); }
                    else if (d == min_d) { cand_k.push_back(k); }
                }

                int best_delta = 1e9;
                int bk = -1, bj = -1, bnd = -1;
                int ties = 0;
                int cur_u = (int)uncov_list.size();

                for (int k : cand_k) {
                    int w = code[k];
                    int tw = w, tu = u;
                    for (int j = 0; j < n; ++j) {
                        int dw = tw % 3, du = tu % 3;
                        tw /= 3; tu /= 3;
                        if (dw == du) continue;
                        int new_w = w + (du - dw) * sp.pow3[j];
                        int delta = eval_flip_delta(w, new_w, j);
                        bool is_tabu = (tabu[(k * n + j) * 3 + du] > iter);
                        if (is_tabu && (cur_u + delta >= r_best)) continue;
                        if (delta < best_delta) {
                            best_delta = delta;
                            bk = k; bj = j; bnd = du;
                            ties = 1;
                        } else if (delta == best_delta) {
                            ties++;
                            if ((int)(rng() % ties) == 0) {
                                bk = k; bj = j; bnd = du;
                            }
                        }
                    }
                }

                if (bk == -1) {
                    // All tabu: pick random move from cand_k
                    bk = cand_k[rng() % cand_k.size()];
                    int w = code[bk];
                    int diffs[16], nd = 0;
                    int tw = w, tu = u;
                    for (int j = 0; j < n; ++j) {
                        if ((tw % 3) != (tu % 3)) diffs[nd++] = j;
                        tw /= 3; tu /= 3;
                    }
                    bj = diffs[rng() % nd];
                    bnd = (u / sp.pow3[bj]) % 3;
                }

                int old_w = code[bk];
                int old_d = (old_w / sp.pow3[bj]) % 3;
                int new_w = old_w + (bnd - old_d) * sp.pow3[bj];
                apply_flip(old_w, new_w, bj);
                code[bk] = new_w;
                int tenure = tabu_min + (int)(rng() % (tabu_max - tabu_min + 1));
                tabu[(bk * n + bj) * 3 + old_d] = iter + tenure;

                int nu = (int)uncov_list.size();
                if (nu < r_best) {
                    r_best = nu;
                    last_impr = iter;
                    if (nu < tid_best) tid_best = nu;
                }

                if (nu == 0) {
                    bool exp = false;
                    if (found.compare_exchange_strong(exp, true)) {
                        ofstream out(out_path);
                        out << "# Tabu Search n=" << n << " R=" << R << " K=" << K << "\n";
                        for (int w : code) out << sp.to_str(w) << "\n";
                        out.close();
                        double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                        printf("[T%d rst=%d] *** FOUND TABU SOLUTION! *** n=%d R=%d K=%d time=%.2fs steps=%llu\n",
                               tid, restart_id, n, R, K, dt, (unsigned long long)total_steps);
                        fflush(stdout);
                    }
                    break;
                }
            }
        }

        double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        #pragma omp critical
        {
            printf("[T%d] done: best_uncov=%d restarts=%d steps=%llu (%.1fk steps/s) time=%.2fs\n",
                   tid, tid_best, restart_id, (unsigned long long)total_steps, total_steps / max(dt, 1e-6) / 1000.0, dt);
            fflush(stdout);
        }
    }

    return found.load() ? 0 : 1;
}
