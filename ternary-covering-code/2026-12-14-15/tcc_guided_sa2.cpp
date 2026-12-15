#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <random>
#include <string>
#include <vector>

using namespace std;

// Precompute all offsets in F_3^n of weight exactly R with coord j fixed to 0
// For a 1-coord flip at position j from old_d to new_d:
//   leaves ball iff coord j == old_d and remaining n-1 coords have distance R
//   enters ball iff coord j == new_d and remaining n-1 coords have distance R
struct DiffOffsets {
    int n, R, N;
    vector<int> pow3;
    // For each coord j, list of (base_offset_in_F3^n) for all patterns of weight R on the other n-1 coords?
    // Wait: in F_3^n, addition mod 3 is NOT integer addition, so we store offsets as ternary masks or use fast base-3 add!
    // Even better: for n <= 11, split n into hi and lo halves for O(1) ternary add!
    int n_hi, n_lo, N_hi, N_lo;
    vector<int> hi_part, lo_part;
    vector<int> add_hi, add_lo;
    vector<vector<int>> shell_R; // shell_R[j] = all vectors x with x[j]==0 and wt(x)==R
    vector<int> full_ball;       // all vectors x with wt(x)<=R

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
            for (int i = 0; i < n; ++i) {
                if (tmp % 3 != 0) w++;
                tmp /= 3;
            }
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

    inline int add(int a, int b) const {
        return add_hi[hi_part[a] * N_hi + hi_part[b]] + add_lo[lo_part[a] * N_lo + lo_part[b]];
    }

    int dist(int a, int b) const {
        int d = 0;
        for (int i = 0; i < n; ++i) {
            if ((a % 3) != (b % 3)) d++;
            a /= 3; b /= 3;
        }
        return d;
    }

    string to_str(int x) const {
        string s(n, '0');
        for (int i = 0; i < n; ++i) {
            s[i] = char('0' + (x % 3));
            x /= 3;
        }
        return s;
    }

    int from_str(const string& s) const {
        int x = 0;
        for (int i = 0; i < n; ++i) x += (s[i] - '0') * pow3[i];
        return x;
    }
};

int main(int argc, char** argv) {
    if (argc < 6) {
        cerr << "Usage: " << argv[0] << " n R K seconds out_path [threads=2] [restarts=4] [t_start=3.0] [t_end=0.05] [init_words_file=-]\n";
        return 1;
    }
    int n = atoi(argv[1]);
    int R = atoi(argv[2]);
    int K = atoi(argv[3]);
    double max_sec = atof(argv[4]);
    string out_path = argv[5];
    int threads = (argc > 6) ? atoi(argv[6]) : 2;
    int restarts = (argc > 7) ? atoi(argv[7]) : 4;
    double t_start = (argc > 8) ? atof(argv[8]) : 3.0;
    double t_end = (argc > 9) ? atof(argv[9]) : 0.05;
    string init_file = (argc > 10) ? argv[10] : "-";

    DiffOffsets sp;
    sp.init(n, R);
    int N = sp.N;

    vector<int> init_words;
    if (init_file != "-") {
        ifstream fin(init_file);
        string line;
        while (getline(fin, line)) {
            if (line.empty() || line[0] == '#') continue;
            if ((int)line.size() >= n && (line[0] == '0' || line[0] == '1' || line[0] == '2')) {
                init_words.push_back(sp.from_str(line.substr(0, n)));
            }
        }
    }

    printf("Guided SA: n=%d R=%d K=%d N=%d |ball|=%zu |shell_R|=%zu sec=%.1f restarts=%d init=%zu\n",
           n, R, K, N, sp.full_ball.size(), sp.shell_R[0].size(), max_sec, restarts, init_words.size());
    fflush(stdout);

    atomic<bool> found(false);
    auto t0 = chrono::steady_clock::now();

    #pragma omp parallel num_threads(threads)
    {
        int tid = omp_get_thread_num();
        mt19937_64 rng(42424242ULL + (uint64_t)tid * 1234567891ULL +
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

        // Fast 1-coord flip delta & apply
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

        uniform_real_distribution<double> u01(0.0, 1.0);
        double sec_per_restart = max_sec / max(1, restarts);
        int tid_best = N + 1; vector<int> tid_best_code;
        uint64_t total_iters = 0;

        for (int rst = 0; rst < restarts && !found.load(memory_order_relaxed); ++rst) {
            double r_start = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            if (r_start >= max_sec) break;

            fill(cov.begin(), cov.end(), 0);
            uncov_list.resize(N);
            for (int x = 0; x < N; ++x) { uncov_list[x] = x; uncov_pos[x] = x; }

            vector<int> code(K);
            int pre = min(K, (int)init_words.size());
            for (int k = 0; k < pre; ++k) {
                code[k] = init_words[k];
                add_full(code[k]);
            }
            for (int k = pre; k < K; ++k) {
                int best_w = (int)(rng() % N);
                if (!uncov_list.empty()) {
                    // Greedy over 32 random words near uncovered
                    int best_gain = -1;
                    for (int tr = 0; tr < 32; ++tr) {
                        int u = uncov_list[rng() % uncov_list.size()];
                        int cand = (tr < 16) ? sp.add(u, sp.full_ball[rng() % sp.full_ball.size()]) : (int)(rng() % N);
                        int gain = 0;
                        int ch = sp.hi_part[cand] * sp.N_hi;
                        int cl = sp.lo_part[cand] * sp.N_lo;
                        const int* ah = sp.add_hi.data() + ch;
                        const int* al = sp.add_lo.data() + cl;
                        const int* hp = sp.hi_part.data();
                        const int* lp = sp.lo_part.data();
                        for (int b : sp.full_ball) if (cov[ah[hp[b]] + al[lp[b]]] == 0) gain++;
                        if (gain > best_gain) { best_gain = gain; best_w = cand; }
                    }
                }
                code[k] = best_w;
                add_full(best_w);
            }

            if ((int)uncov_list.size() < tid_best) { tid_best = (int)uncov_list.size(); tid_best_code = code; }

            uint64_t iters = 0;
            double r_elapsed = 0.0;
            vector<int> close_k;
            close_k.reserve(K);

            while (!found.load(memory_order_relaxed) && !uncov_list.empty()) {
                if ((iters & 2047) == 0) {
                    double now = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                    r_elapsed = now - r_start;
                    if (r_elapsed >= sec_per_restart || now >= max_sec) break;
                }
                iters++;
                total_iters++;
                double frac = min(1.0, r_elapsed / sec_per_restart);
                double temp = t_start * pow(t_end / t_start, frac);

                int k, j, new_d;
                if ((rng() % 10) != 0) {
                    // 90% Guided move: pick random uncovered u, pick closest codeword, flip a differing coord toward u
                    int u = uncov_list[rng() % uncov_list.size()];
                    int min_d = n + 1;
                    close_k.clear();
                    for (int i = 0; i < K; ++i) {
                        int d = sp.dist(code[i], u);
                        if (d < min_d) { min_d = d; close_k.clear(); close_k.push_back(i); }
                        else if (d == min_d) { close_k.push_back(i); }
                    }
                    k = close_k[rng() % close_k.size()];
                    int w = code[k];
                    // Pick random differing coordinate
                    int diffs[16], nd = 0;
                    int tw = w, tu = u;
                    for (int i = 0; i < n; ++i) {
                        if ((tw % 3) != (tu % 3)) diffs[nd++] = i;
                        tw /= 3; tu /= 3;
                    }
                    j = diffs[rng() % nd];
                    new_d = (u / sp.pow3[j]) % 3;
                } else {
                    k = (int)(rng() % K);
                    j = (int)(rng() % n);
                    int old_d = (code[k] / sp.pow3[j]) % 3;
                    new_d = (old_d + 1 + (int)(rng() & 1)) % 3;
                }

                int old_w = code[k];
                int old_d = (old_w / sp.pow3[j]) % 3;
                int new_w = old_w + (new_d - old_d) * sp.pow3[j];

                int old_uncov = (int)uncov_list.size();
                apply_flip(old_w, new_w, j);
                int new_uncov = (int)uncov_list.size();
                int delta = new_uncov - old_uncov;

                if (delta <= 0 || u01(rng) < exp(-(double)delta / temp)) {
                    code[k] = new_w;
                    if (new_uncov < tid_best) { tid_best = new_uncov; tid_best_code = code; }
                } else {
                    apply_flip(new_w, old_w, j);
                }

                if (uncov_list.empty()) {
                    bool expected = false;
                    if (found.compare_exchange_strong(expected, true)) {
                        ofstream out(out_path);
                        out << "# Guided SA n=" << n << " R=" << R << " K=" << K << "\n";
                        for (int w : code) out << sp.to_str(w) << "\n";
                        out.close();
                        double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                        printf("[T%d rst=%d] FOUND SOLUTION! n=%d R=%d K=%d time=%.2fs iters=%llu\n",
                               tid, rst, n, R, K, dt, (unsigned long long)total_iters);
                        fflush(stdout);
                    }
                    break;
                }
            }
        }

        double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        #pragma omp critical
        {
            { ofstream bout(out_path + ".best" + to_string(tid)); bout << "# best_uncov=" << tid_best << "\n"; for (int w : tid_best_code) bout << sp.to_str(w) << "\n"; }
            printf("[T%d] done: best_uncov=%d total_iters=%llu (%.1fk it/s) time=%.2fs\n",
                   tid, tid_best, (unsigned long long)total_iters, total_iters / max(dt, 1e-6) / 1000.0, dt);
            fflush(stdout);
        }
    }

    return found.load() ? 0 : 1;
}
