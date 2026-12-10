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
};

// 3-point radix-3 multidimensional FFT over F_3^r to compute exact autocorrelation:
// out[s] = |{ (u, v) in U x U : u - v = s }| for all s in F_3^r.
// Since u - v = s, if f(x) = 1_{x in U}, then out = IFFT( |FFT(f)|^2 ).
void ternary_autocorr_fft(int r, int N, const vector<int>& U, vector<double>& re, vector<double>& im, vector<int>& out) {
    fill(re.begin(), re.end(), 0.0);
    fill(im.begin(), im.end(), 0.0);
    for (int u : U) re[u] = 1.0;

    const double c = -0.5;
    const double s = 0.86602540378443864676; // sqrt(3)/2

    // Forward radix-3 DFT along each dimension
    int stride = 1;
    for (int d = 0; d < r; ++d) {
        int step = stride * 3;
        for (int base = 0; base < N; base += step) {
            for (int j = 0; j < stride; ++j) {
                int i0 = base + j;
                int i1 = i0 + stride;
                int i2 = i1 + stride;
                double r0 = re[i0], m0 = im[i0];
                double r1 = re[i1], m1 = im[i1];
                double r2 = re[i2], m2 = im[i2];

                double sr = r1 + r2, sm = m1 + m2;
                double dr = r1 - r2, dm = m1 - m2;

                re[i0] = r0 + sr;
                im[i0] = m0 + sm;
                re[i1] = r0 + c * sr - s * dm;
                im[i1] = m0 + c * sm + s * dr;
                re[i2] = r0 + c * sr + s * dm;
                im[i2] = m0 + c * sm - s * dr;
            }
        }
        stride = step;
    }

    // Power spectrum |F|^2 (real!)
    for (int i = 0; i < N; ++i) {
        re[i] = re[i] * re[i] + im[i] * im[i];
        im[i] = 0.0;
    }

    // Inverse radix-3 DFT (conjugate: s -> -s)
    stride = 1;
    for (int d = 0; d < r; ++d) {
        int step = stride * 3;
        for (int base = 0; base < N; base += step) {
            for (int j = 0; j < stride; ++j) {
                int i0 = base + j;
                int i1 = i0 + stride;
                int i2 = i1 + stride;
                double r0 = re[i0], m0 = im[i0];
                double r1 = re[i1], m1 = im[i1];
                double r2 = re[i2], m2 = im[i2];

                double sr = r1 + r2, sm = m1 + m2;
                double dr = r1 - r2, dm = m1 - m2;

                re[i0] = r0 + sr;
                im[i0] = m0 + sm;
                re[i1] = r0 + c * sr + s * dm;
                im[i1] = m0 + c * sm - s * dr;
                re[i2] = r0 + c * sr - s * dm;
                im[i2] = m0 + c * sm + s * dr;
            }
        }
        stride = step;
    }

    double invN = 1.0 / (double)N;
    for (int i = 0; i < N; ++i) {
        out[i] = (int)llround(re[i] * invN);
    }
}

void compute_comp(const TernarySpace& ts, const vector<int>& cols, int R,
                  vector<uint8_t>& dist, vector<uint8_t>& dist_tmp, vector<int>& comp) {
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
    comp.clear();
    const uint8_t* d = dist.data();
    for (int x = 0; x < N; ++x) {
        if (d[x] > (uint8_t)R) comp.push_back(x);
    }
}

void save_sol(const string& out_path, const TernarySpace& ts, int n, int R,
              const vector<int>& cols, int best_s1, int min_uncov) {
    int r = ts.r;
    int k = (int)cols.size();
    long long sz = 2;
    for (int i = 0; i < k; ++i) sz *= 3;
    ofstream out(out_path);
    out << "# M=2 Exact: n=" << n << " R=" << R << " r=" << r << " k=" << k
        << " size=" << sz << " uncov=" << min_uncov << "\n";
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
    out << string(n, '0') << "\n";
    string w(n, '0');
    int tmp = best_s1;
    for (int i = 0; i < r; ++i) {
        w[i] = char('0' + (tmp % 3));
        tmp /= 3;
    }
    out << w << "\n";
    out.close();
}

int main(int argc, char** argv) {
    if (argc < 6) {
        cerr << "Usage: " << argv[0] << " n R r seconds out_path [threads=2] [restarts=4] [t_start=5.0] [t_end=0.1]\n";
        return 1;
    }
    int n = atoi(argv[1]);
    int R = atoi(argv[2]);
    int r = atoi(argv[3]);
    double max_sec = atof(argv[4]);
    string out_path = argv[5];
    int threads = (argc > 6) ? atoi(argv[6]) : 2;
    int restarts = (argc > 7) ? atoi(argv[7]) : 4;
    double t_start = (argc > 8) ? atof(argv[8]) : 5.0;
    double t_end = (argc > 9) ? atof(argv[9]) : 0.1;

    int k = n - r;
    TernarySpace ts;
    ts.init(r);
    int N = ts.N;

    long long sz = 2;
    for (int i = 0; i < k; ++i) sz *= 3;
    printf("M=2 Exact FFT SA: n=%d R=%d r=%d k=%d (size=%lld, N=%d) sec=%.1f restarts=%d\n",
           n, R, r, k, sz, N, max_sec, restarts);
    fflush(stdout);

    atomic<bool> found(false);
    int global_best = N + 1;
    vector<int> global_cols;
    int global_s1 = 0;
    auto t0 = chrono::steady_clock::now();

    #pragma omp parallel num_threads(threads)
    {
        int tid = omp_get_thread_num();
        mt19937_64 rng(314159265ULL + (uint64_t)tid * 987654321ULL +
                       (uint64_t)chrono::high_resolution_clock::now().time_since_epoch().count());

        vector<uint8_t> dist(N), dist_tmp(N);
        vector<int> cols(k), best_cols(k);
        vector<int> comp;
        comp.reserve(N);
        vector<double> re(N), im(N);
        vector<int> ac(N);

        auto eval_cols = [&](const vector<int>& c, int& out_s1, int& out_comp_sz) -> int {
            compute_comp(ts, c, R, dist, dist_tmp, comp);
            out_comp_sz = (int)comp.size();
            if (comp.empty()) { out_s1 = 0; return 0; }
            if ((int)comp.size() <= 450) {
                fill(ac.begin(), ac.end(), 0);
                const int* sh_tab = ts.sub_hi.data();
                const int* sl_tab = ts.sub_lo.data();
                const int* hp = ts.hi_part.data();
                const int* lp = ts.lo_part.data();
                int N_hi = ts.N_hi, N_lo = ts.N_lo;
                for (int u : comp) {
                    const int* sh = sh_tab + hp[u] * N_hi;
                    const int* sl = sl_tab + lp[u] * N_lo;
                    for (int v : comp) {
                        ac[sh[hp[v]] + sl[lp[v]]]++;
                    }
                }
            } else {
                ternary_autocorr_fft(r, N, comp, re, im, ac);
            }
            int best_u = N + 1, bs = 0;
            for (int s = 0; s < N; ++s) {
                if (ac[s] < best_u) {
                    best_u = ac[s];
                    bs = s;
                    if (best_u == 0) break;
                }
            }
            out_s1 = bs;
            return best_u;
        };

        uniform_real_distribution<double> u01(0.0, 1.0);
        double sec_per_rst = max_sec / max(1, restarts);
        int tid_best = N + 1, tid_s1 = 0;
        uint64_t total_evals = 0;

        for (int rst = 0; rst < restarts && !found.load(memory_order_relaxed); ++rst) {
            double r_start = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            if (r_start >= max_sec) break;

            for (int j = 0; j < k; ++j) cols[j] = (int)(rng() % N);
            int cur_s1 = 0, cur_csz = 0;
            int cur_u = eval_cols(cols, cur_s1, cur_csz);
            total_evals++;
            if (cur_u < tid_best) { tid_best = cur_u; tid_s1 = cur_s1; best_cols = cols; }

            uint64_t iters = 0;
            double r_elapsed = 0.0;
            while (!found.load(memory_order_relaxed) && cur_u > 0) {
                if ((iters & 63) == 0) {
                    double now = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                    r_elapsed = now - r_start;
                    if (r_elapsed >= sec_per_rst || now >= max_sec) break;
                }
                iters++;
                total_evals++;
                double frac = min(1.0, r_elapsed / sec_per_rst);
                double temp = t_start * pow(t_end / t_start, frac);

                int j = (int)(rng() % k);
                int old_c = cols[j];
                if ((rng() & 3) != 0) {
                    int p = (int)(rng() % r);
                    int d = (cols[j] / ts.pow3[p]) % 3;
                    int nd = (d + 1 + (int)(rng() & 1)) % 3;
                    cols[j] += (nd - d) * ts.pow3[p];
                } else {
                    cols[j] = (int)(rng() % N);
                }

                int ns1 = 0, ncsz = 0;
                int nu = eval_cols(cols, ns1, ncsz);
                int delta = nu - cur_u;
                if (delta <= 0 || u01(rng) < exp(-(double)delta / temp)) {
                    cur_u = nu;
                    cur_s1 = ns1;
                    cur_csz = ncsz;
                    if (cur_u < tid_best) {
                        tid_best = cur_u;
                        tid_s1 = cur_s1;
                        best_cols = cols;
                    }
                } else {
                    cols[j] = old_c;
                }

                if (cur_u == 0) {
                    bool expected = false;
                    if (found.compare_exchange_strong(expected, true)) {
                        save_sol(out_path, ts, n, R, cols, cur_s1, 0);
                        double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                        printf("[T%d rst=%d] *** FOUND M=2 SOLUTION! *** n=%d R=%d r=%d size=%lld time=%.2fs evals=%llu\n",
                               tid, rst, n, R, r, sz, dt, (unsigned long long)total_evals);
                        fflush(stdout);
                    }
                    break;
                }
            }
        }

        double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        #pragma omp critical
        {
            if (tid_best < global_best) {
                global_best = tid_best;
                global_cols = best_cols;
                global_s1 = tid_s1;
            }
            printf("[T%d] done: best_uncov=%d evals=%llu (%.1f/s) time=%.2fs\n",
                   tid, tid_best, (unsigned long long)total_evals, total_evals / max(dt, 1e-6), dt);
            fflush(stdout);
        }
    }

    if (!found.load() && global_best <= N) {
        save_sol(out_path, ts, n, R, global_cols, global_s1, global_best);
    }

    return found.load() ? 0 : 1;
}
