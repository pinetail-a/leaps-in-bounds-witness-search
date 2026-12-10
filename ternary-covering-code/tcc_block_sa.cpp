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
#include <sstream>
#include <string>
#include <vector>

using namespace std;

struct Comp {
    uint8_t c[3];
};

vector<Comp> get_comps(int b) {
    vector<Comp> res;
    for (int n0 = 0; n0 <= b; ++n0) {
        for (int n1 = 0; n1 <= b - n0; ++n1) {
            int n2 = b - n0 - n1;
            res.push_back({(uint8_t)n0, (uint8_t)n1, (uint8_t)n2});
        }
    }
    return res;
}

int main(int argc, char** argv) {
    if (argc < 6) {
        cerr << "Usage: " << argv[0] << " R K seconds out_path b1,b2,... [threads=2] [t_start=5.0] [t_end=0.05]\n";
        return 1;
    }
    int R = atoi(argv[1]);
    int K = atoi(argv[2]);
    double max_sec = atof(argv[3]);
    string out_path = argv[4];
    string bstr = argv[5];
    int threads = (argc > 6) ? atoi(argv[6]) : 2;
    double t_start = (argc > 7) ? atof(argv[7]) : 5.0;
    double t_end = (argc > 8) ? atof(argv[8]) : 0.05;

    vector<int> blocks;
    {
        stringstream ss(bstr);
        string tok;
        while (getline(ss, tok, ',')) {
            if (!tok.empty()) blocks.push_back(atoi(tok.c_str()));
        }
    }
    int B = (int)blocks.size();
    int n = 0;
    for (int b : blocks) n += b;
    int thresh = n - R;

    vector<vector<Comp>> bcomps(B);
    long long num_classes = 1;
    int num_cands = 1;
    for (int i = 0; i < B; ++i) {
        bcomps[i] = get_comps(blocks[i]);
        num_classes *= (long long)bcomps[i].size();
        num_cands *= 3;
    }

    printf("Block-Constant SA: n=%d R=%d K=%d blocks=[%s] classes=%lld cands=%d thresh=%d\n",
           n, R, K, bstr.c_str(), num_classes, num_cands, thresh);
    fflush(stdout);

    if (num_classes > 2000000 || num_cands > 6561) {
        cerr << "Too large!\n";
        return 1;
    }

    // Enumerate all classes as flattened array of (B * 3) counts? No, just compute cover lists!
    // For each candidate c in [0, num_cands), precompute list of covered class indices.
    vector<vector<int>> cand_trits(num_cands, vector<int>(B));
    for (int c = 0; c < num_cands; ++c) {
        int tmp = c;
        for (int i = 0; i < B; ++i) {
            cand_trits[c][i] = tmp % 3;
            tmp /= 3;
        }
    }

    // Build cover lists for each candidate
    vector<vector<int>> covers(num_cands);
    vector<int> idx(B, 0);
    // Recursive or iterative enumeration of classes
    vector<vector<uint8_t>> cls_counts(num_classes, vector<uint8_t>(B * 3));
    {
        long long cid = 0;
        while (true) {
            for (int i = 0; i < B; ++i) {
                cls_counts[cid][3 * i + 0] = bcomps[i][idx[i]].c[0];
                cls_counts[cid][3 * i + 1] = bcomps[i][idx[i]].c[1];
                cls_counts[cid][3 * i + 2] = bcomps[i][idx[i]].c[2];
            }
            cid++;
            int pos = B - 1;
            while (pos >= 0 && ++idx[pos] == (int)bcomps[pos].size()) {
                idx[pos] = 0;
                pos--;
            }
            if (pos < 0) break;
        }
    }

    // Also build reverse index for guided moves (class -> candidates covering it) if small enough
    #pragma omp parallel for num_threads(threads)
    for (int c = 0; c < num_cands; ++c) {
        vector<int> cov_list;
        cov_list.reserve(num_classes / 4);
        const auto& tr = cand_trits[c];
        for (long long cid = 0; cid < num_classes; ++cid) {
            const auto& cc = cls_counts[cid];
            int s = 0;
            for (int i = 0; i < B; ++i) s += cc[3 * i + tr[i]];
            if (s >= thresh) cov_list.push_back((int)cid);
        }
        covers[c] = move(cov_list);
    }

    int N = (int)num_classes;
    atomic<bool> found(false);
    auto t0 = chrono::steady_clock::now();

    #pragma omp parallel num_threads(threads)
    {
        int tid = omp_get_thread_num();
        mt19937_64 rng(998244353ULL + (uint64_t)tid * 1000000007ULL +
                       (uint64_t)chrono::high_resolution_clock::now().time_since_epoch().count());

        vector<int> chosen(K);
        vector<uint16_t> cov(N, 0);
        int uncov = N;

        // Greedy init
        for (int k = 0; k < K; ++k) {
            int best_c = (int)(rng() % num_cands);
            int best_gain = -1;
            int trials = min(num_cands, 81);
            for (int tr = 0; tr < trials; ++tr) {
                int cand = (num_cands <= 81) ? tr : (int)(rng() % num_cands);
                int gain = 0;
                for (int x : covers[cand]) if (cov[x] == 0) gain++;
                if (gain > best_gain) { best_gain = gain; best_c = cand; }
            }
            chosen[k] = best_c;
            for (int x : covers[best_c]) {
                if (cov[x] == 0) uncov--;
                cov[x]++;
            }
        }

        int best_uncov = uncov;
        uniform_real_distribution<double> u01(0.0, 1.0);
        uint64_t iters = 0;
        double elapsed = 0.0;

        while (!found.load(memory_order_relaxed)) {
            if ((iters & 2047) == 0) {
                elapsed = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                if (elapsed >= max_sec) break;
            }
            iters++;
            double frac = min(1.0, elapsed / max_sec);
            double temp = t_start * pow(t_end / t_start, frac);

            int k = (int)(rng() % K);
            int old_c = chosen[k];
            int new_c;
            if ((rng() & 1) == 0) {
                // 1-block flip
                int b = (int)(rng() % B);
                int p = 1;
                for (int i = 0; i < b; ++i) p *= 3;
                int d = (old_c / p) % 3;
                int nd = (d + 1 + (int)(rng() & 1)) % 3;
                new_c = old_c + (nd - d) * p;
            } else {
                new_c = (int)(rng() % num_cands);
            }
            if (new_c == old_c) continue;

            int old_uncov = uncov;
            for (int x : covers[old_c]) {
                cov[x]--;
                if (cov[x] == 0) uncov++;
            }
            for (int x : covers[new_c]) {
                if (cov[x] == 0) uncov--;
                cov[x]++;
            }
            int delta = uncov - old_uncov;

            if (delta <= 0 || u01(rng) < exp(-(double)delta / temp)) {
                chosen[k] = new_c;
                if (uncov < best_uncov) best_uncov = uncov;
            } else {
                for (int x : covers[new_c]) {
                    cov[x]--;
                    if (cov[x] == 0) uncov++;
                }
                for (int x : covers[old_c]) {
                    if (cov[x] == 0) uncov--;
                    cov[x]++;
                }
            }

            if (uncov == 0) {
                bool expected = false;
                if (found.compare_exchange_strong(expected, true)) {
                    ofstream out(out_path);
                    out << "# Block-constant n=" << n << " R=" << R << " K=" << K << " blocks=" << bstr << "\n";
                    for (int c : chosen) {
                        string w;
                        for (int i = 0; i < B; ++i) {
                            w.append(blocks[i], char('0' + cand_trits[c][i]));
                        }
                        out << w << "\n";
                    }
                    out.close();
                    double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                    printf("[T%d] FOUND BLOCK SOLUTION! n=%d R=%d K=%d blocks=[%s] time=%.2fs iters=%llu\n",
                           tid, n, R, K, bstr.c_str(), dt, (unsigned long long)iters);
                    fflush(stdout);
                }
                break;
            }
        }

        double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        #pragma omp critical
        {
            printf("[T%d] done: best_uncov=%d iters=%llu (%.1fk it/s) time=%.2fs\n",
                   tid, best_uncov, (unsigned long long)iters, iters / max(dt, 1e-6) / 1000.0, dt);
            fflush(stdout);
        }
    }

    return found.load() ? 0 : 1;
}
