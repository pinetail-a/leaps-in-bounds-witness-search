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

int pow3[16];

inline void unpack(int x, int n, uint8_t* a) {
    for (int i = 0; i < n; ++i) { a[i] = x % 3; x /= 3; }
}

inline int pack(const uint8_t* a, int n) {
    int x = 0;
    for (int i = 0; i < n; ++i) x += a[i] * pow3[i];
    return x;
}

vector<int> get_orbit(int x, int n, int P, bool use_refl, bool use_z3) {
    uint8_t a[16], b[16];
    unpack(x, n, a);
    vector<int> orb;
    orb.reserve(P * (use_refl ? 2 : 1) * (use_z3 ? 3 : 1));
    int z_max = use_z3 ? 3 : 1;
    int r_max = use_refl ? 2 : 1;
    for (int z = 0; z < z_max; ++z) {
        for (int rf = 0; rf < r_max; ++rf) {
            for (int sh = 0; sh < P; ++sh) {
                for (int i = 0; i < P; ++i) {
                    int src = rf ? (P - 1 - i) : i;
                    b[(i + sh) % P] = (a[src] + z) % 3;
                }
                for (int i = P; i < n; ++i) b[i] = (a[i] + z) % 3;
                orb.push_back(pack(b, n));
            }
        }
    }
    sort(orb.begin(), orb.end());
    orb.erase(unique(orb.begin(), orb.end()), orb.end());
    return orb;
}

inline int hdist_packed(const uint8_t* a, const uint8_t* b, int n) {
    int d = 0;
    for (int i = 0; i < n; ++i) d += (a[i] != b[i]);
    return d;
}

string to_str(int x, int n) {
    string s(n, '0');
    for (int i = 0; i < n; ++i) { s[i] = char('0' + (x % 3)); x /= 3; }
    return s;
}

int main(int argc, char** argv) {
    if (argc < 10) {
        cerr << "Usage: " << argv[0] << " n R P use_refl use_z3 const_cnt num_orbits seconds out_path [threads=2] [t_start=5.0] [t_end=0.05]\n";
        return 1;
    }
    int n = atoi(argv[1]);
    int R = atoi(argv[2]);
    int P = atoi(argv[3]);
    bool use_refl = atoi(argv[4]) != 0;
    bool use_z3 = atoi(argv[5]) != 0;
    int const_cnt = atoi(argv[6]); // 0, 1, 2, or 3
    int M = atoi(argv[7]);
    double max_sec = atof(argv[8]);
    string out_path = argv[9];
    int threads = (argc > 10) ? atoi(argv[10]) : 2;
    double t_start = (argc > 11) ? atof(argv[11]) : 5.0;
    double t_end = (argc > 12) ? atof(argv[12]) : 0.05;

    pow3[0] = 1;
    for (int i = 1; i <= n; ++i) pow3[i] = pow3[i - 1] * 3;
    int N = pow3[n];

    vector<uint8_t> seen(N, 0);
    vector<int> reps;
    reps.reserve(N / P + 100);
    for (int x = 0; x < N; ++x) {
        if (seen[x]) continue;
        auto orb = get_orbit(x, n, P, use_refl, use_z3);
        for (int y : orb) seen[y] = 1;
        reps.push_back(x);
    }
    int Q = (int)reps.size();

    vector<uint8_t> rep_bytes(Q * 16, 0);
    for (int i = 0; i < Q; ++i) unpack(reps[i], n, &rep_bytes[i * 16]);

    vector<int> fixed_words;
    if (const_cnt > 0) {
        int w0 = 0, w1 = 0, w2 = 0;
        for (int i = 0; i < n; ++i) { w1 += pow3[i]; w2 += 2 * pow3[i]; }
        if (const_cnt >= 1) fixed_words.push_back(w0);
        if (const_cnt >= 2) fixed_words.push_back(w1);
        if (const_cnt >= 3) fixed_words.push_back(w2);
    }

    vector<int> active_reps;
    vector<uint8_t> active_bytes;
    active_reps.reserve(Q);
    for (int i = 0; i < Q; ++i) {
        bool cov = false;
        for (int fw : fixed_words) {
            uint8_t fb[16];
            unpack(fw, n, fb);
            if (hdist_packed(&rep_bytes[i * 16], fb, n) <= R) { cov = true; break; }
        }
        if (!cov) {
            active_reps.push_back(reps[i]);
            for (int j = 0; j < 16; ++j) active_bytes.push_back(rep_bytes[i * 16 + j]);
        }
    }
    int QA = (int)active_reps.size();
    int max_orb_sz = P * (use_refl ? 2 : 1) * (use_z3 ? 3 : 1);
    int max_code_sz = M * max_orb_sz + (int)fixed_words.size();
    printf("Guided Orbit SA: n=%d R=%d P=%d refl=%d z3=%d const=%d M=%d (max_sz=%d) Q=%d active_Q=%d\n",
           n, R, P, (int)use_refl, (int)use_z3, const_cnt, M, max_code_sz, Q, QA);
    fflush(stdout);

    auto eval_orbit_cov = [&](int seed_word, vector<uint8_t>& mask) {
        auto orb = get_orbit(seed_word, n, P, use_refl, use_z3);
        int osz = (int)orb.size();
        uint8_t ob[128 * 16];
        for (int i = 0; i < osz; ++i) unpack(orb[i], n, &ob[i * 16]);
        mask.assign(QA, 0);
        for (int q = 0; q < QA; ++q) {
            const uint8_t* rb = &active_bytes[q * 16];
            for (int i = 0; i < osz; ++i) {
                if (hdist_packed(rb, &ob[i * 16], n) <= R) {
                    mask[q] = 1;
                    break;
                }
            }
        }
    };

    auto save_sol = [&](const vector<int>& seeds) {
        vector<int> all_w = fixed_words;
        for (int s : seeds) {
            auto orb = get_orbit(s, n, P, use_refl, use_z3);
            for (int y : orb) all_w.push_back(y);
        }
        sort(all_w.begin(), all_w.end());
        all_w.erase(unique(all_w.begin(), all_w.end()), all_w.end());
        ofstream out(out_path);
        out << "# Guided Orbit solution n=" << n << " R=" << R << " size=" << all_w.size() << "\n";
        for (int y : all_w) out << to_str(y, n) << "\n";
        out.close();
        return (int)all_w.size();
    };

    atomic<bool> found(false);
    auto t0 = chrono::steady_clock::now();

    #pragma omp parallel num_threads(threads)
    {
        int tid = omp_get_thread_num();
        mt19937_64 rng(2222222ULL + (uint64_t)tid * 987654321ULL +
                       (uint64_t)chrono::high_resolution_clock::now().time_since_epoch().count());

        vector<int> seeds(M);
        vector<vector<uint8_t>> masks(M, vector<uint8_t>(QA, 0));
        vector<uint8_t> cand_mask(QA, 0);
        vector<uint16_t> cov(QA, 0);
        vector<int> uncov_list;
        uncov_list.reserve(QA);
        vector<int> uncov_pos(QA, -1);

        for (int q = 0; q < QA; ++q) { uncov_list.push_back(q); uncov_pos[q] = q; }

        for (int m = 0; m < M; ++m) {
            seeds[m] = reps[rng() % Q];
            eval_orbit_cov(seeds[m], masks[m]);
            for (int q = 0; q < QA; ++q) {
                if (masks[m][q]) {
                    if (cov[q] == 0) {
                        int pos = uncov_pos[q];
                        int last = uncov_list.back();
                        uncov_list[pos] = last;
                        uncov_pos[last] = pos;
                        uncov_list.pop_back();
                        uncov_pos[q] = -1;
                    }
                    cov[q]++;
                }
            }
        }

        int best_uncov = (int)uncov_list.size();
        uniform_real_distribution<double> u01(0.0, 1.0);
        uint64_t iters = 0;
        double elapsed = 0.0;

        while (!found.load(memory_order_relaxed) && !uncov_list.empty()) {
            if ((iters & 15) == 0) {
                elapsed = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                if (elapsed >= max_sec) break;
            }
            iters++;
            double frac = min(1.0, elapsed / max_sec);
            double temp = t_start * pow(t_end / t_start, frac);

            int m = (int)(rng() % M);
            int old_s = seeds[m];
            int new_s;
            uint64_t rv = rng();

            if ((rv % 10) < 7) {
                // 70% Guided move: pick uncovered rep u, find closest word in orbit(old_s), flip 1 coord toward u
                int q_u = uncov_list[rng() % uncov_list.size()];
                const uint8_t* ub = &active_bytes[q_u * 16];
                auto orb = get_orbit(old_s, n, P, use_refl, use_z3);
                int best_w = orb[0], best_d = n + 1;
                uint8_t wb[16];
                for (int y : orb) {
                    unpack(y, n, wb);
                    int d = hdist_packed(wb, ub, n);
                    if (d < best_d) { best_d = d; best_w = y; }
                }
                unpack(best_w, n, wb);
                int diffs[16], nd = 0;
                for (int i = 0; i < n; ++i) if (wb[i] != ub[i]) diffs[nd++] = i;
                int j = diffs[rng() % nd];
                wb[j] = ub[j];
                new_s = pack(wb, n);
            } else if ((rv % 10) < 9) {
                int j = (int)(rng() % n);
                int d = (old_s / pow3[j]) % 3;
                int nd = (d + 1 + (int)(rng() & 1)) % 3;
                new_s = old_s + (nd - d) * pow3[j];
            } else {
                new_s = reps[rng() % Q];
            }
            if (new_s == old_s) continue;

            eval_orbit_cov(new_s, cand_mask);
            int delta = 0;
            const auto& om = masks[m];
            for (int q = 0; q < QA; ++q) {
                int c = cov[q] - om[q] + cand_mask[q];
                if (cov[q] == 0 && c > 0) delta--;
                else if (cov[q] > 0 && c == 0) delta++;
            }

            if (delta <= 0 || u01(rng) < exp(-(double)delta / temp)) {
                for (int q = 0; q < QA; ++q) {
                    int old_c = cov[q];
                    int new_c = old_c - om[q] + cand_mask[q];
                    cov[q] = (uint16_t)new_c;
                    if (old_c == 0 && new_c > 0) {
                        int pos = uncov_pos[q];
                        int last = uncov_list.back();
                        uncov_list[pos] = last;
                        uncov_pos[last] = pos;
                        uncov_list.pop_back();
                        uncov_pos[q] = -1;
                    } else if (old_c > 0 && new_c == 0) {
                        uncov_pos[q] = (int)uncov_list.size();
                        uncov_list.push_back(q);
                    }
                }
                seeds[m] = new_s;
                masks[m].swap(cand_mask);
                if ((int)uncov_list.size() < best_uncov) best_uncov = (int)uncov_list.size();
            }

            if (uncov_list.empty()) {
                bool exp = false;
                if (found.compare_exchange_strong(exp, true)) {
                    int sz = save_sol(seeds);
                    double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                    printf("[T%d] *** FOUND ORBIT SOLUTION! *** n=%d R=%d size=%d time=%.2fs iters=%llu\n",
                           tid, n, R, sz, dt, (unsigned long long)iters);
                    fflush(stdout);
                }
                break;
            }
        }

        double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        #pragma omp critical
        {
            printf("[T%d] done: best_uncov_orbits=%d / %d iters=%llu (%.1f/s) time=%.2fs\n",
                   tid, best_uncov, QA, (unsigned long long)iters, iters / max(dt, 1e-6), dt);
            fflush(stdout);
        }
    }

    return found.load() ? 0 : 1;
}
