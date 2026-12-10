#include <bits/stdc++.h>
using namespace std;

using i64 = long long;
using u64 = unsigned long long;

static inline i64 mul_mod(i64 a, i64 b, i64 m) {
    return (i64)((__int128)a * b % m);
}

static i64 pow_mod(i64 a, i64 e, i64 m) {
    i64 res = 1 % m;
    a %= m;
    while (e > 0) {
        if (e & 1) res = mul_mod(res, a, m);
        a = mul_mod(a, a, m);
        e >>= 1;
    }
    return res;
}

static bool is_prime(i64 n) {
    if (n < 2) return false;
    for (i64 p : {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37}) {
        if (n == p) return true;
        if (n % p == 0) return false;
    }
    i64 d = n - 1, s = 0;
    while ((d & 1) == 0) { d >>= 1; s++; }
    for (i64 a : {2, 325, 9375, 28178, 450775, 9780504, 1795265022}) {
        if (a % n == 0) continue;
        i64 x = pow_mod(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool comp = true;
        for (int r = 1; r < s; r++) {
            x = mul_mod(x, x, n);
            if (x == n - 1) { comp = false; break; }
        }
        if (comp) return false;
    }
    return true;
}

static vector<i64> prime_factors(i64 n) {
    vector<i64> f;
    for (i64 p = 2; p * p <= n; p++) {
        if (n % p == 0) {
            f.push_back(p);
            while (n % p == 0) n /= p;
        }
    }
    if (n > 1) f.push_back(n);
    return f;
}

// Find a primitive M-th root of unity mod prime N (requires M | N-1)
static i64 find_root_prime(i64 N, i64 M, mt19937_64 &rng) {
    vector<i64> pf_M = prime_factors(M);
    i64 exp = (N - 1) / M;
    for (int tries = 0; tries < 200; tries++) {
        i64 g = 2 + (rng() % (N - 2));
        i64 r = pow_mod(g, exp, N);
        if (r == 1) continue;
        bool ok = true;
        for (i64 p : pf_M) {
            if (pow_mod(r, M / p, N) == 1) { ok = false; break; }
        }
        if (ok) return r;
    }
    return -1;
}

struct Step {
    int u;
    i64 ru; // r^u mod N
    i64 v;
};

struct Searcher {
    int M;
    i64 N, r;
    int n;
    int d, k;
    vector<i64> rpow;
    vector<uint32_t> vis;
    vector<int> q;
    uint32_t stamp = 0;

    void init(int M_, i64 N_, i64 r_, int d_, int k_) {
        M = M_; N = N_; r = r_; d = d_; k = k_;
        n = (int)(M * N);
        rpow.resize(M);
        rpow[0] = 1 % N;
        for (int i = 1; i < M; i++) rpow[i] = mul_mod(rpow[i - 1], r, N);
        if ((int)vis.size() < n) {
            vis.assign(n, 0);
            stamp = 0;
        }
        if ((int)q.size() < n) q.resize(n);
    }

    // Build full symmetric step list from pairs + involutions
    // Returns false if duplicate or identity
    bool build_steps(const vector<pair<int, i64>> &pairs, const vector<pair<int, i64>> &invs, vector<Step> &steps) {
        steps.clear();
        steps.reserve(d);
        auto add_elem = [&](int u, i64 v) -> bool {
            if (u == 0 && v == 0) return false;
            for (const auto &s : steps) {
                if (s.u == u && s.v == v) return false;
            }
            steps.push_back({u, rpow[u], v});
            return true;
        };
        for (auto [u, v] : pairs) {
            int iu = (M - u) % M;
            i64 iv = (N - mul_mod(v, rpow[iu], N)) % N;
            if (u == iu && v == iv) return false; // accidentally an involution
            if (!add_elem(u, v)) return false;
            if (!add_elem(iu, iv)) return false;
        }
        for (auto [u, v] : invs) {
            if (!add_elem(u, v)) return false;
        }
        return (int)steps.size() == d;
    }

    int bfs_reached(const vector<Step> &steps, bool prune = false) {
        stamp++;
        if (stamp == 0) {
            fill(vis.begin(), vis.begin() + n, 0);
            stamp = 1;
        }
        const uint32_t st = stamp;
        vis[0] = st;
        q[0] = 0;
        int head = 0, tail = 1;
        const int Ssz = (int)steps.size();
        const int Mloc = M;
        const i64 Nloc = N;
        const int nloc = n;

        for (int lv = 0; lv < k; lv++) {
            int level_end = tail;
            if (head == level_end) break;
            if (prune && lv == k - 1) {
                i64 max_add = (i64)(level_end - head) * (Ssz - (lv > 0 ? 1 : 0));
                if (tail + max_add < nloc) return tail;
            }
            if (lv == k - 1) {
                // Last level: don't even need to push to q, just count!
                int reached = tail;
                for (int idx = head; idx < level_end; idx++) {
                    int cur = q[idx];
                    int x = cur / (int)Nloc;
                    i64 y = cur - (i64)x * Nloc;
                    for (int si = 0; si < Ssz; si++) {
                        int nx = x + steps[si].u;
                        if (nx >= Mloc) nx -= Mloc;
                        i64 ny = (y * steps[si].ru + steps[si].v) % Nloc;
                        int nxt = nx * (int)Nloc + (int)ny;
                        if (vis[nxt] != st) {
                            vis[nxt] = st;
                            reached++;
                        }
                    }
                }
                return reached;
            } else {
                for (int idx = head; idx < level_end; idx++) {
                    int cur = q[idx];
                    int x = cur / (int)Nloc;
                    i64 y = cur - (i64)x * Nloc;
                    for (int si = 0; si < Ssz; si++) {
                        int nx = x + steps[si].u;
                        if (nx >= Mloc) nx -= Mloc;
                        i64 ny = (y * steps[si].ru + steps[si].v) % Nloc;
                        int nxt = nx * (int)Nloc + (int)ny;
                        if (vis[nxt] != st) {
                            vis[nxt] = st;
                            q[tail++] = nxt;
                            if (tail == nloc) return nloc;
                        }
                    }
                }
                head = level_end;
            }
        }
        return tail;
    }
};

int main(int argc, char **argv) {
    if (argc < 9) {
        cerr << "Usage: " << argv[0] << " d k n_min n_max m_min m_max time_sec seed [num_inv]\n";
        return 1;
    }
    int d = atoi(argv[1]);
    int k = atoi(argv[2]);
    i64 n_min = atoll(argv[3]);
    i64 n_max = atoll(argv[4]);
    int m_min = atoi(argv[5]);
    int m_max = atoi(argv[6]);
    double time_sec = atof(argv[7]);
    u64 seed = stoull(argv[8]);
    int num_inv = (argc >= 10) ? atoi(argv[9]) : (d % 2);
    if ((d - num_inv) % 2 != 0 || num_inv < 0 || num_inv > d) {
        cerr << "Invalid num_inv for d=" << d << "\n";
        return 1;
    }
    int num_pairs = (d - num_inv) / 2;

    mt19937_64 rng(seed);
    auto t0 = chrono::steady_clock::now();

    // Collect candidate (M, N) with N prime, M | (N-1)
    vector<pair<int, i64>> candidates;
    for (int M = m_min; M <= m_max; M++) {
        if (num_inv > 0 && (M % 2 != 0)) continue; // need M even for involutions [M/2, v]
        i64 N_lo = (n_min + M - 1) / M;
        i64 N_hi = n_max / M;
        if (N_lo < 5) N_lo = 5;
        // Align N_lo to 1 mod M
        i64 rem = (N_lo - 1) % M;
        if (rem < 0) rem += M;
        if (rem != 0) N_lo += (M - rem);
        for (i64 N = N_lo; N <= N_hi; N += M) {
            if (is_prime(N)) {
                candidates.push_back({M, N});
            }
        }
    }
    // Sort by descending order M*N so we find the largest possible!
    sort(candidates.begin(), candidates.end(), [](auto &a, auto &b) {
        return (i64)a.first * a.second > (i64)b.first * b.second;
    });
    // Shuffle slightly or sample across sizes
    cerr << "Found " << candidates.size() << " prime-N (M,N) candidates in [" << n_min << ", " << n_max << "]\n";
    if (candidates.empty()) return 0;

    Searcher sr;
    i64 best_n_solved = 0;
    double best_ratio = 0.0;
    vector<Step> steps;

    // Interleave: test candidates from largest down, or random sample biased toward large
    int idx = 0;
    while (true) {
        double elapsed = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        if (elapsed >= time_sec) break;

        // Pick a candidate with M*N > best_n_solved
        int pick = -1;
        for (int tries = 0; tries < 50; tries++) {
            int c = (idx < (int)candidates.size() && (tries == 0)) ? idx++ : (int)(rng() % candidates.size());
            if ((i64)candidates[c].first * candidates[c].second > best_n_solved) {
                pick = c;
                break;
            }
        }
        if (pick == -1) break;

        int M = candidates[pick].first;
        i64 N = candidates[pick].second;
        i64 r = find_root_prime(N, M, rng);
        if (r < 0) continue;
        // Verify r^(M/2) == N-1 when M is even
        if (num_inv > 0 && pow_mod(r, M / 2, N) != N - 1) continue;

        sr.init(M, N, r, d, k);

        auto gen_random = [&](vector<pair<int, i64>> &pairs, vector<pair<int, i64>> &invs) {
            pairs.clear(); invs.clear();
            for (int i = 0; i < num_pairs; i++) {
                int u = rng() % M;
                i64 v = rng() % N;
                pairs.push_back({u, v});
            }
            for (int i = 0; i < num_inv; i++) {
                invs.push_back({M / 2, (i64)(rng() % N)});
            }
        };

        vector<pair<int, i64>> best_p, best_i, cur_p, cur_i;
        int best_r = -1;
        // 1. Random warmup (12 tries)
        for (int t = 0; t < 12; t++) {
            gen_random(cur_p, cur_i);
            if (!sr.build_steps(cur_p, cur_i, steps)) continue;
            int got = sr.bfs_reached(steps, false);
            if (got > best_r) {
                best_r = got;
                best_p = cur_p;
                best_i = cur_i;
                if (got == sr.n) break;
            }
        }

        // 2. Hill-climbing if promising (reached >= 0.80 * n)
        if (best_r < sr.n && best_r >= (int)(0.80 * sr.n)) {
            int no_imp = 0;
            int max_steps = 80;
            for (int it = 0; it < max_steps && no_imp < 25; it++) {
                if (chrono::duration<double>(chrono::steady_clock::now() - t0).count() >= time_sec) break;
                cur_p = best_p;
                cur_i = best_i;
                int total_g = num_pairs + num_inv;
                int which = rng() % total_g;
                if (which < num_pairs) {
                    if (rng() % 3 == 0) {
                        cur_p[which].second = rng() % N; // keep u, mutate v
                    } else {
                        cur_p[which].first = rng() % M;
                        cur_p[which].second = rng() % N;
                    }
                } else {
                    cur_i[which - num_pairs].second = rng() % N;
                }
                if (!sr.build_steps(cur_p, cur_i, steps)) continue;
                int got = sr.bfs_reached(steps, false);
                if (got >= best_r) {
                    if (got > best_r) no_imp = 0;
                    else no_imp++;
                    best_r = got;
                    best_p = cur_p;
                    best_i = cur_i;
                    if (got == sr.n) break;
                } else {
                    no_imp++;
                }
            }
        }

        double rat = (double)best_r / sr.n;
        if (rat > best_ratio) {
            best_ratio = rat;
            cerr << fixed << setprecision(5) << "[" << elapsed << "s] best_cov=" << rat
                 << " (" << best_r << "/" << sr.n << ") M=" << M << " N=" << N << "\n";
        }
        if (best_r == sr.n) {
            best_n_solved = sr.n;
            sr.build_steps(best_p, best_i, steps);
            cout << "SOLVED d=" << d << " k=" << k << " n=" << sr.n
                 << " M=" << M << " N=" << N << " r=" << r << " S=[";
            for (int i = 0; i < (int)steps.size(); i++) {
                if (i) cout << ", ";
                cout << "[" << steps[i].u << ", " << steps[i].v << "]";
            }
            cout << "]" << endl;
        }
    }
    cerr << "Done. best_n_solved=" << best_n_solved << " best_cov=" << best_ratio << "\n";
    return 0;
}
