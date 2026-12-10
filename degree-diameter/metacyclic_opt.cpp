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
    i64 ru;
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
            if (u == iu && v == iv) return false;
            if (!add_elem(u, v)) return false;
            if (!add_elem(iu, iv)) return false;
        }
        for (auto [u, v] : invs) {
            if (!add_elem(u, v)) return false;
        }
        return (int)steps.size() == d;
    }

    int bfs_reached(const vector<Step> &steps) {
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
        const int Nloc = (int)N;
        const int nloc = n;

        for (int lv = 0; lv < k; lv++) {
            int level_end = tail;
            if (head == level_end) break;
            if (lv == k - 1) {
                int reached = tail;
                for (int idx = head; idx < level_end; idx++) {
                    int cur = q[idx];
                    int x = cur / Nloc;
                    i64 y = cur - x * Nloc;
                    for (int si = 0; si < Ssz; si++) {
                        int nx = x + steps[si].u;
                        if (nx >= Mloc) nx -= Mloc;
                        int ny = (int)((y * steps[si].ru + steps[si].v) % Nloc);
                        int nxt = nx * Nloc + ny;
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
                    int x = cur / Nloc;
                    i64 y = cur - x * Nloc;
                    for (int si = 0; si < Ssz; si++) {
                        int nx = x + steps[si].u;
                        if (nx >= Mloc) nx -= Mloc;
                        int ny = (int)((y * steps[si].ru + steps[si].v) % Nloc);
                        int nxt = nx * Nloc + ny;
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
    if (argc < 10) {
        cerr << "Usage: " << argv[0] << " d k n_min n_max m_min m_max hc_steps time_sec seed [num_inv]\n";
        return 1;
    }
    int d = atoi(argv[1]);
    int k = atoi(argv[2]);
    i64 n_min = atoll(argv[3]);
    i64 n_max = atoll(argv[4]);
    int m_min = atoi(argv[5]);
    int m_max = atoi(argv[6]);
    int hc_steps = atoi(argv[7]);
    double time_sec = atof(argv[8]);
    u64 seed = stoull(argv[9]);
    int num_inv = (argc >= 11) ? atoi(argv[10]) : (d % 2);
    int num_pairs = (d - num_inv) / 2;

    mt19937_64 rng(seed);
    auto t0 = chrono::steady_clock::now();

    vector<pair<int, i64>> candidates;
    for (int M = m_min; M <= m_max; M++) {
        if (num_inv > 0 && (M % 2 != 0)) continue;
        i64 N_lo = (n_min + M - 1) / M;
        i64 N_hi = n_max / M;
        if (N_lo < 5) N_lo = 5;
        i64 rem = (N_lo - 1) % M;
        if (rem < 0) rem += M;
        if (rem != 0) N_lo += (M - rem);
        for (i64 N = N_lo; N <= N_hi; N += M) {
            if (is_prime(N)) candidates.push_back({M, N});
        }
    }
    if (candidates.empty()) {
        cerr << "No candidates!\n";
        return 0;
    }
    // Shuffle candidates so we sample across [n_min, n_max]
    shuffle(candidates.begin(), candidates.end(), rng);
    cerr << "Candidates: " << candidates.size() << " in [" << n_min << ", " << n_max << "]\n";

    Searcher sr;
    i64 best_n_solved = 0;
    int best_missed_overall = INT_MAX;
    vector<Step> steps;

    int cidx = 0;
    while (true) {
        double elapsed = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        if (elapsed >= time_sec) break;

        // Pick next candidate with M*N > best_n_solved
        int pick = -1;
        for (int tries = 0; tries < (int)candidates.size(); tries++) {
            int c = (cidx++) % candidates.size();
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
        if (num_inv > 0 && pow_mod(r, M / 2, N) != N - 1) continue;

        sr.init(M, N, r, d, k);

        vector<pair<int, i64>> best_p(num_pairs), best_i(num_inv), cur_p(num_pairs), cur_i(num_inv);
        int best_r = -1;
        for (int t = 0; t < 10; t++) {
            for (int i = 0; i < num_pairs; i++) cur_p[i] = {(int)(rng() % M), (i64)(rng() % N)};
            for (int i = 0; i < num_inv; i++) cur_i[i] = {M / 2, (i64)(rng() % N)};
            if (!sr.build_steps(cur_p, cur_i, steps)) continue;
            int got = sr.bfs_reached(steps);
            if (got > best_r) {
                best_r = got; best_p = cur_p; best_i = cur_i;
                if (got == sr.n) break;
            }
        }

        // Focused hill-climbing
        int no_imp = 0;
        for (int it = 0; it < hc_steps && best_r < sr.n && no_imp < 150; it++) {
            if ((it & 31) == 0 && chrono::duration<double>(chrono::steady_clock::now() - t0).count() >= time_sec) break;
            cur_p = best_p;
            cur_i = best_i;
            int total_g = num_pairs + num_inv;
            int which = rng() % total_g;
            if (which < num_pairs) {
                int mode = rng() % 4;
                if (mode == 0) {
                    cur_p[which].second = rng() % N;
                } else if (mode == 1) {
                    cur_p[which].first = rng() % M;
                } else {
                    cur_p[which].first = rng() % M;
                    cur_p[which].second = rng() % N;
                }
            } else {
                cur_i[which - num_pairs].second = rng() % N;
            }
            if (!sr.build_steps(cur_p, cur_i, steps)) continue;
            int got = sr.bfs_reached(steps);
            if (got >= best_r) {
                if (got > best_r) no_imp = 0;
                else no_imp++;
                best_r = got;
                best_p = cur_p;
                best_i = cur_i;
            } else {
                no_imp++;
            }
        }

        int missed = sr.n - best_r;
        if (missed < best_missed_overall) {
            best_missed_overall = missed;
            cerr << fixed << setprecision(2) << "[" << elapsed << "s] missed=" << missed
                 << " (n=" << sr.n << ", M=" << M << ", N=" << N << ")\n";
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
            cerr << ">>> NEW RECORD d=" << d << " k=" << k << " n=" << sr.n << " (M=" << M << ", N=" << N << ") <<<\n";
        }
    }
    cerr << "Done. best_n_solved=" << best_n_solved << " best_missed=" << best_missed_overall << "\n";
    return 0;
}
