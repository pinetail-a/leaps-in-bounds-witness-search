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
    for (int tries = 0; tries < 500; tries++) {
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
        vis.assign(n, 0);
        q.resize(n);
        stamp = 0;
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

    int bfs_missed(const vector<Step> &steps) {
        stamp++;
        if (stamp == 0) {
            fill(vis.begin(), vis.end(), 0);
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
                return nloc - reached;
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
                            if (tail == nloc) return 0;
                        }
                    }
                }
                head = level_end;
            }
        }
        return nloc - tail;
    }
};

int main(int argc, char **argv) {
    if (argc < 8) {
        cerr << "Usage: " << argv[0] << " d k M N num_inv time_sec seed [r]\n";
        return 1;
    }
    int d = atoi(argv[1]);
    int k = atoi(argv[2]);
    int M = atoi(argv[3]);
    i64 N = atoll(argv[4]);
    int num_inv = atoi(argv[5]);
    double time_sec = atof(argv[6]);
    u64 seed = stoull(argv[7]);
    int num_pairs = (d - num_inv) / 2;

    mt19937_64 rng(seed);
    i64 r = (argc >= 9) ? atoll(argv[8]) : find_root_prime(N, M, rng);
    if (r < 0) { cerr << "No root found\n"; return 1; }
    if (num_inv > 0 && pow_mod(r, M / 2, N) != N - 1) {
        cerr << "r^(M/2) != -1 mod N\n"; return 1;
    }

    Searcher sr;
    sr.init(M, N, r, d, k);
    vector<Step> steps;
    vector<pair<int, i64>> cur_p(num_pairs), cur_i(num_inv), best_p, best_i, nxt_p, nxt_i;

    auto init_random = [&]() -> int {
        while (true) {
            for (int i = 0; i < num_pairs; i++) cur_p[i] = {(int)(rng() % M), (i64)(rng() % N)};
            for (int i = 0; i < num_inv; i++) cur_i[i] = {M / 2, (i64)(rng() % N)};
            if (sr.build_steps(cur_p, cur_i, steps)) return sr.bfs_missed(steps);
        }
    };

    int cur_m = init_random();
    int best_m = cur_m;
    best_p = cur_p; best_i = cur_i;
    cerr << "Start d=" << d << " k=" << k << " n=" << sr.n << " (M=" << M << ", N=" << N << ", r=" << r << ") init_missed=" << cur_m << "\n";

    auto t0 = chrono::steady_clock::now();
    uniform_real_distribution<double> u01(0.0, 1.0);
    int iters = 0, no_imp = 0;
    double T = 1.5;
    const double T_min = 0.05;

    while (best_m > 0) {
        if ((iters & 15) == 0) {
            double elapsed = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            if (elapsed >= time_sec) break;
        }
        iters++;

        nxt_p = cur_p;
        nxt_i = cur_i;
        int n_mut = (rng() % 8 == 0) ? 2 : 1;
        for (int m = 0; m < n_mut; m++) {
            int total_g = num_pairs + num_inv;
            int which = rng() % total_g;
            if (which < num_pairs) {
                int mode = rng() % 5;
                if (mode <= 1) nxt_p[which].second = rng() % N;
                else if (mode == 2) nxt_p[which].first = rng() % M;
                else { nxt_p[which].first = rng() % M; nxt_p[which].second = rng() % N; }
            } else {
                nxt_i[which - num_pairs].second = rng() % N;
            }
        }
        if (!sr.build_steps(nxt_p, nxt_i, steps)) continue;
        int nm = sr.bfs_missed(steps);
        int delta = nm - cur_m;
        if (delta <= 0 || u01(rng) < exp(-delta / T)) {
            cur_m = nm;
            cur_p = nxt_p;
            cur_i = nxt_i;
            if (nm < best_m) {
                best_m = nm;
                best_p = cur_p;
                best_i = cur_i;
                no_imp = 0;
                double elapsed = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                cerr << fixed << setprecision(2) << "[" << elapsed << "s it=" << iters << " T=" << T << "] best_missed=" << best_m << "\n";
                if (best_m == 0) break;
            }
        }
        no_imp++;
        T *= 0.996;
        if (T < T_min) T = T_min;
        if (no_imp > 800) {
            // Reheat from best
            cur_p = best_p; cur_i = best_i; cur_m = best_m;
            T = 1.2;
            no_imp = 0;
        }
    }

    if (best_m == 0) {
        sr.build_steps(best_p, best_i, steps);
        cout << "SOLVED d=" << d << " k=" << k << " n=" << sr.n
             << " M=" << M << " N=" << N << " r=" << r << " S=[";
        for (int i = 0; i < (int)steps.size(); i++) {
            if (i) cout << ", ";
            cout << "[" << steps[i].u << ", " << steps[i].v << "]";
        }
        cout << "]" << endl;
    } else {
        cerr << "Finished iters=" << iters << " best_missed=" << best_m << "\n";
    }
    return 0;
}
