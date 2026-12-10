#include <bits/stdc++.h>
#include <omp.h>
using namespace std;

using i64 = long long;
using u64 = unsigned long long;
using u128 = __uint128_t;

static inline i64 mul_mod(i64 a, i64 b, i64 m) {
    return (i64)((u128)a * b % m);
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

struct FastMod {
    u64 m;
    u64 b;
    void init(u64 m_) {
        m = m_;
        b = (u64)(((u128)1 << 64) / m);
    }
    inline u64 reduce(u64 a) const {
        u64 q = (u64)(((u128)a * b) >> 64);
        u64 r = a - q * m;
        if (r >= m) r -= m;
        return r;
    }
};

struct Step {
    int u;
    i64 ru;
    i64 v;
};

struct BigSearcher {
    int M;
    i64 N, r;
    i64 n;
    int d, k;
    FastMod fm;
    vector<i64> rpow;
    vector<u64> vis;
    vector<uint32_t> qx, qy;
    size_t words;
    i64 qcap;

    void init(int M_, i64 N_, i64 r_, int d_, int k_) {
        M = M_; N = N_; r = r_; d = d_; k = k_;
        n = (i64)M * N;
        fm.init((u64)N);
        words = (size_t)((n + 63) >> 6);
        rpow.resize(M);
        rpow[0] = 1 % N;
        for (int i = 1; i < M; i++) rpow[i] = mul_mod(rpow[i - 1], r, N);
        vis.assign(words, 0);
        qcap = max((i64)1000000, n / 3);
        qx.resize(qcap);
        qy.resize(qcap);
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

    i64 bfs_missed(const vector<Step> &steps) {
        memset(vis.data(), 0, words * sizeof(u64));
        vis[0] = 1ULL;
        qx[0] = 0; qy[0] = 0;
        i64 head = 0, tail = 1;
        const int Ssz = d;
        const int Mloc = M;
        const i64 Nloc = N;
        const i64 nloc = n;
        const FastMod fmloc = fm;
        int su[24];
        u64 sru[24], sv[24];
        for (int i = 0; i < Ssz; i++) {
            su[i] = steps[i].u;
            sru[i] = (u64)steps[i].ru;
            sv[i] = (u64)steps[i].v;
        }
        u64 *vptr = vis.data();

        for (int lv = 0; lv < k; lv++) {
            i64 level_end = tail;
            if (head == level_end) break;
            if (lv == k - 1) {
                #pragma omp parallel for schedule(static)
                for (i64 idx = head; idx < level_end; idx++) {
                    int x = (int)qx[idx];
                    u64 y = (u64)qy[idx];
                    for (int si = 0; si < Ssz; si++) {
                        int nx = x + su[si];
                        if (nx >= Mloc) nx -= Mloc;
                        u64 ny = fmloc.reduce(y * sru[si] + sv[si]);
                        i64 nxt = (i64)nx * Nloc + (i64)ny;
                        u64 mask = 1ULL << (nxt & 63);
                        size_t w = (size_t)(nxt >> 6);
                        if (!(vptr[w] & mask)) {
                            __atomic_fetch_or(&vptr[w], mask, __ATOMIC_RELAXED);
                        }
                    }
                }
                i64 reached = 0;
                #pragma omp parallel for reduction(+:reached) schedule(static)
                for (size_t w = 0; w < words; w++) {
                    reached += __builtin_popcountll(vptr[w]);
                }
                return nloc - reached;
            } else {
                for (i64 idx = head; idx < level_end; idx++) {
                    int x = (int)qx[idx];
                    u64 y = (u64)qy[idx];
                    for (int si = 0; si < Ssz; si++) {
                        int nx = x + su[si];
                        if (nx >= Mloc) nx -= Mloc;
                        u64 ny = fmloc.reduce(y * sru[si] + sv[si]);
                        i64 nxt = (i64)nx * Nloc + (i64)ny;
                        u64 mask = 1ULL << (nxt & 63);
                        u64 &word = vptr[nxt >> 6];
                        if (!(word & mask)) {
                            word |= mask;
                            if (tail >= qcap) {
                                qcap = min(nloc, qcap * 2);
                                qx.resize(qcap);
                                qy.resize(qcap);
                            }
                            qx[tail] = (uint32_t)nx;
                            qy[tail] = (uint32_t)ny;
                            tail++;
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
    if (pow_mod(r, M, N) != 1) { cerr << "ERROR: r^M != 1 mod N\n"; return 1; }
    if (num_inv > 0 && pow_mod(r, M / 2, N) != N - 1) {
        cerr << "r^(M/2) != -1 mod N\n"; return 1;
    }

    BigSearcher sr;
    sr.init(M, N, r, d, k);
    vector<Step> steps;
    vector<pair<int, i64>> cur_p(num_pairs), cur_i(num_inv), best_p, best_i, nxt_p, nxt_i;

    auto init_random = [&]() -> i64 {
        while (true) {
            for (int i = 0; i < num_pairs; i++) cur_p[i] = {(int)(rng() % M), (i64)(rng() % N)};
            for (int i = 0; i < num_inv; i++) cur_i[i] = {M / 2, (i64)(rng() % N)};
            if (sr.build_steps(cur_p, cur_i, steps)) return sr.bfs_missed(steps);
        }
    };

    auto t0 = chrono::steady_clock::now();
    i64 cur_m = init_random();
    i64 best_m = cur_m;
    best_p = cur_p; best_i = cur_i;
    double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cerr << fixed << setprecision(2) << "Start d=" << d << " k=" << k << " n=" << sr.n
         << " (M=" << M << ", N=" << N << ", r=" << r << ") init_missed=" << cur_m << " (" << dt << "s/bfs)\n";

    int iters = 0;
    while (best_m > 0) {
        double elapsed = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        if (elapsed >= time_sec) break;
        iters++;

        nxt_p = cur_p;
        nxt_i = cur_i;
        int total_g = num_pairs + num_inv;
        int which = rng() % total_g;
        if (which < num_pairs) {
            int mode = rng() % 4;
            if (mode == 0) nxt_p[which].second = rng() % N;
            else if (mode == 1) nxt_p[which].first = rng() % M;
            else { nxt_p[which].first = rng() % M; nxt_p[which].second = rng() % N; }
        } else {
            nxt_i[which - num_pairs].second = rng() % N;
        }
        if (!sr.build_steps(nxt_p, nxt_i, steps)) continue;
        i64 nm = sr.bfs_missed(steps);
        if (nm <= cur_m) {
            cur_m = nm;
            cur_p = nxt_p;
            cur_i = nxt_i;
            if (nm < best_m) {
                best_m = nm;
                best_p = cur_p;
                best_i = cur_i;
                elapsed = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                cerr << fixed << setprecision(2) << "[" << elapsed << "s it=" << iters << "] best_missed=" << best_m << "\n";
                if (best_m == 0) break;
            }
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
