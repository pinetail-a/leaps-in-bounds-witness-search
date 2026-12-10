#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <algorithm>
#include <random>
#include <chrono>
#include <cmath>
#include <array>
#include <cassert>

using namespace std;

struct Mat {
    int a, b, c, d;
};

struct PGL {
    int p;
    bool bipartite; // true: use PGL(2,p) with gens in PGL\PSL; false: use PSL(2,p)
    int n;          // order of group (PSL or PGL)
    vector<int> invp;
    vector<int> is_sq;
    vector<Mat> elems;
    vector<int> key_to_id; // size p^3 + p^2
    vector<int> inv_id;
    vector<int> cand_invs;
    vector<int> cand_non_invs;
    int p2, p3;

    inline int modp(int x) const {
        int r = x % p;
        return r < 0 ? r + p : r;
    }

    inline int norm_key(int a, int b, int c, int d) const {
        if (a != 0) {
            int iv = invp[a];
            b = (b * iv) % p;
            c = (c * iv) % p;
            d = (d * iv) % p;
            return (b * p + c) * p + d;
        } else {
            // b != 0 (since det != 0)
            int iv = invp[b];
            c = (c * iv) % p;
            d = (d * iv) % p;
            return p3 + c * p + d;
        }
    }

    inline int mult(int id1, int id2) const {
        const Mat& A = elems[id1];
        const Mat& B = elems[id2];
        int na = (A.a * B.a + A.b * B.c) % p;
        int nb = (A.a * B.b + A.b * B.d) % p;
        int nc = (A.c * B.a + A.d * B.c) % p;
        int nd = (A.c * B.b + A.d * B.d) % p;
        return key_to_id[norm_key(na, nb, nc, nd)];
    }

    void init(int p_, bool bip_) {
        p = p_;
        bipartite = bip_;
        p2 = p * p;
        p3 = p * p * p;
        invp.assign(p, 0);
        for (int x = 1; x < p; ++x)
            for (int y = 1; y < p; ++y)
                if ((x * y) % p == 1) invp[x] = y;
        is_sq.assign(p, 0);
        for (int x = 1; x < p; ++x) is_sq[(x * x) % p] = 1;

        key_to_id.assign(p3 + p2, -1);
        elems.clear();

        // Identity first (a=1, b=0, c=0, d=1)
        auto add_mat = [&](int a, int b, int c, int d) {
            int det = modp(a * d - b * c);
            if (det == 0) return;
            if (!bipartite && !is_sq[det]) return;
            int k = norm_key(a, b, c, d);
            if (key_to_id[k] == -1) {
                int id = elems.size();
                key_to_id[k] = id;
                if (a != 0) {
                    int iv = invp[a];
                    elems.push_back({1, (b*iv)%p, (c*iv)%p, (d*iv)%p});
                } else {
                    int iv = invp[b];
                    elems.push_back({0, 1, (c*iv)%p, (d*iv)%p});
                }
            }
        };

        add_mat(1, 0, 0, 1);
        for (int b = 0; b < p; ++b)
            for (int c = 0; c < p; ++c)
                for (int d = 0; d < p; ++d)
                    add_mat(1, b, c, d);
        for (int c = 1; c < p; ++c)
            for (int d = 0; d < p; ++d)
                add_mat(0, 1, c, d);

        n = elems.size();
        inv_id.assign(n, 0);
        cand_invs.clear();
        cand_non_invs.clear();

        for (int i = 0; i < n; ++i) {
            const Mat& M = elems[i];
            int det = modp(M.a * M.d - M.b * M.c);
            // inverse of [a b; c d] is [d -b; -c a]
            int iv = key_to_id[norm_key(M.d, modp(-M.b), modp(-M.c), M.a)];
            inv_id[i] = iv;
            if (i == 0) continue;
            // Generator eligibility:
            // If bipartite: must be in PGL \ PSL (non-square det)
            // If not bipartite: all non-identity elements of PSL
            if (bipartite && is_sq[det]) continue;
            if (iv == i) cand_invs.push_back(i);
            else if (i < iv) cand_non_invs.push_back(i); // store canonical representative of pair
        }
    }
};

struct FastBFS {
    int n;
    vector<int> vis, dist, par, q;
    int stamp = 0;

    FastBFS(int n_) : n(n_), vis(n_, 0), dist(n_, 0), par(n_, -1) {
        q.reserve(n_);
    }

    // Exact penalty for cycles < target_g (works for odd g in general, and even g when bipartite)
    int eval(const PGL& G, const vector<int>& gens, int target_g) {
        int k = gens.size();
        for (int i = 0; i < k; ++i) {
            if (gens[i] == 0) return 1000000;
            for (int j = i + 1; j < k; ++j)
                if (gens[i] == gens[j]) return 1000000;
        }
        stamp++;
        int max_d = (target_g - 1) / 2;
        q.clear();
        vis[0] = stamp;
        dist[0] = 0;
        par[0] = -1;
        q.push_back(0);
        int pen = 0;
        size_t head = 0;
        while (head < q.size()) {
            int u = q[head++];
            int du = dist[u];
            if (du >= max_d) continue;
            for (int g : gens) {
                int v = G.mult(u, g);
                if (v == par[u]) continue;
                if (vis[v] != stamp) {
                    vis[v] = stamp;
                    dist[v] = du + 1;
                    par[v] = u;
                    q.push_back(v);
                } else {
                    int cyc = du + 1 + dist[v];
                    if (cyc < target_g) {
                        int shift = target_g - 1 - cyc;
                        int w = (shift >= 12) ? 4096 : (1 << shift);
                        pen += w;
                    }
                }
            }
        }
        return pen;
    }

    int exact_girth(const PGL& G, const vector<int>& gens, int limit) {
        stamp++;
        q.clear();
        vis[0] = stamp;
        dist[0] = 0;
        par[0] = -1;
        q.push_back(0);
        int best = limit + 1;
        size_t head = 0;
        while (head < q.size()) {
            int u = q[head++];
            int du = dist[u];
            if (2 * du + 1 >= best) break;
            for (int g : gens) {
                int v = G.mult(u, g);
                if (v == par[u]) continue;
                if (vis[v] != stamp) {
                    vis[v] = stamp;
                    dist[v] = du + 1;
                    par[v] = u;
                    q.push_back(v);
                } else {
                    int cyc = du + 1 + dist[v];
                    if (cyc < best) best = cyc;
                }
            }
        }
        return best;
    }
};

// Ball-avoidance greedy + SA search
bool search_pgl(const PGL& G, int k, int target_g, int ninvs, double max_sec, mt19937_64& rng, vector<int>& out_gens, int& best_pen) {
    int npairs = (k - ninvs) / 2;
    if ((k - ninvs) % 2 != 0 || ninvs > (int)G.cand_invs.size() || npairs > (int)G.cand_non_invs.size()) {
        best_pen = 999999;
        return false;
    }

    FastBFS bfs(G.n);
    auto t0 = chrono::steady_clock::now();
    best_pen = 1e9;
    uniform_real_distribution<double> u01(0.0, 1.0);

    // Phase A: Fast greedy ball-avoidance construction (repeated restarts for first 40% of time)
    double greedy_sec = max_sec * 0.45;
    int greedy_attempts = 0;
    while (chrono::duration<double>(chrono::steady_clock::now() - t0).count() < greedy_sec) {
        greedy_attempts++;
        vector<int> gens;
        bool ok = true;
        // Add pairs one by one
        for (int i = 0; i < npairs; ++i) {
            bool added = false;
            for (int t = 0; t < 40; ++t) {
                int g = G.cand_non_invs[rng() % G.cand_non_invs.size()];
                int gi = G.inv_id[g];
                gens.push_back(g);
                gens.push_back(gi);
                if (bfs.eval(G, gens, target_g) == 0) {
                    added = true;
                    break;
                }
                gens.pop_back();
                gens.pop_back();
            }
            if (!added) { ok = false; break; }
        }
        if (!ok) continue;
        // Add involutions one by one
        for (int i = 0; i < ninvs; ++i) {
            bool added = false;
            for (int t = 0; t < 40; ++t) {
                int g = G.cand_invs[rng() % G.cand_invs.size()];
                gens.push_back(g);
                if (bfs.eval(G, gens, target_g) == 0) {
                    added = true;
                    break;
                }
                gens.pop_back();
            }
            if (!added) { ok = false; break; }
        }
        if (ok) {
            best_pen = 0;
            out_gens = gens;
            return true;
        }
    }

    // Phase B: SA for remaining time
    vector<int> slots_p(npairs), slots_i(ninvs);
    for (int i = 0; i < npairs; ++i) slots_p[i] = G.cand_non_invs[rng() % G.cand_non_invs.size()];
    for (int i = 0; i < ninvs; ++i) slots_i[i] = G.cand_invs[rng() % G.cand_invs.size()];

    auto build_gens = [&]() {
        vector<int> gens;
        gens.reserve(k);
        for (int g : slots_p) { gens.push_back(g); gens.push_back(G.inv_id[g]); }
        for (int g : slots_i) gens.push_back(g);
        return gens;
    };

    int cur = bfs.eval(G, build_gens(), target_g);
    if (cur < best_pen) { best_pen = cur; out_gens = build_gens(); }
    if (cur == 0) return true;

    double T_start = 15.0, T_end = 0.2;
    double T = T_start;
    int ntotal = npairs + ninvs;
    long long iters = 0;

    while (true) {
        if ((iters & 127) == 0) {
            double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            if (el >= max_sec) break;
            double frac = (el - greedy_sec) / (max_sec - greedy_sec);
            if (frac < 0) frac = 0;
            T = T_start * pow(T_end / T_start, frac);
        }
        iters++;

        int idx = rng() % ntotal;
        if (idx < npairs) {
            int old_v = slots_p[idx];
            int best_v = old_v, best_p = 1e9;
            for (int t = 0; t < 16; ++t) {
                int v = G.cand_non_invs[rng() % G.cand_non_invs.size()];
                if (v == old_v) continue;
                slots_p[idx] = v;
                auto g2 = build_gens();
                int p = bfs.eval(G, g2, target_g);
                if (p < best_p || (p == best_p && (rng() & 1))) { best_p = p; best_v = v; }
                if (p == 0) { best_pen = 0; out_gens = g2; return true; }
            }
            int d = best_p - cur;
            if (d <= 0 || u01(rng) < exp(-(double)d / T)) {
                slots_p[idx] = best_v;
                cur = best_p;
                if (cur < best_pen) { best_pen = cur; out_gens = build_gens(); }
            } else {
                slots_p[idx] = old_v;
            }
        } else {
            int ii = idx - npairs;
            int old_v = slots_i[ii];
            int best_v = old_v, best_p = 1e9;
            for (int t = 0; t < 16; ++t) {
                int v = G.cand_invs[rng() % G.cand_invs.size()];
                if (v == old_v) continue;
                slots_i[ii] = v;
                auto g2 = build_gens();
                int p = bfs.eval(G, g2, target_g);
                if (p < best_p || (p == best_p && (rng() & 1))) { best_p = p; best_v = v; }
                if (p == 0) { best_pen = 0; out_gens = g2; return true; }
            }
            int d = best_p - cur;
            if (d <= 0 || u01(rng) < exp(-(double)d / T)) {
                slots_i[ii] = best_v;
                cur = best_p;
                if (cur < best_pen) { best_pen = cur; out_gens = build_gens(); }
            } else {
                slots_i[ii] = old_v;
            }
        }
    }
    return (best_pen == 0);
}

int main(int argc, char** argv) {
    if (argc < 7) {
        cerr << "Usage: " << argv[0] << " <p> <bip:0|1> <k> <g> <ninvs> <sec> [seed]\n";
        return 1;
    }
    int p = stoi(argv[1]);
    bool bip = stoi(argv[2]) != 0;
    int k = stoi(argv[3]);
    int g = stoi(argv[4]);
    int ninvs = stoi(argv[5]);
    double sec = stod(argv[6]);
    uint64_t seed = (argc >= 8) ? stoull(argv[7]) : 20261210;

    PGL G;
    G.init(p, bip);
    mt19937_64 rng(seed);
    vector<int> gens;
    int best_pen = 1e9;
    bool ok = search_pgl(G, k, g, ninvs, sec, rng, gens, best_pen);

    cout << (bip ? "PGL" : "PSL") << "(2," << p << ") n=" << G.n
         << " k=" << k << " g=" << g << " inv=" << ninvs
         << " -> best_pen=" << best_pen;
    if (ok) {
        FastBFS bfs(G.n);
        int eg = bfs.exact_girth(G, gens, g + 2);
        cout << "  *** WIN!!! exact_girth=" << eg << " ***\n";
        cout << "GENS_MAT:";
        for (int id : gens) {
            const Mat& M = G.elems[id];
            cout << " (" << M.a << "," << M.b << "," << M.c << "," << M.d << ")";
        }
        cout << endl;
        return 0;
    } else {
        cout << endl;
        return 2;
    }
}
