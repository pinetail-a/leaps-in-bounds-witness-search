#include <iostream>
#include <vector>
#include <algorithm>
#include <random>
#include <chrono>
#include <cassert>

using namespace std;

struct Mat { int a, b, c, d; };

struct PGL {
    int p, n, p2, p3;
    bool bipartite;
    vector<int> invp, is_sq, key_to_id, inv_id;
    vector<Mat> elems;
    vector<int> cand_invs, cand_non_invs;

    inline int modp(int x) const { int r = x % p; return r < 0 ? r + p : r; }

    inline int norm_key(int a, int b, int c, int d) const {
        if (a != 0) {
            int iv = invp[a];
            return (((b * iv) % p) * p + ((c * iv) % p)) * p + ((d * iv) % p);
        } else {
            int iv = invp[b];
            return p3 + ((c * iv) % p) * p + ((d * iv) % p);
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

    int elem_order(int id, int cap) const {
        int cur = id;
        for (int o = 1; o <= cap; ++o) {
            if (cur == 0) return o;
            cur = mult(cur, id);
        }
        return cap + 1;
    }

    void init(int p_, bool bip_) {
        p = p_; bipartite = bip_; p2 = p * p; p3 = p * p * p;
        invp.assign(p, 0);
        for (int x = 1; x < p; ++x)
            for (int y = 1; y < p; ++y)
                if ((x * y) % p == 1) invp[x] = y;
        is_sq.assign(p, 0);
        for (int x = 1; x < p; ++x) is_sq[(x * x) % p] = 1;

        key_to_id.assign(p3 + p2, -1);
        elems.clear();
        auto add_mat = [&](int a, int b, int c, int d) {
            int det = modp(a * d - b * c);
            if (det == 0) return;
            if (!bipartite && !is_sq[det]) return;
            int k = norm_key(a, b, c, d);
            if (key_to_id[k] == -1) {
                key_to_id[k] = elems.size();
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
            int iv = key_to_id[norm_key(M.d, modp(-M.b), modp(-M.c), M.a)];
            inv_id[i] = iv;
            if (i == 0) continue;
            if (bipartite && is_sq[det]) continue;
            if (iv == i) cand_invs.push_back(i);
            else if (i < iv) cand_non_invs.push_back(i);
        }
    }
};

struct EarlyBFS {
    int n;
    vector<int> vis, dist, par, q;
    int stamp = 0;
    EarlyBFS(int n_) : n(n_), vis(n_, 0), dist(n_, 0), par(n_, -1) { q.reserve(n_); }

    inline bool check_girth_ge(const PGL& G, const vector<int>& gens, int target_g) {
        stamp++;
        int max_d = (target_g - 1) / 2;
        q.clear();
        vis[0] = stamp; dist[0] = 0; par[0] = -1;
        q.push_back(0);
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
                    if (du + 1 + dist[v] < target_g) return false;
                }
            }
        }
        return true;
    }

    int exact_girth(const PGL& G, const vector<int>& gens, int limit) {
        stamp++;
        q.clear();
        vis[0] = stamp; dist[0] = 0; par[0] = -1;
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

int main(int argc, char** argv) {
    if (argc < 7) {
        cerr << "Usage: " << argv[0] << " <p> <bip:0|1> <k> <g> <ninvs> <sec> [seed]\n";
        return 1;
    }
    int p = stoi(argv[1]);
    bool bip = stoi(argv[2]) != 0;
    int k = stoi(argv[3]);
    int target_g = stoi(argv[4]);
    int ninvs = stoi(argv[5]);
    double max_sec = stod(argv[6]);
    uint64_t seed = (argc >= 8) ? stoull(argv[7]) : 2026;

    PGL G;
    G.init(p, bip);
    int npairs = (k - ninvs) / 2;
    assert((k - ninvs) % 2 == 0);

    // Filter pairs of order >= target_g
    vector<int> good_pairs;
    for (int id : G.cand_non_invs) {
        if (G.elem_order(id, target_g - 1) >= target_g) good_pairs.push_back(id);
    }

    EarlyBFS bfs(G.n);
    mt19937_64 rng(seed);
    auto t0 = chrono::steady_clock::now();
    long long attempts = 0;
    int max_deg_reached = 0;

    while (true) {
        if ((attempts & 63) == 0) {
            if (chrono::duration<double>(chrono::steady_clock::now() - t0).count() >= max_sec) break;
        }
        attempts++;

        vector<int> gens;
        gens.reserve(k);
        bool ok = true;

        // Add pairs incrementally with early-exit BFS
        for (int i = 0; i < npairs; ++i) {
            bool added = false;
            int tries = (i == 0) ? 1 : 60;
            for (int t = 0; t < tries; ++t) {
                int g = good_pairs[rng() % good_pairs.size()];
                int gi = G.inv_id[g];
                bool dup = false;
                for (int x : gens) if (x == g || x == gi) { dup = true; break; }
                if (dup) continue;
                gens.push_back(g);
                gens.push_back(gi);
                if (i == 0 || bfs.check_girth_ge(G, gens, target_g)) {
                    added = true;
                    break;
                }
                gens.pop_back();
                gens.pop_back();
            }
            if (!added) { ok = false; break; }
            if ((int)gens.size() > max_deg_reached) max_deg_reached = gens.size();
        }
        if (!ok) continue;

        // Add involutions incrementally
        for (int i = 0; i < ninvs; ++i) {
            bool added = false;
            int tries = (gens.empty()) ? 1 : 120;
            for (int t = 0; t < tries; ++t) {
                int g = G.cand_invs[rng() % G.cand_invs.size()];
                bool dup = false;
                for (int x : gens) if (x == g) { dup = true; break; }
                if (dup) continue;
                gens.push_back(g);
                if (gens.size() == 1 || bfs.check_girth_ge(G, gens, target_g)) {
                    added = true;
                    break;
                }
                gens.pop_back();
            }
            if (!added) { ok = false; break; }
            if ((int)gens.size() > max_deg_reached) max_deg_reached = gens.size();
        }

        if (ok) {
            int eg = bfs.exact_girth(G, gens, target_g + 2);
            double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            cout << "WIN!!! " << (bip ? "PGL" : "PSL") << "(2," << p << ") n=" << G.n
                 << " k=" << k << " g=" << target_g << " inv=" << ninvs
                 << " exact_girth=" << eg << " in " << dt << "s (attempts=" << attempts << ")" << endl;
            cout << "GENS:";
            for (int id : gens) {
                const Mat& M = G.elems[id];
                cout << " (" << M.a << "," << M.b << "," << M.c << "," << M.d << ")";
            }
            cout << endl;
            return 0;
        }
    }
    cout << "FAIL " << (bip ? "PGL" : "PSL") << "(2," << p << ") n=" << G.n
         << " k=" << k << " g=" << target_g << " inv=" << ninvs
         << " max_deg=" << max_deg_reached << "/" << k << " attempts=" << attempts << endl;
    return 2;
}
