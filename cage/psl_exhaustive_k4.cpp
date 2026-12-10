#include <iostream>
#include <vector>
#include <algorithm>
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

    // Returns true iff girth >= target_g (exact for odd g in general, even g when bipartite)
    inline bool check_girth_ge(const PGL& G, const int* gens, int k, int target_g) {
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
            for (int i = 0; i < k; ++i) {
                int v = G.mult(u, gens[i]);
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

    int exact_girth(const PGL& G, const int* gens, int k, int limit) {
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
            for (int i = 0; i < k; ++i) {
                int v = G.mult(u, gens[i]);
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
    if (argc < 4) {
        cerr << "Usage: " << argv[0] << " <p> <bip:0|1> <g>\n";
        return 1;
    }
    int p = stoi(argv[1]);
    bool bip = stoi(argv[2]) != 0;
    int target_g = stoi(argv[3]);

    PGL G;
    G.init(p, bip);

    // Filter candidate pairs with order >= target_g
    vector<int> good_pairs;
    for (int id : G.cand_non_invs) {
        if (G.elem_order(id, target_g - 1) >= target_g) {
            good_pairs.push_back(id);
        }
    }

    // Group good_pairs by conjugacy invariant: tr^2 / det mod p (unique conjugacy classes in PGL(2,p) for non-scalar elements!)
    vector<int> seen_inv(p, 0);
    vector<int> g1_reps;
    for (int id : good_pairs) {
        const Mat& M = G.elems[id];
        int tr = (M.a + M.d) % p;
        int det = G.modp(M.a * M.d - M.b * M.c);
        int invar = (tr * tr % p) * G.invp[det] % p;
        if (!seen_inv[invar]) {
            seen_inv[invar] = 1;
            g1_reps.push_back(id);
        }
    }

    cout << (bip ? "PGL" : "PSL") << "(2," << p << ") n=" << G.n << " g=" << target_g
         << " good_pairs=" << good_pairs.size() << " conj_reps=" << g1_reps.size() << endl;

    EarlyBFS bfs(G.n);
    auto t0 = chrono::steady_clock::now();
    long long tested = 0;

    for (size_t ri = 0; ri < g1_reps.size(); ++ri) {
        int g1 = g1_reps[ri];
        int g1i = G.inv_id[g1];
        for (int g2 : good_pairs) {
            if (g2 == g1 || g2 == g1i) continue;
            int gens[4] = {g1, g1i, g2, G.inv_id[g2]};
            tested++;
            if (bfs.check_girth_ge(G, gens, 4, target_g)) {
                int eg = bfs.exact_girth(G, gens, 4, target_g + 2);
                double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                cout << "FOUND!!! girth=" << eg << " in " << dt << "s (tested=" << tested << ")" << endl;
                cout << "GENS:";
                for (int i = 0; i < 4; ++i) {
                    const Mat& M = G.elems[gens[i]];
                    cout << " (" << M.a << "," << M.b << "," << M.c << "," << M.d << ")";
                }
                cout << endl;
                return 0;
            }
        }
    }
    double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cout << "Exhausted all " << tested << " pairs in " << dt << "s. None found for inv=0." << endl;
    return 2;
}
