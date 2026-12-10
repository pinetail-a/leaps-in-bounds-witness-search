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

struct BallBFS {
    int n;
    vector<int> vis, dist, par, q;
    int stamp = 0;
    // Separate ball marker for fast pre-filtering
    vector<int> bvis, bdist;
    int bstamp = 0;

    BallBFS(int n_) : n(n_), vis(n_, 0), dist(n_, 0), par(n_, -1), bvis(n_, 0), bdist(n_, 0) {
        q.reserve(n_);
    }

    // Build ball of radius R around identity using current gens
    void build_ball(const PGL& G, const vector<int>& gens, int R) {
        bstamp++;
        q.clear();
        bvis[0] = bstamp; bdist[0] = 0;
        q.push_back(0);
        size_t head = 0;
        while (head < q.size()) {
            int u = q[head++];
            int du = bdist[u];
            if (du >= R) continue;
            for (int g : gens) {
                int v = G.mult(u, g);
                if (bvis[v] != bstamp) {
                    bvis[v] = bstamp;
                    bdist[v] = du + 1;
                    q.push_back(v);
                }
            }
        }
    }

    // Fast necessary check before full BFS:
    // For adding generator g:
    // 1) g must not be in B_{target_g - 2} (if R = target_g - 2, or R = min(target_g-2, ...))
    // Actually if we build ball of radius R:
    // Any path of length <= R from 0 to g gives a cycle of length <= R + 1!
    // So if R <= target_g - 2, g MUST NOT be in B_R!
    // Furthermore, for any s in gens, s*g must not be in B_{R - 1} (would give cycle of len <= R + 1)!
    inline bool passes_ball_filter(const PGL& G, const vector<int>& gens, int g, int R) const {
        if (bvis[g] == bstamp) return false;
        int R1 = R - 1;
        for (int s : gens) {
            int sg = G.mult(s, g);
            if (bvis[sg] == bstamp && bdist[sg] <= R1) return false;
        }
        return true;
    }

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
    if (argc < 6) {
        cerr << "Usage: " << argv[0] << " <p> <bip:0|1> <k> <g> <sec> [seed]\n";
        return 1;
    }
    int p = stoi(argv[1]);
    bool bip = stoi(argv[2]) != 0;
    int k = stoi(argv[3]);
    int target_g = stoi(argv[4]);
    double max_sec = stod(argv[5]);
    uint64_t seed = (argc >= 7) ? stoull(argv[6]) : 2026;

    PGL G;
    G.init(p, bip);
    BallBFS bfs(G.n);
    mt19937_64 rng(seed);
    auto t0 = chrono::steady_clock::now();

    // All-involution search with true ball-avoidance pre-filter and exhaustive scan on the last generator!
    // Fix first involution g_0 = cand_invs[0] (all involutions in PGL\PSL or PSL are conjugate!)
    int g0 = G.cand_invs[0];
    int n_invs = G.cand_invs.size();
    // Pre-filter radius R: we want B_R to stay small (< n/2) and <= target_g - 2
    // Actually for k-1 generators, depth (target_g - 1)/2 is safe and fast!
    int filter_R = min(target_g - 2, (target_g - 1) / 2 + 1);
    if (k >= 7 && target_g >= 9) filter_R = (target_g - 1) / 2;

    long long attempts = 0;
    long long reached_k_minus_1 = 0;
    int max_deg = 1;

    while (true) {
        if ((attempts & 15) == 0) {
            if (chrono::duration<double>(chrono::steady_clock::now() - t0).count() >= max_sec) break;
        }
        attempts++;

        vector<int> gens = {g0};
        bool ok = true;

        for (int step = 1; step < k; ++step) {
            // Build ball around 0 for current gens
            int R = (step <= 2) ? (target_g - 2) : filter_R;
            bfs.build_ball(G, gens, R);

            if (step == k - 1) {
                reached_k_minus_1++;
                // EXHAUSTIVE scan of ALL involutions that pass the ball filter!
                for (int g : G.cand_invs) {
                    if (!bfs.passes_ball_filter(G, gens, g, R)) continue;
                    gens.push_back(g);
                    if (bfs.check_girth_ge(G, gens, target_g)) {
                        int eg = bfs.exact_girth(G, gens, target_g + 2);
                        double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                        cout << "WIN!!! " << (bip ? "PGL" : "PSL") << "(2," << p << ") n=" << G.n
                             << " k=" << k << " g=" << target_g << " inv=" << k
                             << " exact_girth=" << eg << " in " << dt << "s (attempts=" << attempts
                             << ", reached_km1=" << reached_k_minus_1 << ")" << endl;
                        cout << "GENS:";
                        for (int id : gens) {
                            const Mat& M = G.elems[id];
                            cout << " (" << M.a << "," << M.b << "," << M.c << "," << M.d << ")";
                        }
                        cout << endl;
                        return 0;
                    }
                    gens.pop_back();
                }
                ok = false;
                break;
            } else {
                // Random filtered search for intermediate steps
                bool added = false;
                int tries = (step == k - 2) ? 200 : 80;
                for (int t = 0; t < tries; ++t) {
                    int g = G.cand_invs[rng() % n_invs];
                    if (!bfs.passes_ball_filter(G, gens, g, R)) continue;
                    gens.push_back(g);
                    if (bfs.check_girth_ge(G, gens, target_g)) {
                        added = true;
                        break;
                    }
                    gens.pop_back();
                }
                if (!added) { ok = false; break; }
                if ((int)gens.size() > max_deg) max_deg = gens.size();
            }
        }
    }

    cout << "FAIL " << (bip ? "PGL" : "PSL") << "(2," << p << ") n=" << G.n
         << " k=" << k << " g=" << target_g << " inv=" << k
         << " max_deg=" << max_deg << "/" << k
         << " attempts=" << attempts << " reached_km1=" << reached_k_minus_1 << endl;
    return 2;
}
