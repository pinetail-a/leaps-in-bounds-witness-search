#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <algorithm>
#include <random>
#include <chrono>
#include <cmath>
#include <map>
#include <array>
#include <cassert>

using namespace std;

struct Group {
    int m;
    string name;
    vector<int> mul; // flat m*m
    vector<int> inv;
    vector<int> involutions;
    vector<int> non_involutions;

    inline int mult(int a, int b) const { return mul[a * m + b]; }

    void finalize() {
        inv.assign(m, 0);
        for (int a = 0; a < m; ++a)
            for (int b = 0; b < m; ++b)
                if (mult(a, b) == 0) inv[a] = b;
        involutions.clear();
        non_involutions.clear();
        for (int g = 1; g < m; ++g) {
            if (mult(g, g) == 0) involutions.push_back(g);
            else non_involutions.push_back(g);
        }
    }
};

// Build PSL(2, p) or PGL(2, p) for odd prime p
Group make_pgl_psl_prime(int p, bool psl_only) {
    auto modp = [&](int x) { return (x % p + p) % p; };
    auto invp = [&](int x) {
        x = modp(x);
        for (int y = 1; y < p; ++y) if ((x * y) % p == 1) return y;
        assert(false);
        return 0;
    };
    vector<int> is_sq(p, 0);
    for (int x = 1; x < p; ++x) is_sq[(x * x) % p] = 1;

    using Mat = array<int, 4>;
    auto norm = [&](Mat M) -> Mat {
        // Normalize first nonzero entry to 1
        for (int i = 0; i < 4; ++i) {
            if (M[i] != 0) {
                int iv = invp(M[i]);
                for (int j = 0; j < 4; ++j) M[j] = (M[j] * iv) % p;
                return M;
            }
        }
        assert(false);
        return M;
    };

    vector<Mat> elems;
    map<Mat, int> id;
    Mat I = {1, 0, 0, 1};
    id[I] = 0;
    elems.push_back(I);

    for (int a = 0; a < p; ++a)
    for (int b = 0; b < p; ++b)
    for (int c = 0; c < p; ++c)
    for (int d = 0; d < p; ++d) {
        int det = modp(a * d - b * c);
        if (det == 0) continue;
        if (psl_only && !is_sq[det]) continue;
        Mat M = norm({a, b, c, d});
        if (id.find(M) == id.end()) {
            int idx = elems.size();
            id[M] = idx;
            elems.push_back(M);
        }
    }

    Group G;
    G.m = elems.size();
    G.name = (psl_only ? "PSL2_" : "PGL2_") + to_string(p);
    G.mul.resize((size_t)G.m * G.m);
    for (int i = 0; i < G.m; ++i) {
        const auto& A = elems[i];
        for (int j = 0; j < G.m; ++j) {
            const auto& B = elems[j];
            Mat C = {
                (A[0]*B[0] + A[1]*B[2]) % p,
                (A[0]*B[1] + A[1]*B[3]) % p,
                (A[2]*B[0] + A[3]*B[2]) % p,
                (A[2]*B[1] + A[3]*B[3]) % p
            };
            G.mul[i * G.m + j] = id[norm(C)];
        }
    }
    G.finalize();
    return G;
}

// Build PSL(2, 8) over GF(8) = GF(2)[t]/(t^3 + t + 1)
Group make_psl2_8() {
    auto fmul = [](int a, int b) {
        int res = 0;
        for (int i = 0; i < 3; ++i) {
            if (b & 1) res ^= a;
            int hi = a & 4;
            a = (a << 1) & 7;
            if (hi) a ^= 3;
            b >>= 1;
        }
        return res;
    };
    auto finv = [&](int a) {
        for (int b = 1; b < 8; ++b) if (fmul(a, b) == 1) return b;
        assert(false);
        return 0;
    };
    using Mat = array<int, 4>;
    auto norm = [&](Mat M) -> Mat {
        for (int i = 0; i < 4; ++i) {
            if (M[i] != 0) {
                int iv = finv(M[i]);
                for (int j = 0; j < 4; ++j) M[j] = fmul(M[j], iv);
                return M;
            }
        }
        assert(false);
        return M;
    };
    vector<Mat> elems;
    map<Mat, int> id;
    Mat I = {1, 0, 0, 1};
    id[I] = 0; elems.push_back(I);
    for (int a = 0; a < 8; ++a)
    for (int b = 0; b < 8; ++b)
    for (int c = 0; c < 8; ++c)
    for (int d = 0; d < 8; ++d) {
        int det = fmul(a, d) ^ fmul(b, c);
        if (det == 0) continue;
        Mat M = norm({a, b, c, d});
        if (id.find(M) == id.end()) {
            id[M] = elems.size();
            elems.push_back(M);
        }
    }
    Group G;
    G.m = elems.size();
    G.name = "PSL2_8";
    G.mul.resize((size_t)G.m * G.m);
    for (int i = 0; i < G.m; ++i) {
        const auto& A = elems[i];
        for (int j = 0; j < G.m; ++j) {
            const auto& B = elems[j];
            Mat C = {
                fmul(A[0], B[0]) ^ fmul(A[1], B[2]),
                fmul(A[0], B[1]) ^ fmul(A[1], B[3]),
                fmul(A[2], B[0]) ^ fmul(A[3], B[2]),
                fmul(A[2], B[1]) ^ fmul(A[3], B[3])
            };
            G.mul[i * G.m + j] = id[norm(C)];
        }
    }
    G.finalize();
    return G;
}

// Build S_6 (order 720)
Group make_S6() {
    using Perm = array<int, 6>;
    vector<Perm> elems;
    map<Perm, int> id;
    Perm p = {0, 1, 2, 3, 4, 5};
    do {
        id[p] = elems.size();
        elems.push_back(p);
    } while (next_permutation(p.begin(), p.end()));
    Group G;
    G.m = elems.size();
    G.name = "S6";
    G.mul.resize((size_t)G.m * G.m);
    for (int i = 0; i < G.m; ++i) {
        for (int j = 0; j < G.m; ++j) {
            Perm c;
            for (int k = 0; k < 6; ++k) c[k] = elems[i][elems[j][k]];
            G.mul[i * G.m + j] = id[c];
        }
    }
    G.finalize();
    return G;
}

// Fast exact penalty for girth >= target_g via BFS from identity (0)
// Counts collisions (cycles of length < target_g) weighted heavily for shorter cycles
struct BFSEval {
    int m;
    vector<int> dist;
    vector<int> par;
    vector<int> q;
    vector<int> touched;
    int stamp = 0;
    vector<int> vis;

    BFSEval(int m_) : m(m_), dist(m_, 0), par(m_, -1), vis(m_, 0) {
        q.reserve(m_);
        touched.reserve(m_);
    }

    int eval(const Group& G, const vector<int>& gens, int target_g) {
        stamp++;
        int max_d = (target_g - 1) / 2; // e.g. g=7 -> max_d=3, g=9 -> max_d=4
        int pen = 0;

        // Check self-loops / duplicate gens
        int k = gens.size();
        for (int i = 0; i < k; ++i) {
            if (gens[i] == 0) pen += 10000;
            for (int j = i + 1; j < k; ++j)
                if (gens[i] == gens[j]) pen += 10000;
        }
        if (pen > 0) return pen;

        q.clear();
        vis[0] = stamp;
        dist[0] = 0;
        par[0] = -1;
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
                    int cyc_len = du + 1 + dist[v];
                    if (cyc_len < target_g) {
                        // Weight shorter cycles much more
                        int w = 1 << (2 * (target_g - 1 - cyc_len));
                        if (w > 10000) w = 10000;
                        pen += w;
                    }
                }
            }
        }
        // If target_g is even (e.g. 10), max_d = 4 handles cycles up to 9:
        //Wait: for target_g = 9, max_d = 4:
        // - cycles of len <= 8: two branches of len <= 4 meet at depth <= 4 (du=3, dist[v]=4 -> 8; du=3, dist[v]=3 -> 7)
        // - Wait: a cycle of len 8 has u at depth 3 and v at depth 4? No!
        //   At du = 3, we expand to depth 4. If two depth-3 vertices expand to the SAME depth-4 vertex v,
        //   when the second depth-3 vertex sees v, dist[v] == 4, du == 3 -> du + 1 + dist[v] = 8! Caught!
        //   What about a cycle of len 9? u at depth 4, v at depth 4, edge (u, v) -> 4 + 4 + 1 = 9!
        //   Since we stop expanding at du == 4, we do NOT check edges between depth-4 vertices, so len 9 is allowed!
        //   What about target_g = 7, max_d = 3:
        //   du <= 2 expands to depth 3. Two depth-2 vertices hitting same depth-3 vertex v -> 2 + 1 + 3 = 6 < 7! Caught!
        //   Edge between two depth-2 vertices -> 2 + 1 + 2 = 5 < 7! Caught!
        //   Edge between two depth-3 vertices -> 3 + 1 + 3 = 7 == 7! Allowed!
        //   EXACT for ALL odd target_g!
        return pen;
    }
};

bool search_cayley_g(const Group& G, int k, int target_g, int ninvs, int restarts, double sec_per, mt19937_64& rng, vector<int>& out_gens, int& global_best) {
    if ((k - ninvs) < 0 || (k - ninvs) % 2 != 0) return false;
    int npairs = (k - ninvs) / 2;
    if (ninvs > (int)G.involutions.size() || (int)G.non_involutions.size() < 2 * npairs) {
        global_best = 999999;
        return false;
    }

    global_best = 1e9;
    BFSEval ev(G.m);
    uniform_real_distribution<double> u01(0.0, 1.0);

    for (int rep = 0; rep < restarts; ++rep) {
        vector<int> slots_p(npairs), slots_i(ninvs);
        for (int i = 0; i < npairs; ++i)
            slots_p[i] = G.non_involutions[rng() % G.non_involutions.size()];
        for (int i = 0; i < ninvs; ++i)
            slots_i[i] = G.involutions[rng() % G.involutions.size()];

        auto build_gens = [&]() {
            vector<int> gens;
            gens.reserve(k);
            for (int g : slots_p) { gens.push_back(g); gens.push_back(G.inv[g]); }
            for (int g : slots_i) gens.push_back(g);
            return gens;
        };

        auto gens = build_gens();
        int cur = ev.eval(G, gens, target_g);
        if (cur < global_best) { global_best = cur; out_gens = gens; }
        if (cur == 0) return true;

        auto t0 = chrono::steady_clock::now();
        double T_start = 20.0, T_end = 0.2;
        double T = T_start;
        long long iters = 0;
        int ntotal = npairs + ninvs;

        while (true) {
            if ((iters & 511) == 0) {
                double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                if (el >= sec_per) break;
                T = T_start * pow(T_end / T_start, el / sec_per);
            }
            iters++;

            int idx = rng() % ntotal;
            if (idx < npairs) {
                int old_v = slots_p[idx];
                int best_v = old_v, best_p = 1e9;
                int sz = G.non_involutions.size();
                int tries = min(sz, 32);
                for (int t = 0; t < tries; ++t) {
                    int v = G.non_involutions[rng() % sz];
                    if (v == old_v) continue;
                    slots_p[idx] = v;
                    auto g2 = build_gens();
                    int p = ev.eval(G, g2, target_g);
                    if (p < best_p || (p == best_p && (rng() & 1))) {
                        best_p = p; best_v = v;
                    }
                    if (p == 0) { global_best = 0; out_gens = g2; return true; }
                }
                int d = best_p - cur;
                if (d <= 0 || u01(rng) < exp(-(double)d / T)) {
                    slots_p[idx] = best_v;
                    cur = best_p;
                    if (cur < global_best) { global_best = cur; out_gens = build_gens(); }
                } else {
                    slots_p[idx] = old_v;
                }
            } else {
                int ii = idx - npairs;
                int old_v = slots_i[ii];
                int sz = G.involutions.size();
                if (sz <= 1) continue;
                int best_v = old_v, best_p = 1e9;
                int tries = min(sz, 32);
                for (int t = 0; t < tries; ++t) {
                    int v = G.involutions[rng() % sz];
                    if (v == old_v) continue;
                    slots_i[ii] = v;
                    auto g2 = build_gens();
                    int p = ev.eval(G, g2, target_g);
                    if (p < best_p || (p == best_p && (rng() & 1))) {
                        best_p = p; best_v = v;
                    }
                    if (p == 0) { global_best = 0; out_gens = g2; return true; }
                }
                int d = best_p - cur;
                if (d <= 0 || u01(rng) < exp(-(double)d / T)) {
                    slots_i[ii] = best_v;
                    cur = best_p;
                    if (cur < global_best) { global_best = cur; out_gens = build_gens(); }
                } else {
                    slots_i[ii] = old_v;
                }
            }
        }
    }
    return (global_best == 0);
}

void save_cayley(const Group& G, const vector<int>& gens, const string& path) {
    ofstream out(path);
    out << G.m << " " << gens.size() << "\n";
    for (int x = 0; x < G.m; ++x) {
        for (int g : gens) {
            int y = G.mult(x, g);
            if (x < y) out << x << " " << y << "\n";
        }
    }
}

int main(int argc, char** argv) {
    int part = (argc >= 2) ? stoi(argv[1]) : 0;
    mt19937_64 rng(77777 + part * 12345);

    if (part == 0) {
        auto G17 = make_pgl_psl_prime(17, true);
        cout << "Built " << G17.name << " order=" << G17.m << " invs=" << G17.involutions.size() << endl;
        for (int inv : {0, 2, 4, 6}) {
            vector<int> gens; int best;
            bool ok = search_cayley_g(G17, 6, 9, inv, 3, 5.0, rng, gens, best);
            cout << "cage-6-9 on PSL(2,17) (n=2448, inv=" << inv << "): best_pen=" << best << (ok ? "  *** WIN!!! ***" : "") << endl;
            if (ok) { save_cayley(G17, gens, "WIN_cage_6_9_2448.edges"); return 0; }
        }

        auto G13 = make_pgl_psl_prime(13, true);
        cout << "Built " << G13.name << " order=" << G13.m << " invs=" << G13.involutions.size() << endl;
        for (int inv : {1, 3, 5}) {
            vector<int> gens; int best;
            bool ok = search_cayley_g(G13, 9, 7, inv, 3, 4.0, rng, gens, best);
            cout << "cage-9-7 on PSL(2,13) (n=1092, inv=" << inv << "): best_pen=" << best << (ok ? "  *** WIN!!! ***" : "") << endl;
            if (ok) { save_cayley(G13, gens, "WIN_cage_9_7_1092.edges"); return 0; }
        }
    } else {
        auto G8 = make_psl2_8();
        cout << "Built " << G8.name << " order=" << G8.m << " invs=" << G8.involutions.size() << endl;
        for (int inv : {1, 3, 5, 7}) {
            vector<int> gens; int best;
            bool ok = search_cayley_g(G8, 7, 7, inv, 3, 4.0, rng, gens, best);
            cout << "cage-7-7 on PSL(2,8) (n=504, inv=" << inv << "): best_pen=" << best << (ok ? "  *** WIN!!! ***" : "") << endl;
            if (ok) { save_cayley(G8, gens, "WIN_cage_7_7_504.edges"); return 0; }
        }

        auto GS6 = make_S6();
        cout << "Built " << GS6.name << " order=" << GS6.m << " invs=" << GS6.involutions.size() << endl;
        for (int inv : {0, 2, 4}) {
            vector<int> gens; int best;
            bool ok = search_cayley_g(GS6, 8, 7, inv, 3, 3.0, rng, gens, best);
            cout << "cage-8-7 on S6 (n=720, inv=" << inv << "): best_pen=" << best << (ok ? "  *** WIN!!! ***" : "") << endl;
            if (ok) { save_cayley(GS6, gens, "WIN_cage_8_7_720.edges"); return 0; }
        }

        auto GP11 = make_pgl_psl_prime(11, false);
        cout << "Built " << GP11.name << " order=" << GP11.m << " invs=" << GP11.involutions.size() << endl;
        for (int inv : {0, 2, 4}) {
            vector<int> gens; int best;
            bool ok = search_cayley_g(GP11, 10, 7, inv, 3, 4.0, rng, gens, best);
            cout << "cage-10-7 on PGL(2,11) (n=1320, inv=" << inv << "): best_pen=" << best << (ok ? "  *** WIN!!! ***" : "") << endl;
            if (ok) { save_cayley(GP11, gens, "WIN_cage_10_7_1320.edges"); return 0; }
        }
    }
    return 0;
}
