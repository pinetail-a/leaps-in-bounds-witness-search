#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <algorithm>
#include <random>
#include <chrono>
#include <cmath>

using namespace std;

// Build Frobenius group F_q \rtimes Z_d where q = p^e, d | (q - 1)
// For e = 1 (prime p): Z_p \rtimes Z_d with multiplier mult of order d mod p.
// For e = 2 (p^2): GF(p^2) = GF(p)[t]/(t^2 - non_res) or irreducible poly, mult is generator of GF(p^2)^* raised to (p^2-1)/d.

struct Group {
    int m;
    string name;
    vector<vector<int>> mul;
    vector<int> inv;
    vector<int> involutions;
    vector<int> non_involutions;

    void finalize() {
        inv.assign(m, 0);
        for (int a = 0; a < m; ++a)
            for (int b = 0; b < m; ++b)
                if (mul[a][b] == 0) inv[a] = b;
        involutions.clear();
        non_involutions.clear();
        for (int g = 1; g < m; ++g) {
            if (mul[g][g] == 0) involutions.push_back(g);
            else non_involutions.push_back(g);
        }
    }
};

// Prime field Frobenius Z_p \rtimes Z_d
Group make_frob_prime(int p, int d) {
    // Find element of exact order d mod p
    int mult = -1;
    for (int g = 2; g < p; ++g) {
        int cur = 1;
        bool ok = true;
        for (int i = 1; i < d; ++i) {
            cur = (cur * g) % p;
            if (cur == 1) { ok = false; break; }
        }
        if (ok && (cur * g) % p == 1) { mult = g; break; }
    }
    Group G;
    G.m = p * d;
    G.name = "Frob_Z" + to_string(p) + "_Z" + to_string(d);
    G.mul.assign(G.m, vector<int>(G.m));
    vector<int> pwr(d, 1);
    for (int i = 1; i < d; ++i) pwr[i] = (pwr[i-1] * mult) % p;
    for (int u = 0; u < G.m; ++u) {
        int a1 = u % p, b1 = u / p;
        for (int v = 0; v < G.m; ++v) {
            int a2 = v % p, b2 = v / p;
            int a3 = (a1 + pwr[b1] * a2) % p;
            int b3 = (b1 + b2) % d;
            G.mul[u][v] = a3 + b3 * p;
        }
    }
    G.finalize();
    return G;
}

// GF(p^2) Frobenius: GF(p)[t]/(t^2 + c1*t + c0)
Group make_frob_p2(int p, int c1, int c0, int d) {
    int q = p * p;
    auto fmul = [&](int x, int y) {
        int x0 = x % p, x1 = x / p;
        int y0 = y % p, y1 = y / p;
        int z0 = (x0 * y0) % p;
        int z1 = (x0 * y1 + x1 * y0) % p;
        int z2 = (x1 * y1) % p;
        // t^2 = -c1*t - c0
        z0 = (z0 - z2 * c0 % p + p) % p;
        z1 = (z1 - z2 * c1 % p + p) % p;
        return z0 + z1 * p;
    };
    auto fadd = [&](int x, int y) {
        return ((x % p + y % p) % p) + ((x / p + y / p) % p) * p;
    };
    // Find element of exact order d in GF(p^2)*
    int mult = -1;
    for (int g = 1; g < q; ++g) {
        int cur = 1;
        bool ok = true;
        for (int i = 1; i < d; ++i) {
            cur = fmul(cur, g);
            if (cur == 1) { ok = false; break; }
        }
        if (ok && fmul(cur, g) == 1) { mult = g; break; }
    }
    Group G;
    G.m = q * d;
    G.name = "Frob_GF" + to_string(q) + "_Z" + to_string(d);
    G.mul.assign(G.m, vector<int>(G.m));
    vector<int> pwr(d, 1);
    for (int i = 1; i < d; ++i) pwr[i] = fmul(pwr[i-1], mult);
    for (int u = 0; u < G.m; ++u) {
        int a1 = u % q, b1 = u / q;
        for (int v = 0; v < G.m; ++v) {
            int a2 = v % q, b2 = v / q;
            int a3 = fadd(a1, fmul(pwr[b1], a2));
            int b3 = (b1 + b2) % d;
            G.mul[u][v] = a3 + b3 * q;
        }
    }
    G.finalize();
    return G;
}

// Evaluate Cayley graph penalty for girth >= 5
// Generators: pairs (g, g^-1) + optional involutions
int eval_cayley_g5(const Group& G, const vector<int>& gens, vector<int>& mark, vector<int>& cnt, int& stamp) {
    stamp++;
    int pen = 0;
    // Mark N1
    for (int g : gens) {
        if (g == 0) { pen += 100; continue; }
        if (mark[g] == stamp) pen += 100;
        else mark[g] = stamp;
    }
    // Count N2
    vector<int> touched;
    touched.reserve(gens.size() * gens.size());
    for (int g : gens) {
        for (int h : gens) {
            int gh = G.mul[g][h];
            if (gh == 0) continue; // backtrack (g*g^-1 = 0)
            if (mark[gh] == stamp) pen += 6; // 3-cycle
            if (cnt[gh] == 0) touched.push_back(gh);
            pen += cnt[gh]; // 4-cycle
            cnt[gh]++;
        }
    }
    for (int x : touched) cnt[x] = 0;
    return pen;
}

bool search_cayley(const Group& G, int k, int restarts, double sec_per, mt19937_64& rng, vector<int>& out_gens, int& global_best) {
    int npairs = k / 2;
    int ninvs = k % 2;
    // Also allow using 2 involutions instead of 1 pair? For now try standard npairs + ninvs,
    // and if enough involutions exist, could also try more involutions.
    if (ninvs > (int)G.involutions.size() || (int)G.non_involutions.size() < 2 * npairs) {
        global_best = 999999;
        return false;
    }

    global_best = 1e9;
    vector<int> mark(G.m, 0), cnt(G.m, 0);
    int stamp = 1;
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
        int cur = eval_cayley_g5(G, gens, mark, cnt, stamp);
        if (cur < global_best) { global_best = cur; out_gens = gens; }
        if (cur == 0) return true;

        auto t0 = chrono::steady_clock::now();
        double T_start = 8.0, T_end = 0.1;
        double T = T_start;
        long long iters = 0;
        int ntotal = npairs + ninvs;

        while (true) {
            if ((iters & 2047) == 0) {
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
                int tries = min(sz, 30);
                for (int t = 0; t < tries; ++t) {
                    int v = G.non_involutions[rng() % sz];
                    if (v == old_v) continue;
                    slots_p[idx] = v;
                    auto g2 = build_gens();
                    int p = eval_cayley_g5(G, g2, mark, cnt, stamp);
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
                int tries = min(sz, 30);
                for (int t = 0; t < tries; ++t) {
                    int v = G.involutions[rng() % sz];
                    if (v == old_v) continue;
                    slots_i[ii] = v;
                    auto g2 = build_gens();
                    int p = eval_cayley_g5(G, g2, mark, cnt, stamp);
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
            int y = G.mul[x][g];
            if (x < y) out << x << " " << y << "\n";
        }
    }
}

int main() {
    mt19937_64 rng(20261210);
    struct Task { Group G; int k; string label; };
    vector<Task> tasks;

    // Verify on known (12, 5) n=203 = 29*7!
    tasks.push_back({make_frob_prime(29, 7), 12, "verify_12_5_203"});

    // cage-12-5 (current record 203)
    tasks.push_back({make_frob_p2(5, 1, 2, 8), 12, "cage_12_5_200"}); // GF(25): t^2+t+2 irred over F5 (disc=1-8=-7=3 non-sq mod 5!)
    tasks.push_back({make_frob_p2(7, 1, 3, 4), 12, "cage_12_5_196"}); // GF(49): t^2+t+3 irred over F7 (disc=1-12=-11=3 non-sq mod 7!)
    tasks.push_back({make_frob_prime(31, 6), 12, "cage_12_5_186"});
    tasks.push_back({make_frob_prime(61, 3), 12, "cage_12_5_183"});

    // cage-13-5 (current record 226)
    tasks.push_back({make_frob_prime(37, 6), 13, "cage_13_5_222"});
    tasks.push_back({make_frob_prime(73, 3), 13, "cage_13_5_219"});

    // cage-14-5 (current record 280)
    tasks.push_back({make_frob_prime(17, 16), 14, "cage_14_5_272"});
    tasks.push_back({make_frob_prime(43, 6), 14, "cage_14_5_258"});
    tasks.push_back({make_frob_prime(23, 11), 14, "cage_14_5_253"});
    tasks.push_back({make_frob_prime(61, 4), 14, "cage_14_5_244"});

    // cage-15-5 (current record 308)
    tasks.push_back({make_frob_prime(43, 7), 15, "cage_15_5_301"});
    tasks.push_back({make_frob_p2(5, 1, 2, 12), 15, "cage_15_5_300"});
    tasks.push_back({make_frob_p2(7, 1, 3, 6), 15, "cage_15_5_294"});
    tasks.push_back({make_frob_prime(73, 4), 15, "cage_15_5_292"});

    // cage-11-5 (current record 154)
    tasks.push_back({make_frob_p2(5, 1, 2, 6), 11, "cage_11_5_150"});
    tasks.push_back({make_frob_prime(37, 4), 11, "cage_11_5_148"});

    // cage-10-5 (current record 124)
    tasks.push_back({make_frob_prime(41, 3), 10, "cage_10_5_123"});

    // cage-8-5 (current record 80)
    tasks.push_back({make_frob_prime(13, 6), 8, "cage_8_5_78"});
    tasks.push_back({make_frob_p2(5, 1, 2, 3), 8, "cage_8_5_75"});

    for (auto& t : tasks) {
        vector<int> gens;
        int best = 1e9;
        bool ok = search_cayley(t.G, t.k, 3, 1.5, rng, gens, best);
        cout << t.label << " (" << t.G.name << ", n=" << t.G.m << ", k=" << t.k << "): best_pen=" << best << (ok ? "  *** SUCCESS! ***" : "") << endl;
        if (ok) {
            string path = "WIN_FROB_" + t.label + ".edges";
            save_cayley(t.G, gens, path);
            cout << "  Saved to " << path << endl;
        }
    }
    return 0;
}
