#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <algorithm>
#include <random>
#include <cstdint>
#include <cmath>
#include <chrono>
#include <cstring>

using namespace std;

struct Group {
    int m;
    string name;
    vector<vector<int>> mul;
    vector<int> inv;
    vector<int> involutions;     // g != 0 with g*g == 0
    vector<int> non_involutions; // g != 0 with g*g != 0

    void build_cyclic(int m_) {
        m = m_;
        name = "Z_" + to_string(m);
        mul.assign(m, vector<int>(m));
        inv.assign(m, 0);
        for (int a = 0; a < m; ++a) {
            inv[a] = (m - a) % m;
            for (int b = 0; b < m; ++b) mul[a][b] = (a + b) % m;
        }
        classify();
    }

    void build_dihedral(int m_) {
        // m_ must be even, n = m_/2, elements (r, s) = r + s*n, r in [0,n), s in {0,1}
        // (r1, s1)*(r2, s2) = ((r1 + (s1 ? -r2 : r2)) mod n, s1 ^ s2)
        m = m_;
        int n = m / 2;
        name = "D_" + to_string(n);
        mul.assign(m, vector<int>(m));
        inv.assign(m, 0);
        for (int a = 0; a < m; ++a) {
            int r1 = a % n, s1 = a / n;
            for (int b = 0; b < m; ++b) {
                int r2 = b % n, s2 = b / n;
                int r3 = s1 ? (r1 - r2 + n) % n : (r1 + r2) % n;
                int s3 = s1 ^ s2;
                int c = r3 + s3 * n;
                mul[a][b] = c;
                if (c == 0) inv[a] = b;
            }
        }
        classify();
    }

    void build_semidirect(int a, int b, int mult) {
        // Z_a \rtimes Z_b: (x1, y1)*(x2, y2) = ((x1 + mult^{y1}*x2) mod a, (y1+y2) mod b)
        m = a * b;
        name = "SD_" + to_string(a) + "_" + to_string(b) + "_" + to_string(mult);
        vector<int> pwr(b, 1);
        for (int i = 1; i < b; ++i) pwr[i] = (pwr[i-1] * mult) % a;
        mul.assign(m, vector<int>(m));
        inv.assign(m, 0);
        for (int u = 0; u < m; ++u) {
            int x1 = u % a, y1 = u / a;
            for (int v = 0; v < m; ++v) {
                int x2 = v % a, y2 = v / a;
                int x3 = (x1 + pwr[y1] * x2) % a;
                int y3 = (y1 + y2) % b;
                int w = x3 + y3 * a;
                mul[u][v] = w;
                if (w == 0) inv[u] = v;
            }
        }
        classify();
    }

    void classify() {
        involutions.clear();
        non_involutions.clear();
        for (int g = 1; g < m; ++g) {
            if (mul[g][g] == 0) involutions.push_back(g);
            else non_involutions.push_back(g);
        }
    }
};

// An edge slot in the quotient graph
struct Slot {
    int u, v;      // orbits u <= v
    int type;      // 0: inter-orbit (u < v), 1: loop pair (u==v, non-involution, adds +2 deg), 2: loop involution (u==v, adds +1 deg)
    int val;       // group element
};

struct LiftSolver {
    const Group& G;
    int r; // number of orbits
    int k; // target degree
    vector<Slot> slots;

    // Adjacency of representative vertices: rep_adj[u] = list of (v, g)
    vector<vector<pair<int,int>>> rep_adj;
    vector<int> vis_count;
    vector<int> n1_mark;
    int stamp = 1;

    LiftSolver(const Group& G_, int r_, int k_) : G(G_), r(r_), k(k_) {
        rep_adj.resize(r);
        vis_count.assign(r * G.m, 0);
        n1_mark.assign(r * G.m, 0);
    }

    void build_rep_adj() {
        for (int i = 0; i < r; ++i) rep_adj[i].clear();
        for (const auto& s : slots) {
            if (s.type == 0) {
                rep_adj[s.u].push_back({s.v, s.val});
                rep_adj[s.v].push_back({s.u, G.inv[s.val]});
            } else if (s.type == 1) {
                rep_adj[s.u].push_back({s.u, s.val});
                rep_adj[s.u].push_back({s.u, G.inv[s.val]});
            } else {
                rep_adj[s.u].push_back({s.u, s.val});
            }
        }
    }

    // Evaluate penalty for girth >= 5 (or >= 6 if bipartite)
    // Counts:
    // - self-loops / parallel edges (weight 100)
    // - 3-cycles (weight 10)
    // - 4-cycles (weight 1)
    int eval_girth5() {
        build_rep_adj();
        int m = G.m;
        int pen = 0;
        for (int u = 0; u < r; ++u) {
            stamp++;
            int base_u = u * m;
            // Mark N1(u)
            for (auto [v, g] : rep_adj[u]) {
                int id = v * m + g;
                if (id == base_u) {
                    pen += 100; // self-loop
                } else if (n1_mark[id] == stamp) {
                    pen += 100; // parallel edge
                } else {
                    n1_mark[id] = stamp;
                }
            }
            // Count N2(u)
            vector<int> touched;
            touched.reserve(k * k);
            for (auto [v, g] : rep_adj[u]) {
                for (auto [w, h] : rep_adj[v]) {
                    int gh = G.mul[g][h];
                    int id = w * m + gh;
                    if (id == base_u) continue; // backtrack (and 2-cycle already caught by parallel edge)
                    if (n1_mark[id] == stamp) {
                        pen += 10; // 3-cycle
                    }
                    if (vis_count[id] == 0) touched.push_back(id);
                    pen += vis_count[id]; // each previous path to id forms a 4-cycle
                    vis_count[id]++;
                }
            }
            for (int id : touched) vis_count[id] = 0;
        }
        return pen;
    }

    bool solve(double max_sec, mt19937_64& rng, double T_start = 15.0, double T_end = 0.2) {
        int m = G.m;
        // Random init
        for (auto& s : slots) {
            if (s.type == 0) s.val = rng() % m;
            else if (s.type == 1) s.val = G.non_involutions[rng() % G.non_involutions.size()];
            else s.val = G.involutions[rng() % G.involutions.size()];
        }
        int cur = eval_girth5();
        if (cur == 0) return true;

        auto t0 = chrono::steady_clock::now();
        uniform_real_distribution<double> u01(0.0, 1.0);
        int nslots = slots.size();
        int best = cur;
        long long iters = 0;
        double T = T_start;

        while (true) {
            if ((iters & 1023) == 0) {
                double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                if (el >= max_sec) break;
                T = T_start * pow(T_end / T_start, el / max_sec);
            }
            iters++;

            int si = rng() % nslots;
            int old_val = slots[si].val;
            // Min-conflicts: try all (or sample up to 40) values for slot si
            int cand_count = 0;
            int best_val = old_val;
            int best_pen = 1e9;

            if (slots[si].type == 0) {
                int tries = min(m, 40);
                for (int t = 0; t < tries; ++t) {
                    int v = (tries == m) ? t : (int)(rng() % m);
                    if (v == old_val) continue;
                    slots[si].val = v;
                    int p = eval_girth5();
                    if (p < best_pen || (p == best_pen && (rng() & 1))) {
                        best_pen = p;
                        best_val = v;
                    }
                    if (p == 0) return true;
                }
            } else if (slots[si].type == 1) {
                int sz = G.non_involutions.size();
                int tries = min(sz, 40);
                for (int t = 0; t < tries; ++t) {
                    int v = (tries == sz) ? G.non_involutions[t] : G.non_involutions[rng() % sz];
                    if (v == old_val) continue;
                    slots[si].val = v;
                    int p = eval_girth5();
                    if (p < best_pen || (p == best_pen && (rng() & 1))) {
                        best_pen = p;
                        best_val = v;
                    }
                    if (p == 0) return true;
                }
            } else {
                int sz = G.involutions.size();
                if (sz <= 1) continue;
                int tries = min(sz, 40);
                for (int t = 0; t < tries; ++t) {
                    int v = (tries == sz) ? G.involutions[t] : G.involutions[rng() % sz];
                    if (v == old_val) continue;
                    slots[si].val = v;
                    int p = eval_girth5();
                    if (p < best_pen || (p == best_pen && (rng() & 1))) {
                        best_pen = p;
                        best_val = v;
                    }
                    if (p == 0) return true;
                }
            }

            int d = best_pen - cur;
            if (d <= 0 || u01(rng) < exp(-(double)d / T)) {
                slots[si].val = best_val;
                cur = best_pen;
                if (cur < best) best = cur;
            } else {
                slots[si].val = old_val;
            }
        }
        return (cur == 0);
    }

    void save_edges(const string& path) {
        build_rep_adj();
        int m = G.m;
        int n = r * m;
        ofstream out(path);
        out << n << " " << k << "\n";
        for (int u = 0; u < r; ++u) {
            for (int x = 0; x < m; ++x) {
                int id1 = u * m + x;
                for (auto [v, g] : rep_adj[u]) {
                    int y = G.mul[x][g];
                    int id2 = v * m + y;
                    if (id1 < id2) {
                        out << id1 << " " << id2 << "\n";
                    }
                }
            }
        }
    }
};

int main(int argc, char** argv) {
    if (argc < 8) {
        cerr << "Usage: " << argv[0] << " <mode:bip|gen> <grp:Z|D|SD> <m_or_a_b_mult> <r> <k> <sec> <out_path> [seed]\n";
        return 1;
    }
    string mode = argv[1];
    string grp = argv[2];
    string gparam = argv[3];
    int r = stoi(argv[4]);
    int k = stoi(argv[5]);
    double sec = stod(argv[6]);
    string out_path = argv[7];
    uint64_t seed = (argc >= 9) ? stoull(argv[8]) : 12345;

    Group G;
    if (grp == "Z") {
        G.build_cyclic(stoi(gparam));
    } else if (grp == "D") {
        G.build_dihedral(stoi(gparam));
    } else if (grp == "SD") {
        int a, b, mult;
        sscanf(gparam.c_str(), "%d_%d_%d", &a, &b, &mult);
        G.build_semidirect(a, b, mult);
    }

    mt19937_64 rng(seed);
    LiftSolver solver(G, r, k);

    if (mode == "bip") {
        // r must be even: s = r/2 left orbits (0..s-1), s right orbits (s..2s-1)
        // Distribute k edges per orbit evenly among the s opposite orbits
        int s = r / 2;
        int q = k / s, rem = k % s;
        for (int i = 0; i < s; ++i) {
            for (int j = 0; j < s; ++j) {
                int mult = q + (((j - i + s) % s) < rem ? 1 : 0);
                for (int t = 0; t < mult; ++t) {
                    solver.slots.push_back({i, s + j, 0, 0});
                }
            }
        }
    } else if (mode == "gen") {
        // Try a balanced configuration of inter-orbit edges and loop pairs
        // For r=1: pure Cayley graph
        if (r == 1) {
            int pairs = k / 2;
            int invs = k % 2;
            if (invs > (int)G.involutions.size()) { cerr << "Not enough involutions\n"; return 2; }
            for (int i = 0; i < pairs; ++i) solver.slots.push_back({0, 0, 1, 0});
            for (int i = 0; i < invs; ++i) solver.slots.push_back({0, 0, 2, 0});
        } else if (r == 2) {
            // Bi-Cayley: we can specify inner degree d_in via env or try d_in = 2, 4, ...
            int d_in = 2;
            if (getenv("D_IN")) d_in = atoi(getenv("D_IN"));
            int d_cross = k - d_in;
            for (int i = 0; i < d_cross; ++i) solver.slots.push_back({0, 1, 0, 0});
            for (int u = 0; u < 2; ++u) {
                for (int i = 0; i < d_in / 2; ++i) solver.slots.push_back({u, u, 1, 0});
                if (d_in % 2 == 1) solver.slots.push_back({u, u, 2, 0});
            }
        } else {
            // General r orbits: complete graph K_r with multiplicity + loops
            int d_in = 0;
            if (getenv("D_IN")) d_in = atoi(getenv("D_IN"));
            int d_cross = k - d_in;
            // Distribute d_cross across other r-1 orbits (needs r*d_cross even)
            // Simple circulant pattern on orbits
            vector<int> deg(r, 0);
            for (int step = 1; step <= r / 2 && deg[0] < d_cross; ++step) {
                if (step * 2 == r) {
                    if (deg[0] + 1 <= d_cross) {
                        for (int i = 0; i < r / 2; ++i) {
                            solver.slots.push_back({i, i + step, 0, 0});
                            deg[i]++; deg[i + step]++;
                        }
                    }
                } else {
                    while (deg[0] + 2 <= d_cross) {
                        for (int i = 0; i < r; ++i) {
                            int j = (i + step) % r;
                            solver.slots.push_back({min(i, j), max(i, j), 0, 0});
                            deg[i]++; deg[j]++;
                        }
                        if (d_cross - deg[0] < 2 * (r / 2 - step)) break;
                    }
                }
            }
            // Remaining degree as loops
            for (int u = 0; u < r; ++u) {
                int rem = k - deg[u];
                for (int i = 0; i < rem / 2; ++i) solver.slots.push_back({u, u, 1, 0});
                if (rem % 2 == 1) solver.slots.push_back({u, u, 2, 0});
            }
        }
    }

    if (solver.solve(sec, rng)) {
        cout << "SUCCESS! " << mode << " " << G.name << " r=" << r << " n=" << (r * G.m) << " k=" << k << endl;
        solver.save_edges(out_path);
        return 0;
    } else {
        cout << "FAIL " << mode << " " << G.name << " r=" << r << " n=" << (r * G.m) << " k=" << k << " best_pen=" << solver.eval_girth5() << endl;
        return 2;
    }
}
