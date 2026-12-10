#include <iostream>
#include <fstream>
#include <vector>
#include <algorithm>
#include <random>
#include <cstdint>
#include <cmath>
#include <chrono>
#include <cstring>
#include <cassert>

using namespace std;

static const int MAXN = 600;
static const int MAXK = 32;

struct Graph {
    int n, k;
    int adj[MAXN][MAXK];
    int deg[MAXN];
    uint8_t has[MAXN][MAXN];
    int16_t cn[MAXN][MAXN];
    long long F;
    int w3 = 4;
    int w4 = 1;

    vector<pair<int,int>> edges;

    void init(int n_, int k_) {
        n = n_;
        k = k_;
        memset(deg, 0, sizeof(deg));
        memset(has, 0, sizeof(has));
        memset(cn, 0, sizeof(cn));
        F = 0;
        edges.clear();
    }

    inline void add_edge_inc(int a, int b) {
        int da = deg[a];
        for (int i = 0; i < da; ++i) {
            int x = adj[a][i];
            int c = cn[x][b];
            F += (long long)w4 * c;
            if (has[x][b]) F += w3;
            cn[x][b] = cn[b][x] = c + 1;
        }
        int db = deg[b];
        for (int i = 0; i < db; ++i) {
            int y = adj[b][i];
            int c = cn[y][a];
            F += (long long)w4 * c;
            if (has[y][a]) F += w3;
            cn[y][a] = cn[a][y] = c + 1;
        }
        has[a][b] = has[b][a] = 1;
        adj[a][deg[a]++] = b;
        adj[b][deg[b]++] = a;
        F += (long long)w3 * cn[a][b];
    }

    inline void rem_edge_inc(int a, int b) {
        F -= (long long)w3 * cn[a][b];
        has[a][b] = has[b][a] = 0;
        for (int i = 0; i < deg[a]; ++i) {
            if (adj[a][i] == b) {
                adj[a][i] = adj[a][--deg[a]];
                break;
            }
        }
        for (int i = 0; i < deg[b]; ++i) {
            if (adj[b][i] == a) {
                adj[b][i] = adj[b][--deg[b]];
                break;
            }
        }
        int da = deg[a];
        for (int i = 0; i < da; ++i) {
            int x = adj[a][i];
            int c = cn[x][b] - 1;
            cn[x][b] = cn[b][x] = c;
            F -= (long long)w4 * c;
            if (has[x][b]) F -= w3;
        }
        int db = deg[b];
        for (int i = 0; i < db; ++i) {
            int y = adj[b][i];
            int c = cn[y][a] - 1;
            cn[y][a] = cn[a][y] = c;
            F -= (long long)w4 * c;
            if (has[y][a]) F -= w3;
        }
    }

    void rebuild_edges_list() {
        edges.clear();
        for (int u = 0; u < n; ++u) {
            for (int i = 0; i < deg[u]; ++i) {
                int v = adj[u][i];
                if (u < v) edges.push_back({u, v});
            }
        }
    }

    long long compute_F_exact() const {
        long long res = 0;
        for (int u = 0; u < n; ++u) {
            for (int v = u + 1; v < n; ++v) {
                int c = 0;
                for (int i = 0; i < deg[u]; ++i) {
                    if (has[adj[u][i]][v]) c++;
                }
                if (has[u][v]) res += (long long)w3 * c;
                res += (long long)w4 * c * (c - 1) / 2;
            }
        }
        return res;
    }

    bool is_edge_violated(int a, int b) const {
        if (cn[a][b] > 0) return true;
        for (int i = 0; i < deg[a]; ++i) {
            int x = adj[a][i];
            if (x != b && cn[x][b] >= 2) return true;
        }
        for (int i = 0; i < deg[b]; ++i) {
            int y = adj[b][i];
            if (y != a && cn[y][a] >= 2) return true;
        }
        return false;
    }

    void save_edges(const string& path) const {
        ofstream out(path);
        out << n << " " << k << "\n";
        for (int u = 0; u < n; ++u) {
            for (int i = 0; i < deg[u]; ++i) {
                int v = adj[u][i];
                if (u < v) out << u << " " << v << "\n";
            }
        }
    }
};

bool load_and_shrink(const string& in_path, int target_n, Graph& g, mt19937_64& rng) {
    ifstream in(in_path);
    int orig_n, k;
    if (!(in >> orig_n >> k)) return false;
    vector<pair<int,int>> orig_edges;
    int u, v;
    while (in >> u >> v) orig_edges.push_back({u, v});

    int to_del = orig_n - target_n;
    if (to_del < 0) return false;

    vector<int> perm(orig_n);
    for (int i = 0; i < orig_n; ++i) perm[i] = i;
    shuffle(perm.begin(), perm.end(), rng);
    vector<int> new_id(orig_n, -1);
    int idx = 0;
    for (int i = to_del; i < orig_n; ++i) {
        new_id[perm[i]] = idx++;
    }

    g.init(target_n, k);
    for (auto [a, b] : orig_edges) {
        if (new_id[a] != -1 && new_id[b] != -1) {
            g.add_edge_inc(new_id[a], new_id[b]);
        }
    }

    for (int attempt = 0; attempt < 500; ++attempt) {
        vector<int> nodes;
        for (int i = 0; i < target_n; ++i) if (g.deg[i] < k) nodes.push_back(i);
        if (nodes.empty()) break;
        sort(nodes.begin(), nodes.end(), [&](int a, int b) {
            return g.deg[a] < g.deg[b];
        });
        int a = nodes[0];
        int best_b = -1;
        long long best_dF = 1e18;
        for (size_t j = 1; j < nodes.size(); ++j) {
            int b = nodes[j];
            if (!g.has[a][b]) {
                long long F0 = g.F;
                g.add_edge_inc(a, b);
                long long dF = g.F - F0;
                g.rem_edge_inc(a, b);
                if (dF < best_dF) {
                    best_dF = dF;
                    best_b = b;
                }
            }
        }
        if (best_b != -1) {
            g.add_edge_inc(a, best_b);
        } else {
            int b = (nodes.size() >= 2) ? nodes[1] : a;
            g.rebuild_edges_list();
            shuffle(g.edges.begin(), g.edges.end(), rng);
            bool progress = false;
            for (auto [x, y] : g.edges) {
                if (x == a || y == a || x == b || y == b) continue;
                if (!g.has[a][x] && !g.has[b][y]) {
                    g.rem_edge_inc(x, y);
                    g.add_edge_inc(a, x);
                    g.add_edge_inc(b, y);
                    progress = true;
                    break;
                } else if (!g.has[a][y] && !g.has[b][x]) {
                    g.rem_edge_inc(x, y);
                    g.add_edge_inc(a, y);
                    g.add_edge_inc(b, x);
                    progress = true;
                    break;
                }
            }
            if (!progress) return false;
        }
    }

    for (int i = 0; i < target_n; ++i) {
        if (g.deg[i] != k) return false;
    }
    g.rebuild_edges_list();
    return true;
}

bool build_random_regular(int n, int k, Graph& g, mt19937_64& rng) {
    if ((n * k) % 2 != 0) return false;
    for (int tries = 0; tries < 50; ++tries) {
        g.init(n, k);
        vector<int> stubs;
        stubs.reserve(n * k);
        for (int i = 0; i < n; ++i)
            for (int d = 0; d < k; ++d) stubs.push_back(i);
        shuffle(stubs.begin(), stubs.end(), rng);
        for (size_t i = 0; i < stubs.size(); i += 2) {
            int a = stubs[i], b = stubs[i+1];
            if (a != b && !g.has[a][b]) {
                g.add_edge_inc(a, b);
            }
        }
        bool ok = true;
        for (int step = 0; step < n * k; ++step) {
            vector<int> nodes;
            for (int i = 0; i < n; ++i) if (g.deg[i] < k) nodes.push_back(i);
            if (nodes.empty()) break;
            sort(nodes.begin(), nodes.end(), [&](int a, int b){ return g.deg[a] < g.deg[b]; });
            int a = nodes[0];
            int best_b = -1;
            for (size_t j = 1; j < nodes.size(); ++j) {
                if (!g.has[a][nodes[j]]) { best_b = nodes[j]; break; }
            }
            if (best_b != -1) {
                g.add_edge_inc(a, best_b);
            } else {
                int b = (nodes.size() >= 2) ? nodes[1] : a;
                g.rebuild_edges_list();
                shuffle(g.edges.begin(), g.edges.end(), rng);
                bool fixed = false;
                for (auto [x, y] : g.edges) {
                    if (x == a || y == a || x == b || y == b) continue;
                    if (!g.has[a][x] && !g.has[b][y]) {
                        g.rem_edge_inc(x, y);
                        g.add_edge_inc(a, x);
                        g.add_edge_inc(b, y);
                        fixed = true;
                        break;
                    }
                }
                if (!fixed) { ok = false; break; }
            }
        }
        if (ok) {
            bool allk = true;
            for (int i = 0; i < n; ++i) if (g.deg[i] != k) allk = false;
            if (allk) {
                g.rebuild_edges_list();
                return true;
            }
        }
    }
    return false;
}

long long optimize_girth5(Graph& g, double max_sec, mt19937_64& rng, double T_start, double T_end, int sample_M) {
    auto t0 = chrono::steady_clock::now();
    int E = g.edges.size();
    long long best_F = g.F;
    long long iters = 0;

    if (g.F == 0) return 0;

    vector<int> viol_edges;
    viol_edges.reserve(E);

    auto refresh_viol = [&]() {
        viol_edges.clear();
        for (int i = 0; i < E; ++i) {
            auto [a, b] = g.edges[i];
            if (g.is_edge_violated(a, b)) viol_edges.push_back(i);
        }
    };
    refresh_viol();

    uniform_real_distribution<double> u01(0.0, 1.0);
    double T = T_start;

    while (true) {
        if ((iters & 1023) == 0) {
            double elapsed = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            if (elapsed >= max_sec) break;
            double frac = elapsed / max_sec;
            T = T_start * pow(T_end / T_start, frac);
            refresh_viol();
            if (viol_edges.empty() && g.F == 0) return 0;
        }
        iters++;

        int e1_idx;
        if (!viol_edges.empty() && u01(rng) < 0.96) {
            e1_idx = viol_edges[rng() % viol_edges.size()];
            auto [a, b] = g.edges[e1_idx];
            if (!g.is_edge_violated(a, b)) {
                e1_idx = rng() % E;
            }
        } else {
            e1_idx = rng() % E;
        }

        int a = g.edges[e1_idx].first;
        int b = g.edges[e1_idx].second;

        long long F0 = g.F;
        g.rem_edge_inc(a, b);

        int best_e2 = -1;
        int best_mode = 0;
        long long best_F_cand = (1LL << 60);

        for (int s = 0; s < sample_M; ++s) {
            int e2_idx = (sample_M >= E) ? s : (int)(rng() % E);
            if (e2_idx == e1_idx) continue;
            int c = g.edges[e2_idx].first;
            int d = g.edges[e2_idx].second;
            if (c == a || c == b || d == a || d == b) continue;

            bool ok0 = (!g.has[a][c] && !g.has[b][d]);
            bool ok1 = (!g.has[a][d] && !g.has[b][c]);
            if (!ok0 && !ok1) continue;

            g.rem_edge_inc(c, d);
            if (ok0) {
                g.add_edge_inc(a, c);
                g.add_edge_inc(b, d);
                if (g.F < best_F_cand) {
                    best_F_cand = g.F;
                    best_e2 = e2_idx;
                    best_mode = 0;
                }
                g.rem_edge_inc(b, d);
                g.rem_edge_inc(a, c);
            }
            if (ok1) {
                g.add_edge_inc(a, d);
                g.add_edge_inc(b, c);
                if (g.F < best_F_cand) {
                    best_F_cand = g.F;
                    best_e2 = e2_idx;
                    best_mode = 1;
                }
                g.rem_edge_inc(b, c);
                g.rem_edge_inc(a, d);
            }
            g.add_edge_inc(c, d);
            if (best_F_cand == 0) break;
        }

        if (best_e2 != -1) {
            long long dF = best_F_cand - F0;
            if (dF <= 0 || (T > 1e-9 && u01(rng) < exp(-(double)dF / T))) {
                int c = g.edges[best_e2].first;
                int d = g.edges[best_e2].second;
                g.rem_edge_inc(c, d);
                if (best_mode == 0) {
                    g.add_edge_inc(a, c);
                    g.add_edge_inc(b, d);
                    g.edges[e1_idx] = {min(a,c), max(a,c)};
                    g.edges[best_e2] = {min(b,d), max(b,d)};
                } else {
                    g.add_edge_inc(a, d);
                    g.add_edge_inc(b, c);
                    g.edges[e1_idx] = {min(a,d), max(a,d)};
                    g.edges[best_e2] = {min(b,c), max(b,c)};
                }
                if (g.F < best_F) {
                    best_F = g.F;
                    if (best_F == 0) return 0;
                }
                continue;
            }
        }
        g.add_edge_inc(a, b);
    }
    return best_F;
}

int main(int argc, char** argv) {
    if (argc < 10) {
        cerr << "Usage: " << argv[0] << " <mode:shrink|rand> <in_or_k> <target_n> <out_path> <restarts> <sec_per_restart> <T_start> <T_end> <sample_M> [seed]\n";
        return 1;
    }
    string mode = argv[1];
    string arg2 = argv[2];
    int target_n = stoi(argv[3]);
    string out_path = argv[4];
    int restarts = stoi(argv[5]);
    double sec_per = stod(argv[6]);
    double T_start = stod(argv[7]);
    double T_end = stod(argv[8]);
    int sample_M = stoi(argv[9]);
    uint64_t seed = (argc >= 11) ? stoull(argv[10]) : 42;

    mt19937_64 rng(seed);
    Graph g;

    long long global_best = 1e18;
    for (int r = 0; r < restarts; ++r) {
        bool ok = false;
        if (mode == "shrink") {
            ok = load_and_shrink(arg2, target_n, g, rng);
        } else {
            int k = stoi(arg2);
            ok = build_random_regular(target_n, k, g, rng);
        }
        if (!ok) {
            cerr << "Init failed on restart " << r << "\n";
            continue;
        }
        long long init_F = g.F;
        long long min_F = optimize_girth5(g, sec_per, rng, T_start, T_end, sample_M);
        if (min_F < global_best) global_best = min_F;
        cout << "Restart " << r << ": init_F=" << init_F << " min_F=" << min_F << " end_F=" << g.F << " best=" << global_best << endl;
        if (min_F == 0) {
            assert(g.compute_F_exact() == 0);
            cout << "SUCCESS! Found (" << g.k << ", 5)-graph on " << g.n << " vertices!" << endl;
            g.save_edges(out_path);
            return 0;
        }
    }
    cout << "Did not reach F=0. Best F=" << global_best << endl;
    return 2;
}
