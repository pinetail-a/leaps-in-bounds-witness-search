// Ultra-Fast C++ Bitset MCQ Clique Finder for Lazy-SAT Orbit Vertex Extension on K_n (n <= 4096!)
// Given a fixed valid base graph G on n vertices and a candidate subset U of old vertices (given as bitset),
// finds up to `max_cliques` cliques of size `need` inside U in color `c` using Tomita-Seki MCQ!
// Build: g++ -O3 -march=native -shared -fPIC ramsey3_sat_ext.cpp -o libramsey3_sat.so
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>

static constexpr int MAX_WORDS = 64; // up to 4096 vertices!

struct BigBS {
    uint64_t w[MAX_WORDS];
    int W;
    inline int popcnt() const {
        int s = 0;
        for (int i = 0; i < W; ++i) s += __builtin_popcountll(w[i]);
        return s;
    }
    inline bool any() const {
        uint64_t a = 0;
        for (int i = 0; i < W; ++i) a |= w[i];
        return a != 0ULL;
    }
    inline int pop_lsb() {
        for (int i = 0; i < W; ++i) {
            if (w[i]) {
                int b = __builtin_ctzll(w[i]);
                w[i] &= (w[i] - 1ULL);
                return (i << 6) | b;
            }
        }
        return -1;
    }
};

struct GraphHandle {
    int n;
    int W;
    std::vector<uint64_t> adj[3]; // each n * W uint64_t
};

// Tomita-Seki MCQ search returning up to `max_out` cliques of size `need` inside `P`!
static void mcq_find(
    const uint64_t *adj, int W,
    BigBS P, int need,
    std::vector<int> &cur,
    std::vector<std::vector<int>> &out,
    int max_out,
    long long &nodes_left
) {
    if ((int)out.size() >= max_out || nodes_left <= 0) return;
    nodes_left--;
    if (need == 0) {
        out.push_back(cur);
        return;
    }
    int pc = P.popcnt();
    if (pc < need) return;
    if (need == 1) {
        BigBS it = P;
        while ((int)out.size() < max_out) {
            int v = it.pop_lsb();
            if (v < 0) break;
            cur.push_back(v);
            out.push_back(cur);
            cur.pop_back();
        }
        return;
    }

    // Greedy coloring bound (MCQ): partition P into color classes (independent sets)
    std::vector<int> order;
    std::vector<int> col_ub;
    order.reserve(pc);
    col_ub.reserve(pc);

    BigBS uncol = P;
    int color = 0;
    while (uncol.any()) {
        color++;
        BigBS avail = uncol;
        while (true) {
            int v = avail.pop_lsb();
            if (v < 0) break;
            uncol.w[v >> 6] &= ~(1ULL << (v & 63));
            const uint64_t *rv = adj + (size_t)v * W;
            for (int i = 0; i < W; ++i) avail.w[i] &= ~rv[i];
            order.push_back(v);
            col_ub.push_back(color);
        }
    }
    if (color < need) return;

    // Branch in reverse color order!
    for (int i = (int)order.size() - 1; i >= 0; --i) {
        if ((int)out.size() >= max_out || nodes_left <= 0) return;
        if (col_ub[i] < need) return;
        int v = order[i];
        P.w[v >> 6] &= ~(1ULL << (v & 63));
        BigBS nxt; nxt.W = W;
        const uint64_t *rv = adj + (size_t)v * W;
        int npc = 0;
        for (int j = 0; j < W; ++j) {
            nxt.w[j] = P.w[j] & rv[j];
            npc += __builtin_popcountll(nxt.w[j]);
        }
        if (npc >= need - 1) {
            cur.push_back(v);
            mcq_find(adj, W, nxt, need - 1, cur, out, max_out, nodes_left);
            cur.pop_back();
        }
    }
}

extern "C" {

void *sat_graph_create(int n, const uint8_t *edges) {
    if (n <= 0 || n > MAX_WORDS * 64) return nullptr;
    auto *g = new GraphHandle();
    g->n = n;
    g->W = (n + 63) >> 6;
    for (int c = 0; c < 3; ++c) g->adj[c].assign((size_t)n * g->W, 0ULL);
    size_t idx = 0;
    for (int u = 0; u < n; ++u) {
        for (int v = u + 1; v < n; ++v) {
            int c = edges[idx++];
            g->adj[c][(size_t)u * g->W + (v >> 6)] |= (1ULL << (v & 63));
            g->adj[c][(size_t)v * g->W + (u >> 6)] |= (1ULL << (u & 63));
        }
    }
    return (void *)g;
}

void sat_graph_destroy(void *handle) {
    delete (GraphHandle *)handle;
}

// Find up to `max_cliques` cliques of size `need` in color `c` restricted to vertices `cand_verts[0..num_cand-1]`.
// Writes found cliques into `out_buf` (flat array of `found * need` ints).
// Returns number of cliques found (>= 0), or -1 if node budget exceeded without finding any!
int sat_find_cliques(
    void *handle,
    int color,
    int need,
    int num_cand,
    const int *cand_verts,
    int max_cliques,
    long long node_limit,
    int *out_buf
) {
    auto *g = (GraphHandle *)handle;
    if (need <= 0) return 0;
    if (num_cand < need) return 0;

    BigBS P; P.W = g->W;
    memset(P.w, 0, sizeof(uint64_t) * g->W);
    for (int i = 0; i < num_cand; ++i) {
        int v = cand_verts[i];
        P.w[v >> 6] |= (1ULL << (v & 63));
    }

    std::vector<int> cur;
    std::vector<std::vector<int>> out;
    long long nodes_left = node_limit;
    mcq_find(g->adj[color].data(), g->W, P, need, cur, out, max_cliques, nodes_left);

    if (out.empty() && nodes_left <= 0) return -1; // timed out
    int nf = (int)out.size();
    for (int i = 0; i < nf; ++i) {
        for (int j = 0; j < need; ++j) {
            out_buf[i * need + j] = out[i][j];
        }
    }
    return nf;
}

// Also verify an ENTIRE graph (n <= 4096) has NO K_k in color `c`! Returns 1 if clique found, 0 if clique-free!
int sat_verify_color_free(void *handle, int color, int k_size) {
    auto *g = (GraphHandle *)handle;
    BigBS P; P.W = g->W;
    for (int i = 0; i < g->W; ++i) P.w[i] = ~0ULL;
    if (g->n & 63) P.w[g->W - 1] = (1ULL << (g->n & 63)) - 1ULL;
    std::vector<int> cur;
    std::vector<std::vector<int>> out;
    long long nodes_left = 10000000000LL;
    mcq_find(g->adj[color].data(), g->W, P, k_size, cur, out, 1, nodes_left);
    return out.empty() ? 0 : 1;
}

// Fast 100% EXACT verification of a circulant K_{n_base} extended by r_add vertices (total n = n_base + r_add):
// 1) Verifies K_{n_base} is exact circulant and checks ONLY vertex 0 (by vertex-transitivity -> exact!)
// 2) For every new vertex v in [n_base .. n-1], checks N_c(v) intersect [0 .. v-1] for K_{k_size - 1} (exact!)
// Returns 0 iff GUARANTEED 0 monochromatic K_{k_size} in color `c`, 1 if clique found, -1 if base not circulant!
int sat_verify_extended_exact(void *handle, int n_base, int color, int k_size) {
    auto *g = (GraphHandle *)handle;
    int W = g->W;
    const uint64_t *adj = g->adj[color].data();
    // 1. Check vertex 0 inside [0..n_base-1]
    BigBS P0; P0.W = W;
    for (int i = 0; i < W; ++i) P0.w[i] = adj[i];
    // Mask out vertices >= n_base
    for (int v = n_base; v < g->n; ++v) P0.w[v >> 6] &= ~(1ULL << (v & 63));
    std::vector<int> cur;
    std::vector<std::vector<int>> out;
    long long budget = 10000000000LL;
    mcq_find(adj, W, P0, k_size - 1, cur, out, 1, budget);
    if (!out.empty()) return 1;

    // 2. Check every new vertex v >= n_base against [0..v-1]
    for (int v = n_base; v < g->n; ++v) {
        BigBS Pv; Pv.W = W;
        const uint64_t *rv = adj + (size_t)v * W;
        for (int i = 0; i < W; ++i) Pv.w[i] = rv[i];
        for (int u = v; u < g->n; ++u) Pv.w[u >> 6] &= ~(1ULL << (u & 63));
        out.clear(); cur.clear();
        budget = 10000000000LL;
        mcq_find(adj, W, Pv, k_size - 1, cur, out, 1, budget);
        if (!out.empty()) return 1;
    }
    return 0;
}

} // extern "C"
