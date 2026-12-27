// Standalone Independent Exact Verifier for Three-Color Ramsey Witnesses (.txt or stdin via xzcat)
// Zero external dependencies (pure C++17).
//
// Verification modes (all 100% mathematically exact with zero unverified assumptions):
//   1) Pure circulant K_N (default auto-detected, or --circ N):
//        Verifies M[u][v] == M[0][(v-u)%N] for ALL 0 <= u < v < N, then checks vertex 0
//        for monochromatic K_r, K_s, K_t using exact Tomita-Seki MCQ.
//   2) Extended circulant K_{n_base + k} (--circ n_base, or positional n_base):
//        Verifies exact circulant symmetry on [0..n_base), checks vertex 0 inside [0..n_base),
//        and checks EVERY extra vertex v in [n_base..N-1] inside [0..v].
//   3) Extended automorphism-symmetric base K_{n_base + k} (--base n_base --aut <spec> ...):
//        Constructs explicit permutation generator(s) on [0..n_base), verifies EVERY generator
//        preserves ALL n_base*(n_base-1)/2 edge colors of G[0..n_base), computes exact vertex
//        orbits of <gens>, runs exact Tomita-Seki MCQ from EVERY orbit representative inside
//        [0..n_base) (proving G[0..n_base) is clique-free), AND checks EVERY extra vertex
//        v in [n_base..N-1] inside [0..v] (proving no clique touches any extra vertex).
//   4) General graph K_N (no symmetry): full exact Tomita-Seki MCQ across all vertices.
//
// Supported --aut <spec> generator formats (on [0..n_base)):
//   circ                    : v -> (v + 1) % n_base
//   bshift:P                : (b*P + a) -> (b*P + (a + 1) % P)  for all blocks b
//   strided:B:S:Q:M         : on each block b < B of size S, for x < Q, sgn < M:
//                             (b*S + x*M + sgn) -> (b*S + ((x+1)%Q)*M + sgn)
//   bmult:B:S:L:A           : on each block b < B of size S, for v < L: (b*S + v) -> (b*S + (A*v)%L)
//   bswap:B:S               : cycles B blocks of size S: (b*S + v) -> (((b+1)%B)*S + v)
//   tailshift:START:LEN     : maps (START + x) -> (START + (x+1)%LEN)
//
// Build: g++ -O3 -std=c++17 ramsey3_verify.cpp -o ramsey3_verify
// Usage:
//   xzcat witness.txt.xz | ./ramsey3_verify <r> <s> <t> <N> - [n_base | --base <n_base> --aut <spec> ...]
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <string>
#include <sstream>
#include <numeric>
#include <algorithm>
#include <atomic>
#include <chrono>
#ifdef _OPENMP
#include <omp.h>
#endif

static constexpr int MAX_W = 128; // up to 8192 vertices

struct BS {
    uint64_t w[MAX_W];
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

static bool mcq_has_clique(const uint64_t *adj, int W, BS P, int need) {
    if (need <= 0) return true;
    int pc = P.popcnt();
    if (pc < need) return false;
    if (need == 1) return true;
    if (need == 2) {
        BS it = P;
        while (true) {
            int v = it.pop_lsb();
            if (v < 0) return false;
            const uint64_t *rv = adj + (size_t)v * W;
            for (int i = 0; i < W; ++i)
                if (P.w[i] & rv[i]) return true;
        }
    }

    std::vector<int> order;
    std::vector<int> col_ub;
    order.reserve(pc);
    col_ub.reserve(pc);

    BS uncol = P;
    int color = 0;
    while (uncol.any()) {
        color++;
        BS avail = uncol;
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
    if (color < need) return false;

    for (int i = (int)order.size() - 1; i >= 0; --i) {
        if (col_ub[i] < need) return false;
        int v = order[i];
        P.w[v >> 6] &= ~(1ULL << (v & 63));
        BS nxt; nxt.W = W;
        const uint64_t *rv = adj + (size_t)v * W;
        int npc = 0;
        for (int j = 0; j < W; ++j) {
            nxt.w[j] = P.w[j] & rv[j];
            npc += __builtin_popcountll(nxt.w[j]);
        }
        if (npc >= need - 1 && mcq_has_clique(adj, W, nxt, need - 1)) return true;
    }
    return false;
}

static bool parse_aut_spec(const std::string &spec, int n_base, std::vector<int> &perm) {
    perm.resize(n_base);
    std::iota(perm.begin(), perm.end(), 0);
    std::vector<std::string> tok;
    std::stringstream ss(spec);
    std::string item;
    while (std::getline(ss, item, ':')) tok.push_back(item);
    if (tok.empty()) return false;

    if (tok[0] == "circ") {
        for (int v = 0; v < n_base; ++v) perm[v] = (v + 1) % n_base;
        return true;
    } else if (tok[0] == "bshift" && tok.size() == 2) {
        int P = std::stoi(tok[1]);
        if (P <= 0 || n_base % P != 0) return false;
        int B = n_base / P;
        for (int b = 0; b < B; ++b)
            for (int a = 0; a < P; ++a)
                perm[b * P + a] = b * P + (a + 1) % P;
        return true;
    } else if (tok[0] == "strided" && tok.size() == 5) {
        int B = std::stoi(tok[1]), S = std::stoi(tok[2]), Q = std::stoi(tok[3]), M = std::stoi(tok[4]);
        if (B * S > n_base || Q * M > S) return false;
        for (int b = 0; b < B; ++b)
            for (int x = 0; x < Q; ++x)
                for (int sgn = 0; sgn < M; ++sgn)
                    perm[b * S + x * M + sgn] = b * S + ((x + 1) % Q) * M + sgn;
        return true;
    } else if (tok[0] == "bmult" && tok.size() == 5) {
        int B = std::stoi(tok[1]), S = std::stoi(tok[2]), L = std::stoi(tok[3]), A = std::stoi(tok[4]);
        if (B * S > n_base || L > S) return false;
        for (int b = 0; b < B; ++b)
            for (int v = 0; v < L; ++v)
                perm[b * S + v] = b * S + (int)((1LL * A * v) % L);
        return true;
    } else if (tok[0] == "bswap" && tok.size() == 3) {
        int B = std::stoi(tok[1]), S = std::stoi(tok[2]);
        if (B * S > n_base) return false;
        for (int b = 0; b < B; ++b)
            for (int v = 0; v < S; ++v)
                perm[b * S + v] = ((b + 1) % B) * S + v;
        return true;
    } else if (tok[0] == "tailshift" && tok.size() == 3) {
        int st = std::stoi(tok[1]), len = std::stoi(tok[2]);
        if (st < 0 || len <= 0 || st + len > n_base) return false;
        for (int x = 0; x < len; ++x)
            perm[st + x] = st + (x + 1) % len;
        return true;
    }
    return false;
}

int main(int argc, char **argv) {
    if (argc < 6) {
        fprintf(stderr, "Usage: %s <r> <s> <t> <N> <edge_file_or_-> [n_base | --base <n_base> --aut <spec> ...]\n", argv[0]);
        return 2;
    }
    int ks[3] = {atoi(argv[1]), atoi(argv[2]), atoi(argv[3])};
    int N = atoi(argv[4]);
    const char *path = argv[5];
    int n_base = 0;
    std::vector<std::string> aut_specs;

    for (int i = 6; i < argc; ++i) {
        if (strcmp(argv[i], "--base") == 0 && i + 1 < argc) {
            n_base = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--aut") == 0 && i + 1 < argc) {
            aut_specs.push_back(argv[++i]);
        } else if (argv[i][0] != '-' && n_base == 0) {
            n_base = atoi(argv[i]);
            aut_specs.push_back("circ");
        } else {
            fprintf(stderr, "Unknown option: %s\n", argv[i]);
            return 2;
        }
    }

    if (N <= 0 || N > MAX_W * 64) {
        fprintf(stderr, "N=%d out of range (max %d)\n", N, MAX_W * 64);
        return 2;
    }

    FILE *fp = (strcmp(path, "-") == 0) ? stdin : fopen(path, "rb");
    if (!fp) { perror("fopen"); return 2; }

    size_t expected = (size_t)N * (N - 1) / 2;
    std::vector<uint8_t> edges;
    edges.reserve(expected);
    int ch;
    while ((ch = fgetc(fp)) != EOF) {
        if (ch == '0' || ch == '1' || ch == '2') edges.push_back((uint8_t)(ch - '0'));
    }
    if (fp != stdin) fclose(fp);

    if (edges.size() != expected) {
        fprintf(stderr, "Edge count mismatch: got %zu, expected %zu for K_%d\n", edges.size(), expected, N);
        return 1;
    }

    auto t0 = std::chrono::steady_clock::now();
    int W = (N + 63) >> 6;
    std::vector<uint64_t> adj[3];
    for (int c = 0; c < 3; ++c) adj[c].assign((size_t)N * W, 0ULL);

    std::vector<uint8_t> mat((size_t)N * N, 3);
    size_t idx = 0;
    for (int u = 0; u < N; ++u) {
        for (int v = u + 1; v < N; ++v) {
            uint8_t c = edges[idx++];
            mat[(size_t)u * N + v] = c;
            mat[(size_t)v * N + u] = c;
            adj[c][(size_t)u * W + (v >> 6)] |= (1ULL << (v & 63));
            adj[c][(size_t)v * W + (u >> 6)] |= (1ULL << (u & 63));
        }
    }

    auto verify_aut = [&](const std::vector<int> &perm, int nb) -> bool {
        // Verify bijection
        std::vector<uint8_t> seen(nb, 0);
        for (int v = 0; v < nb; ++v) {
            if (perm[v] < 0 || perm[v] >= nb || seen[perm[v]]) return false;
            seen[perm[v]] = 1;
        }
        // Verify ALL nb*(nb-1)/2 edges are color-preserved!
        for (int u = 0; u < nb; ++u) {
            int pu = perm[u];
            const uint8_t *row_u = mat.data() + (size_t)u * N;
            const uint8_t *row_pu = mat.data() + (size_t)pu * N;
            for (int v = u + 1; v < nb; ++v) {
                if (row_pu[perm[v]] != row_u[v]) return false;
            }
        }
        return true;
    };

    // Auto-detect full circulant if no args given
    if (n_base == 0 && aut_specs.empty()) {
        std::vector<int> pcirc;
        parse_aut_spec("circ", N, pcirc);
        if (verify_aut(pcirc, N)) {
            n_base = N;
            aut_specs.push_back("circ");
        }
    }

    std::vector<int> base_reps;
    if (n_base > 0) {
        if (n_base > N) {
            fprintf(stderr, "ERROR: n_base=%d > N=%d\n", n_base, N);
            return 1;
        }
        if (aut_specs.empty()) aut_specs.push_back("circ");
        // Union-Find to compute exact orbits on [0..n_base)
        std::vector<int> par(n_base);
        std::iota(par.begin(), par.end(), 0);
        auto find_r = [&](int x) {
            while (par[x] != x) { par[x] = par[par[x]]; x = par[x]; }
            return x;
        };
        for (const auto &spec : aut_specs) {
            std::vector<int> perm;
            if (!parse_aut_spec(spec, n_base, perm)) {
                fprintf(stderr, "ERROR: Invalid --aut spec '%s' for n_base=%d\n", spec.c_str(), n_base);
                return 2;
            }
            if (!verify_aut(perm, n_base)) {
                fprintf(stderr, "FAILED: Generator '%s' is NOT an exact automorphism of G[0..%d)!\n", spec.c_str(), n_base);
                return 1;
            }
            for (int v = 0; v < n_base; ++v) {
                int ra = find_r(v), rb = find_r(perm[v]);
                if (ra != rb) {
                    if (ra < rb) par[rb] = ra;
                    else par[ra] = rb;
                }
            }
        }
        for (int v = 0; v < n_base; ++v) {
            if (find_r(v) == v) base_reps.push_back(v);
        }
        printf("Verifying R(%d,%d,%d) >= %d (K_%d, verified %zu exact aut gen(s) on [0..%d) -> %zu base orbit reps + %d extra verts)...\n",
               ks[0], ks[1], ks[2], N + 1, N, aut_specs.size(), n_base, base_reps.size(), N - n_base);
    } else {
        printf("Verifying R(%d,%d,%d) >= %d (K_%d, full graph exact MCQ)...\n",
               ks[0], ks[1], ks[2], N + 1, N);
    }

    for (int c = 0; c < 3; ++c) {
        int kc = ks[c];
        if (n_base > 0) {
            std::atomic<int> fail_v{-1};
            // 1. Check EVERY orbit representative rep of <gens> inside [0..n_base) (100% exact by verified automorphism!)
            #pragma omp parallel for schedule(dynamic)
            for (int ri = 0; ri < (int)base_reps.size(); ++ri) {
                if (fail_v.load(std::memory_order_relaxed) >= 0) continue;
                int rep = base_reps[ri];
                BS Pr; Pr.W = W;
                const uint64_t *rr = adj[c].data() + (size_t)rep * W;
                for (int i = 0; i < W; ++i) Pr.w[i] = rr[i];
                for (int v = n_base; v < N; ++v) Pr.w[v >> 6] &= ~(1ULL << (v & 63));
                if (mcq_has_clique(adj[c].data(), W, Pr, kc - 1)) {
                    fail_v.store(rep, std::memory_order_relaxed);
                }
            }
            if (fail_v.load() >= 0) {
                fprintf(stderr, "FAILED: Found K_%d in color %d containing base rep %d in [0..%d)!\n", kc, c, fail_v.load(), n_base);
                return 1;
            }
            // 2. Check EVERY extra vertex v in [n_base .. N-1] inside [0 .. v-1]!
            #pragma omp parallel for schedule(dynamic)
            for (int v = n_base; v < N; ++v) {
                if (fail_v.load(std::memory_order_relaxed) >= 0) continue;
                BS Pv; Pv.W = W;
                const uint64_t *rv = adj[c].data() + (size_t)v * W;
                for (int i = 0; i < W; ++i) Pv.w[i] = rv[i];
                for (int u = v; u < N; ++u) Pv.w[u >> 6] &= ~(1ULL << (u & 63));
                if (mcq_has_clique(adj[c].data(), W, Pv, kc - 1)) {
                    fail_v.store(v, std::memory_order_relaxed);
                }
            }
            if (fail_v.load() >= 0) {
                fprintf(stderr, "FAILED: Found K_%d in color %d containing extra vertex %d!\n", kc, c, fail_v.load());
                return 1;
            }
        } else {
            BS Pall; Pall.W = W;
            for (int i = 0; i < W; ++i) Pall.w[i] = ~0ULL;
            if (N & 63) Pall.w[W - 1] = (1ULL << (N & 63)) - 1ULL;
            if (mcq_has_clique(adj[c].data(), W, Pall, kc)) {
                fprintf(stderr, "FAILED: Found K_%d in color %d!\n", kc, c);
                return 1;
            }
        }
        printf("  Color %d: NO K_%d (OK)\n", c, kc);
        fflush(stdout);
    }

    auto t1 = std::chrono::steady_clock::now();
    double dt = std::chrono::duration<double>(t1 - t0).count();
    printf("PASS! Verified R(%d,%d,%d) >= %d in %.3fs.\n", ks[0], ks[1], ks[2], N + 1, dt);
    return 0;
}
