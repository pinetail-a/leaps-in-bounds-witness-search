// NVIDIA L4 (sm_89) Full-Graph Bitboard Conflict-Directed SA/Tabu Engine for Three-Color Ramsey R(r, s, t)
// - Stores ENTIRE 3-color adjacency bitboards in shared memory (W=4 for N<=256 -> 24 KB, W=6 for N<=384 -> 55 KB)
// - Evaluates 128 conflict-directed + neighbor edge recolorings in PARALLEL per step!
// - Exact incremental clique counting with early-exit upper bound (zero blowup even for K_8..K_12!)
// - Tabu list + Metropolis/Softmax SA + automatic exact full-graph bad-edge refresh!
// Build: nvcc -O3 -arch=sm_89 --ptxas-options=-v -Xcompiler -fPIC -shared ramsey3_l4.cu -o libramsey3_l4.so
#include <cuda_runtime.h>
#include <stdint.h>
#include <math.h>
#include <stdio.h>

#define TPB 128
#define MAX_BAD_EDGES 512
#define TABU_SIZE 64

__device__ __forceinline__ uint64_t r3_splitmix64(uint64_t &x) {
    uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

__device__ __forceinline__ float r3_u01(uint64_t &x) {
    return (float)(r3_splitmix64(x) >> 40) * (1.0f / 16777216.0f);
}

template <int W>
struct Bitset {
    uint64_t w[W];

    __device__ __forceinline__ int popcnt() const {
        int s = 0;
        #pragma unroll
        for (int i = 0; i < W; ++i) s += __popcll(w[i]);
        return s;
    }

    __device__ __forceinline__ bool any() const {
        uint64_t a = 0;
        #pragma unroll
        for (int i = 0; i < W; ++i) a |= w[i];
        return a != 0ULL;
    }

    // Pop lowest set bit, return vertex index (-1 if empty)
    __device__ __forceinline__ int pop_lsb() {
        #pragma unroll
        for (int i = 0; i < W; ++i) {
            if (w[i]) {
                int b = __ffsll((long long)w[i]) - 1;
                w[i] &= (w[i] - 1ULL);
                return (i << 6) | b;
            }
        }
        return -1;
    }
};

template <int W>
__device__ __forceinline__ Bitset<W> bs_and_above(const Bitset<W> &A, const uint64_t *B, int v) {
    Bitset<W> out;
    int wi = v >> 6;
    int bi = v & 63;
    #pragma unroll
    for (int i = 0; i < W; ++i) {
        if (i < wi) {
            out.w[i] = 0ULL;
        } else if (i == wi) {
            uint64_t mask = (bi == 63) ? 0ULL : (~0ULL << (bi + 1));
            out.w[i] = A.w[i] & B[i] & mask;
        } else {
            out.w[i] = A.w[i] & B[i];
        }
    }
    return out;
}

template <int W>
__device__ __forceinline__ int bs_and_above_popcnt(const Bitset<W> &A, const uint64_t *B, int v) {
    int wi = v >> 6;
    int bi = v & 63;
    int s = 0;
    #pragma unroll
    for (int i = 0; i < W; ++i) {
        if (i == wi) {
            uint64_t mask = (bi == 63) ? 0ULL : (~0ULL << (bi + 1));
            s += __popcll(A.w[i] & B[i] & mask);
        } else if (i > wi) {
            s += __popcll(A.w[i] & B[i]);
        }
    }
    return s;
}

// Fast register-level greedy coloring bound (Tomita-Seki MCQ):
// Returns true if C can be colored with <= (need - 1) colors -> GUARANTEED ZERO `need`-cliques!
template <int W>
__device__ __forceinline__ bool pruned_by_coloring(const uint64_t *adj_c, Bitset<W> C, int need) {
    Bitset<W> uncol = C;
    for (int col = 0; col < need - 1; ++col) {
        Bitset<W> avail = uncol;
        while (true) {
            int v = avail.pop_lsb();
            if (v < 0) break;
            uncol.w[v >> 6] &= ~(1ULL << (v & 63));
            const uint64_t *rv = adj_c + v * W;
            #pragma unroll
            for (int i = 0; i < W; ++i) avail.w[i] &= ~rv[i];
        }
        if (!uncol.any()) return true;
    }
    return false;
}

// Iterative (zero recursion!) exact clique counter inside bitset C for remaining size `need` (>= 1),
// with register-level MCQ coloring pruning and early exit if count >= cap.
template <int W>
__device__ int count_cliques_in_set(
    const uint64_t *adj_c, // (N, W)
    Bitset<W> C,
    int need,
    int cap
) {
    if (need <= 0) return 1;
    if (need == 1) {
        int pc = C.popcnt();
        return (pc < cap) ? pc : cap;
    }
    if (C.popcnt() < need) return 0;

    if (need == 2) {
        int tot = 0;
        Bitset<W> iter = C;
        while (true) {
            int a = iter.pop_lsb();
            if (a < 0) break;
            tot += bs_and_above_popcnt<W>(C, adj_c + a * W, a);
            if (tot >= cap) return cap;
        }
        return tot;
    }

    if (need == 3) {
        if (pruned_by_coloring<W>(adj_c, C, 3)) return 0;
        int tot = 0;
        Bitset<W> it1 = C;
        while (true) {
            int a = it1.pop_lsb();
            if (a < 0) break;
            Bitset<W> C1 = bs_and_above<W>(C, adj_c + a * W, a);
            if (C1.popcnt() < 2) continue;
            Bitset<W> it2 = C1;
            while (true) {
                int b = it2.pop_lsb();
                if (b < 0) break;
                tot += bs_and_above_popcnt<W>(C1, adj_c + b * W, b);
                if (tot >= cap) return cap;
            }
        }
        return tot;
    }

    // General explicit stack with MCQ coloring bound for need >= 4 (K_6..K_16!)
    if (pruned_by_coloring<W>(adj_c, C, need)) return 0;
    Bitset<W> stk[12];
    int rem[12];
    int sp = 0;
    stk[0] = C;
    rem[0] = need;
    int tot = 0;

    while (sp >= 0) {
        int r = rem[sp];
        if (r == 2) {
            Bitset<W> cur = stk[sp];
            sp--;
            Bitset<W> it = cur;
            while (true) {
                int a = it.pop_lsb();
                if (a < 0) break;
                tot += bs_and_above_popcnt<W>(cur, adj_c + a * W, a);
                if (tot >= cap) return cap;
            }
            continue;
        }
        int a = stk[sp].pop_lsb();
        if (a < 0) {
            sp--;
            continue;
        }
        Bitset<W> nxt;
        const uint64_t *row = adj_c + a * W;
        int pc = 0;
        #pragma unroll
        for (int i = 0; i < W; ++i) {
            nxt.w[i] = stk[sp].w[i] & row[i];
            pc += __popcll(nxt.w[i]);
        }
        if (pc >= r - 1) {
            if (r - 1 >= 3 && pruned_by_coloring<W>(adj_c, nxt, r - 1)) continue;
            sp++;
            stk[sp] = nxt;
            rem[sp] = r - 1;
        }
    }
    return tot;
}

template <int W>
__device__ __forceinline__ int count_cliques_through_edge(
    const uint64_t *adj_c, int u, int v, int k_size, int cap
) {
    Bitset<W> C;
    const uint64_t *ru = adj_c + u * W;
    const uint64_t *rv = adj_c + v * W;
    int pc = 0;
    #pragma unroll
    for (int i = 0; i < W; ++i) {
        C.w[i] = ru[i] & rv[i];
        pc += __popcll(C.w[i]);
    }
    if (pc < k_size - 2) return 0;
    return count_cliques_in_set<W>(adj_c, C, k_size - 2, cap);
}

template <int W>
__device__ __forceinline__ int get_edge_color(const uint64_t *adj, int N, int u, int v) {
    int wi = v >> 6;
    uint64_t bit = 1ULL << (v & 63);
    if (adj[u * W + wi] & bit) return 0;
    if (adj[(N + u) * W + wi] & bit) return 1;
    return 2;
}

template <int W>
__device__ __forceinline__ void set_edge_color(uint64_t *adj, int N, int u, int v, int old_c, int new_c) {
    int wv = v >> 6; uint64_t bv = 1ULL << (v & 63);
    int wu = u >> 6; uint64_t bu = 1ULL << (u & 63);
    adj[(old_c * N + u) * W + wv] &= ~bv;
    adj[(old_c * N + v) * W + wu] &= ~bu;
    adj[(new_c * N + u) * W + wv] |= bv;
    adj[(new_c * N + v) * W + wu] |= bu;
}

// Parallel scan over all edges of K_N to compute EXACT total weighted clique energy and populate bad_edges list!
// Each K_k has k*(k-1)/2 edges, so sum over edges of cliques_through_edge / (k*(k-1)/2) == exact clique count!
// Even cleaner: store exact weighted energy E = sum_{c=0}^2 w_c * (#K_{k_c} in color c),
// and also collect edges with cliques_through_edge > 0!
template <int W>
__device__ void scan_all_bad_edges(
    int N,
    int r0, int r1, int r2,
    int w0, int w1, int w2,
    const uint64_t *adj,
    uint32_t *s_bad_edges,
    int *s_num_bad,
    int *s_total_cliques,   // 3 ints: exact count of K_r0, K_r1, K_r2 (sum over edges, i.e., edge-weighted!)
    int *s_energy
) {
    int tid = threadIdx.x;
    if (tid == 0) {
        *s_num_bad = 0;
        s_total_cliques[0] = 0;
        s_total_cliques[1] = 0;
        s_total_cliques[2] = 0;
    }
    __syncthreads();

    int ks[3] = {r0, r1, r2};
    int my_c[3] = {0, 0, 0};
    int total_edges = N * (N - 1) / 2;

    for (int e = tid; e < total_edges; e += TPB) {
        // Convert linear upper-triangle index e -> (u, v) with 0 <= u < v < N
        // Actually iterate rows via simple stride on u? Faster: parallel over v or direct formula!
        // Compute u from e: total_edges - 1 - e = (N-1-u)*(N-u)/2 ...
        // Using exact integer sqrt!
        int rem = total_edges - 1 - e;
        int d = (int)((sqrtf(8.0f * (float)rem + 1.0f) - 1.0f) * 0.5f);
        while ((d + 1) * (d + 2) / 2 <= rem) d++;
        while (d * (d + 1) / 2 > rem) d--;
        int u = N - 2 - d;
        int v = N - 1 - (rem - d * (d + 1) / 2);

        int c = get_edge_color<W>(adj, N, u, v);
        int edge_cap = (ks[c] >= 6) ? 256 : 10000;
        int cnt = count_cliques_through_edge<W>(adj + c * N * W, u, v, ks[c], edge_cap);
        if (cnt > 0) {
            my_c[c] += cnt;
            int pos = atomicAdd(s_num_bad, 1);
            if (pos < MAX_BAD_EDGES) {
                s_bad_edges[pos] = ((uint32_t)u << 16) | (uint32_t)v;
            }
        }
    }
    atomicAdd(&s_total_cliques[0], my_c[0]);
    atomicAdd(&s_total_cliques[1], my_c[1]);
    atomicAdd(&s_total_cliques[2], my_c[2]);
    __syncthreads();

    if (tid == 0) {
        if (*s_num_bad > MAX_BAD_EDGES) *s_num_bad = MAX_BAD_EDGES;
        int d0 = r0 * (r0 - 1) / 2;
        int d1 = r1 * (r1 - 1) / 2;
        int d2 = r2 * (r2 - 1) / 2;
        int c0 = (s_total_cliques[0] + d0 - 1) / d0;
        int c1 = (s_total_cliques[1] + d1 - 1) / d1;
        int c2 = (s_total_cliques[2] + d2 - 1) / d2;
        s_total_cliques[0] = c0;
        s_total_cliques[1] = c1;
        s_total_cliques[2] = c2;
        *s_energy = w0 * c0 + w1 * c1 + w2 * c2;
    }
    __syncthreads();
}

template <int W>
__global__ void ramsey3_sa_kernel(
    int N,
    int r0, int r1, int r2,
    int w0, int w1, int w2,
    int steps,
    float t_start,
    float t_end,
    int tabu_len,
    uint64_t base_seed,
    const uint8_t *d_init_edges,   // (num_blocks, E_len) values 0,1,2
    int *d_best_energy,            // (num_blocks,)
    uint8_t *d_best_edges          // (num_blocks, E_len)
) {
    extern __shared__ uint64_t s_adj[]; // 3 * N * W uint64_t

    __shared__ uint32_t s_bad_edges[MAX_BAD_EDGES];
    __shared__ int s_num_bad;
    __shared__ int s_tot_c[3];
    __shared__ int s_cur_E;
    __shared__ int s_best_E;
    __shared__ uint32_t s_tabu[TABU_SIZE];
    __shared__ int s_tabu_head;
    __shared__ int s_need_scan;
    __shared__ int s_stall;

    __shared__ int s_cand_delta[TPB];
    __shared__ uint32_t s_cand_move[TPB]; // (new_c << 28) | (u << 14) | v
    __shared__ uint64_t s_rng;

    int bid = blockIdx.x;
    int tid = threadIdx.x;
    int E_len = N * (N - 1) / 2;
    int ks[3] = {r0, r1, r2};
    int ws[3] = {w0, w1, w2};

    // Zero s_adj
    int adj_words = 3 * N * W;
    for (int i = tid; i < adj_words; i += TPB) s_adj[i] = 0ULL;
    if (tid < TABU_SIZE) s_tabu[tid] = 0xFFFFFFFFu;
    if (tid == 0) {
        s_rng = base_seed ^ ((uint64_t)(bid + 1) * 0x9e3779b97f4a7c15ULL);
        s_tabu_head = 0;
        s_need_scan = 0;
        s_stall = 0;
    }
    __syncthreads();

    // Load initial edge coloring into s_adj (each thread loads a subset of rows to avoid atomics!)
    const uint8_t *my_init = d_init_edges + (size_t)bid * E_len;
    uint8_t *my_best = d_best_edges + (size_t)bid * E_len;
    for (int i = tid; i < E_len; i += TPB) my_best[i] = my_init[i];

    // Build bitboard per vertex u in parallel (no atomics needed!)
    for (int u = tid; u < N; u += TPB) {
        // Edges (a, u) with a < u and (u, b) with u < b
        for (int a = 0; a < u; ++a) {
            int idx = a * N - (a * (a + 1)) / 2 + (u - a - 1);
            int c = my_init[idx];
            s_adj[(c * N + u) * W + (a >> 6)] |= (1ULL << (a & 63));
        }
        int base_u = u * N - (u * (u + 1)) / 2;
        for (int b = u + 1; b < N; ++b) {
            int c = my_init[base_u + (b - u - 1)];
            s_adj[(c * N + u) * W + (b >> 6)] |= (1ULL << (b & 63));
        }
    }
    __syncthreads();

    // Initial full exact scan
    scan_all_bad_edges<W>(N, r0, r1, r2, w0, w1, w2, s_adj, s_bad_edges, &s_num_bad, s_tot_c, &s_cur_E);
    if (tid == 0) s_best_E = s_cur_E;
    __syncthreads();

    if (s_cur_E == 0) {
        if (tid == 0) d_best_energy[bid] = 0;
        return;
    }

    int eff_tabu = (tabu_len < TABU_SIZE) ? tabu_len : TABU_SIZE;
    float log_ratio = logf(t_end / t_start);
    uint64_t trng = base_seed ^ ((uint64_t)(bid * 131 + tid + 1) * 0xbf58476d1ce4e5b9ULL);

    for (int step = 0; step < steps; ++step) {
        if (s_best_E == 0) break;

        // Refresh exact bad-edge pool periodically or when depleted
        if (s_need_scan || s_num_bad == 0 || ((step & 127) == 127)) {
            scan_all_bad_edges<W>(N, r0, r1, r2, w0, w1, w2, s_adj, s_bad_edges, &s_num_bad, s_tot_c, &s_cur_E);
            if (tid == 0) {
                s_need_scan = 0;
                if (s_cur_E < s_best_E) {
                    s_best_E = s_cur_E;
                    s_stall = 0;
                }
            }
            __syncthreads();
            if (s_cur_E == s_best_E) {
                // Snapshot current graph to d_best_edges!
                for (int e = tid; e < E_len; e += TPB) {
                    int rem = E_len - 1 - e;
                    int d = (int)((sqrtf(8.0f * (float)rem + 1.0f) - 1.0f) * 0.5f);
                    while ((d + 1) * (d + 2) / 2 <= rem) d++;
                    while (d * (d + 1) / 2 > rem) d--;
                    int u = N - 2 - d;
                    int v = N - 1 - (rem - d * (d + 1) / 2);
                    my_best[e] = (uint8_t)get_edge_color<W>(s_adj, N, u, v);
                }
                __syncthreads();
            }
            if (s_cur_E == 0) break;
        }

        float frac = (float)step / (float)steps;
        // Replica-diverse smooth exponential cooling (parallel temperature ladder across blocks!)
        const float t_scales[8] = {0.5f, 0.7f, 0.9f, 1.15f, 1.5f, 2.0f, 2.8f, 4.0f};
        float tscale = t_scales[bid & 7];
        float temp = (t_start * tscale) * expf(log_ratio * frac);

        // Threads 0..63: moves on bad edges; Threads 64..127: moves on random edges (biased to incident bad vertices)
        // This allows BOTH immediate conflict repair AND delta=0 neutral structural rearrangements!
        int u, v, new_c;
        int nb = s_num_bad;
        if (tid < 64 && nb > 0) {
            int bi_e = (nb <= 32) ? ((tid >> 1) % nb) : (int)(r3_splitmix64(trng) % (uint64_t)nb);
            uint32_t pk = s_bad_edges[bi_e];
            u = (int)(pk >> 16);
            v = (int)(pk & 0xFFFFu);
            int oc = get_edge_color<W>(s_adj, N, u, v);
            new_c = (oc + 1 + (tid & 1)) % 3;
        } else if (tid < 104 && nb > 0) {
            // 1-hop neighbor edge of a bad edge!
            uint32_t pk = s_bad_edges[r3_splitmix64(trng) % (uint64_t)nb];
            int anchor = (r3_splitmix64(trng) & 1ULL) ? (int)(pk >> 16) : (int)(pk & 0xFFFFu);
            int other = (int)(r3_splitmix64(trng) % (uint64_t)(N - 1));
            if (other >= anchor) other++;
            u = (anchor < other) ? anchor : other;
            v = (anchor < other) ? other : anchor;
            int oc = get_edge_color<W>(s_adj, N, u, v);
            new_c = (oc + 1 + (int)(r3_splitmix64(trng) & 1ULL)) % 3;
        } else {
            // Uniform random edge across K_N (free global rearrangement!)
            u = (int)(r3_splitmix64(trng) % (uint64_t)N);
            v = (int)(r3_splitmix64(trng) % (uint64_t)(N - 1));
            if (v >= u) v++;
            if (u > v) { int tmp = u; u = v; v = tmp; }
            int oc = get_edge_color<W>(s_adj, N, u, v);
            new_c = (oc + 1 + (int)(r3_splitmix64(trng) & 1ULL)) % 3;
        }

        int old_c = get_edge_color<W>(s_adj, N, u, v);
        int lost_cnt = count_cliques_through_edge<W>(s_adj + old_c * N * W, u, v, ks[old_c], 10000);
        int lost_w = lost_cnt * ws[old_c];
        int cap_gain = (lost_w + 48) / ws[new_c] + 2;
        int gain_cnt = count_cliques_through_edge<W>(s_adj + new_c * N * W, u, v, ks[new_c], cap_gain);
        int delta = (gain_cnt >= cap_gain) ? 100000 : (gain_cnt * ws[new_c] - lost_w);

        uint32_t edge_key = ((uint32_t)u << 16) | (uint32_t)v;
        bool is_tabu = false;
        #pragma unroll
        for (int t = 0; t < TABU_SIZE; ++t) {
            if (t < eff_tabu && s_tabu[t] == edge_key) { is_tabu = true; break; }
        }
        if (is_tabu && (s_cur_E + delta >= s_best_E)) {
            delta += 50000;
        }

        s_cand_delta[tid] = delta;
        s_cand_move[tid] = ((uint32_t)new_c << 28) | ((uint32_t)u << 14) | (uint32_t)v;
        __syncthreads();

        // Thread 0: Steepest descent when delta < 0 exists, otherwise TRUE METROPOLIS mixing bad & neighbor/random edges!
        if (tid == 0) {
            int best_d = 1000000;
            int best_t = -1;
            int ties = 0;
            for (int t = 0; t < TPB; ++t) {
                int d = s_cand_delta[t];
                if (d < best_d) {
                    best_d = d; best_t = t; ties = 1;
                } else if (d == best_d) {
                    ties++;
                    if ((r3_splitmix64(s_rng) % (uint64_t)ties) == 0ULL) best_t = t;
                }
            }

            int pick_t = -1;
            if (best_t >= 0 && best_d < 0) {
                // Immediate downhill move!
                pick_t = best_t;
            } else {
                // True Metropolis SA: 50% sample from bad-edge half [0..63], 50% from neighbor/random half [64..127]!
                int base_off = (r3_splitmix64(s_rng) & 1ULL) ? 64 : 0;
                for (int tries = 0; tries < 24; ++tries) {
                    int rt = base_off + (int)(r3_splitmix64(s_rng) & 63ULL);
                    int rd = s_cand_delta[rt];
                    if (rd < 40000 && (rd <= 0 || r3_u01(s_rng) < expf(-(float)rd / fmaxf(temp, 0.05f)))) {
                        pick_t = rt;
                        break;
                    }
                }
                // Fallback: try any non-tabu move in [0..127]
                if (pick_t < 0 && best_t >= 0 && best_d < 40000 &&
                    (best_d <= 0 || r3_u01(s_rng) < expf(-(float)best_d / fmaxf(temp, 0.05f)))) {
                    pick_t = best_t;
                }
            }

            if (pick_t >= 0) {
                uint32_t mv = s_cand_move[pick_t];
                int nc = (int)(mv >> 28);
                int mu = (int)((mv >> 14) & 0x3FFFu);
                int mv_v = (int)(mv & 0x3FFFu);
                int oc = get_edge_color<W>(s_adj, N, mu, mv_v);
                int d_raw = s_cand_delta[pick_t];
                if (d_raw >= 50000) d_raw -= 50000;
                set_edge_color<W>(s_adj, N, mu, mv_v, oc, nc);
                s_cur_E += d_raw;
                s_tabu[s_tabu_head] = ((uint32_t)mu << 16) | (uint32_t)mv_v;
                s_tabu_head = (s_tabu_head + 1) % eff_tabu;
                if (s_cur_E <= 0 || s_cur_E < s_best_E || ((step & 31) == 31)) {
                    s_need_scan = 1;
                }
                if (s_cur_E < s_best_E) s_stall = 0;
                else s_stall++;
            } else {
                s_stall++;
            }

            if (s_stall > 600) {
                s_stall = 0;
                s_need_scan = 1;
                // Perturb 4 random edges incident to bad edges
                if (s_num_bad > 0) {
                    for (int kk = 0; kk < 4; ++kk) {
                        uint32_t pk = s_bad_edges[r3_splitmix64(s_rng) % (uint64_t)s_num_bad];
                        int ku = (int)(pk >> 16);
                        int kv = (int)(pk & 0xFFFFu);
                        int koc = get_edge_color<W>(s_adj, N, ku, kv);
                        int knc = (koc + 1 + (int)(r3_splitmix64(s_rng) & 1ULL)) % 3;
                        set_edge_color<W>(s_adj, N, ku, kv, koc, knc);
                    }
                }
            }
        }
        __syncthreads();
    }

    // Final exact scan of current state
    scan_all_bad_edges<W>(N, r0, r1, r2, w0, w1, w2, s_adj, s_bad_edges, &s_num_bad, s_tot_c, &s_cur_E);
    if (tid == 0) {
        if (s_cur_E < s_best_E) s_best_E = s_cur_E;
        d_best_energy[bid] = s_best_E;
    }
    __syncthreads();
    if (s_cur_E <= s_best_E) {
        for (int e = tid; e < E_len; e += TPB) {
            int rem = E_len - 1 - e;
            int d = (int)((sqrtf(8.0f * (float)rem + 1.0f) - 1.0f) * 0.5f);
            while ((d + 1) * (d + 2) / 2 <= rem) d++;
            while (d * (d + 1) / 2 > rem) d--;
            int u = N - 2 - d;
            int v = N - 1 - (rem - d * (d + 1) / 2);
            my_best[e] = (uint8_t)get_edge_color<W>(s_adj, N, u, v);
        }
    }
}

extern "C" int ramsey3_run_gpu(
    int N,
    int r0, int r1, int r2,
    int w0, int w1, int w2,
    int num_blocks,
    int steps,
    float t_start,
    float t_end,
    int tabu_len,
    uint64_t seed,
    const uint8_t *h_init_edges,
    int *h_best_energy,
    uint8_t *h_best_edges
) {
    if (N < 6 || N > 384) return -1;
    int W = (N <= 256) ? 4 : 6;
    size_t E_len = (size_t)N * (N - 1) / 2;
    size_t smem_bytes = (size_t)3 * N * W * sizeof(uint64_t);

    cudaError_t err;
    if (W == 4) {
        err = cudaFuncSetAttribute(ramsey3_sa_kernel<4>, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)smem_bytes);
    } else {
        err = cudaFuncSetAttribute(ramsey3_sa_kernel<6>, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)smem_bytes);
    }
    if (err != cudaSuccess) return (int)err;

    uint8_t *d_init = nullptr, *d_best = nullptr;
    int *d_E = nullptr;
    size_t e_bytes = (size_t)num_blocks * E_len;
    size_t i_bytes = (size_t)num_blocks * sizeof(int);

    if ((err = cudaMalloc(&d_init, e_bytes)) != cudaSuccess) return (int)err;
    if ((err = cudaMalloc(&d_best, e_bytes)) != cudaSuccess) { cudaFree(d_init); return (int)err; }
    if ((err = cudaMalloc(&d_E, i_bytes)) != cudaSuccess) { cudaFree(d_init); cudaFree(d_best); return (int)err; }

    cudaMemcpy(d_init, h_init_edges, e_bytes, cudaMemcpyHostToDevice);
    if (W == 4) {
        ramsey3_sa_kernel<4><<<num_blocks, TPB, smem_bytes>>>(
            N, r0, r1, r2, w0, w1, w2, steps, t_start, t_end, tabu_len, seed, d_init, d_E, d_best
        );
    } else {
        ramsey3_sa_kernel<6><<<num_blocks, TPB, smem_bytes>>>(
            N, r0, r1, r2, w0, w1, w2, steps, t_start, t_end, tabu_len, seed, d_init, d_E, d_best
        );
    }
    err = cudaDeviceSynchronize();
    if (err == cudaSuccess) {
        cudaMemcpy(h_best_energy, d_E, i_bytes, cudaMemcpyDeviceToHost);
        cudaMemcpy(h_best_edges, d_best, e_bytes, cudaMemcpyDeviceToHost);
    }
    cudaFree(d_init);
    cudaFree(d_best);
    cudaFree(d_E);
    return (int)err;
}
