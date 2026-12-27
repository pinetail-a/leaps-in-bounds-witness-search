// === NVIDIA L4 GPU Rectilinear Crossing Number Engine v2.0 ===
// Exact 128-bit integer geometry + CUB BlockRadixSort 1D full-line sweep
// + Geometry-aware directions + 2-step ejection bursts + 12-core OpenMP topology seeding
#include <cuda_runtime.h>
#include <cub/block/block_radix_sort.cuh>
#include <stdint.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <algorithm>
#include <vector>
#include <omp.h>

static constexpr int64_t COORD_LIMIT = 1000000000000000000LL; // 1e18 (safe for __int128 orient)

__device__ __host__ __forceinline__ int orient128_sign(
    int64_t ax, int64_t ay, int64_t bx, int64_t by, int64_t cx, int64_t cy
) {
    __int128 dx1 = (__int128)bx - (__int128)ax;
    __int128 dy1 = (__int128)by - (__int128)ay;
    __int128 dx2 = (__int128)cx - (__int128)ax;
    __int128 dy2 = (__int128)cy - (__int128)ay;
    __int128 cross = dx1 * dy2 - dy1 * dx2;
    return (cross > 0) - (cross < 0);
}

__device__ __forceinline__ uint64_t xorshift64(uint64_t &s) {
    s ^= s << 13;
    s ^= s >> 7;
    s ^= s << 17;
    return s;
}

__device__ __forceinline__ float rand_f01(uint64_t &s) {
    return (float)(xorshift64(s) >> 40) * (1.0f / 16777216.0f);
}

__device__ __forceinline__ double rand_d01(uint64_t &s) {
    return (double)(xorshift64(s) >> 11) * (1.0 / 9007199254740992.0);
}

__device__ __forceinline__ uint32_t float_to_sortable(float f) {
    uint32_t u = __float_as_uint(f);
    return (u & 0x80000000u) ? ~u : (u ^ 0x80000000u);
}

__device__ __forceinline__ float sortable_to_float(uint32_t k) {
    uint32_t u = (k & 0x80000000u) ? (k ^ 0x80000000u) : ~k;
    return __uint_as_float(u);
}

// Compute exact double intersection parameter t for pair (q, r) with line p + t*d
__device__ __forceinline__ double exact_t_double(
    int64_t px, int64_t py, int64_t qx, int64_t qy, int64_t rx, int64_t ry,
    double dx, double dy
) {
    double qpx = (double)(qx - px);
    double qpy = (double)(qy - py);
    double ex  = (double)(rx - qx);
    double ey  = (double)(ry - qy);
    double A = ey * qpx - ex * qpy;
    double B = ex * dy - ey * dx;
    if (B == 0.0) return 0.0;
    return -A / B;
}

template <int MAX_N_T, int ITEMS_T>
__global__ void __launch_bounds__(256, 2)
rcn_linesweep_kernel(
    int n,
    int P, // (n-1)*(n-2)/2
    const uint16_t* __restrict__ d_pair_qr,
    int64_t* __restrict__ d_x,        // [num_blocks * n]
    int64_t* __restrict__ d_y,        // [num_blocks * n]
    int64_t* __restrict__ d_cur_cr,   // [num_blocks]
    int64_t* __restrict__ d_best_cr,  // [num_blocks]
    int64_t* __restrict__ d_best_x,   // [num_blocks * n]
    int64_t* __restrict__ d_best_y,   // [num_blocks * n]
    int steps,
    float T_start,
    float T_end,
    int sa_cycles,
    int max_above_best,
    uint64_t base_seed,
    uint32_t* __restrict__ d_stats    // [4]: accepted, improved, exact_mismatch, collinear_rej
) {
    using BlockRadixSort = cub::BlockRadixSort<uint32_t, 256, ITEMS_T, uint16_t>;
    constexpr int SORT_CAP = 256 * ITEMS_T;

    __shared__ int8_t  s_D[MAX_N_T][MAX_N_T];
    __shared__ int64_t s_x[MAX_N_T];
    __shared__ int64_t s_y[MAX_N_T];
    __shared__ float   s_rx[MAX_N_T];
    __shared__ float   s_ry[MAX_N_T];
    __shared__ int16_t s_Dp_pos[MAX_N_T];
    __shared__ int16_t s_Dp_neg[MAX_N_T];
    __shared__ int32_t s_new_Dp[MAX_N_T];

    __shared__ union {
        typename BlockRadixSort::TempStorage sort_temp;
        struct {
            uint32_t key[SORT_CAP];
            uint16_t ev[SORT_CAP];
        } sorted;
    } s_buf;

    // Shared control variables
    __shared__ int     s_p;
    __shared__ double  s_dx, s_dy;
    __shared__ float   s_fdx, s_fdy;
    __shared__ int     s_valid_P;
    __shared__ int     s_mid;
    __shared__ int     s_best_delta_pos, s_best_idx_pos, s_tie_pos;
    __shared__ int     s_best_delta_neg, s_best_idx_neg, s_tie_neg;
    __shared__ int     s_have_cand;
    __shared__ int     s_pred_delta;
    __shared__ int64_t s_cand_x, s_cand_y;
    __shared__ int     s_collinear;
    __shared__ int64_t s_exact_delta_sq;
    __shared__ int     s_accept_move;
    __shared__ int64_t s_cur_cr;
    __shared__ int64_t s_best_cr;
    __shared__ int     s_ejection_left;
    __shared__ int     s_last_p;

    int tid = threadIdx.x;
    int bid = blockIdx.x;
    int off = bid * n;

    // Load coordinates into shared memory
    if (tid < n) {
        s_x[tid] = d_x[off + tid];
        s_y[tid] = d_y[off + tid];
    }
    __syncthreads();

    // Build exact D matrix in parallel: each thread computes a subset of pairs (i, j)
    // D[i][j] = sum_{k != i, j} orient128_sign(i, j, k)
    int total_pairs = n * (n - 1) / 2;
    if (tid == 0) {
        s_exact_delta_sq = 0;
        s_collinear = 0;
    }
    __syncthreads();

    int64_t local_sq = 0;
    for (int idx = tid; idx < total_pairs; idx += 256) {
        // decode (i, j) with 0 <= i < j < n
        // Use simple incremental or formula
        int i = (int)((2 * n - 1 - sqrtf((float)((2 * n - 1) * (2 * n - 1) - 8 * idx))) * 0.5f);
        while (i * (2 * n - 1 - i) / 2 > idx) i--;
        while ((i + 1) * (2 * n - 2 - i) / 2 <= idx) i++;
        int j = idx - i * (2 * n - 1 - i) / 2 + i + 1;
        int64_t ix = s_x[i], iy = s_y[i];
        int64_t jx = s_x[j], jy = s_y[j];
        int dval = 0;
        for (int k = 0; k < n; ++k) {
            if (k == i || k == j) continue;
            int sg = orient128_sign(ix, iy, jx, jy, s_x[k], s_y[k]);
            if (sg == 0) s_collinear = 1;
            dval += sg;
        }
        s_D[i][j] = (int8_t)dval;
        s_D[j][i] = (int8_t)(-dval);
        local_sq += (int64_t)dval * (int64_t)dval;
    }
    if (tid < n) s_D[tid][tid] = 0;
    atomicAdd((unsigned long long*)&s_exact_delta_sq, (unsigned long long)local_sq);
    __syncthreads();

    if (s_collinear) {
        if (tid == 0) {
            d_cur_cr[bid] = -1;
            d_best_cr[bid] = -1;
        }
        return;
    }

    if (tid == 0) {
        int64_t c3 = (int64_t)n * (n - 1) * (n - 2) / 6;
        int64_t init_cr = (s_exact_delta_sq - 3 * c3) / 4;
        s_cur_cr = init_cr;
        s_best_cr = init_cr;
        d_cur_cr[bid] = init_cr;
        d_best_cr[bid] = init_cr;
        s_ejection_left = 0;
        s_last_p = -1;
    }
    if (tid < n) {
        d_best_x[off + tid] = s_x[tid];
        d_best_y[off + tid] = s_y[tid];
    }
    __syncthreads();

    uint64_t rng0 = base_seed ^ ((uint64_t)(bid + 1) * 0x9E3779B97F4A7C15ULL) ^ ((uint64_t)(tid + 1) * 0xBF58476D1CE4E5B9ULL);
    xorshift64(rng0);
    xorshift64(rng0);

    // Per-replica temperature & exploration diversity:
    // 10%: pure T=0 aggressive plateau descent
    // 50%: medium cyclic SA
    // 40%: HOT basin-hopping cyclic SA with 3x higher drift allowance!
    float replica_T_mult = 1.0f;
    int replica_max_above = max_above_best;
    int bucket = bid % 10;
    if (bucket == 0) {
        replica_T_mult = 0.0f;
    } else if (bucket <= 5) {
        replica_T_mult = 0.5f + 0.35f * (float)bucket; // 0.85 .. 2.25
    } else {
        replica_T_mult = 2.5f + 1.2f * (float)(bucket - 5); // 3.7 .. 7.3 (HOT!)
        replica_max_above = max_above_best * 3;
    }

    int cycle_len = (sa_cycles > 0) ? max(1, steps / sa_cycles) : steps;

    for (int step = 0; step < steps; ++step) {
        // 1. Choose moving point p and sweep direction (dx, dy) on thread 0
        if (tid == 0) {
            int p;
            if (s_ejection_left > 0 && s_last_p >= 0) {
                // Pick a point geometrically near s_last_p or random
                if ((xorshift64(rng0) & 3ULL) != 0) {
                    // Pick best of 4 random points closest to last_p
                    int best_q = (int)(xorshift64(rng0) % (uint64_t)n);
                    double best_d2 = 1e99;
                    for (int t = 0; t < 5; ++t) {
                        int cand = (int)(xorshift64(rng0) % (uint64_t)n);
                        if (cand == s_last_p) continue;
                        double ddx = (double)(s_x[cand] - s_x[s_last_p]);
                        double ddy = (double)(s_y[cand] - s_y[s_last_p]);
                        double d2 = ddx * ddx + ddy * ddy;
                        if (d2 < best_d2) { best_d2 = d2; best_q = cand; }
                    }
                    p = best_q;
                } else {
                    p = (int)(xorshift64(rng0) % (uint64_t)n);
                }
                s_ejection_left--;
            } else {
                p = (int)(xorshift64(rng0) % (uint64_t)n);
            }
            s_p = p;

            int mode = (int)(xorshift64(rng0) % 10ULL);
            double dx = 1.0, dy = 0.0;
            if (mode < 3) {
                // Uniform random angle
                double ang = rand_d01(rng0) * 3.14159265358979323846;
                dx = cos(ang);
                dy = sin(ang);
            } else if (mode < 6) {
                // Along or perpendicular to segment p -> q
                int q = (int)(xorshift64(rng0) % (uint64_t)(n - 1));
                if (q >= p) q++;
                dx = (double)(s_x[q] - s_x[p]);
                dy = (double)(s_y[q] - s_y[p]);
                if (mode == 5) { double tmp = dx; dx = -dy; dy = tmp; } // perpendicular
            } else if (mode < 8) {
                // Toward midpoint of two other points q, r
                int q = (int)(xorshift64(rng0) % (uint64_t)(n - 1));
                if (q >= p) q++;
                int r = (int)(xorshift64(rng0) % (uint64_t)(n - 1));
                if (r >= p) r++;
                dx = 0.5 * ((double)(s_x[q] - s_x[p]) + (double)(s_x[r] - s_x[p]));
                dy = 0.5 * ((double)(s_y[q] - s_y[p]) + (double)(s_y[r] - s_y[p]));
            } else {
                // Along or perpendicular to line between two nearby points (filament tangent!)
                int q = (int)(xorshift64(rng0) % (uint64_t)(n - 1));
                if (q >= p) q++;
                int r = (int)(xorshift64(rng0) % (uint64_t)(n - 1));
                if (r >= p) r++;
                if (r == q) { r = (q + 1) % n; if (r == p) r = (r + 1) % n; }
                dx = (double)(s_x[r] - s_x[q]);
                dy = (double)(s_y[r] - s_y[q]);
                if (mode == 9) { double tmp = dx; dx = -dy; dy = tmp; }
            }
            double len = sqrt(dx * dx + dy * dy);
            if (len < 1e-12) { dx = 1.0; dy = 0.0; }
            else { dx /= len; dy /= len; }
            s_dx = dx;
            s_dy = dy;
            s_fdx = (float)dx;
            s_fdy = (float)dy;
        }
        __syncthreads();

        int p = s_p;
        int64_t px = s_x[p], py = s_y[p];
        double ddx = s_dx, ddy = s_dy;

        // 2. Initialize Dp buffers (no lossy s_rx/s_ry needed!)
        if (tid < n) {
            s_Dp_pos[tid] = (int16_t)s_D[p][tid];
            s_Dp_neg[tid] = (int16_t)s_D[p][tid];
        }
        __syncthreads();

        // 3. Each thread computes ITEMS_T intersection events with exact int64 differences + FP64 A, B -> FP32 key
        uint32_t t_keys[ITEMS_T];
        uint16_t t_vals[ITEMS_T];
        #pragma unroll
        for (int it = 0; it < ITEMS_T; ++it) {
            int idx = tid * ITEMS_T + it;
            if (idx < P) {
                uint16_t packed = d_pair_qr[idx];
                int q = (int)(packed >> 8);
                int r = (int)(packed & 0xFF);
                if (q >= p) q++;
                if (r >= p) r++;
                int64_t qxi = s_x[q], qyi = s_y[q];
                double qpx = (double)(qxi - px);
                double qpy = (double)(qyi - py);
                double ex  = (double)(s_x[r] - qxi);
                double ey  = (double)(s_y[r] - qyi);
                double A = ey * qpx - ex * qpy;
                double B = ex * ddy - ey * ddx;
                if (fabs(B) > 1e-12 * (fabs(ex) + fabs(ey) + 1.0)) {
                    float t = (float)(-A / B);
                    if (isfinite(t)) {
                        t_keys[it] = float_to_sortable(t);
                        uint16_t sbit = (B > 0.0) ? 0x8000u : 0x0000u;
                        t_vals[it] = (uint16_t)idx | sbit;
                    } else {
                        t_keys[it] = 0xFFFFFFFFu;
                        t_vals[it] = 0x7FFFu;
                    }
                } else {
                    t_keys[it] = 0xFFFFFFFFu;
                    t_vals[it] = 0x7FFFu;
                }
            } else {
                t_keys[it] = 0xFFFFFFFFu;
                t_vals[it] = 0x7FFFu;
            }
        }

        // 4. Sort all events with CUB BlockRadixSort!
        BlockRadixSort(s_buf.sort_temp).Sort(t_keys, t_vals);
        __syncthreads();

        // Store sorted events into shared memory (reusing s_buf union!)
        #pragma unroll
        for (int it = 0; it < ITEMS_T; ++it) {
            int pos = tid * ITEMS_T + it;
            s_buf.sorted.key[pos] = t_keys[it];
            s_buf.sorted.ev[pos]  = t_vals[it];
        }
        __syncthreads();

        // 5. Find valid_P and mid (first key >= +0.0f = 0x80000000u)
        if (tid == 0) {
            int lo = 0, hi = P;
            while (lo < hi) {
                int m = (lo + hi) >> 1;
                if (s_buf.sorted.key[m] == 0xFFFFFFFFu) hi = m;
                else lo = m + 1;
            }
            s_valid_P = lo;
            int mlo = 0, mhi = lo;
            while (mlo < mhi) {
                int m = (mlo + mhi) >> 1;
                if (s_buf.sorted.key[m] >= 0x80000000u) mhi = m;
                else mlo = m + 1;
            }
            s_mid = mlo;
        }
        __syncthreads();

        int valid_P = s_valid_P;
        int mid = s_mid;

        // 6. Parallel 2-way sweep: Thread 0 sweeps +t (mid .. valid_P-1), Thread 1 sweeps -t (mid-1 .. 0)
        if (tid == 0) {
            int delta = 0;
            int best_d = 1000000000;
            int best_k = -1;
            int ties = 0;
            for (int k = mid; k < valid_P; ++k) {
                uint16_t ev = s_buf.sorted.ev[k];
                int pair_idx = (int)(ev & 0x7FFFu);
                int s = (ev & 0x8000u) ? 1 : -1;
                uint16_t packed = d_pair_qr[pair_idx];
                int q = (int)(packed >> 8);
                int r = (int)(packed & 0xFF);
                if (q >= p) q++;
                if (r >= p) r++;

                int dqr = (int)s_D[q][r];
                int dpq = (int)s_Dp_pos[q];
                int dpr = (int)s_Dp_pos[r];
                delta += s * (dqr + dpq - dpr) + 3;
                s_Dp_pos[q] = (int16_t)(dpq + 2 * s);
                s_Dp_pos[r] = (int16_t)(dpr - 2 * s);

                // Cell after event k: (t_k, t_{k+1})
                if (k + 1 < valid_P) {
                    if (s_buf.sorted.key[k + 1] <= s_buf.sorted.key[k] + 2u) continue;
                }
                if (delta < best_d) {
                    best_d = delta;
                    best_k = k;
                    ties = 1;
                } else if (delta == best_d) {
                    ties++;
                    if ((xorshift64(rng0) % (uint64_t)ties) == 0ULL) {
                        best_k = k;
                    }
                }
            }
            s_best_delta_pos = best_d;
            s_best_idx_pos = best_k;
            s_tie_pos = ties;
        } else if (tid == 1) {
            int delta = 0;
            int best_d = 1000000000;
            int best_k = -1;
            int ties = 0;
            for (int k = mid - 1; k >= 0; --k) {
                uint16_t ev = s_buf.sorted.ev[k];
                int pair_idx = (int)(ev & 0x7FFFu);
                int s = (ev & 0x8000u) ? -1 : 1; // negated for decreasing t
                uint16_t packed = d_pair_qr[pair_idx];
                int q = (int)(packed >> 8);
                int r = (int)(packed & 0xFF);
                if (q >= p) q++;
                if (r >= p) r++;

                int dqr = (int)s_D[q][r];
                int dpq = (int)s_Dp_neg[q];
                int dpr = (int)s_Dp_neg[r];
                delta += s * (dqr + dpq - dpr) + 3;
                s_Dp_neg[q] = (int16_t)(dpq + 2 * s);
                s_Dp_neg[r] = (int16_t)(dpr - 2 * s);

                // Cell before event k: (t_{k-1}, t_k)
                if (k > 0) {
                    if (s_buf.sorted.key[k] <= s_buf.sorted.key[k - 1] + 2u) continue;
                }
                if (delta < best_d) {
                    best_d = delta;
                    best_k = k;
                    ties = 1;
                } else if (delta == best_d) {
                    ties++;
                    if ((xorshift64(rng0) % (uint64_t)ties) == 0ULL) {
                        best_k = k;
                    }
                }
            }
            s_best_delta_neg = best_d;
            s_best_idx_neg = best_k;
            s_tie_neg = ties;
        }
        __syncthreads();

        // 7. Combine best positive and negative candidate, compute exact double t_mid, check acceptance
        if (tid == 0) {
            s_have_cand = 0;
            int bd_pos = s_best_delta_pos;
            int bd_neg = s_best_delta_neg;
            int chosen_dir = 0; // +1 pos, -1 neg
            int best_d = 1000000000;
            int best_k = -1;

            if (s_best_idx_pos >= 0 && s_best_idx_neg >= 0) {
                if (bd_pos < bd_neg) {
                    chosen_dir = 1; best_d = bd_pos; best_k = s_best_idx_pos;
                } else if (bd_neg < bd_pos) {
                    chosen_dir = -1; best_d = bd_neg; best_k = s_best_idx_neg;
                } else {
                    int tot_ties = s_tie_pos + s_tie_neg;
                    if ((int)(xorshift64(rng0) % (uint64_t)tot_ties) < s_tie_pos) {
                        chosen_dir = 1; best_d = bd_pos; best_k = s_best_idx_pos;
                    } else {
                        chosen_dir = -1; best_d = bd_neg; best_k = s_best_idx_neg;
                    }
                }
            } else if (s_best_idx_pos >= 0) {
                chosen_dir = 1; best_d = bd_pos; best_k = s_best_idx_pos;
            } else if (s_best_idx_neg >= 0) {
                chosen_dir = -1; best_d = bd_neg; best_k = s_best_idx_neg;
            }

            // Compute current SA temperature
            float frac = (float)(step % cycle_len) / (float)cycle_len;
            float T = 0.0f;
            if (replica_T_mult > 0.0f && frac < 0.75f) {
                float u = frac / 0.75f;
                T = replica_T_mult * (T_start * powf(fmaxf(T_end / fmaxf(T_start, 1e-6f), 1e-4f), u));
            }
            // In last 15% of entire run, force pure T=0 polish
            if (step > (steps * 85) / 100) T = 0.0f;

            // Pre-filter before exact 128-bit check
            bool try_cand = false;
            if (chosen_dir != 0) {
                if (best_d <= 0) {
                    try_cand = true;
                } else if (T > 1e-5f && best_d <= 24) {
                    float prob = expf(-(float)best_d / T);
                    if (rand_f01(rng0) < prob) try_cand = true;
                } else if (s_ejection_left == 0 && best_d <= 4 && (xorshift64(rng0) % 256ULL) == 0ULL && s_cur_cr <= s_best_cr + 4) {
                    // Occasional tiny ejection kick even at T=0 to trigger 2-step neighbor burst!
                    try_cand = true;
                    s_ejection_left = 3;
                }
            }

            if (try_cand) {
                double dx = s_dx, dy = s_dy;
                auto get_exact_t = [&](int idx) -> double {
                    int pidx = (int)(s_buf.sorted.ev[idx] & 0x7FFFu);
                    uint16_t pk = d_pair_qr[pidx];
                    int q = (int)(pk >> 8);
                    int r = (int)(pk & 0xFF);
                    if (q >= p) q++;
                    if (r >= p) r++;
                    return exact_t_double(px, py, s_x[q], s_y[q], s_x[r], s_y[r], dx, dy);
                };

                double t_mid = 0.0;
                double u = 0.25 + 0.50 * rand_d01(rng0);
                if (chosen_dir == 1) {
                    double t1 = get_exact_t(best_k);
                    if (best_k + 1 < valid_P) {
                        double t2 = get_exact_t(best_k + 1);
                        if (t2 < t1) { double tmp = t1; t1 = t2; t2 = tmp; }
                        t_mid = t1 + u * (t2 - t1);
                    } else {
                        double span = fmax(fabs(t1) * 0.25, 1024.0);
                        t_mid = t1 + (0.1 + 0.9 * rand_d01(rng0)) * span;
                    }
                } else {
                    double t2 = get_exact_t(best_k);
                    if (best_k > 0) {
                        double t1 = get_exact_t(best_k - 1);
                        if (t2 < t1) { double tmp = t1; t1 = t2; t2 = tmp; }
                        t_mid = t1 + u * (t2 - t1);
                    } else {
                        double span = fmax(fabs(t2) * 0.25, 1024.0);
                        t_mid = t2 - (0.1 + 0.9 * rand_d01(rng0)) * span;
                    }
                }

                double nx_d = (double)px + t_mid * dx;
                double ny_d = (double)py + t_mid * dy;
                if (isfinite(nx_d) && isfinite(ny_d) &&
                    fabs(nx_d) < (double)COORD_LIMIT && fabs(ny_d) < (double)COORD_LIMIT) {
                    int64_t nx = (int64_t)llround(nx_d);
                    int64_t ny = (int64_t)llround(ny_d);
                    if ((nx != px || ny != py) && llabs(nx) <= COORD_LIMIT && llabs(ny) <= COORD_LIMIT) {
                        s_cand_x = nx;
                        s_cand_y = ny;
                        s_pred_delta = best_d;
                        s_have_cand = 1;
                        s_collinear = 0;
                        s_exact_delta_sq = 0;
                        s_accept_move = 0;
                    }
                }
            }
        }
        __syncthreads();

        if (!s_have_cand) continue;

        // 8. EXACT 128-bit parallel verification of candidate (s_cand_x, s_cand_y)!
        if (tid < n) s_new_Dp[tid] = 0;
        __syncthreads();

        int64_t cx = s_cand_x, cy = s_cand_y;
        int64_t loc_dsq = 0;
        int loc_coll = 0;
        for (int idx = tid; idx < P; idx += 256) {
            uint16_t pk = d_pair_qr[idx];
            int q = (int)(pk >> 8);
            int r = (int)(pk & 0xFF);
            if (q >= p) q++;
            if (r >= p) r++;
            int64_t qx = s_x[q], qy = s_y[q];
            int64_t rx = s_x[r], ry = s_y[r];
            int ns = orient128_sign(qx, qy, rx, ry, cx, cy);
            if (ns == 0) {
                loc_coll = 1;
            } else {
                int os = orient128_sign(qx, qy, rx, ry, px, py);
                if (ns != os) {
                    int dold = (int)s_D[q][r];
                    int dnew = dold + (ns - os);
                    loc_dsq += (int64_t)(dnew * dnew - dold * dold);
                }
                atomicAdd(&s_new_Dp[q], ns);
                atomicAdd(&s_new_Dp[r], -ns);
            }
        }
        if (loc_coll) s_collinear = 1;
        if (loc_dsq != 0) atomicAdd((unsigned long long*)&s_exact_delta_sq, (unsigned long long)loc_dsq);
        __syncthreads();

        if (s_collinear) {
            if (tid == 0 && d_stats) atomicAdd(&d_stats[3], 1u);
            continue;
        }

        // Add change in D[p][j]^2 for j != p
        if (tid < n && tid != p) {
            int dold = (int)s_D[p][tid];
            int dnew = s_new_Dp[tid];
            int64_t diff = (int64_t)(dnew * dnew - dold * dold);
            if (diff != 0) atomicAdd((unsigned long long*)&s_exact_delta_sq, (unsigned long long)diff);
        }
        __syncthreads();

        if (tid == 0) {
            int64_t exact_dcr = s_exact_delta_sq / 4;
            if (exact_dcr != (int64_t)s_pred_delta && d_stats) {
                atomicAdd(&d_stats[2], 1u);
            }
            // Re-check acceptance using EXACT delta_cr!
            float frac = (float)(step % cycle_len) / (float)cycle_len;
            float T = 0.0f;
            if (replica_T_mult > 0.0f && frac < 0.75f) {
                float u = frac / 0.75f;
                T = replica_T_mult * (T_start * powf(fmaxf(T_end / fmaxf(T_start, 1e-6f), 1e-4f), u));
            }
            if (step > (steps * 85) / 100) T = 0.0f;

            bool acc = false;
            if (exact_dcr <= 0) {
                acc = true;
            } else if (s_cur_cr + exact_dcr <= s_best_cr + replica_max_above) {
                if (T > 1e-5f) {
                    if (rand_f01(rng0) < expf(-(float)exact_dcr / T)) acc = true;
                } else if (s_ejection_left > 0 && exact_dcr <= 4) {
                    acc = true;
                }
            }
            if (acc) {
                s_accept_move = 1;
                s_cur_cr += exact_dcr;
                s_last_p = p;
                if (d_stats) atomicAdd(&d_stats[0], 1u);
                if (s_cur_cr < s_best_cr) {
                    s_best_cr = s_cur_cr;
                    s_ejection_left = 0;
                    if (d_stats) atomicAdd(&d_stats[1], 1u);
                }
            }
        }
        __syncthreads();

        // 9. Commit accepted move to shared D matrix and coordinates!
        if (s_accept_move) {
            for (int idx = tid; idx < P; idx += 256) {
                uint16_t pk = d_pair_qr[idx];
                int q = (int)(pk >> 8);
                int r = (int)(pk & 0xFF);
                if (q >= p) q++;
                if (r >= p) r++;
                int64_t qx = s_x[q], qy = s_y[q];
                int64_t rx = s_x[r], ry = s_y[r];
                int os = orient128_sign(qx, qy, rx, ry, px, py);
                int ns = orient128_sign(qx, qy, rx, ry, cx, cy);
                if (ns != os) {
                    int8_t dnew = (int8_t)((int)s_D[q][r] + (ns - os));
                    s_D[q][r] = dnew;
                    s_D[r][q] = (int8_t)(-dnew);
                }
            }
            if (tid < n && tid != p) {
                int8_t dnew = (int8_t)s_new_Dp[tid];
                s_D[p][tid] = dnew;
                s_D[tid][p] = (int8_t)(-dnew);
            }
            __syncthreads();
            if (tid == 0) {
                s_x[p] = cx;
                s_y[p] = cy;
            }
            __syncthreads();

            // Save global best if improved
            if (s_cur_cr == s_best_cr) {
                if (tid < n) {
                    d_best_x[off + tid] = s_x[tid];
                    d_best_y[off + tid] = s_y[tid];
                }
                if (tid == 0) d_best_cr[bid] = s_best_cr;
            }
            // If drifted too far above best, reset replica to its best state!
            if (s_cur_cr > s_best_cr + replica_max_above) {
                if (tid < n) {
                    s_x[tid] = d_best_x[off + tid];
                    s_y[tid] = d_best_y[off + tid];
                }
                __syncthreads();
                // Rebuild D matrix cleanly from best state
                for (int idx = tid; idx < total_pairs; idx += 256) {
                    int i = (int)((2 * n - 1 - sqrtf((float)((2 * n - 1) * (2 * n - 1) - 8 * idx))) * 0.5f);
                    while (i * (2 * n - 1 - i) / 2 > idx) i--;
                    while ((i + 1) * (2 * n - 2 - i) / 2 <= idx) i++;
                    int j = idx - i * (2 * n - 1 - i) / 2 + i + 1;
                    int64_t ix = s_x[i], iy = s_y[i];
                    int64_t jx = s_x[j], jy = s_y[j];
                    int dval = 0;
                    for (int k = 0; k < n; ++k) {
                        if (k == i || k == j) continue;
                        dval += orient128_sign(ix, iy, jx, jy, s_x[k], s_y[k]);
                    }
                    s_D[i][j] = (int8_t)dval;
                    s_D[j][i] = (int8_t)(-dval);
                }
                if (tid == 0) s_cur_cr = s_best_cr;
                __syncthreads();
            }
        }
    }

    // Write final state back
    if (tid < n) {
        d_x[off + tid] = s_x[tid];
        d_y[off + tid] = s_y[tid];
    }
    if (tid == 0) {
        d_cur_cr[bid] = s_cur_cr;
        d_best_cr[bid] = s_best_cr;
    }
}

// =========================================================================
// HOST EXACT UTILITIES & 12-CORE OPENMP TOPOLOGY SEEDERS
// =========================================================================

static int64_t host_exact_D_and_cr(int n, const int64_t* x, const int64_t* y, std::vector<int16_t>* D_out = nullptr) {
    if (D_out) D_out->assign(n * n, 0);
    int64_t sum_sq = 0;
    int coll = 0;
    #pragma omp parallel for schedule(dynamic, 4) reduction(+:sum_sq) reduction(|:coll)
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            int64_t ix = x[i], iy = y[i], jx = x[j], jy = y[j];
            int d = 0;
            for (int k = 0; k < n; ++k) {
                if (k == i || k == j) continue;
                int sg = orient128_sign(ix, iy, jx, jy, x[k], y[k]);
                if (sg == 0) coll = 1;
                d += sg;
            }
            if (D_out) {
                (*D_out)[i * n + j] = (int16_t)d;
                (*D_out)[j * n + i] = (int16_t)(-d);
            }
            sum_sq += (int64_t)d * (int64_t)d;
        }
    }
    if (coll) return -1;
    int64_t c3 = (int64_t)n * (n - 1) * (n - 2) / 6;
    return (sum_sq - 3 * c3) / 4;
}

// Exact O(n^2) delta when deleting point `del_i` from n-point set with precomputed D (n x n)
static int64_t host_cr_after_drop1(int n, const int64_t* x, const int64_t* y, const std::vector<int16_t>& D, int64_t base_cr, int del_i) {
    int64_t dsq = 0;
    for (int a = 0; a < n; ++a) {
        if (a == del_i) continue;
        // remove pair (a, del_i)
        int dap = D[a * n + del_i];
        dsq -= (int64_t)dap * dap;
        for (int b = a + 1; b < n; ++b) {
            if (b == del_i) continue;
            int sg = orient128_sign(x[a], y[a], x[b], y[b], x[del_i], y[del_i]);
            int dold = D[a * n + b];
            int dnew = dold - sg;
            dsq += (int64_t)(dnew * dnew - dold * dold);
        }
    }
    // Note: cr(n-1) = (sum_sq_new - 3*C(n-1, 3)) / 4
    // C(n, 3) - C(n-1, 3) = C(n-1, 2)
    int64_t dc3 = (int64_t)(n - 1) * (n - 2) / 2;
    return base_cr + (dsq + 3 * dc3) / 4;
}

// Exact O(n^2) crossing count when moving point `p` to `(nx, ny)` given precomputed D
static int64_t host_cr_after_move1(
    int n, const int64_t* x, const int64_t* y, const std::vector<int16_t>& D,
    int64_t base_cr, int p, int64_t nx, int64_t ny
) {
    int new_Dp[128];
    for (int j = 0; j < n; ++j) new_Dp[j] = 0;
    int64_t dsq = 0;
    int64_t px = x[p], py = y[p];
    for (int q = 0; q < n; ++q) {
        if (q == p) continue;
        int64_t qx = x[q], qy = y[q];
        for (int r = q + 1; r < n; ++r) {
            if (r == p) continue;
            int64_t rx = x[r], ry = y[r];
            int ns = orient128_sign(qx, qy, rx, ry, nx, ny);
            if (ns == 0) return -1;
            int os = orient128_sign(qx, qy, rx, ry, px, py);
            if (ns != os) {
                int dold = D[q * n + r];
                int dnew = dold + (ns - os);
                dsq += (int64_t)(dnew * dnew - dold * dold);
            }
            new_Dp[q] += ns;
            new_Dp[r] -= ns;
        }
    }
    for (int j = 0; j < n; ++j) {
        if (j == p) continue;
        int dold = D[p * n + j];
        int dnew = new_Dp[j];
        dsq += (int64_t)(dnew * dnew - dold * dold);
    }
    return base_cr + dsq / 4;
}

// Exact O(n^2) crossing count when inserting `(nx, ny)` into an m-point set (m = n-1)
static int64_t host_cr_after_insert1(
    int m, const int64_t* x, const int64_t* y, const std::vector<int16_t>& D,
    int64_t base_cr, int64_t nx, int64_t ny
) {
    int new_Dp[128];
    for (int j = 0; j < m; ++j) new_Dp[j] = 0;
    int64_t dsq = 0;
    for (int q = 0; q < m; ++q) {
        int64_t qx = x[q], qy = y[q];
        for (int r = q + 1; r < m; ++r) {
            int64_t rx = x[r], ry = y[r];
            int ns = orient128_sign(qx, qy, rx, ry, nx, ny);
            if (ns == 0) return -1;
            int dold = D[q * m + r];
            int dnew = dold + ns;
            dsq += (int64_t)(dnew * dnew - dold * dold);
            new_Dp[q] += ns;
            new_Dp[r] -= ns;
        }
    }
    for (int j = 0; j < m; ++j) {
        dsq += (int64_t)new_Dp[j] * new_Dp[j];
    }
    // C(m+1, 3) - C(m, 3) = C(m, 2)
    int64_t dc3 = (int64_t)m * (m - 1) / 2;
    return base_cr + (dsq - 3 * dc3) / 4;
}

extern "C" {

int64_t rcn_exact_count_o3(int n, const int64_t* x, const int64_t* y) {
    return host_exact_D_and_cr(n, x, y, nullptr);
}

int64_t rcn_exact_count_o4(int n, const int64_t* x, const int64_t* y) {
    // Independent O(n^4) triangle containment verification
    int coll = 0;
    int64_t inside = 0;
    #pragma omp parallel for schedule(dynamic, 2) reduction(+:inside) reduction(|:coll)
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            for (int k = j + 1; k < n; ++k) {
                int s0 = orient128_sign(x[i], y[i], x[j], y[j], x[k], y[k]);
                if (s0 == 0) { coll = 1; continue; }
                int a = i, b = (s0 > 0) ? j : k, c = (s0 > 0) ? k : j;
                int64_t ax = x[a], ay = y[a], bx = x[b], by = y[b], cx = x[c], cy = y[c];
                for (int s = 0; s < n; ++s) {
                    if (s == a || s == b || s == c) continue;
                    if (orient128_sign(ax, ay, bx, by, x[s], y[s]) > 0 &&
                        orient128_sign(bx, by, cx, cy, x[s], y[s]) > 0 &&
                        orient128_sign(cx, cy, ax, ay, x[s], y[s]) > 0) {
                        inside++;
                    }
                }
            }
        }
    }
    if (coll) return -1;
    int64_t c4 = (int64_t)n * (n - 1) * (n - 2) * (n - 3) / 24;
    return c4 - inside;
}

// Exhaustive CROSS-FILAMENT 1-point RELOCATE scoring:
// Enforces long-range jump dist(i, j) >= min_dist_frac * diameter AND diversity per source point i!
int rcn_gen_cross_relocate1_seeds(
    int n, const int64_t* x, const int64_t* y, int K, double min_dist_frac, int max_per_src,
    int64_t* out_x, int64_t* out_y, int64_t* out_cr
) {
    std::vector<int16_t> D;
    int64_t base_cr = host_exact_D_and_cr(n, x, y, &D);
    if (base_cr < 0) return 0;

    std::vector<double> nn_dist(n, 1e18);
    std::vector<double> all_dists;
    all_dists.reserve(n * (n - 1) / 2);
    for (int j = 0; j < n; ++j) {
        for (int k = 0; k < n; ++k) {
            if (j == k) continue;
            double dx = (double)(x[k] - x[j]);
            double dy = (double)(y[k] - y[j]);
            double d = sqrt(dx * dx + dy * dy);
            if (d < nn_dist[j]) nn_dist[j] = d;
            if (j < k) all_dists.push_back(d);
        }
    }
    std::nth_element(all_dists.begin(), all_dists.begin() + all_dists.size() / 2, all_dists.end());
    double med_dist = std::max(1.0, all_dists[all_dists.size() / 2]);
    double min_jump = min_dist_frac * med_dist;

    struct Cand { int64_t cr; int i, j; int64_t nx, ny; };
    std::vector<Cand> all_cands(n * n, {(1LL << 60), 0, 0, 0, 0});

    static const double angs[8] = {0.0, 0.78539816, 1.57079633, 2.35619449, 3.14159265, 3.92699082, 4.71238898, 5.49778714};

    #pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            if (i == j) continue;
            double jdx = (double)(x[j] - x[i]), jdy = (double)(y[j] - y[i]);
            if (sqrt(jdx * jdx + jdy * jdy) < min_jump) continue;
            double rad1 = std::max(10.0, nn_dist[j] * 0.02);
            double rad2 = std::max(50.0, nn_dist[j] * 0.15);
            int64_t best_c = (1LL << 60);
            int64_t bnx = 0, bny = 0;
            for (int r_idx = 0; r_idx < 2; ++r_idx) {
                double rad = (r_idx == 0) ? rad1 : rad2;
                for (int a = 0; a < 8; ++a) {
                    int64_t nx = x[j] + (int64_t)llround(rad * cos(angs[a]));
                    int64_t ny = y[j] + (int64_t)llround(rad * sin(angs[a]));
                    if (llabs(nx) > COORD_LIMIT || llabs(ny) > COORD_LIMIT) continue;
                    int64_t cr = host_cr_after_move1(n, x, y, D, base_cr, i, nx, ny);
                    if (cr >= 0 && cr < best_c) {
                        best_c = cr; bnx = nx; bny = ny;
                    }
                }
            }
            all_cands[i * n + j] = {best_c, i, j, bnx, bny};
        }
    }

    std::sort(all_cands.begin(), all_cands.end(), [](const Cand& a, const Cand& b) {
        return a.cr < b.cr;
    });

    std::vector<int> src_cnt(n, 0);
    int count = 0;
    for (const auto& c : all_cands) {
        if (count >= K || c.cr >= (1LL << 59)) break;
        if (max_per_src > 0 && src_cnt[c.i] >= max_per_src) continue;
        src_cnt[c.i]++;
        memcpy(out_x + count * n, x, n * sizeof(int64_t));
        memcpy(out_y + count * n, y, n * sizeof(int64_t));
        out_x[count * n + c.i] = c.nx;
        out_y[count * n + c.i] = c.ny;
        out_cr[count] = c.cr;
        count++;
    }
    return count;
}

// Exhaustive 1-point RELOCATE scoring (unrestricted):
int rcn_gen_relocate1_seeds(
    int n, const int64_t* x, const int64_t* y, int K,
    int64_t* out_x, int64_t* out_y, int64_t* out_cr
) {
    std::vector<int16_t> D;
    int64_t base_cr = host_exact_D_and_cr(n, x, y, &D);
    if (base_cr < 0) return 0;

    // Estimate local nearest-neighbor scale for each point j
    std::vector<double> nn_dist(n, 1e18);
    for (int j = 0; j < n; ++j) {
        for (int k = 0; k < n; ++k) {
            if (j == k) continue;
            double dx = (double)(x[k] - x[j]);
            double dy = (double)(y[k] - y[j]);
            double d = sqrt(dx * dx + dy * dy);
            if (d < nn_dist[j]) nn_dist[j] = d;
        }
    }

    struct Cand { int64_t cr; int i, j; int64_t nx, ny; };
    std::vector<Cand> all_cands;
    all_cands.resize(n * n);
    for (auto &c : all_cands) c.cr = (1LL << 60);

    static const double angs[8] = {0.0, 0.78539816, 1.57079633, 2.35619449, 3.14159265, 3.92699082, 4.71238898, 5.49778714};

    #pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            if (i == j) continue;
            double rad = std::max(10.0, nn_dist[j] * 0.02);
            int64_t best_c = (1LL << 60);
            int64_t bnx = 0, bny = 0;
            for (int a = 0; a < 8; ++a) {
                int64_t nx = x[j] + (int64_t)llround(rad * cos(angs[a]));
                int64_t ny = y[j] + (int64_t)llround(rad * sin(angs[a]));
                if (llabs(nx) > COORD_LIMIT || llabs(ny) > COORD_LIMIT) continue;
                int64_t cr = host_cr_after_move1(n, x, y, D, base_cr, i, nx, ny);
                if (cr >= 0 && cr < best_c) {
                    best_c = cr; bnx = nx; bny = ny;
                }
            }
            // Also try midpoint between j and its nearest neighbor!
            all_cands[i * n + j] = {best_c, i, j, bnx, bny};
        }
    }

    std::sort(all_cands.begin(), all_cands.end(), [](const Cand& a, const Cand& b) {
        return a.cr < b.cr;
    });

    int count = 0;
    for (const auto& c : all_cands) {
        if (count >= K || c.cr >= (1LL << 59)) break;
        memcpy(out_x + count * n, x, n * sizeof(int64_t));
        memcpy(out_y + count * n, y, n * sizeof(int64_t));
        out_x[count * n + c.i] = c.nx;
        out_y[count * n + c.i] = c.ny;
        out_cr[count] = c.cr;
        count++;
    }
    return count;
}

// Top 2-point simultaneous CROSS-FILAMENT RELOCATE seeds
int rcn_gen_relocate2_seeds(
    int n, const int64_t* x, const int64_t* y, int K,
    int64_t* out_x, int64_t* out_y, int64_t* out_cr
) {
    int top1 = std::min(32, n);
    std::vector<int64_t> x1(top1 * n), y1(top1 * n), cr1(top1);
    int got1 = rcn_gen_cross_relocate1_seeds(n, x, y, top1, 0.20, 2, x1.data(), y1.data(), cr1.data());
    if (got1 < 2) got1 = rcn_gen_relocate1_seeds(n, x, y, top1, x1.data(), y1.data(), cr1.data());
    if (got1 < 2) return 0;

    // Extract moved indices and new coords
    struct Move1 { int i; int64_t nx, ny; };
    std::vector<Move1> m1(got1);
    for (int t = 0; t < got1; ++t) {
        int mi = 0;
        for (int k = 0; k < n; ++k) {
            if (x1[t * n + k] != x[k] || y1[t * n + k] != y[k]) { mi = k; break; }
        }
        m1[t] = {mi, x1[t * n + mi], y1[t * n + mi]};
    }

    struct Cand2 { int64_t cr; int a, b; };
    std::vector<Cand2> pairs;
    for (int a = 0; a < got1; ++a) {
        for (int b = a + 1; b < got1; ++b) {
            if (m1[a].i == m1[b].i) continue;
            pairs.push_back({(1LL << 60), a, b});
        }
    }

    #pragma omp parallel for schedule(dynamic, 4)
    for (int idx = 0; idx < (int)pairs.size(); ++idx) {
        int a = pairs[idx].a, b = pairs[idx].b;
        std::vector<int64_t> tx(x, x + n), ty(y, y + n);
        tx[m1[a].i] = m1[a].nx; ty[m1[a].i] = m1[a].ny;
        tx[m1[b].i] = m1[b].nx; ty[m1[b].i] = m1[b].ny;
        // Exact O(n^3) check is very fast (0.1ms per thread, ~300 pairs total -> < 5ms on 12 cores!)
        int64_t sum_sq = 0;
        int coll = 0;
        for (int i = 0; i < n && !coll; ++i) {
            for (int j = i + 1; j < n && !coll; ++j) {
                int d = 0;
                for (int k = 0; k < n; ++k) {
                    if (k == i || k == j) continue;
                    int sg = orient128_sign(tx[i], ty[i], tx[j], ty[j], tx[k], ty[k]);
                    if (sg == 0) { coll = 1; break; }
                    d += sg;
                }
                sum_sq += (int64_t)d * d;
            }
        }
        if (!coll) {
            int64_t c3 = (int64_t)n * (n - 1) * (n - 2) / 6;
            pairs[idx].cr = (sum_sq - 3 * c3) / 4;
        }
    }

    std::sort(pairs.begin(), pairs.end(), [](const Cand2& u, const Cand2& v) { return u.cr < v.cr; });
    int count = 0;
    for (const auto& pr : pairs) {
        if (count >= K || pr.cr >= (1LL << 59)) break;
        memcpy(out_x + count * n, x, n * sizeof(int64_t));
        memcpy(out_y + count * n, y, n * sizeof(int64_t));
        out_x[count * n + m1[pr.a].i] = m1[pr.a].nx;
        out_y[count * n + m1[pr.a].i] = m1[pr.a].ny;
        out_x[count * n + m1[pr.b].i] = m1[pr.b].nx;
        out_y[count * n + m1[pr.b].i] = m1[pr.b].ny;
        out_cr[count] = pr.cr;
        count++;
    }
    return count;
}

// DROP1: delete 1 point from an (n+1)-point set -> top K n-point sets
int rcn_gen_drop1_seeds(
    int n_src, const int64_t* x, const int64_t* y, int K,
    int64_t* out_x, int64_t* out_y, int64_t* out_cr
) {
    int n = n_src - 1;
    std::vector<int16_t> D;
    int64_t base_cr = host_exact_D_and_cr(n_src, x, y, &D);
    if (base_cr < 0) return 0;

    std::vector<std::pair<int64_t, int>> res(n_src);
    #pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < n_src; ++i) {
        res[i] = {host_cr_after_drop1(n_src, x, y, D, base_cr, i), i};
    }
    std::sort(res.begin(), res.end());

    int count = std::min(K, n_src);
    for (int c = 0; c < count; ++c) {
        int del = res[c].second;
        int w = 0;
        for (int i = 0; i < n_src; ++i) {
            if (i == del) continue;
            out_x[c * n + w] = x[i];
            out_y[c * n + w] = y[i];
            w++;
        }
        out_cr[c] = res[c].first;
    }
    return count;
}

// SPLIT1: split 1 point in an (n-1)-point set into 2 -> top K n-point sets
int rcn_gen_split1_seeds(
    int n_src, const int64_t* x, const int64_t* y, int K,
    int64_t* out_x, int64_t* out_y, int64_t* out_cr
) {
    int n = n_src + 1;
    std::vector<int16_t> D;
    int64_t base_cr = host_exact_D_and_cr(n_src, x, y, &D);
    if (base_cr < 0) return 0;

    std::vector<double> nn_dist(n_src, 1e18);
    for (int j = 0; j < n_src; ++j) {
        for (int k = 0; k < n_src; ++k) {
            if (j == k) continue;
            double dx = (double)(x[k] - x[j]), dy = (double)(y[k] - y[j]);
            double d = sqrt(dx * dx + dy * dy);
            if (d < nn_dist[j]) nn_dist[j] = d;
        }
    }

    static const double angs[8] = {0.0, 0.78539816, 1.57079633, 2.35619449, 3.14159265, 3.92699082, 4.71238898, 5.49778714};
    struct SCand { int64_t cr; int64_t nx, ny; };
    std::vector<SCand> res(n_src, {(1LL << 60), 0, 0});

    #pragma omp parallel for schedule(dynamic, 1)
    for (int j = 0; j < n_src; ++j) {
        double rad = std::max(10.0, nn_dist[j] * 0.02);
        int64_t best_c = (1LL << 60), bnx = 0, bny = 0;
        for (int a = 0; a < 8; ++a) {
            int64_t nx = x[j] + (int64_t)llround(rad * cos(angs[a]));
            int64_t ny = y[j] + (int64_t)llround(rad * sin(angs[a]));
            if (llabs(nx) > COORD_LIMIT || llabs(ny) > COORD_LIMIT) continue;
            int64_t cr = host_cr_after_insert1(n_src, x, y, D, base_cr, nx, ny);
            if (cr >= 0 && cr < best_c) {
                best_c = cr; bnx = nx; bny = ny;
            }
        }
        res[j] = {best_c, bnx, bny};
    }

    std::sort(res.begin(), res.end(), [](const SCand& a, const SCand& b) { return a.cr < b.cr; });
    int count = 0;
    for (const auto& c : res) {
        if (count >= K || c.cr >= (1LL << 59)) break;
        memcpy(out_x + count * n, x, n_src * sizeof(int64_t));
        memcpy(out_y + count * n, y, n_src * sizeof(int64_t));
        out_x[count * n + n_src] = c.nx;
        out_y[count * n + n_src] = c.ny;
        out_cr[count] = c.cr;
        count++;
    }
    return count;
}

int rcn_run_gpu(
    int n,
    int num_blocks,
    int steps,
    float T_start,
    float T_end,
    int sa_cycles,
    int max_above_best,
    uint64_t base_seed,
    int64_t* h_x,       // [num_blocks * n] in/out
    int64_t* h_y,       // [num_blocks * n] in/out
    int64_t* h_cur_cr,  // [num_blocks] out
    int64_t* h_best_cr, // [num_blocks] out
    int64_t* h_best_x,  // [num_blocks * n] out
    int64_t* h_best_y,  // [num_blocks * n] out
    uint32_t* h_stats   // [4] out
) {
    if (n < 5 || n > 100) return -1;
    int P = (n - 1) * (n - 2) / 2;
    std::vector<uint16_t> pair_qr(P);
    int idx = 0;
    for (int q = 0; q < n - 1; ++q) {
        for (int r = q + 1; r < n - 1; ++r) {
            pair_qr[idx++] = (uint16_t)((q << 8) | r);
        }
    }

    uint16_t* d_pair_qr = nullptr;
    int64_t *d_x = nullptr, *d_y = nullptr, *d_bx = nullptr, *d_by = nullptr;
    int64_t *d_ccr = nullptr, *d_bcr = nullptr;
    uint32_t* d_stats = nullptr;

    size_t coord_bytes = (size_t)num_blocks * n * sizeof(int64_t);
    size_t blk_bytes = (size_t)num_blocks * sizeof(int64_t);

    cudaError_t err;
    #define CUDA_CHECK(call) do { err = (call); if (err != cudaSuccess) { fprintf(stderr, "CUDA err %d: %s\n", (int)err, cudaGetErrorString(err)); return (int)err; } } while(0)

    CUDA_CHECK(cudaMalloc(&d_pair_qr, P * sizeof(uint16_t)));
    CUDA_CHECK(cudaMalloc(&d_x, coord_bytes));
    CUDA_CHECK(cudaMalloc(&d_y, coord_bytes));
    CUDA_CHECK(cudaMalloc(&d_bx, coord_bytes));
    CUDA_CHECK(cudaMalloc(&d_by, coord_bytes));
    CUDA_CHECK(cudaMalloc(&d_ccr, blk_bytes));
    CUDA_CHECK(cudaMalloc(&d_bcr, blk_bytes));
    CUDA_CHECK(cudaMalloc(&d_stats, 4 * sizeof(uint32_t)));

    CUDA_CHECK(cudaMemcpy(d_pair_qr, pair_qr.data(), P * sizeof(uint16_t), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_x, h_x, coord_bytes, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_y, h_y, coord_bytes, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemset(d_stats, 0, 4 * sizeof(uint32_t)));

    if (n <= 64) {
        rcn_linesweep_kernel<64, 8><<<num_blocks, 256>>>(
            n, P, d_pair_qr, d_x, d_y, d_ccr, d_bcr, d_bx, d_by,
            steps, T_start, T_end, sa_cycles, max_above_best, base_seed, d_stats
        );
    } else if (n <= 82) {
        rcn_linesweep_kernel<84, 13><<<num_blocks, 256>>>(
            n, P, d_pair_qr, d_x, d_y, d_ccr, d_bcr, d_bx, d_by,
            steps, T_start, T_end, sa_cycles, max_above_best, base_seed, d_stats
        );
    } else {
        rcn_linesweep_kernel<104, 19><<<num_blocks, 256>>>(
            n, P, d_pair_qr, d_x, d_y, d_ccr, d_bcr, d_bx, d_by,
            steps, T_start, T_end, sa_cycles, max_above_best, base_seed, d_stats
        );
    }

    CUDA_CHECK(cudaGetLastError());
    CUDA_CHECK(cudaDeviceSynchronize());

    CUDA_CHECK(cudaMemcpy(h_x, d_x, coord_bytes, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_y, d_y, coord_bytes, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_cur_cr, d_ccr, blk_bytes, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_best_cr, d_bcr, blk_bytes, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_best_x, d_bx, coord_bytes, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_best_y, d_by, coord_bytes, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_stats, d_stats, 4 * sizeof(uint32_t), cudaMemcpyDeviceToHost));

    cudaFree(d_pair_qr);
    cudaFree(d_x); cudaFree(d_y);
    cudaFree(d_bx); cudaFree(d_by);
    cudaFree(d_ccr); cudaFree(d_bcr);
    cudaFree(d_stats);
    return 0;
}

} // extern "C"
