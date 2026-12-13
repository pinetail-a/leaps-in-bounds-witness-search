#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr int NU = 20;
constexpr int NV = 25;
constexpr int NW = 20;
constexpr int VARS_PER_TRIPLE = NU + NV + NW; // 65
constexpr int M_TENSOR = NU * NV * NW;        // 10000

struct SchemeF2 {
    int rank = 0;
    std::vector<std::array<uint8_t, NU>> U;
    std::vector<std::array<uint8_t, NV>> V;
    std::vector<std::array<uint8_t, NW>> W;
};

inline int expected_T(int a, int b, int c) {
    int i = a / 5, j = a % 5;
    int j2 = b / 5, k = b % 5;
    int k2 = c / 4, i2 = c % 4;
    return (i == i2 && j == j2 && k == k2) ? 1 : 0;
}

SchemeF2 load_f2(const std::string& path) {
    std::ifstream ifs(path);
    SchemeF2 s;
    std::string line;
    while (std::getline(ifs, line)) {
        if (line.empty()) continue;
        std::replace(line.begin(), line.end(), ';', ' ');
        std::istringstream iss(line);
        std::array<uint8_t, NU> u{};
        std::array<uint8_t, NV> v{};
        std::array<uint8_t, NW> w{};
        for (int i = 0; i < NU; ++i) { int x; iss >> x; u[i] = static_cast<uint8_t>(x & 1); }
        for (int i = 0; i < NV; ++i) { int x; iss >> x; v[i] = static_cast<uint8_t>(x & 1); }
        for (int i = 0; i < NW; ++i) { int x; iss >> x; w[i] = static_cast<uint8_t>(x & 1); }
        if (!iss) continue;
        s.U.push_back(u);
        s.V.push_back(v);
        s.W.push_back(w);
    }
    s.rank = static_cast<int>(s.U.size());
    return s;
}

void compute_residual_u64(int r,
                          const std::vector<std::array<uint64_t, NU>>& U,
                          const std::vector<std::array<uint64_t, NV>>& V,
                          const std::vector<std::array<uint64_t, NW>>& W,
                          std::vector<uint64_t>& res_out) {
    res_out.assign(M_TENSOR, 0ULL);
    for (int l = 0; l < r; ++l) {
        for (int a = 0; a < NU; ++a) {
            uint64_t ua = U[l][a];
            if (!ua) continue;
            for (int b = 0; b < NV; ++b) {
                uint64_t uavb = ua * V[l][b];
                if (!uavb) continue;
                uint64_t* row = &res_out[(a * NV + b) * NW];
                for (int c = 0; c < NW; ++c) {
                    row[c] += uavb * W[l][c];
                }
            }
        }
    }
    for (int a = 0; a < NU; ++a) {
        for (int b = 0; b < NV; ++b) {
            for (int c = 0; c < NW; ++c) {
                int idx = (a * NV + b) * NW + c;
                res_out[idx] = static_cast<uint64_t>(expected_T(a, b, c)) - res_out[idx];
            }
        }
    }
}

struct ElimOp {
    uint16_t target_m;
    uint16_t src_m;
};

struct JacobianF2 {
    int N = 0;
    int W_words = 0;
    std::vector<uint8_t> basis_exists;
    std::vector<uint16_t> basis_src_m;
    std::vector<uint64_t> basis_rows;
    std::vector<ElimOp> ops;
    std::vector<uint16_t> zero_rows;
    std::vector<int> pivot_cols;

    void build(const SchemeF2& s) {
        int r = s.rank;
        N = VARS_PER_TRIPLE * r;
        W_words = (N + 63) / 64;

        struct SparseRow {
            uint16_t m;
            std::vector<uint16_t> cols;
        };
        std::vector<SparseRow> srows(M_TENSOR);
        for (int a = 0; a < NU; ++a) {
            for (int b = 0; b < NV; ++b) {
                for (int c = 0; c < NW; ++c) {
                    uint16_t m = static_cast<uint16_t>((a * NV + b) * NW + c);
                    srows[m].m = m;
                    auto& cols = srows[m].cols;
                    for (int l = 0; l < r; ++l) {
                        uint8_t u = s.U[l][a], v = s.V[l][b], w = s.W[l][c];
                        int base = l * VARS_PER_TRIPLE;
                        if (v & w) cols.push_back(static_cast<uint16_t>(base + a));
                        if (u & w) cols.push_back(static_cast<uint16_t>(base + NU + b));
                        if (u & v) cols.push_back(static_cast<uint16_t>(base + NU + NV + c));
                    }
                }
            }
        }
        std::sort(srows.begin(), srows.end(), [](const SparseRow& x, const SparseRow& y) {
            return x.cols.size() < y.cols.size();
        });

        basis_exists.assign(N, 0);
        basis_src_m.assign(N, 0);
        basis_rows.assign(static_cast<size_t>(N) * W_words, 0ULL);
        ops.clear();
        zero_rows.clear();
        pivot_cols.clear();

        std::vector<uint64_t> cur(W_words);
        for (const auto& sr : srows) {
            std::fill(cur.begin(), cur.end(), 0ULL);
            for (uint16_t col : sr.cols) {
                cur[col >> 6] |= (1ULL << (col & 63));
            }
            int first_w = 0;
            while (true) {
                while (first_w < W_words && cur[first_w] == 0ULL) ++first_w;
                if (first_w >= W_words) {
                    zero_rows.push_back(sr.m);
                    break;
                }
                int col = (first_w << 6) + __builtin_ctzll(cur[first_w]);
                if (basis_exists[col]) {
                    const uint64_t* brow = &basis_rows[static_cast<size_t>(col) * W_words];
                    for (int w = first_w; w < W_words; ++w) cur[w] ^= brow[w];
                    ops.push_back({sr.m, basis_src_m[col]});
                } else {
                    basis_exists[col] = 1;
                    basis_src_m[col] = sr.m;
                    uint64_t* brow = &basis_rows[static_cast<size_t>(col) * W_words];
                    std::copy(cur.begin(), cur.end(), brow);
                    pivot_cols.push_back(col);
                    break;
                }
            }
        }
        std::sort(pivot_cols.begin(), pivot_cols.end());
    }

    bool solve(const std::vector<uint8_t>& rhs_in, std::vector<uint8_t>& delta_out,
               std::mt19937_64* rng_free = nullptr) const {
        std::vector<uint8_t> r = rhs_in;
        for (const auto& op : ops) {
            r[op.target_m] ^= r[op.src_m];
        }
        for (uint16_t zm : zero_rows) {
            if (r[zm] != 0) return false;
        }
        delta_out.assign(N, 0);
        if (rng_free) {
            for (int col = 0; col < N; ++col) {
                if (!basis_exists[col]) delta_out[col] = static_cast<uint8_t>((*rng_free)() & 1);
            }
        }
        for (int idx = static_cast<int>(pivot_cols.size()) - 1; idx >= 0; --idx) {
            int col = pivot_cols[idx];
            uint8_t val = r[basis_src_m[col]];
            const uint64_t* brow = &basis_rows[static_cast<size_t>(col) * W_words];
            int start_w = col >> 6;
            uint64_t first_mask = brow[start_w] & (~0ULL << (col & 63)) & ~(1ULL << (col & 63));
            auto dot_word = [&](int w, uint64_t m) -> uint8_t {
                uint8_t p = 0;
                while (m) {
                    int b = __builtin_ctzll(m);
                    m &= m - 1;
                    p ^= delta_out[(w << 6) + b];
                }
                return p;
            };
            val ^= dot_word(start_w, first_mask);
            for (int w = start_w + 1; w < W_words; ++w) {
                if (brow[w]) val ^= dot_word(w, brow[w]);
            }
            delta_out[col] = val & 1;
        }
        return true;
    }
};

bool reconstruct_rational(uint64_t x, int64_t& num_out, int64_t& den_out) {
    if (x == 0) { num_out = 0; den_out = 1; return true; }
    int64_t sx = static_cast<int64_t>(x);
    if (sx >= -(1LL << 28) && sx <= (1LL << 28)) {
        num_out = sx;
        den_out = 1;
        return true;
    }
    __int128 r0 = static_cast<__int128>(1) << 64;
    __int128 r1 = static_cast<__int128>(x);
    __int128 t0 = 0, t1 = 1;
    const __int128 B = static_cast<__int128>(1) << 28;
    while (r1 > B) {
        __int128 q = r0 / r1;
        __int128 r2 = r0 - q * r1;
        __int128 t2 = t0 - q * t1;
        r0 = r1; r1 = r2;
        t0 = t1; t1 = t2;
    }
    if (t1 < 0) { r1 = -r1; t1 = -t1; }
    if (t1 <= 0 || t1 > B) return false;
    __int128 g = std::gcd(static_cast<int64_t>(r1 < 0 ? -r1 : r1), static_cast<int64_t>(t1));
    num_out = static_cast<int64_t>(r1 / g);
    den_out = static_cast<int64_t>(t1 / g);
    uint64_t lhs = static_cast<uint64_t>(den_out) * x;
    uint64_t rhs = static_cast<uint64_t>(num_out);
    return lhs == rhs;
}

bool save_rational_scheme(const std::string& path, int r,
                          const std::vector<std::array<uint64_t, NU>>& U,
                          const std::vector<std::array<uint64_t, NV>>& V,
                          const std::vector<std::array<uint64_t, NW>>& W) {
    std::ostringstream oss;
    auto emit_val = [&](uint64_t v) -> bool {
        int64_t p, q;
        if (!reconstruct_rational(v, p, q)) return false;
        if (q == 1) oss << p;
        else oss << p << "/" << q;
        return true;
    };
    for (int l = 0; l < r; ++l) {
        for (int a = 0; a < NU; ++a) {
            if (a) oss << " ";
            if (!emit_val(U[l][a])) return false;
        }
        oss << " ; ";
        for (int b = 0; b < NV; ++b) {
            if (b) oss << " ";
            if (!emit_val(V[l][b])) return false;
        }
        oss << " ; ";
        for (int c = 0; c < NW; ++c) {
            if (c) oss << " ";
            if (!emit_val(W[l][c])) return false;
        }
        oss << "\n";
    }
    std::ofstream ofs(path);
    ofs << oss.str();
    return true;
}

bool try_lift_candidate(const std::string& f2_path, const std::string& out_path, int& best_k_out) {
    SchemeF2 s0 = load_f2(f2_path);
    int r = s0.rank;
    best_k_out = 0;
    if (r == 0) return false;

    JacobianF2 jac;
    jac.build(s0);

    std::vector<uint64_t> res_u64;
    std::vector<uint8_t> rhs_bit(M_TENSOR);
    std::vector<uint8_t> delta;

    for (int attempt = 0; attempt < 16; ++attempt) {
        std::mt19937_64 rng(0xabcdef1234567890ULL ^ (static_cast<uint64_t>(attempt) * 0x9e3779b97f4a7c15ULL));
        std::vector<std::array<uint64_t, NU>> U(r);
        std::vector<std::array<uint64_t, NV>> V(r);
        std::vector<std::array<uint64_t, NW>> W(r);
        for (int l = 0; l < r; ++l) {
            for (int a = 0; a < NU; ++a) U[l][a] = s0.U[l][a];
            for (int b = 0; b < NV; ++b) V[l][b] = s0.V[l][b];
            for (int c = 0; c < NW; ++c) W[l][c] = s0.W[l][c];
        }

        bool ok = true;
        for (int k = 1; k <= 63; ++k) {
            compute_residual_u64(r, U, V, W, res_u64);
            bool all_zero = true;
            for (int m = 0; m < M_TENSOR; ++m) {
                if (res_u64[m] != 0) all_zero = false;
                rhs_bit[m] = static_cast<uint8_t>((res_u64[m] >> k) & 1ULL);
            }
            if (all_zero) {
                best_k_out = 64;
                return save_rational_scheme(out_path, r, U, V, W);
            }
            std::mt19937_64* prng = (attempt == 0) ? nullptr : &rng;
            if (!jac.solve(rhs_bit, delta, prng)) {
                best_k_out = std::max(best_k_out, k);
                ok = false;
                break;
            }
            best_k_out = std::max(best_k_out, k);
            uint64_t bit = 1ULL << k;
            for (int l = 0; l < r; ++l) {
                int base = l * VARS_PER_TRIPLE;
                for (int a = 0; a < NU; ++a) if (delta[base + a]) U[l][a] |= bit;
                for (int b = 0; b < NV; ++b) if (delta[base + NU + b]) V[l][b] |= bit;
                for (int c = 0; c < NW; ++c) if (delta[base + NU + NV + c]) W[l][c] |= bit;
            }
            if (k == 1 && !prng) {
                // Keep attempt 0 deterministic, subsequent attempts randomize
            }
        }
        if (ok) {
            compute_residual_u64(r, U, V, W, res_u64);
            bool mod64_zero = true;
            for (int m = 0; m < M_TENSOR; ++m) {
                if (res_u64[m] != 0) { mod64_zero = false; break; }
            }
            if (mod64_zero && save_rational_scheme(out_path, r, U, V, W)) {
                best_k_out = 64;
                return true;
            }
        }
        // If k=1 itself failed deterministically, randomizing free vars won't change k=1 consistency!
        if (best_k_out <= 1) break;
    }
    return false;
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: hensel_lift <f2_dir_or_file> <out_dir>\n";
        return 2;
    }
    std::string in_path = argv[1];
    std::string out_dir = argv[2];
    std::filesystem::create_directories(out_dir);

    std::vector<std::string> files;
    if (std::filesystem::is_directory(in_path)) {
        for (const auto& entry : std::filesystem::directory_iterator(in_path)) {
            if (entry.is_regular_file() && entry.path().extension() == ".txt") {
                std::string fn = entry.path().filename().string();
                if (fn.rfind("f2_r", 0) == 0 || fn.rfind("best_r", 0) == 0) {
                    files.push_back(entry.path().string());
                }
            }
        }
        std::sort(files.begin(), files.end());
    } else {
        files.push_back(in_path);
    }
    std::cout << "Testing " << files.size() << " F2 candidates for <4,5,5> Hensel lifting...\n";

    std::atomic<int> lifted_count{0};
    std::array<std::atomic<int>, 66> k_hist{};
    #pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < static_cast<int>(files.size()); ++i) {
        std::filesystem::path p(files[i]);
        std::string out_file = out_dir + "/lifted_" + p.filename().string();
        int best_k = 0;
        if (try_lift_candidate(files[i], out_file, best_k)) {
            ++lifted_count;
            k_hist[64].fetch_add(1, std::memory_order_relaxed);
            #pragma omp critical
            {
                std::cout << "SUCCESS LIFTED: " << files[i] << " -> " << out_file << std::endl;
            }
        } else {
            k_hist[std::clamp(best_k, 0, 63)].fetch_add(1, std::memory_order_relaxed);
        }
    }
    std::cout << "Done Hensel lifting. Lifted " << lifted_count.load() << " / " << files.size() << " candidates.\n";
    std::cout << "Max k reached histogram:\n";
    for (int k = 0; k <= 64; ++k) {
        int c = k_hist[k].load();
        if (c > 0) std::cout << "  k=" << k << ": " << c << "\n";
    }
    return 0;
}
