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
constexpr uint64_t MOD3_38 = 1350851717672992089ULL; // 3^38

struct SchemeF3 {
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

SchemeF3 load_f3(const std::string& path) {
    std::ifstream ifs(path);
    SchemeF3 s;
    std::string line;
    auto to_trit = [](int x) -> uint8_t { return static_cast<uint8_t>(((x % 3) + 3) % 3); };
    while (std::getline(ifs, line)) {
        if (line.empty()) continue;
        std::replace(line.begin(), line.end(), ';', ' ');
        std::istringstream iss(line);
        std::array<uint8_t, NU> u{};
        std::array<uint8_t, NV> v{};
        std::array<uint8_t, NW> w{};
        for (int i = 0; i < NU; ++i) { int x; iss >> x; u[i] = to_trit(x); }
        for (int i = 0; i < NV; ++i) { int x; iss >> x; v[i] = to_trit(x); }
        for (int i = 0; i < NW; ++i) { int x; iss >> x; w[i] = to_trit(x); }
        if (!iss) continue;
        s.U.push_back(u);
        s.V.push_back(v);
        s.W.push_back(w);
    }
    s.rank = static_cast<int>(s.U.size());
    return s;
}

void compute_residual_mod3_38(int r,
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
                uint64_t vb = V[l][b];
                if (!vb) continue;
                uint64_t uavb = static_cast<uint64_t>((static_cast<__int128>(ua) * vb) % MOD3_38);
                uint64_t* row = &res_out[(a * NV + b) * NW];
                for (int c = 0; c < NW; ++c) {
                    uint64_t wc = W[l][c];
                    if (!wc) continue;
                    uint64_t term = static_cast<uint64_t>((static_cast<__int128>(uavb) * wc) % MOD3_38);
                    uint64_t sum = row[c] + term;
                    if (sum >= MOD3_38) sum -= MOD3_38;
                    row[c] = sum;
                }
            }
        }
    }
    for (int a = 0; a < NU; ++a) {
        for (int b = 0; b < NV; ++b) {
            for (int c = 0; c < NW; ++c) {
                int idx = (a * NV + b) * NW + c;
                uint64_t exp_t = static_cast<uint64_t>(expected_T(a, b, c));
                if (exp_t >= res_out[idx]) res_out[idx] = exp_t - res_out[idx];
                else res_out[idx] = MOD3_38 + exp_t - res_out[idx];
            }
        }
    }
}

struct ElimOpF3 {
    uint16_t target_m;
    uint16_t src_m;
    uint8_t mult; // if target == src: r[target] = (r[target]*mult)%3; else r[target] = (r[target] + mult*r[src])%3
};

struct JacobianF3 {
    int N = 0;
    std::vector<uint8_t> basis_exists;
    std::vector<uint16_t> basis_src_m;
    std::vector<uint8_t> basis_rows; // N * N trits
    std::vector<ElimOpF3> ops;
    std::vector<uint16_t> zero_rows;
    std::vector<int> pivot_cols;

    void build(const SchemeF3& s) {
        int r = s.rank;
        N = VARS_PER_TRIPLE * r;

        struct SparseEntry { uint16_t col; uint8_t val; };
        struct SparseRow { uint16_t m; std::vector<SparseEntry> entries; };
        std::vector<SparseRow> srows(M_TENSOR);
        for (int a = 0; a < NU; ++a) {
            for (int b = 0; b < NV; ++b) {
                for (int c = 0; c < NW; ++c) {
                    uint16_t m = static_cast<uint16_t>((a * NV + b) * NW + c);
                    srows[m].m = m;
                    auto& ents = srows[m].entries;
                    for (int l = 0; l < r; ++l) {
                        uint8_t u = s.U[l][a], v = s.V[l][b], w = s.W[l][c];
                        int base = l * VARS_PER_TRIPLE;
                        if (v && w) ents.push_back({static_cast<uint16_t>(base + a), static_cast<uint8_t>((v * w) % 3)});
                        if (u && w) ents.push_back({static_cast<uint16_t>(base + NU + b), static_cast<uint8_t>((u * w) % 3)});
                        if (u && v) ents.push_back({static_cast<uint16_t>(base + NU + NV + c), static_cast<uint8_t>((u * v) % 3)});
                    }
                }
            }
        }
        std::sort(srows.begin(), srows.end(), [](const SparseRow& x, const SparseRow& y) {
            return x.entries.size() < y.entries.size();
        });

        basis_exists.assign(N, 0);
        basis_src_m.assign(N, 0);
        basis_rows.assign(static_cast<size_t>(N) * N, 0);
        ops.clear();
        zero_rows.clear();
        pivot_cols.clear();

        std::vector<uint8_t> cur(N);
        for (const auto& sr : srows) {
            std::fill(cur.begin(), cur.end(), 0);
            for (const auto& e : sr.entries) cur[e.col] = e.val;
            int col = 0;
            while (true) {
                while (col < N && cur[col] == 0) ++col;
                if (col >= N) {
                    zero_rows.push_back(sr.m);
                    break;
                }
                if (basis_exists[col]) {
                    uint8_t mult = static_cast<uint8_t>((3 - cur[col]) % 3); // 1 or 2
                    const uint8_t* brow = &basis_rows[static_cast<size_t>(col) * N];
                    for (int c = col; c < N; ++c) {
                        if (brow[c]) cur[c] = static_cast<uint8_t>((cur[c] + mult * brow[c]) % 3);
                    }
                    ops.push_back({sr.m, basis_src_m[col], mult});
                } else {
                    uint8_t inv = cur[col]; // in F3, 1^-1 = 1, 2^-1 = 2
                    if (inv == 2) {
                        for (int c = col; c < N; ++c) {
                            if (cur[c]) cur[c] = static_cast<uint8_t>((cur[c] * 2) % 3);
                        }
                        ops.push_back({sr.m, sr.m, 2});
                    }
                    basis_exists[col] = 1;
                    basis_src_m[col] = sr.m;
                    uint8_t* brow = &basis_rows[static_cast<size_t>(col) * N];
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
            if (op.target_m == op.src_m) {
                r[op.target_m] = static_cast<uint8_t>((r[op.target_m] * op.mult) % 3);
            } else {
                r[op.target_m] = static_cast<uint8_t>((r[op.target_m] + op.mult * r[op.src_m]) % 3);
            }
        }
        for (uint16_t zm : zero_rows) {
            if (r[zm] != 0) return false;
        }
        delta_out.assign(N, 0);
        if (rng_free) {
            for (int col = 0; col < N; ++col) {
                if (!basis_exists[col]) delta_out[col] = static_cast<uint8_t>((*rng_free)() % 3);
            }
        }
        for (int idx = static_cast<int>(pivot_cols.size()) - 1; idx >= 0; --idx) {
            int col = pivot_cols[idx];
            int val = r[basis_src_m[col]];
            const uint8_t* brow = &basis_rows[static_cast<size_t>(col) * N];
            int dot = 0;
            for (int c = col + 1; c < N; ++c) {
                if (brow[c] && delta_out[c]) dot += brow[c] * delta_out[c];
            }
            val = ((val - dot) % 3 + 3) % 3;
            delta_out[col] = static_cast<uint8_t>(val);
        }
        return true;
    }
};

// Rational reconstruction mod 3^38 with bound B = 3^17 = 129140163
bool reconstruct_rational_p3(uint64_t x, int64_t& num_out, int64_t& den_out) {
    if (x == 0) { num_out = 0; den_out = 1; return true; }
    __int128 r0 = static_cast<__int128>(MOD3_38);
    __int128 r1 = static_cast<__int128>(x);
    __int128 t0 = 0, t1 = 1;
    const __int128 B = 129140163LL; // 3^17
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
    __int128 lhs = (static_cast<__int128>(den_out) * static_cast<__int128>(x)) % MOD3_38;
    __int128 rhs = ((static_cast<__int128>(num_out) % MOD3_38) + MOD3_38) % MOD3_38;
    return lhs == rhs;
}

bool save_rational_scheme(const std::string& path, int r,
                          const std::vector<std::array<uint64_t, NU>>& U,
                          const std::vector<std::array<uint64_t, NV>>& V,
                          const std::vector<std::array<uint64_t, NW>>& W) {
    std::ostringstream oss;
    auto emit_val = [&](uint64_t v) -> bool {
        int64_t p, q;
        if (!reconstruct_rational_p3(v, p, q)) return false;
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

bool try_lift_candidate(const std::string& f3_path, const std::string& out_path, int& best_k_out) {
    SchemeF3 s0 = load_f3(f3_path);
    int r = s0.rank;
    best_k_out = 0;
    if (r == 0) return false;

    JacobianF3 jac;
    jac.build(s0);

    std::vector<uint64_t> res_mod;
    std::vector<uint8_t> rhs_trit(M_TENSOR);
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
        uint64_t pow3 = 3ULL;
        for (int k = 1; k <= 37; ++k, pow3 *= 3ULL) {
            compute_residual_mod3_38(r, U, V, W, res_mod);
            bool all_zero = true;
            for (int m = 0; m < M_TENSOR; ++m) {
                if (res_mod[m] != 0) all_zero = false;
                rhs_trit[m] = static_cast<uint8_t>((res_mod[m] / pow3) % 3ULL);
            }
            if (all_zero) {
                best_k_out = 38;
                return save_rational_scheme(out_path, r, U, V, W);
            }
            std::mt19937_64* prng = (attempt == 0) ? nullptr : &rng;
            if (!jac.solve(rhs_trit, delta, prng)) {
                best_k_out = std::max(best_k_out, k);
                ok = false;
                break;
            }
            best_k_out = std::max(best_k_out, k);
            for (int l = 0; l < r; ++l) {
                int base = l * VARS_PER_TRIPLE;
                for (int a = 0; a < NU; ++a) if (delta[base + a]) U[l][a] = (U[l][a] + pow3 * delta[base + a]) % MOD3_38;
                for (int b = 0; b < NV; ++b) if (delta[base + NU + b]) V[l][b] = (V[l][b] + pow3 * delta[base + NU + b]) % MOD3_38;
                for (int c = 0; c < NW; ++c) if (delta[base + NU + NV + c]) W[l][c] = (W[l][c] + pow3 * delta[base + NU + NV + c]) % MOD3_38;
            }
        }
        if (ok) {
            compute_residual_mod3_38(r, U, V, W, res_mod);
            bool mod_zero = true;
            for (int m = 0; m < M_TENSOR; ++m) {
                if (res_mod[m] != 0) { mod_zero = false; break; }
            }
            if (mod_zero && save_rational_scheme(out_path, r, U, V, W)) {
                best_k_out = 38;
                return true;
            }
        }
        if (best_k_out <= 1) break;
    }
    return false;
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: hensel_lift_p3 <f3_dir_or_file> <out_dir>\n";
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
                if (fn.rfind("f3_r", 0) == 0 || fn.rfind("best_r", 0) == 0) {
                    files.push_back(entry.path().string());
                }
            }
        }
        std::sort(files.begin(), files.end());
    } else {
        files.push_back(in_path);
    }
    std::cout << "Testing " << files.size() << " F3 candidates for <4,5,5> Mod-3 Hensel lifting...\n";

    std::atomic<int> lifted_count{0};
    std::array<std::atomic<int>, 40> k_hist{};
    #pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < static_cast<int>(files.size()); ++i) {
        std::filesystem::path p(files[i]);
        std::string out_file = out_dir + "/lifted_" + p.filename().string();
        int best_k = 0;
        if (try_lift_candidate(files[i], out_file, best_k)) {
            ++lifted_count;
            k_hist[38].fetch_add(1, std::memory_order_relaxed);
            #pragma omp critical
            {
                std::cout << "SUCCESS LIFTED (mod 3): " << files[i] << " -> " << out_file << std::endl;
            }
        } else {
            k_hist[std::clamp(best_k, 0, 37)].fetch_add(1, std::memory_order_relaxed);
        }
    }
    std::cout << "Done Mod-3 Hensel lifting. Lifted " << lifted_count.load() << " / " << files.size() << " candidates.\n";
    std::cout << "Max k reached histogram:\n";
    for (int k = 0; k <= 38; ++k) {
        int c = k_hist[k].load();
        if (c > 0) std::cout << "  k=" << k << ": " << c << "\n";
    }
    return 0;
}
