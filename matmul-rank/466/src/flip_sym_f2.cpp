#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <random>
#include <string>
#include <unordered_set>
#include <vector>

namespace {

constexpr int NU = 24;
constexpr int NV = 36;
constexpr int NW = 24;

struct Triple {
    uint64_t u = 0; // 24 bits: i*6 + j
    uint64_t v = 0; // 36 bits: j*6 + k
    uint64_t w = 0; // 24 bits: k*4 + i
    bool operator==(const Triple& o) const { return u == o.u && v == o.v && w == o.w; }
};

inline uint64_t transpose_u_to_w(uint64_t u) {
    uint64_t w = 0;
    for (int i = 0; i < 4; ++i) {
        for (int k = 0; k < 6; ++k) {
            if ((u >> (i * 6 + k)) & 1ULL) w |= (1ULL << (k * 4 + i));
        }
    }
    return w;
}

inline uint64_t transpose_w_to_u(uint64_t w) {
    uint64_t u = 0;
    for (int k = 0; k < 6; ++k) {
        for (int i = 0; i < 4; ++i) {
            if ((w >> (k * 4 + i)) & 1ULL) u |= (1ULL << (i * 6 + k));
        }
    }
    return u;
}

inline uint64_t transpose_v(uint64_t v) {
    uint64_t vt = 0;
    for (int j = 0; j < 6; ++j) {
        for (int k = 0; k < 6; ++k) {
            if ((v >> (j * 6 + k)) & 1ULL) vt |= (1ULL << (k * 6 + j));
        }
    }
    return vt;
}

inline Triple apply_tau(const Triple& t) {
    return {transpose_w_to_u(t.w), transpose_v(t.v), transpose_u_to_w(t.u)};
}

inline Triple apply_sigma2(const Triple& t) {
    uint64_t u2 = 0, v2 = 0, w2 = 0;
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 6; ++j) {
            if ((t.u >> (i * 6 + j)) & 1ULL) u2 |= (1ULL << (((i ^ 1) * 6) + (j ^ 1)));
        }
    }
    for (int j = 0; j < 6; ++j) {
        for (int k = 0; k < 6; ++k) {
            if ((t.v >> (j * 6 + k)) & 1ULL) v2 |= (1ULL << (((j ^ 1) * 6) + (k ^ 1)));
        }
    }
    for (int k = 0; k < 6; ++k) {
        for (int i = 0; i < 4; ++i) {
            if ((t.w >> (k * 4 + i)) & 1ULL) w2 |= (1ULL << (((k ^ 1) * 4) + (i ^ 1)));
        }
    }
    return {u2, v2, w2};
}

inline Triple apply_g(const Triple& t, int g_idx) {
    // 0: id, 1: tau, 2: sigma2, 3: tau(sigma2)
    if (g_idx == 0) return t;
    if (g_idx == 1) return apply_tau(t);
    if (g_idx == 2) return apply_sigma2(t);
    return apply_tau(apply_sigma2(t));
}

struct SymScheme {
    bool use_g4 = true;
    std::vector<Triple> fixed;    // tau(f) == f (so w == u^T, v == v^T)
    std::vector<Triple> free_orb; // orbit under G

    int rank() const {
        return use_g4 ? static_cast<int>(2 * fixed.size() + 4 * free_orb.size())
                      : static_cast<int>(fixed.size() + 2 * free_orb.size());
    }

    std::vector<Triple> expand() const {
        std::vector<Triple> out;
        out.reserve(rank());
        for (const auto& f : fixed) {
            out.push_back(f);
            if (use_g4) out.push_back(apply_sigma2(f));
        }
        for (const auto& t : free_orb) {
            out.push_back(t);
            out.push_back(apply_tau(t));
            if (use_g4) {
                Triple ts = apply_sigma2(t);
                out.push_back(ts);
                out.push_back(apply_tau(ts));
            }
        }
        return out;
    }
};

bool verify_f2_466(const std::vector<Triple>& s) {
    std::array<uint32_t, NU * NV> T{};
    for (const auto& t : s) {
        uint32_t um = static_cast<uint32_t>(t.u);
        uint64_t vm = t.v;
        uint32_t wm = static_cast<uint32_t>(t.w);
        while (um) {
            int a = __builtin_ctz(um);
            um &= um - 1;
            uint64_t vtmp = vm;
            while (vtmp) {
                int b = __builtin_ctzll(vtmp);
                vtmp &= vtmp - 1;
                T[a * NV + b] ^= wm;
            }
        }
    }
    for (int a = 0; a < NU; ++a) {
        int i = a / 6, j = a % 6;
        for (int b = 0; b < NV; ++b) {
            int j2 = b / 6, k = b % 6;
            uint32_t expected = (j == j2) ? (1u << (k * 4 + i)) : 0u;
            if (T[a * NV + b] != expected) return false;
        }
    }
    return true;
}

void save_f2_scheme(const std::string& path, const std::vector<Triple>& s) {
    std::ofstream ofs(path);
    for (const auto& t : s) {
        for (int i = 0; i < NU; ++i) ofs << (i ? " " : "") << ((t.u >> i) & 1);
        ofs << " ; ";
        for (int i = 0; i < NV; ++i) ofs << (i ? " " : "") << ((t.v >> i) & 1);
        ofs << " ; ";
        for (int i = 0; i < NW; ++i) ofs << (i ? " " : "") << ((t.w >> i) & 1);
        ofs << "\n";
    }
}

uint64_t scheme_hash(std::vector<Triple> s) {
    std::sort(s.begin(), s.end(), [](const Triple& a, const Triple& b) {
        if (a.u != b.u) return a.u < b.u;
        if (a.v != b.v) return a.v < b.v;
        return a.w < b.w;
    });
    uint64_t h = 0x123456789abcdef0ULL;
    for (const auto& t : s) {
        uint64_t x = t.u ^ (t.v * 0x9e3779b97f4a7c15ULL) ^ (t.w * 0xbf58476d1ce4e5b9ULL);
        h ^= x + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        h *= 0x94d049bb133111ebULL;
    }
    return h;
}

SymScheme make_initial_sym(bool use_g4) {
    SymScheme sc;
    sc.use_g4 = use_g4;
    int i_step = use_g4 ? 2 : 1;
    for (int i = 0; i < 4; i += i_step) {
        for (int j = 0; j < 6; ++j) {
            Triple f;
            f.u = 1ULL << (i * 6 + j);
            f.v = 1ULL << (j * 6 + j);
            f.w = 1ULL << (j * 4 + i);
            sc.fixed.push_back(f);
            for (int k = j + 1; k < 6; ++k) {
                Triple t;
                t.u = 1ULL << (i * 6 + j);
                t.v = 1ULL << (j * 6 + k);
                t.w = 1ULL << (k * 4 + i);
                sc.free_orb.push_back(t);
            }
        }
    }
    return sc;
}

bool reduce_sym(SymScheme& s) {
    const int G = s.use_g4 ? 4 : 2;
    bool changed_any = false;
    while (true) {
        bool changed = false;

        // 1. Remove zeros and G4 self-canceling orbits
        for (size_t i = 0; i < s.fixed.size();) {
            auto& f = s.fixed[i];
            if (f.u == 0 || f.v == 0 || f.w == 0 || (s.use_g4 && apply_sigma2(f) == f)) {
                f = s.fixed.back();
                s.fixed.pop_back();
                changed = true;
            } else {
                ++i;
            }
        }
        for (size_t i = 0; i < s.free_orb.size();) {
            auto& t = s.free_orb[i];
            if (t.u == 0 || t.v == 0 || t.w == 0) {
                t = s.free_orb.back();
                s.free_orb.pop_back();
                changed = true;
                continue;
            }
            if (s.use_g4) {
                Triple ts = apply_sigma2(t);
                if (ts == t || ts == apply_tau(t)) {
                    t = s.free_orb.back();
                    s.free_orb.pop_back();
                    changed = true;
                    continue;
                }
            }
            // 2. Self-collapse of free orbit into fixed: t.w == transpose_u_to_w(t.u)
            if (t.w == transpose_u_to_w(t.u)) {
                uint64_t vv = t.v ^ transpose_v(t.v);
                if (vv != 0) {
                    s.fixed.push_back({t.u, vv, t.w});
                }
                t = s.free_orb.back();
                s.free_orb.pop_back();
                changed = true;
                continue;
            }
            ++i;
        }
        if (changed) { changed_any = true; continue; }

        // 3. Fixed-Fixed merge (same u up to sigma2)
        for (size_t i = 0; i < s.fixed.size() && !changed; ++i) {
            for (size_t j = i + 1; j < s.fixed.size(); ++j) {
                Triple f2 = s.fixed[j];
                if (s.use_g4 && f2.u != s.fixed[i].u) {
                    Triple f2s = apply_sigma2(f2);
                    if (f2s.u == s.fixed[i].u) f2 = f2s;
                }
                if (s.fixed[i].u == f2.u) {
                    s.fixed[i].v ^= f2.v;
                    s.fixed[j] = s.fixed.back();
                    s.fixed.pop_back();
                    changed = true;
                    break;
                }
            }
        }
        if (changed) { changed_any = true; continue; }

        // 4. Free-Free merge (2-slot duplicate up to G)
        for (size_t i = 0; i < s.free_orb.size() && !changed; ++i) {
            const auto& ti = s.free_orb[i];
            for (size_t j = i + 1; j < s.free_orb.size() && !changed; ++j) {
                for (int g = 0; g < G; ++g) {
                    Triple tj = apply_g(s.free_orb[j], g);
                    if (ti.u == tj.u && ti.v == tj.v) {
                        s.free_orb[i].w ^= tj.w;
                        s.free_orb[j] = s.free_orb.back();
                        s.free_orb.pop_back();
                        changed = true; break;
                    }
                    if (ti.u == tj.u && ti.w == tj.w) {
                        s.free_orb[i].v ^= tj.v;
                        s.free_orb[j] = s.free_orb.back();
                        s.free_orb.pop_back();
                        changed = true; break;
                    }
                    if (ti.v == tj.v && ti.w == tj.w) {
                        s.free_orb[i].u ^= tj.u;
                        s.free_orb[j] = s.free_orb.back();
                        s.free_orb.pop_back();
                        changed = true; break;
                    }
                }
            }
        }
        if (changed) { changed_any = true; continue; }

        // 5. Fixed-Free merge: t.v == f.v and f.u == (t.u ^ t.w^T)
        for (size_t fi = 0; fi < s.fixed.size() && !changed; ++fi) {
            for (size_t ai = 0; ai < s.free_orb.size() && !changed; ++ai) {
                for (int g = 0; g < G; ++g) {
                    Triple f = s.fixed[fi];
                    Triple t = apply_g(s.free_orb[ai], g);
                    if (t.v == f.v && f.u == (t.u ^ transpose_w_to_u(t.w))) {
                        Triple f_new1{t.u, f.v, transpose_u_to_w(t.u)};
                        Triple f_new2{transpose_w_to_u(t.w), f.v, t.w};
                        s.fixed[fi] = f_new1;
                        s.fixed.push_back(f_new2);
                        s.free_orb[ai] = s.free_orb.back();
                        s.free_orb.pop_back();
                        changed = true;
                        break;
                    }
                }
            }
        }
        if (!changed) break;
        changed_any = true;
    }
    return changed_any;
}

struct SymFlip {
    uint8_t kind; // 0: free-free, 1: fixed-free
    uint16_t a, b;
    uint8_t g;
    uint8_t axis;
    uint8_t dir;
};

void collect_sym_flips(const SymScheme& s, std::vector<SymFlip>& flips) {
    flips.clear();
    const int G = s.use_g4 ? 4 : 2;
    size_t nf = s.fixed.size();
    size_t na = s.free_orb.size();

    // Free-Free flips (all g in G for b)
    for (size_t i = 0; i < na; ++i) {
        for (size_t j = i + 1; j < na; ++j) {
            for (int g = 0; g < G; ++g) {
                Triple tj = apply_g(s.free_orb[j], g);
                if (s.free_orb[i].u == tj.u) {
                    flips.push_back({0, static_cast<uint16_t>(i), static_cast<uint16_t>(j), static_cast<uint8_t>(g), 0, 0});
                    flips.push_back({0, static_cast<uint16_t>(i), static_cast<uint16_t>(j), static_cast<uint8_t>(g), 0, 1});
                }
                if (s.free_orb[i].v == tj.v) {
                    flips.push_back({0, static_cast<uint16_t>(i), static_cast<uint16_t>(j), static_cast<uint8_t>(g), 1, 0});
                    flips.push_back({0, static_cast<uint16_t>(i), static_cast<uint16_t>(j), static_cast<uint8_t>(g), 1, 1});
                }
                if (s.free_orb[i].w == tj.w) {
                    flips.push_back({0, static_cast<uint16_t>(i), static_cast<uint16_t>(j), static_cast<uint8_t>(g), 2, 0});
                    flips.push_back({0, static_cast<uint16_t>(i), static_cast<uint16_t>(j), static_cast<uint8_t>(g), 2, 1});
                }
            }
        }
    }

    // Fixed-Free flips: t = g(free_orb[a]) has t.u == f.u
    for (size_t fi = 0; fi < nf; ++fi) {
        for (size_t ai = 0; ai < na; ++ai) {
            for (int g = 0; g < G; ++g) {
                Triple t = apply_g(s.free_orb[ai], g);
                if (t.u == s.fixed[fi].u) {
                    flips.push_back({1, static_cast<uint16_t>(fi), static_cast<uint16_t>(ai), static_cast<uint8_t>(g), 0, 0});
                }
            }
        }
    }
}

void apply_sym_flip(SymScheme& s, const SymFlip& fl) {
    if (fl.kind == 0) {
        Triple& ti = s.free_orb[fl.a];
        Triple tj = apply_g(s.free_orb[fl.b], fl.g);
        if (fl.axis == 0) {
            if (fl.dir == 0) { ti.v ^= tj.v; tj.w ^= ti.w; }
            else { ti.w ^= tj.w; tj.v ^= ti.v; }
        } else if (fl.axis == 1) {
            if (fl.dir == 0) { ti.u ^= tj.u; tj.w ^= ti.w; }
            else { ti.w ^= tj.w; tj.u ^= ti.u; }
        } else {
            if (fl.dir == 0) { ti.u ^= tj.u; tj.v ^= ti.v; }
            else { ti.v ^= tj.v; tj.u ^= ti.u; }
        }
        s.free_orb[fl.b] = tj;
    } else {
        Triple& f = s.fixed[fl.a];
        Triple t = apply_g(s.free_orb[fl.b], fl.g);
        f.v ^= (t.v ^ transpose_v(t.v));
        t.w ^= f.w;
        s.free_orb[fl.b] = t;
    }
}

bool try_sym_plus(SymScheme& s, std::mt19937_64& rng) {
    const int G = s.use_g4 ? 4 : 2;
    // Try Fixed-Fixed split first (adds only |G|/2)
    if (s.fixed.size() >= 2 && (rng() & 1)) {
        std::vector<std::tuple<uint16_t, uint16_t, int>> pairs;
        for (size_t i = 0; i < s.fixed.size(); ++i) {
            for (size_t j = i + 1; j < s.fixed.size(); ++j) {
                for (int g = 0; g < (s.use_g4 ? 2 : 1); ++g) {
                    Triple f2 = (g == 0) ? s.fixed[j] : apply_sigma2(s.fixed[j]);
                    if (s.fixed[i].v == f2.v) pairs.emplace_back(static_cast<uint16_t>(i), static_cast<uint16_t>(j), g);
                }
            }
        }
        if (!pairs.empty()) {
            auto [i, j, g] = pairs[rng() % pairs.size()];
            Triple f1 = s.fixed[i];
            Triple f2 = (g == 0) ? s.fixed[j] : apply_sigma2(s.fixed[j]);
            uint64_t u_sum = f1.u ^ f2.u;
            Triple f_new{u_sum, f1.v, transpose_u_to_w(u_sum)};
            Triple t_new{f1.u, f1.v, f2.w};
            s.fixed[i] = f_new;
            s.fixed[j] = s.fixed.back();
            s.fixed.pop_back();
            s.free_orb.push_back(t_new);
            return true;
        }
    }
    // Standard Plus on two free_orb representatives
    size_t na = s.free_orb.size();
    if (na < 2) return false;
    for (int tries = 0; tries < 16; ++tries) {
        size_t i = rng() % na;
        size_t j = rng() % (na - 1);
        if (j >= i) ++j;
        Triple ti = s.free_orb[i];
        Triple tj = apply_g(s.free_orb[j], static_cast<int>(rng() % G));
        int axis = rng() % 3;
        Triple a, b, c;
        if (axis == 0) {
            a = {ti.u, ti.v, ti.w ^ tj.w};
            b = {ti.u ^ tj.u, tj.v, tj.w};
            c = {ti.u, ti.v ^ tj.v, tj.w};
        } else if (axis == 1) {
            a = {ti.u, ti.v ^ tj.v, ti.w};
            b = {tj.u, tj.v, ti.w ^ tj.w};
            c = {ti.u ^ tj.u, tj.v, ti.w};
        } else {
            a = {ti.u ^ tj.u, ti.v, ti.w};
            b = {tj.u, ti.v ^ tj.v, ti.w};
            c = {tj.u, ti.v, ti.w ^ tj.w};
        }
        if (a.u == 0 || a.v == 0 || a.w == 0 ||
            b.u == 0 || b.v == 0 || b.w == 0 ||
            c.u == 0 || c.v == 0 || c.w == 0) continue;
        s.free_orb[i] = a;
        s.free_orb[j] = b;
        s.free_orb.push_back(c);
        return true;
    }
    return false;
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: flip_sym_f2 <g4|g2> <out_dir> <seconds>\n";
        return 2;
    }
    std::string mode = argv[1];
    bool use_g4 = (mode == "g4");
    std::string out_dir = argv[2];
    double max_seconds = std::atof(argv[3]);
    std::filesystem::create_directories(out_dir);

    SymScheme init = make_initial_sym(use_g4);
    auto init_exp = init.expand();
    assert(init.rank() == 144);
    if (!verify_f2_466(init_exp)) {
        std::cerr << "ERROR: initial symmetric expansion failed verify_f2_466!\n";
        return 1;
    }
    std::cout << "Mode=" << mode << " initialized: rank=" << init.rank()
              << " (fixed=" << init.fixed.size() << ", free=" << init.free_orb.size() << "), verified!\n";

    std::atomic<int> global_best_rank{init.rank()};
    std::vector<SymScheme> best_pool{init};
    std::vector<SymScheme> near_pool;
    std::unordered_set<uint64_t> pool_hashes{scheme_hash(init_exp)};
    std::unordered_set<uint64_t> saved_hashes;
    std::array<int, 160> saved_per_rank{};
    std::atomic<uint64_t> total_flips{0};
    std::atomic<uint64_t> total_saved{0};

    auto t0 = std::chrono::steady_clock::now();

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(0x7a2b3c4d5e6f1023ULL ^ (static_cast<uint64_t>(tid + 1) * 0x9e3779b97f4a7c15ULL));
        SymScheme cur = init;
        std::vector<SymFlip> flips;
        uint64_t since_improve = 0;
        uint64_t local_flips = 0;

        auto record_scheme = [&](const SymScheme& sc, double elapsed) {
            int r = sc.rank();
            auto exp = sc.expand();
            uint64_t h = scheme_hash(exp);
            bool should_save = false;
            bool new_best = false;
            #pragma omp critical
            {
                int gbest = global_best_rank.load();
                if (r < gbest) {
                    if (verify_f2_466(exp)) {
                        global_best_rank.store(r);
                        near_pool = std::move(best_pool);
                        best_pool.clear();
                        best_pool.push_back(sc);
                        pool_hashes.insert(h);
                        new_best = true;
                    }
                } else if (r == gbest && best_pool.size() < 32 && pool_hashes.find(h) == pool_hashes.end()) {
                    best_pool.push_back(sc);
                    pool_hashes.insert(h);
                } else if (r <= gbest + 4 && near_pool.size() < 32 && pool_hashes.find(h) == pool_hashes.end()) {
                    near_pool.push_back(sc);
                    pool_hashes.insert(h);
                }
                if (r <= 104 && saved_hashes.find(h) == saved_hashes.end() && saved_per_rank[r] < 80) {
                    if (new_best || verify_f2_466(exp)) {
                        saved_hashes.insert(h);
                        ++saved_per_rank[r];
                        should_save = true;
                    }
                }
            }
            if (should_save) {
                uint64_t id = total_saved.fetch_add(1) + 1;
                std::string fn = out_dir + "/sym_" + mode + "_r" + std::to_string(r) + "_" + std::to_string(id) + ".txt";
                save_f2_scheme(fn, exp);
            }
            if (new_best) {
                std::cout << "[t=" << elapsed << "s, tid=" << tid << ", " << mode
                          << "] NEW SYM F2 BEST rank=" << r
                          << " (fixed=" << sc.fixed.size() << ", free=" << sc.free_orb.size() << ")" << std::endl;
            }
        };

        while (true) {
            auto now = std::chrono::steady_clock::now();
            double elapsed = std::chrono::duration<double>(now - t0).count();
            if (elapsed >= max_seconds) break;

            int gbest = global_best_rank.load(std::memory_order_relaxed);
            int max_walk_rank = std::max(gbest + 8, 112);

            if (since_improve > 30000 || cur.rank() > max_walk_rank) {
                #pragma omp critical
                {
                    if (!near_pool.empty() && (rng() % 3 == 0)) {
                        cur = near_pool[rng() % near_pool.size()];
                    } else {
                        cur = best_pool[rng() % best_pool.size()];
                    }
                }
                since_improve = 0;
            }

            collect_sym_flips(cur, flips);
            if (!flips.empty()) {
                const auto& fl = flips[rng() % flips.size()];
                apply_sym_flip(cur, fl);
                ++local_flips;
                ++since_improve;
                if (reduce_sym(cur)) {
                    since_improve = 0;
                    record_scheme(cur, elapsed);
                }
            } else {
                if (cur.rank() < max_walk_rank && try_sym_plus(cur, rng)) {
                    reduce_sym(cur);
                } else {
                    since_improve = 100000;
                }
            }

            if (since_improve > 0 && (since_improve % 3000 == 0) && cur.rank() < max_walk_rank) {
                if (try_sym_plus(cur, rng)) {
                    reduce_sym(cur);
                }
            }

            if ((local_flips & 0x1FFF) == 0) {
                total_flips.fetch_add(local_flips, std::memory_order_relaxed);
                local_flips = 0;
            }
        }
        total_flips.fetch_add(local_flips, std::memory_order_relaxed);
    }

    auto elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "Done " << mode << " in " << elapsed << "s. Best rank=" << global_best_rank.load()
              << ", total_flips=" << total_flips.load()
              << ", candidates_saved=" << total_saved.load() << "\n";
    return 0;
}
