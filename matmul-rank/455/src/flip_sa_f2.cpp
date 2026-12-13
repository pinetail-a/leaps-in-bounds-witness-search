#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <unordered_set>
#include <vector>

namespace {

constexpr int NU = 20;
constexpr int NV = 25;
constexpr int NW = 20;

struct Triple {
    uint64_t u = 0; // 20 bits
    uint64_t v = 0; // 25 bits
    uint64_t w = 0; // 20 bits
};

struct FlipEdge {
    uint16_t i, j;
    uint8_t axis;
};

bool verify_f2_455(const std::vector<Triple>& s) {
    std::array<uint32_t, NU * NV> T{};
    for (const auto& t : s) {
        uint32_t um = static_cast<uint32_t>(t.u);
        uint32_t vm = static_cast<uint32_t>(t.v);
        uint32_t wm = static_cast<uint32_t>(t.w);
        while (um) {
            int a = __builtin_ctz(um);
            um &= um - 1;
            uint32_t vtmp = vm;
            while (vtmp) {
                int b = __builtin_ctz(vtmp);
                vtmp &= vtmp - 1;
                T[a * NV + b] ^= wm;
            }
        }
    }
    for (int a = 0; a < NU; ++a) {
        int i = a / 5, j = a % 5;
        for (int b = 0; b < NV; ++b) {
            int j2 = b / 5, k = b % 5;
            uint32_t expected = (j == j2) ? (1u << (k * 4 + i)) : 0u;
            if (T[a * NV + b] != expected) return false;
        }
    }
    return true;
}

std::vector<Triple> load_f2_from_txt(const std::string& path) {
    std::ifstream ifs(path);
    if (!ifs) {
        std::cerr << "Failed to open " << path << "\n";
        std::exit(1);
    }
    std::vector<Triple> res;
    std::string line;
    while (std::getline(ifs, line)) {
        if (line.empty()) continue;
        std::replace(line.begin(), line.end(), ';', ' ');
        std::istringstream iss(line);
        Triple t;
        for (int i = 0; i < NU; ++i) { int x; iss >> x; if (x & 1) t.u |= (1ULL << i); }
        for (int i = 0; i < NV; ++i) { int x; iss >> x; if (x & 1) t.v |= (1ULL << i); }
        for (int i = 0; i < NW; ++i) { int x; iss >> x; if (x & 1) t.w |= (1ULL << i); }
        if (!iss) continue;
        res.push_back(t);
    }
    return res;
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

bool reduce_f2(std::vector<Triple>& s) {
    bool changed_any = false;
    while (true) {
        bool changed = false;
        for (size_t i = 0; i < s.size();) {
            if (s[i].u == 0 || s[i].v == 0 || s[i].w == 0) {
                s[i] = s.back();
                s.pop_back();
                changed = true;
            } else {
                ++i;
            }
        }
        for (size_t i = 0; i < s.size() && !changed; ++i) {
            for (size_t j = i + 1; j < s.size(); ++j) {
                if (s[i].u == s[j].u && s[i].v == s[j].v) {
                    s[i].w ^= s[j].w;
                    s[j] = s.back(); s.pop_back();
                    changed = true; break;
                }
                if (s[i].u == s[j].u && s[i].w == s[j].w) {
                    s[i].v ^= s[j].v;
                    s[j] = s.back(); s.pop_back();
                    changed = true; break;
                }
                if (s[i].v == s[j].v && s[i].w == s[j].w) {
                    s[i].u ^= s[j].u;
                    s[j] = s.back(); s.pop_back();
                    changed = true; break;
                }
            }
        }
        if (changed) { changed_any = true; continue; }

        auto check_groups = [&](int axis) -> bool {
            std::vector<uint16_t> idx(s.size());
            for (size_t i = 0; i < s.size(); ++i) idx[i] = static_cast<uint16_t>(i);
            auto key = [&](uint16_t i) -> uint64_t {
                return axis == 0 ? s[i].u : (axis == 1 ? s[i].v : s[i].w);
            };
            std::sort(idx.begin(), idx.end(), [&](uint16_t a, uint16_t b) { return key(a) < key(b); });

            for (size_t p = 0; p < idx.size();) {
                size_t q = p + 1;
                uint64_t k = key(idx[p]);
                while (q < idx.size() && key(idx[q]) == k) ++q;
                if (q - p >= 3) {
                    for (int sub = 0; sub < 2; ++sub) {
                        std::vector<uint64_t> basis_vec;
                        std::vector<std::vector<uint16_t>> basis_comb;
                        for (size_t t = p; t < q; ++t) {
                            uint16_t id = idx[t];
                            uint64_t vec = 0;
                            if (axis == 0) vec = (sub == 0) ? s[id].v : s[id].w;
                            else if (axis == 1) vec = (sub == 0) ? s[id].u : s[id].w;
                            else vec = (sub == 0) ? s[id].u : s[id].v;

                            uint64_t x = vec;
                            std::vector<uint16_t> comb;
                            for (size_t b = 0; b < basis_vec.size(); ++b) {
                                uint64_t lsb = basis_vec[b] & -basis_vec[b];
                                if (x & lsb) {
                                    x ^= basis_vec[b];
                                    for (uint16_t o : basis_comb[b]) comb.push_back(o);
                                }
                            }
                            if (x == 0) {
                                std::sort(comb.begin(), comb.end());
                                std::vector<uint16_t> uniq;
                                for (size_t c = 0; c < comb.size();) {
                                    size_t d = c + 1;
                                    while (d < comb.size() && comb[d] == comb[c]) ++d;
                                    if ((d - c) & 1) uniq.push_back(comb[c]);
                                    c = d;
                                }
                                for (uint16_t o : uniq) {
                                    if (axis == 0) {
                                        if (sub == 0) s[o].w ^= s[id].w;
                                        else s[o].v ^= s[id].v;
                                    } else if (axis == 1) {
                                        if (sub == 0) s[o].w ^= s[id].w;
                                        else s[o].u ^= s[id].u;
                                    } else {
                                        if (sub == 0) s[o].v ^= s[id].v;
                                        else s[o].u ^= s[id].u;
                                    }
                                }
                                s[id] = s.back();
                                s.pop_back();
                                return true;
                            } else {
                                comb.push_back(id);
                                basis_vec.push_back(x);
                                basis_comb.push_back(std::move(comb));
                            }
                        }
                    }
                }
                p = q;
            }
            return false;
        };

        if (check_groups(0) || check_groups(1) || check_groups(2)) {
            changed_any = true;
            continue;
        }
        break;
    }
    return changed_any;
}

void rebuild_edges(const std::vector<Triple>& s, std::vector<FlipEdge>& edges) {
    edges.clear();
    uint16_t n = static_cast<uint16_t>(s.size());
    for (uint16_t i = 0; i < n; ++i) {
        for (uint16_t j = i + 1; j < n; ++j) {
            if (s[i].u == s[j].u) edges.push_back({i, j, 0});
            if (s[i].v == s[j].v) edges.push_back({i, j, 1});
            if (s[i].w == s[j].w) edges.push_back({i, j, 2});
        }
    }
}

bool update_edges_pair(const std::vector<Triple>& s, std::vector<FlipEdge>& edges, uint16_t a, uint16_t b) {
    if (s[a].u == 0 || s[a].v == 0 || s[a].w == 0 ||
        s[b].u == 0 || s[b].v == 0 || s[b].w == 0) {
        return true;
    }
    for (size_t idx = 0; idx < edges.size();) {
        auto& e = edges[idx];
        if (e.i == a || e.j == a || e.i == b || e.j == b) {
            e = edges.back();
            edges.pop_back();
        } else {
            ++idx;
        }
    }
    bool need_reduce = false;
    uint16_t n = static_cast<uint16_t>(s.size());
    auto add_pair = [&](uint16_t x, uint16_t y) {
        int m = 0;
        if (s[x].u == s[y].u) { edges.push_back({x, y, 0}); ++m; }
        if (s[x].v == s[y].v) { edges.push_back({x, y, 1}); ++m; }
        if (s[x].w == s[y].w) { edges.push_back({x, y, 2}); ++m; }
        if (m >= 2) need_reduce = true;
    };
    add_pair(a < b ? a : b, a < b ? b : a);
    for (uint16_t k = 0; k < n; ++k) {
        if (k == a || k == b) continue;
        add_pair(a < k ? a : k, a < k ? k : a);
        add_pair(b < k ? b : k, b < k ? k : b);
    }
    return need_reduce;
}

bool try_reducing_flip(std::vector<Triple>& s, const std::vector<FlipEdge>& edges) {
    size_t n = s.size();
    for (const auto& e : edges) {
        uint16_t i = e.i, j = e.j;
        for (int dir = 0; dir < 2; ++dir) {
            uint64_t new_a = 0, new_b = 0;
            uint64_t fixed_i = 0, fixed_j = 0;
            if (e.axis == 0) {
                if (dir == 0) {
                    new_a = s[i].v ^ s[j].v; new_b = s[j].w ^ s[i].w;
                    fixed_i = s[i].u; fixed_j = s[j].u;
                } else {
                    new_a = s[i].w ^ s[j].w; new_b = s[j].v ^ s[i].v;
                    fixed_i = s[i].u; fixed_j = s[j].u;
                }
            } else if (e.axis == 1) {
                if (dir == 0) {
                    new_a = s[i].u ^ s[j].u; new_b = s[j].w ^ s[i].w;
                    fixed_i = s[i].v; fixed_j = s[j].v;
                } else {
                    new_a = s[i].w ^ s[j].w; new_b = s[j].u ^ s[i].u;
                    fixed_i = s[i].v; fixed_j = s[j].v;
                }
            } else {
                if (dir == 0) {
                    new_a = s[i].u ^ s[j].u; new_b = s[j].v ^ s[i].v;
                    fixed_i = s[i].w; fixed_j = s[j].w;
                } else {
                    new_a = s[i].v ^ s[j].v; new_b = s[j].u ^ s[i].u;
                    fixed_i = s[i].w; fixed_j = s[j].w;
                }
            }
            bool reduces = (new_a == 0 || new_b == 0);
            if (!reduces) {
                for (size_t k = 0; k < n; ++k) {
                    if (k == i || k == j) continue;
                    if (e.axis == 0) {
                        if (dir == 0) {
                            if (s[k].v == new_a && (s[k].u == fixed_i || s[k].w == s[i].w)) { reduces = true; break; }
                            if (s[k].w == new_b && (s[k].u == fixed_j || s[k].v == s[j].v)) { reduces = true; break; }
                        } else {
                            if (s[k].w == new_a && (s[k].u == fixed_i || s[k].v == s[i].v)) { reduces = true; break; }
                            if (s[k].v == new_b && (s[k].u == fixed_j || s[k].w == s[j].w)) { reduces = true; break; }
                        }
                    } else if (e.axis == 1) {
                        if (dir == 0) {
                            if (s[k].u == new_a && (s[k].v == fixed_i || s[k].w == s[i].w)) { reduces = true; break; }
                            if (s[k].w == new_b && (s[k].v == fixed_j || s[k].u == s[j].u)) { reduces = true; break; }
                        } else {
                            if (s[k].w == new_a && (s[k].v == fixed_i || s[k].u == s[i].u)) { reduces = true; break; }
                            if (s[k].u == new_b && (s[k].v == fixed_j || s[k].w == s[j].w)) { reduces = true; break; }
                        }
                    } else {
                        if (dir == 0) {
                            if (s[k].u == new_a && (s[k].w == fixed_i || s[k].v == s[i].v)) { reduces = true; break; }
                            if (s[k].v == new_b && (s[k].w == fixed_j || s[k].u == s[j].u)) { reduces = true; break; }
                        } else {
                            if (s[k].v == new_a && (s[k].w == fixed_i || s[k].u == s[i].u)) { reduces = true; break; }
                            if (s[k].u == new_b && (s[k].w == fixed_j || s[k].v == s[j].v)) { reduces = true; break; }
                        }
                    }
                }
            }
            if (reduces) {
                if (e.axis == 0) {
                    if (dir == 0) { s[i].v ^= s[j].v; s[j].w ^= s[i].w; }
                    else { s[i].w ^= s[j].w; s[j].v ^= s[i].v; }
                } else if (e.axis == 1) {
                    if (dir == 0) { s[i].u ^= s[j].u; s[j].w ^= s[i].w; }
                    else { s[i].w ^= s[j].w; s[j].u ^= s[i].u; }
                } else {
                    if (dir == 0) { s[i].u ^= s[j].u; s[j].v ^= s[i].v; }
                    else { s[i].v ^= s[j].v; s[j].u ^= s[i].u; }
                }
                reduce_f2(s);
                return true;
            }
        }
    }
    return false;
}

bool plus_move_f2(std::vector<Triple>& s, std::mt19937_64& rng) {
    size_t n = s.size();
    if (n < 2) return false;
    for (int tries = 0; tries < 16; ++tries) {
        size_t i = rng() % n;
        size_t j = rng() % (n - 1);
        if (j >= i) ++j;
        Triple ti = s[i], tj = s[j];
        int axis = rng() % 3;
        Triple a, b, c;
        if (axis == 0) {
            a = {ti.u ^ tj.u, ti.v, ti.w};
            b = {tj.u, ti.v ^ tj.v, ti.w};
            c = {tj.u, tj.v, ti.w ^ tj.w};
        } else if (axis == 1) {
            a = {ti.u, ti.v ^ tj.v, ti.w};
            b = {ti.u ^ tj.u, tj.v, ti.w};
            c = {ti.u, tj.v, ti.w ^ tj.w};
        } else {
            a = {ti.u, ti.v, ti.w ^ tj.w};
            b = {ti.u ^ tj.u, ti.v, tj.w};
            c = {ti.u, ti.v ^ tj.v, tj.w};
        }
        if (a.u == 0 || a.v == 0 || a.w == 0 ||
            b.u == 0 || b.v == 0 || b.w == 0 ||
            c.u == 0 || c.v == 0 || c.w == 0) continue;
        s[i] = a;
        s[j] = b;
        s.push_back(c);
        return true;
    }
    return false;
}

bool targeted_plus_move_f2(std::vector<Triple>& s, std::mt19937_64& rng, bool& hit_target) {
    hit_target = false;
    size_t n = s.size();
    if (n < 2) return false;

    for (int tries = 0; tries < 64; ++tries) {
        size_t i = rng() % n;
        size_t j = rng() % (n - 1);
        if (j >= i) ++j;
        Triple ti = s[i], tj = s[j];
        if (ti.u == tj.u || ti.v == tj.v || ti.w == tj.w) continue;

        for (int axis = 0; axis < 3; ++axis) {
            Triple a, b, c;
            if (axis == 0) {
                a = {ti.u ^ tj.u, ti.v, ti.w};
                b = {tj.u, ti.v ^ tj.v, ti.w};
                c = {tj.u, tj.v, ti.w ^ tj.w};
            } else if (axis == 1) {
                a = {ti.u, ti.v ^ tj.v, ti.w};
                b = {ti.u ^ tj.u, tj.v, ti.w};
                c = {ti.u, tj.v, ti.w ^ tj.w};
            } else {
                a = {ti.u, ti.v, ti.w ^ tj.w};
                b = {ti.u ^ tj.u, ti.v, tj.w};
                c = {ti.u, ti.v ^ tj.v, tj.w};
            }
            if (a.u == 0 || a.v == 0 || a.w == 0 ||
                b.u == 0 || b.v == 0 || b.w == 0 ||
                c.u == 0 || c.v == 0 || c.w == 0) continue;

            uint64_t m_a_u = a.u, m_a_v = a.v, m_a_w = a.w;
            uint64_t m_b_u = b.u, m_b_v = b.v, m_b_w = b.w;
            uint64_t m_c_u = c.u, m_c_v = c.v, m_c_w = c.w;

            bool creates_edge = false;
            for (size_t k = 0; k < n; ++k) {
                if (k == i || k == j) continue;
                const auto& sk = s[k];
                if (sk.u == m_a_u || sk.v == m_a_v || sk.w == m_a_w ||
                    sk.u == m_b_u || sk.v == m_b_v || sk.w == m_b_w ||
                    sk.u == m_c_u || sk.v == m_c_v || sk.w == m_c_w) {
                    creates_edge = true;
                    break;
                }
            }
            if (!creates_edge) continue;

            s[i] = a;
            s[j] = b;
            s.push_back(c);
            hit_target = true;
            return true;
        }
    }
    return plus_move_f2(s, rng);
}

struct PoolEntry {
    std::vector<Triple> s;
    size_t edges = 0;
};

size_t count_edges_f2(const std::vector<Triple>& s) {
    size_t n = s.size(), e = 0;
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = i + 1; j < n; ++j) {
            if (s[i].u == s[j].u) ++e;
            if (s[i].v == s[j].v) ++e;
            if (s[i].w == s[j].w) ++e;
        }
    }
    return e;
}

inline int pair_matches(const Triple& a, const Triple& b) {
    return (a.u == b.u) + (a.v == b.v) + (a.w == b.w);
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: flip_sa_f2 <out_dir> <seconds> <start1.txt> [start2.txt ...]\n";
        return 2;
    }
    std::string out_dir = argv[1];
    double max_seconds = std::atof(argv[2]);
    std::filesystem::create_directories(out_dir);

    std::vector<std::vector<Triple>> starts;
    int min_start_rank = 999999;
    std::vector<Triple> best_init;
    for (int a = 3; a < argc; ++a) {
        auto s = load_f2_from_txt(argv[a]);
        reduce_f2(s);
        if (!verify_f2_455(s)) {
            std::cerr << "ERROR: start scheme " << argv[a] << " failed F2 <4,5,5> verification!\n";
            return 1;
        }
        std::vector<FlipEdge> ed;
        rebuild_edges(s, ed);
        std::cout << "Loaded " << argv[a] << ": F2 rank=" << s.size() << ", initial_edges=" << ed.size() << "\n";
        if (static_cast<int>(s.size()) < min_start_rank) {
            min_start_rank = static_cast<int>(s.size());
            best_init = s;
        }
        starts.push_back(std::move(s));
    }

    static constexpr double kBetas[4] = {0.15, 0.30, 0.50, 0.80};

    std::atomic<int> global_best_rank{min_start_rank};
    int saved_best_rank = 999999;
    std::vector<PoolEntry> best_pool{{best_init, count_edges_f2(best_init)}};
    std::vector<PoolEntry> plus1_pool;
    std::unordered_set<uint64_t> pool_hashes{scheme_hash(best_init)};
    std::unordered_set<uint64_t> saved_hashes;
    std::array<int, 160> saved_per_rank{};
    std::atomic<uint64_t> total_proposals{0};
    std::atomic<uint64_t> total_accepted{0};
    std::atomic<uint64_t> total_saved{0};
    std::atomic<uint64_t> total_targeted_plus{0};

    auto t0 = std::chrono::steady_clock::now();

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        int nthreads = omp_get_num_threads();
        double beta = kBetas[tid % 4];
        std::mt19937_64 rng(0x9a7b5c3d1e0f2468ULL ^ (static_cast<uint64_t>(tid + 1) * 0x9e3779b97f4a7c15ULL));
        std::vector<Triple> cur = starts[tid % starts.size()];
        std::vector<Triple> local_best_scheme = cur;
        int local_best_rank = static_cast<int>(cur.size());
        bool switched_second = false;
        std::vector<FlipEdge> edges;
        rebuild_edges(cur, edges);
        uint64_t since_improve = 0;
        uint64_t local_proposals = 0;
        uint64_t local_accepted = 0;

        auto record_scheme = [&](const std::vector<Triple>& sc, size_t n_edges, double elapsed) {
            int r = static_cast<int>(sc.size());
            uint64_t h = scheme_hash(sc);
            bool should_save = false;
            bool new_best = false;
            bool save_milestone = false;
            #pragma omp critical
            {
                int gbest = global_best_rank.load();
                if (r < gbest) {
                    if (verify_f2_455(sc)) {
                        global_best_rank.store(r);
                        plus1_pool = std::move(best_pool);
                        if (plus1_pool.size() > 4096) plus1_pool.resize(4096);
                        best_pool.clear();
                        best_pool.push_back({sc, n_edges});
                        pool_hashes.clear();
                        pool_hashes.insert(h);
                        new_best = true;
                        if (r <= 75 && r < saved_best_rank) {
                            saved_best_rank = r;
                            save_milestone = true;
                        }
                    }
                } else if (r == gbest && best_pool.size() < 4096 && pool_hashes.find(h) == pool_hashes.end()) {
                    best_pool.push_back({sc, n_edges});
                    pool_hashes.insert(h);
                } else if (r == gbest + 1 && plus1_pool.size() < 4096 && pool_hashes.find(h) == pool_hashes.end()) {
                    plus1_pool.push_back({sc, n_edges});
                    pool_hashes.insert(h);
                }
                if (r <= 75 && saved_hashes.find(h) == saved_hashes.end() && saved_per_rank[r] < 500) {
                    if (new_best || verify_f2_455(sc)) {
                        saved_hashes.insert(h);
                        ++saved_per_rank[r];
                        should_save = true;
                    }
                }
            }
            if (save_milestone) {
                save_f2_scheme(out_dir + "/best_r" + std::to_string(r) + ".txt", sc);
            }
            if (should_save) {
                uint64_t id = total_saved.fetch_add(1) + 1;
                std::string fn = out_dir + "/f2_r" + std::to_string(r) + "_" + std::to_string(id) + ".txt";
                save_f2_scheme(fn, sc);
            }
            if (new_best) {
                std::cout << "[t=" << elapsed << "s, tid=" << tid << ", beta=" << beta
                          << "] NEW F2 BEST rank=" << r << " (edges=" << n_edges << ")" << std::endl;
            }
        };

        record_scheme(cur, edges.size(), 0.0);

        while (true) {
            auto now = std::chrono::steady_clock::now();
            double elapsed = std::chrono::duration<double>(now - t0).count();
            if (elapsed >= max_seconds) break;

            bool in_warmup = (elapsed < 20.0);
            if (in_warmup && elapsed >= 10.0 && !switched_second) {
                switched_second = true;
                size_t next_idx = static_cast<size_t>(tid + nthreads);
                if (next_idx < starts.size()) {
                    cur = starts[next_idx];
                    local_best_scheme = cur;
                    local_best_rank = static_cast<int>(cur.size());
                    rebuild_edges(cur, edges);
                    since_improve = 0;
                    record_scheme(cur, edges.size(), elapsed);
                }
            }

            int gbest = global_best_rank.load(std::memory_order_relaxed);
            int ref_best = in_warmup ? local_best_rank : gbest;
            int max_walk_rank = std::max(ref_best + 6, 82);

            if (since_improve > 120000 || static_cast<int>(cur.size()) > max_walk_rank) {
                if (in_warmup) {
                    cur = local_best_scheme;
                } else {
                    #pragma omp critical
                    {
                        const auto& pool = (!plus1_pool.empty() && (rng() % 10 < 3)) ? plus1_pool : best_pool;
                        size_t i1 = rng() % pool.size();
                        size_t i2 = rng() % pool.size();
                        cur = (pool[i1].edges >= pool[i2].edges) ? pool[i1].s : pool[i2].s;
                    }
                }
                rebuild_edges(cur, edges);
                since_improve = 0;
            }

            if (!in_warmup && local_accepted > 0 && (local_accepted % 1000) == 0) {
                int r_cur = static_cast<int>(cur.size());
                if (r_cur == gbest || r_cur == gbest + 1) {
                    size_t ne = edges.size();
                    #pragma omp critical
                    {
                        int gb_now = global_best_rank.load();
                        if (r_cur == gb_now) {
                            if (best_pool.size() < 4096) best_pool.push_back({cur, ne});
                            else best_pool[rng() % 4096] = {cur, ne};
                        } else if (r_cur == gb_now + 1) {
                            if (plus1_pool.size() < 4096) plus1_pool.push_back({cur, ne});
                            else plus1_pool[rng() % 4096] = {cur, ne};
                        }
                    }
                }
            }

            if (!edges.empty()) {
                const auto e = edges[rng() % edges.size()];
                uint16_t i = e.i, j = e.j;
                int dir = rng() & 1;

                Triple ti2 = cur[i], tj2 = cur[j];
                if (e.axis == 0) {
                    if (dir == 0) { ti2.v ^= tj2.v; tj2.w ^= ti2.w; }
                    else { ti2.w ^= tj2.w; tj2.v ^= ti2.v; }
                } else if (e.axis == 1) {
                    if (dir == 0) { ti2.u ^= tj2.u; tj2.w ^= ti2.w; }
                    else { ti2.w ^= tj2.w; tj2.u ^= ti2.u; }
                } else {
                    if (dir == 0) { ti2.u ^= tj2.u; tj2.v ^= ti2.v; }
                    else { ti2.v ^= tj2.v; tj2.u ^= ti2.u; }
                }

                ++local_proposals;
                ++since_improve;

                bool immediate_reduce = (ti2.u == 0 || ti2.v == 0 || ti2.w == 0 ||
                                         tj2.u == 0 || tj2.v == 0 || tj2.w == 0 ||
                                         pair_matches(ti2, tj2) >= 2);
                int old_deg = pair_matches(cur[i], cur[j]);
                int new_deg = pair_matches(ti2, tj2);
                size_t n_cur = cur.size();
                if (!immediate_reduce) {
                    for (size_t k = 0; k < n_cur; ++k) {
                        if (k == i || k == j) continue;
                        old_deg += pair_matches(cur[i], cur[k]) + pair_matches(cur[j], cur[k]);
                        int mi = pair_matches(ti2, cur[k]);
                        int mj = pair_matches(tj2, cur[k]);
                        if (mi >= 2 || mj >= 2) {
                            immediate_reduce = true;
                            break;
                        }
                        new_deg += mi + mj;
                    }
                }

                bool accept = immediate_reduce || (new_deg >= old_deg);
                if (!accept) {
                    int delta = new_deg - old_deg; // negative
                    double prob = std::exp(beta * static_cast<double>(delta));
                    double u01 = static_cast<double>(rng() >> 11) * (1.0 / 9007199254740992.0);
                    accept = (u01 < prob);
                }

                if (accept) {
                    cur[i] = ti2;
                    cur[j] = tj2;
                    ++local_accepted;

                    bool need_reduce = update_edges_pair(cur, edges, i, j);
                    if (need_reduce || (local_accepted & 31) == 0) {
                        if (reduce_f2(cur)) {
                            rebuild_edges(cur, edges);
                            since_improve = 0;
                            if (static_cast<int>(cur.size()) < local_best_rank) {
                                local_best_rank = static_cast<int>(cur.size());
                                local_best_scheme = cur;
                            }
                            record_scheme(cur, edges.size(), elapsed);
                            while (try_reducing_flip(cur, edges)) {
                                rebuild_edges(cur, edges);
                                if (static_cast<int>(cur.size()) < local_best_rank) {
                                    local_best_rank = static_cast<int>(cur.size());
                                    local_best_scheme = cur;
                                }
                                record_scheme(cur, edges.size(), elapsed);
                            }
                        } else if ((local_accepted & 31) == 0) {
                            if (try_reducing_flip(cur, edges)) {
                                rebuild_edges(cur, edges);
                                since_improve = 0;
                                if (static_cast<int>(cur.size()) < local_best_rank) {
                                    local_best_rank = static_cast<int>(cur.size());
                                    local_best_scheme = cur;
                                }
                                record_scheme(cur, edges.size(), elapsed);
                                while (try_reducing_flip(cur, edges)) {
                                    rebuild_edges(cur, edges);
                                    if (static_cast<int>(cur.size()) < local_best_rank) {
                                        local_best_rank = static_cast<int>(cur.size());
                                        local_best_scheme = cur;
                                    }
                                    record_scheme(cur, edges.size(), elapsed);
                                }
                            }
                        }
                    }
                }
            } else {
                ++since_improve;
                bool hit = false;
                if (static_cast<int>(cur.size()) < max_walk_rank && targeted_plus_move_f2(cur, rng, hit)) {
                    if (hit) total_targeted_plus.fetch_add(1, std::memory_order_relaxed);
                    reduce_f2(cur);
                    rebuild_edges(cur, edges);
                } else {
                    since_improve = 200000;
                }
            }

            if (since_improve > 0 && (since_improve % 5000 == 0) && static_cast<int>(cur.size()) < gbest + 4) {
                bool hit = false;
                if (targeted_plus_move_f2(cur, rng, hit)) {
                    if (hit) total_targeted_plus.fetch_add(1, std::memory_order_relaxed);
                    if (reduce_f2(cur)) {
                        if (static_cast<int>(cur.size()) < local_best_rank) {
                            local_best_rank = static_cast<int>(cur.size());
                            local_best_scheme = cur;
                        }
                        rebuild_edges(cur, edges);
                        record_scheme(cur, edges.size(), elapsed);
                    } else {
                        rebuild_edges(cur, edges);
                    }
                }
            }

            if ((local_proposals & 0x3FFF) == 0) {
                total_proposals.fetch_add(local_proposals, std::memory_order_relaxed);
                total_accepted.fetch_add(local_accepted, std::memory_order_relaxed);
                local_proposals = 0;
                local_accepted = 0;
            }
        }
        total_proposals.fetch_add(local_proposals, std::memory_order_relaxed);
        total_accepted.fetch_add(local_accepted, std::memory_order_relaxed);
    }

    auto elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "Done F2 SA in " << elapsed << "s. Best F2 rank=" << global_best_rank.load()
              << ", total_proposals=" << total_proposals.load()
              << ", total_accepted=" << total_accepted.load()
              << ", targeted_plus_hits=" << total_targeted_plus.load()
              << ", candidates_saved=" << total_saved.load() << "\n";
    for (int r = 60; r <= 75; ++r) {
        if (saved_per_rank[r] > 0) {
            std::cout << "  rank " << r << ": " << saved_per_rank[r] << " candidates saved\n";
        }
    }
    return 0;
}
