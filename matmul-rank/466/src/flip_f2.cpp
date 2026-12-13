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
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <unordered_set>
#include <vector>

namespace {

constexpr int NU = 24;
constexpr int NV = 36;
constexpr int NW = 24;

struct Triple {
    uint64_t u = 0; // 24 bits
    uint64_t v = 0; // 36 bits
    uint64_t w = 0; // 24 bits
};

struct FlipEdge {
    uint16_t i, j;
    uint8_t axis; // 0: u_i==u_j, 1: v_i==v_j, 2: w_i==w_j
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
        s[i] = a;
        s[j] = b;
        s.push_back(c);
        return true;
    }
    return false;
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: flip_f2 <out_dir> <seconds> <start1.txt> [start2.txt ...]\n";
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
        if (!verify_f2_466(s)) {
            std::cerr << "ERROR: start scheme " << argv[a] << " failed F2 verification!\n";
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

    std::atomic<int> global_best_rank{min_start_rank};
    int saved_best_rank = 999999;
    std::vector<std::vector<Triple>> best_pool{best_init};
    std::vector<std::vector<Triple>> plus1_pool;
    std::unordered_set<uint64_t> pool_hashes{scheme_hash(best_init)};
    std::unordered_set<uint64_t> saved_hashes;
    std::array<int, 160> saved_per_rank{};
    std::atomic<uint64_t> total_flips{0};
    std::atomic<uint64_t> total_saved{0};

    auto t0 = std::chrono::steady_clock::now();

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        int nthreads = omp_get_num_threads();
        std::mt19937_64 rng(0x517cc1b727220a95ULL ^ (static_cast<uint64_t>(tid + 1) * 0x9e3779b97f4a7c15ULL));
        std::vector<Triple> cur = starts[tid % starts.size()];
        std::vector<Triple> local_best_scheme = cur;
        int local_best_rank = static_cast<int>(cur.size());
        bool switched_second = false;
        std::vector<FlipEdge> edges;
        rebuild_edges(cur, edges);
        uint64_t since_improve = 0;
        uint64_t local_flips = 0;

        auto record_scheme = [&](const std::vector<Triple>& sc, double elapsed) {
            int r = static_cast<int>(sc.size());
            uint64_t h = scheme_hash(sc);
            bool should_save = false;
            bool new_best = false;
            bool save_milestone = false;
            #pragma omp critical
            {
                int gbest = global_best_rank.load();
                if (r < gbest) {
                    if (verify_f2_466(sc)) {
                        global_best_rank.store(r);
                        plus1_pool = std::move(best_pool);
                        if (plus1_pool.size() > 256) plus1_pool.resize(256);
                        best_pool.clear();
                        best_pool.push_back(sc);
                        pool_hashes.insert(h);
                        new_best = true;
                        if (r <= 106 && r < saved_best_rank) {
                            saved_best_rank = r;
                            save_milestone = true;
                        }
                    }
                } else if (r == gbest && best_pool.size() < 256 && pool_hashes.find(h) == pool_hashes.end()) {
                    best_pool.push_back(sc);
                    pool_hashes.insert(h);
                } else if (r == gbest + 1 && plus1_pool.size() < 256 && pool_hashes.find(h) == pool_hashes.end()) {
                    plus1_pool.push_back(sc);
                    pool_hashes.insert(h);
                }
                if (r <= 104 && saved_hashes.find(h) == saved_hashes.end() && saved_per_rank[r] < 100) {
                    if (new_best || verify_f2_466(sc)) {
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
                std::cout << "[t=" << elapsed << "s, tid=" << tid << "] NEW F2 BEST rank=" << r << std::endl;
            }
        };

        // Record initial thread start in case it's already <= min_start_rank
        record_scheme(cur, 0.0);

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
                    record_scheme(cur, elapsed);
                }
            }

            int gbest = global_best_rank.load(std::memory_order_relaxed);
            int ref_best = in_warmup ? local_best_rank : gbest;
            int max_walk_rank = std::max(ref_best + 4, 112);

            if (since_improve > 18000 || static_cast<int>(cur.size()) > max_walk_rank) {
                if (in_warmup) {
                    cur = local_best_scheme;
                } else {
                    #pragma omp critical
                    {
                        if (!plus1_pool.empty() && (rng() % 10 < 3)) {
                            cur = plus1_pool[rng() % plus1_pool.size()];
                        } else {
                            cur = best_pool[rng() % best_pool.size()];
                        }
                    }
                }
                rebuild_edges(cur, edges);
                since_improve = 0;
            }

            if (!edges.empty()) {
                const auto e = edges[rng() % edges.size()];
                uint16_t i = e.i, j = e.j;
                int dir = rng() & 1;
                if (e.axis == 0) {
                    if (dir == 0) { cur[i].v ^= cur[j].v; cur[j].w ^= cur[i].w; }
                    else { cur[i].w ^= cur[j].w; cur[j].v ^= cur[i].v; }
                } else if (e.axis == 1) {
                    if (dir == 0) { cur[i].u ^= cur[j].u; cur[j].w ^= cur[i].w; }
                    else { cur[i].w ^= cur[j].w; cur[j].u ^= cur[i].u; }
                } else {
                    if (dir == 0) { cur[i].u ^= cur[j].u; cur[j].v ^= cur[i].v; }
                    else { cur[i].v ^= cur[j].v; cur[j].u ^= cur[i].u; }
                }
                ++local_flips;
                ++since_improve;

                bool need_reduce = update_edges_pair(cur, edges, i, j);
                if (need_reduce || (local_flips & 31) == 0) {
                    if (reduce_f2(cur)) {
                        rebuild_edges(cur, edges);
                        since_improve = 0;
                        if (static_cast<int>(cur.size()) < local_best_rank) {
                            local_best_rank = static_cast<int>(cur.size());
                            local_best_scheme = cur;
                        }
                        record_scheme(cur, elapsed);
                        while (try_reducing_flip(cur, edges)) {
                            rebuild_edges(cur, edges);
                            if (static_cast<int>(cur.size()) < local_best_rank) {
                                local_best_rank = static_cast<int>(cur.size());
                                local_best_scheme = cur;
                            }
                            record_scheme(cur, elapsed);
                        }
                    } else if ((local_flips & 31) == 0) {
                        if (try_reducing_flip(cur, edges)) {
                            rebuild_edges(cur, edges);
                            since_improve = 0;
                            if (static_cast<int>(cur.size()) < local_best_rank) {
                                local_best_rank = static_cast<int>(cur.size());
                                local_best_scheme = cur;
                            }
                            record_scheme(cur, elapsed);
                            while (try_reducing_flip(cur, edges)) {
                                rebuild_edges(cur, edges);
                                if (static_cast<int>(cur.size()) < local_best_rank) {
                                    local_best_rank = static_cast<int>(cur.size());
                                    local_best_scheme = cur;
                                }
                                record_scheme(cur, elapsed);
                            }
                        }
                    }
                }
            } else {
                if (static_cast<int>(cur.size()) < max_walk_rank && plus_move_f2(cur, rng)) {
                    rebuild_edges(cur, edges);
                } else {
                    since_improve = 100000;
                }
            }

            if (since_improve > 0 && (since_improve % 2500 == 0) && static_cast<int>(cur.size()) < ref_best + 4) {
                int nplus = (rng() & 1) ? 2 : 1;
                for (int k = 0; k < nplus && static_cast<int>(cur.size()) < max_walk_rank; ++k) {
                    plus_move_f2(cur, rng);
                }
                rebuild_edges(cur, edges);
            }

            if ((local_flips & 0x3FFF) == 0) {
                total_flips.fetch_add(local_flips, std::memory_order_relaxed);
                local_flips = 0;
            }
        }
        total_flips.fetch_add(local_flips, std::memory_order_relaxed);
    }

    auto elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "Done F2 in " << elapsed << "s. Best F2 rank=" << global_best_rank.load()
              << ", total_flips=" << total_flips.load()
              << ", candidates_saved=" << total_saved.load() << "\n";
    return 0;
}
