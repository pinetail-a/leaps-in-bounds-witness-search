#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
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
    std::array<int8_t, NU> u{};
    std::array<int8_t, NV> v{};
    std::array<int8_t, NW> w{};
    uint64_t hu = 0, hv = 0, hw = 0;
    int8_t su = 0, sv = 0, sw = 0;
};

template <size_t N>
inline void compute_canon_hash(const std::array<int8_t, N>& a, uint64_t& h_out, int8_t& s_out) {
    int8_t s = 0;
    for (size_t i = 0; i < N; ++i) {
        if (a[i] != 0) {
            s = (a[i] > 0) ? 1 : -1;
            break;
        }
    }
    s_out = s;
    if (s == 0) {
        h_out = 0;
        return;
    }
    uint64_t h = 0x9e3779b97f4a7c15ULL;
    for (size_t i = 0; i < N; ++i) {
        uint64_t x = static_cast<uint64_t>(static_cast<int64_t>(a[i] * s) + 128);
        h ^= (x + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2));
        h *= 0xbf58476d1ce4e5b9ULL;
        h ^= h >> 31;
    }
    h_out = h ? h : 1;
}

inline void refresh_triple(Triple& t) {
    compute_canon_hash(t.u, t.hu, t.su);
    compute_canon_hash(t.v, t.hv, t.sv);
    compute_canon_hash(t.w, t.hw, t.sw);
}

template <size_t N>
inline int match_sign(const std::array<int8_t, N>& a, uint64_t ha, int8_t sa,
                      const std::array<int8_t, N>& b, uint64_t hb, int8_t sb) {
    if (sa == 0 || sb == 0 || ha != hb) return 0;
    int s = sa * sb;
    for (size_t i = 0; i < N; ++i) {
        if (a[i] != static_cast<int8_t>(s * b[i])) return 0;
    }
    return s;
}

template <size_t N>
inline bool add_scaled_bounded(const std::array<int8_t, N>& a, const std::array<int8_t, N>& b,
                               int sb, int B, std::array<int8_t, N>& out) {
    for (size_t i = 0; i < N; ++i) {
        int val = static_cast<int>(a[i]) + sb * static_cast<int>(b[i]);
        if (val > B || val < -B) return false;
        out[i] = static_cast<int8_t>(val);
    }
    return true;
}

inline void normalize_signs(Triple& t) {
    if (t.su < 0) {
        for (auto& x : t.u) x = -x;
        for (auto& x : t.w) x = -x;
        t.su = 1;
        t.sw = -t.sw;
    }
    if (t.sv < 0) {
        for (auto& x : t.v) x = -x;
        for (auto& x : t.w) x = -x;
        t.sv = 1;
        t.sw = -t.sw;
    }
}

bool verify_exact_455(const std::vector<Triple>& scheme) {
    std::vector<int32_t> T(NU * NV * NW, 0);
    for (const auto& t : scheme) {
        for (int a = 0; a < NU; ++a) {
            int ua = t.u[a];
            if (!ua) continue;
            for (int b = 0; b < NV; ++b) {
                int uavb = ua * t.v[b];
                if (!uavb) continue;
                int32_t* row = &T[(a * NV + b) * NW];
                for (int c = 0; c < NW; ++c) {
                    row[c] += uavb * t.w[c];
                }
            }
        }
    }
    for (int a = 0; a < NU; ++a) {
        int i = a / 5, j = a % 5;
        for (int b = 0; b < NV; ++b) {
            int j2 = b / 5, k = b % 5;
            for (int c = 0; c < NW; ++c) {
                int k2 = c / 4, i2 = c % 4;
                int32_t expected = (i == i2 && j == j2 && k == k2) ? 1 : 0;
                if (T[(a * NV + b) * NW + c] != expected) return false;
            }
        }
    }
    return true;
}

uint64_t scheme_hash(std::vector<Triple> s) {
    std::sort(s.begin(), s.end(), [](const Triple& a, const Triple& b) {
        if (a.hu != b.hu) return a.hu < b.hu;
        if (a.hv != b.hv) return a.hv < b.hv;
        return a.hw < b.hw;
    });
    uint64_t h = 0x123456789abcdef0ULL;
    for (const auto& t : s) {
        uint64_t x = t.hu ^ (t.hv * 0x9e3779b97f4a7c15ULL) ^ (t.hw * 0xbf58476d1ce4e5b9ULL);
        h ^= x + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        h *= 0x94d049bb133111ebULL;
    }
    return h;
}

std::vector<Triple> load_scheme(const std::string& path) {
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
        for (int i = 0; i < NU; ++i) { int x; iss >> x; t.u[i] = static_cast<int8_t>(x); }
        for (int i = 0; i < NV; ++i) { int x; iss >> x; t.v[i] = static_cast<int8_t>(x); }
        for (int i = 0; i < NW; ++i) { int x; iss >> x; t.w[i] = static_cast<int8_t>(x); }
        if (!iss) continue;
        refresh_triple(t);
        normalize_signs(t);
        res.push_back(t);
    }
    return res;
}

void save_scheme(const std::string& path, const std::vector<Triple>& scheme) {
    std::ofstream ofs(path);
    for (const auto& t : scheme) {
        for (int i = 0; i < NU; ++i) ofs << (i ? " " : "") << static_cast<int>(t.u[i]);
        ofs << " ; ";
        for (int i = 0; i < NV; ++i) ofs << (i ? " " : "") << static_cast<int>(t.v[i]);
        ofs << " ; ";
        for (int i = 0; i < NW; ++i) ofs << (i ? " " : "") << static_cast<int>(t.w[i]);
        ofs << "\n";
    }
}

bool reduce_direct(std::vector<Triple>& s, int B) {
    bool changed_any = false;
    while (true) {
        bool changed = false;
        for (size_t i = 0; i < s.size();) {
            if (s[i].su == 0 || s[i].sv == 0 || s[i].sw == 0) {
                s[i] = s.back();
                s.pop_back();
                changed = true;
            } else {
                ++i;
            }
        }
        size_t n = s.size();
        for (size_t i = 0; i < n && !changed; ++i) {
            for (size_t j = i + 1; j < n; ++j) {
                int su = match_sign(s[i].u, s[i].hu, s[i].su, s[j].u, s[j].hu, s[j].su);
                int sv = match_sign(s[i].v, s[i].hv, s[i].sv, s[j].v, s[j].hv, s[j].sv);
                if (su && sv) {
                    std::array<int8_t, NW> nw;
                    if (add_scaled_bounded(s[i].w, s[j].w, su * sv, B, nw)) {
                        s[i].w = nw;
                        refresh_triple(s[i]);
                        normalize_signs(s[i]);
                        s[j] = s.back();
                        s.pop_back();
                        changed = true;
                        break;
                    }
                }
                int sw = match_sign(s[i].w, s[i].hw, s[i].sw, s[j].w, s[j].hw, s[j].sw);
                if (su && sw) {
                    std::array<int8_t, NV> nv;
                    if (add_scaled_bounded(s[i].v, s[j].v, su * sw, B, nv)) {
                        s[i].v = nv;
                        refresh_triple(s[i]);
                        normalize_signs(s[i]);
                        s[j] = s.back();
                        s.pop_back();
                        changed = true;
                        break;
                    }
                }
                if (sv && sw) {
                    std::array<int8_t, NU> nu;
                    if (add_scaled_bounded(s[i].u, s[j].u, sv * sw, B, nu)) {
                        s[i].u = nu;
                        refresh_triple(s[i]);
                        normalize_signs(s[i]);
                        s[j] = s.back();
                        s.pop_back();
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

bool try_reducing_flip(std::vector<Triple>& s, int B) {
    size_t n = s.size();
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) {
            if (i == j) continue;
            if (int su = match_sign(s[i].u, s[i].hu, s[i].su, s[j].u, s[j].hu, s[j].su)) {
                std::array<int8_t, NV> vi2;
                std::array<int8_t, NW> wj2;
                if (add_scaled_bounded(s[i].v, s[j].v, su, B, vi2) &&
                    add_scaled_bounded(s[j].w, s[i].w, -1, B, wj2)) {
                    uint64_t hvi2, hwj2;
                    int8_t svi2, swj2;
                    compute_canon_hash(vi2, hvi2, svi2);
                    compute_canon_hash(wj2, hwj2, swj2);
                    bool reduces = (svi2 == 0 || swj2 == 0);
                    if (!reduces) {
                        for (size_t k = 0; k < n && !reduces; ++k) {
                            if (k == i || k == j) continue;
                            if (match_sign(vi2, hvi2, svi2, s[k].v, s[k].hv, s[k].sv) &&
                                (match_sign(s[i].u, s[i].hu, s[i].su, s[k].u, s[k].hu, s[k].su) ||
                                 match_sign(s[i].w, s[i].hw, s[i].sw, s[k].w, s[k].hw, s[k].sw)))
                                reduces = true;
                            if (match_sign(wj2, hwj2, swj2, s[k].w, s[k].hw, s[k].sw) &&
                                (match_sign(s[j].u, s[j].hu, s[j].su, s[k].u, s[k].hu, s[k].su) ||
                                 match_sign(s[j].v, s[j].hv, s[j].sv, s[k].v, s[k].hv, s[k].sv)))
                                reduces = true;
                        }
                    }
                    if (reduces) {
                        s[i].v = vi2; s[j].w = wj2;
                        refresh_triple(s[i]); refresh_triple(s[j]);
                        normalize_signs(s[i]); normalize_signs(s[j]);
                        reduce_direct(s, B);
                        return true;
                    }
                }
            }
            if (int sv = match_sign(s[i].v, s[i].hv, s[i].sv, s[j].v, s[j].hv, s[j].sv)) {
                std::array<int8_t, NU> ui2;
                std::array<int8_t, NW> wj2;
                if (add_scaled_bounded(s[i].u, s[j].u, sv, B, ui2) &&
                    add_scaled_bounded(s[j].w, s[i].w, -1, B, wj2)) {
                    uint64_t hui2, hwj2;
                    int8_t sui2, swj2;
                    compute_canon_hash(ui2, hui2, sui2);
                    compute_canon_hash(wj2, hwj2, swj2);
                    bool reduces = (sui2 == 0 || swj2 == 0);
                    if (!reduces) {
                        for (size_t k = 0; k < n && !reduces; ++k) {
                            if (k == i || k == j) continue;
                            if (match_sign(ui2, hui2, sui2, s[k].u, s[k].hu, s[k].su) &&
                                (match_sign(s[i].v, s[i].hv, s[i].sv, s[k].v, s[k].hv, s[k].sv) ||
                                 match_sign(s[i].w, s[i].hw, s[i].sw, s[k].w, s[k].hw, s[k].sw)))
                                reduces = true;
                            if (match_sign(wj2, hwj2, swj2, s[k].w, s[k].hw, s[k].sw) &&
                                (match_sign(s[j].u, s[j].hu, s[j].su, s[k].u, s[k].hu, s[k].su) ||
                                 match_sign(s[j].v, s[j].hv, s[j].sv, s[k].v, s[k].hv, s[k].sv)))
                                reduces = true;
                        }
                    }
                    if (reduces) {
                        s[i].u = ui2; s[j].w = wj2;
                        refresh_triple(s[i]); refresh_triple(s[j]);
                        normalize_signs(s[i]); normalize_signs(s[j]);
                        reduce_direct(s, B);
                        return true;
                    }
                }
            }
            if (int sw = match_sign(s[i].w, s[i].hw, s[i].sw, s[j].w, s[j].hw, s[j].sw)) {
                std::array<int8_t, NU> ui2;
                std::array<int8_t, NV> vj2;
                if (add_scaled_bounded(s[i].u, s[j].u, sw, B, ui2) &&
                    add_scaled_bounded(s[j].v, s[i].v, -1, B, vj2)) {
                    uint64_t hui2, hvj2;
                    int8_t sui2, svj2;
                    compute_canon_hash(ui2, hui2, sui2);
                    compute_canon_hash(vj2, hvj2, svj2);
                    bool reduces = (sui2 == 0 || svj2 == 0);
                    if (!reduces) {
                        for (size_t k = 0; k < n && !reduces; ++k) {
                            if (k == i || k == j) continue;
                            if (match_sign(ui2, hui2, sui2, s[k].u, s[k].hu, s[k].su) &&
                                (match_sign(s[i].v, s[i].hv, s[i].sv, s[k].v, s[k].hv, s[k].sv) ||
                                 match_sign(s[i].w, s[i].hw, s[i].sw, s[k].w, s[k].hw, s[k].sw)))
                                reduces = true;
                            if (match_sign(vj2, hvj2, svj2, s[k].v, s[k].hv, s[k].sv) &&
                                (match_sign(s[j].u, s[j].hu, s[j].su, s[k].u, s[k].hu, s[k].su) ||
                                 match_sign(s[j].w, s[j].hw, s[j].sw, s[k].w, s[k].hw, s[k].sw)))
                                reduces = true;
                        }
                    }
                    if (reduces) {
                        s[i].u = ui2; s[j].v = vj2;
                        refresh_triple(s[i]); refresh_triple(s[j]);
                        normalize_signs(s[i]); normalize_signs(s[j]);
                        reduce_direct(s, B);
                        return true;
                    }
                }
            }
        }
    }
    return false;
}

struct FlipCand {
    uint16_t i, j;
    uint8_t mode;
    int8_t sign;
};

bool random_flip(std::vector<Triple>& s, int B, std::mt19937_64& rng, std::vector<FlipCand>& cands) {
    cands.clear();
    size_t n = s.size();
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = i + 1; j < n; ++j) {
            if (int su = match_sign(s[i].u, s[i].hu, s[i].su, s[j].u, s[j].hu, s[j].su)) {
                cands.push_back({static_cast<uint16_t>(i), static_cast<uint16_t>(j), 0, static_cast<int8_t>(su)});
                cands.push_back({static_cast<uint16_t>(j), static_cast<uint16_t>(i), 0, static_cast<int8_t>(su)});
                cands.push_back({static_cast<uint16_t>(i), static_cast<uint16_t>(j), 1, static_cast<int8_t>(su)});
                cands.push_back({static_cast<uint16_t>(j), static_cast<uint16_t>(i), 1, static_cast<int8_t>(su)});
            }
            if (int sv = match_sign(s[i].v, s[i].hv, s[i].sv, s[j].v, s[j].hv, s[j].sv)) {
                cands.push_back({static_cast<uint16_t>(i), static_cast<uint16_t>(j), 2, static_cast<int8_t>(sv)});
                cands.push_back({static_cast<uint16_t>(j), static_cast<uint16_t>(i), 2, static_cast<int8_t>(sv)});
                cands.push_back({static_cast<uint16_t>(i), static_cast<uint16_t>(j), 3, static_cast<int8_t>(sv)});
                cands.push_back({static_cast<uint16_t>(j), static_cast<uint16_t>(i), 3, static_cast<int8_t>(sv)});
            }
            if (int sw = match_sign(s[i].w, s[i].hw, s[i].sw, s[j].w, s[j].hw, s[j].sw)) {
                cands.push_back({static_cast<uint16_t>(i), static_cast<uint16_t>(j), 4, static_cast<int8_t>(sw)});
                cands.push_back({static_cast<uint16_t>(j), static_cast<uint16_t>(i), 4, static_cast<int8_t>(sw)});
                cands.push_back({static_cast<uint16_t>(i), static_cast<uint16_t>(j), 5, static_cast<int8_t>(sw)});
                cands.push_back({static_cast<uint16_t>(j), static_cast<uint16_t>(i), 5, static_cast<int8_t>(sw)});
            }
        }
    }
    if (cands.empty()) return false;

    for (int tries = 0; tries < 32; ++tries) {
        const auto& c = cands[rng() % cands.size()];
        size_t i = c.i, j = c.j;
        int sig = c.sign;
        if (c.mode == 0) {
            std::array<int8_t, NV> vi2; std::array<int8_t, NW> wj2;
            if (add_scaled_bounded(s[i].v, s[j].v, sig, B, vi2) &&
                add_scaled_bounded(s[j].w, s[i].w, -1, B, wj2)) {
                s[i].v = vi2; s[j].w = wj2;
                refresh_triple(s[i]); refresh_triple(s[j]);
                normalize_signs(s[i]); normalize_signs(s[j]);
                return true;
            }
        } else if (c.mode == 1) {
            std::array<int8_t, NW> wi2; std::array<int8_t, NV> vj2;
            if (add_scaled_bounded(s[i].w, s[j].w, sig, B, wi2) &&
                add_scaled_bounded(s[j].v, s[i].v, -1, B, vj2)) {
                s[i].w = wi2; s[j].v = vj2;
                refresh_triple(s[i]); refresh_triple(s[j]);
                normalize_signs(s[i]); normalize_signs(s[j]);
                return true;
            }
        } else if (c.mode == 2) {
            std::array<int8_t, NU> ui2; std::array<int8_t, NW> wj2;
            if (add_scaled_bounded(s[i].u, s[j].u, sig, B, ui2) &&
                add_scaled_bounded(s[j].w, s[i].w, -1, B, wj2)) {
                s[i].u = ui2; s[j].w = wj2;
                refresh_triple(s[i]); refresh_triple(s[j]);
                normalize_signs(s[i]); normalize_signs(s[j]);
                return true;
            }
        } else if (c.mode == 3) {
            std::array<int8_t, NW> wi2; std::array<int8_t, NU> uj2;
            if (add_scaled_bounded(s[i].w, s[j].w, sig, B, wi2) &&
                add_scaled_bounded(s[j].u, s[i].u, -1, B, uj2)) {
                s[i].w = wi2; s[j].u = uj2;
                refresh_triple(s[i]); refresh_triple(s[j]);
                normalize_signs(s[i]); normalize_signs(s[j]);
                return true;
            }
        } else if (c.mode == 4) {
            std::array<int8_t, NU> ui2; std::array<int8_t, NV> vj2;
            if (add_scaled_bounded(s[i].u, s[j].u, sig, B, ui2) &&
                add_scaled_bounded(s[j].v, s[i].v, -1, B, vj2)) {
                s[i].u = ui2; s[j].v = vj2;
                refresh_triple(s[i]); refresh_triple(s[j]);
                normalize_signs(s[i]); normalize_signs(s[j]);
                return true;
            }
        } else {
            std::array<int8_t, NV> vi2; std::array<int8_t, NU> uj2;
            if (add_scaled_bounded(s[i].v, s[j].v, sig, B, vi2) &&
                add_scaled_bounded(s[j].u, s[i].u, -1, B, uj2)) {
                s[i].v = vi2; s[j].u = uj2;
                refresh_triple(s[i]); refresh_triple(s[j]);
                normalize_signs(s[i]); normalize_signs(s[j]);
                return true;
            }
        }
    }
    return false;
}

bool try_plus_move(std::vector<Triple>& s, int B, std::mt19937_64& rng) {
    size_t n = s.size();
    if (n < 2) return false;
    for (int tries = 0; tries < 64; ++tries) {
        size_t i = rng() % n;
        size_t j = rng() % (n - 1);
        if (j >= i) ++j;
        Triple ti = s[i], tj = s[j];
        if (rng() & 1) { for (auto& x : tj.u) x = -x; for (auto& x : tj.w) x = -x; }
        if (rng() & 1) { for (auto& x : tj.v) x = -x; for (auto& x : tj.w) x = -x; }

        Triple a, b, c;
        int axis = rng() % 3;
        bool ok = false;
        if (axis == 0) {
            a.u = ti.u; a.v = ti.v;
            b.v = tj.v; b.w = tj.w;
            c.u = ti.u; c.w = tj.w;
            ok = add_scaled_bounded(ti.w, tj.w, -1, B, a.w) &&
                 add_scaled_bounded(tj.u, ti.u, -1, B, b.u) &&
                 add_scaled_bounded(ti.v, tj.v, +1, B, c.v);
        } else if (axis == 1) {
            a.u = ti.u; a.w = ti.w;
            b.u = tj.u; b.v = tj.v;
            c.v = tj.v; c.w = ti.w;
            ok = add_scaled_bounded(ti.v, tj.v, -1, B, a.v) &&
                 add_scaled_bounded(tj.w, ti.w, -1, B, b.w) &&
                 add_scaled_bounded(ti.u, tj.u, +1, B, c.u);
        } else {
            a.v = ti.v; a.w = ti.w;
            b.u = tj.u; b.w = tj.w;
            c.u = tj.u; c.v = ti.v;
            ok = add_scaled_bounded(ti.u, tj.u, -1, B, a.u) &&
                 add_scaled_bounded(tj.v, ti.v, -1, B, b.v) &&
                 add_scaled_bounded(ti.w, tj.w, +1, B, c.w);
        }
        if (!ok) continue;
        refresh_triple(a); normalize_signs(a);
        refresh_triple(b); normalize_signs(b);
        refresh_triple(c); normalize_signs(c);
        if (a.su == 0 || a.sv == 0 || a.sw == 0 ||
            b.su == 0 || b.sv == 0 || b.sw == 0 ||
            c.su == 0 || c.sv == 0 || c.sw == 0) continue;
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
        std::cerr << "Usage: flip_z <out_prefix> <seconds> <start1.txt> [start2.txt ...]\n";
        return 2;
    }
    std::string out_prefix = argv[1];
    double max_seconds = std::atof(argv[2]);

    std::vector<std::vector<Triple>> starts;
    int min_r = 999999;
    std::vector<Triple> best_init;
    for (int a = 3; a < argc; ++a) {
        auto s = load_scheme(argv[a]);
        if (!verify_exact_455(s)) {
            std::cerr << "ERROR: start scheme " << argv[a] << " failed exact <4,5,5> verification!\n";
            return 1;
        }
        std::cout << "Loaded " << argv[a] << " rank=" << s.size() << " (exact verified)\n";
        if (static_cast<int>(s.size()) < min_r) {
            min_r = static_cast<int>(s.size());
            best_init = s;
        }
        starts.push_back(std::move(s));
    }

    std::atomic<int> global_best_rank{min_r};
    std::vector<std::vector<Triple>> best_pool{best_init};
    std::unordered_set<uint64_t> pool_hashes{scheme_hash(best_init)};
    std::atomic<uint64_t> total_flips{0};
    std::atomic<uint64_t> total_pluses{0};
    auto t0 = std::chrono::steady_clock::now();

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        int B = 1 + (tid % 4);
        std::mt19937_64 rng(0x9e3779b97f4a7c15ULL ^ (static_cast<uint64_t>(tid + 1) * 0xbf58476d1ce4e5b9ULL));

        std::vector<Triple> cur = starts[tid % starts.size()];
        std::vector<Triple> local_best = cur;
        int local_best_r = static_cast<int>(cur.size());
        std::vector<FlipCand> cands;
        uint64_t since_improve = 0;
        uint64_t local_flips = 0;
        uint64_t local_pluses = 0;

        auto on_reduce = [&](const std::vector<Triple>& sc, double elapsed) {
            int r = static_cast<int>(sc.size());
            if (r < local_best_r) {
                local_best_r = r;
                local_best = sc;
            }
            uint64_t h = scheme_hash(sc);
            bool new_global = false;
            #pragma omp critical
            {
                int gbest = global_best_rank.load();
                if (r < gbest) {
                    if (verify_exact_455(sc)) {
                        global_best_rank.store(r);
                        best_pool.clear();
                        best_pool.push_back(sc);
                        pool_hashes.insert(h);
                        new_global = true;
                        std::string out_path = out_prefix + "_r" + std::to_string(r) + ".txt";
                        save_scheme(out_path, sc);
                        std::cout << "[t=" << elapsed << "s, tid=" << tid << ", B=" << B
                                  << "] NEW Z RECORD rank=" << r << " saved to " << out_path << std::endl;
                    }
                } else if (r == gbest && best_pool.size() < 32 && pool_hashes.find(h) == pool_hashes.end()) {
                    if (verify_exact_455(sc)) {
                        best_pool.push_back(sc);
                        pool_hashes.insert(h);
                    }
                }
            }
            (void)new_global;
        };

        while (true) {
            double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (elapsed >= max_seconds) break;

            bool in_warmup = (elapsed < 20.0);
            int gbest = global_best_rank.load(std::memory_order_relaxed);
            int ref_best = in_warmup ? local_best_r : gbest;

            if (static_cast<int>(cur.size()) > ref_best + 2 || since_improve > 30000) {
                if (in_warmup) {
                    cur = local_best;
                } else {
                    #pragma omp critical
                    { cur = best_pool[rng() % best_pool.size()]; }
                }
                since_improve = 0;
            }

            if ((local_flips & 31) == 0 && try_reducing_flip(cur, B)) {
                since_improve = 0;
                on_reduce(cur, elapsed);
                continue;
            }

            if (random_flip(cur, B, rng, cands)) {
                ++local_flips;
                ++since_improve;
                if (reduce_direct(cur, B)) {
                    since_improve = 0;
                    on_reduce(cur, elapsed);
                }
            } else {
                if (static_cast<int>(cur.size()) <= ref_best + 1 && try_plus_move(cur, B, rng)) {
                    ++local_pluses;
                } else {
                    since_improve = 100000;
                }
            }

            if (since_improve > 0 && (since_improve % 2500 == 0) && static_cast<int>(cur.size()) <= ref_best + 1) {
                if (try_plus_move(cur, B, rng)) ++local_pluses;
            }

            if ((local_flips & 0x3FFF) == 0) {
                total_flips.fetch_add(local_flips, std::memory_order_relaxed);
                total_pluses.fetch_add(local_pluses, std::memory_order_relaxed);
                local_flips = 0;
                local_pluses = 0;
            }
        }
        total_flips.fetch_add(local_flips, std::memory_order_relaxed);
        total_pluses.fetch_add(local_pluses, std::memory_order_relaxed);
    }

    auto elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "Done in " << elapsed << "s. Best Z rank=" << global_best_rank.load()
              << ", total_flips=" << total_flips.load()
              << ", total_pluses=" << total_pluses.load() << "\n";
    return 0;
}
