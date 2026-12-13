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
#include <sstream>
#include <string>
#include <unordered_set>
#include <vector>

namespace {

constexpr int NU = 20;
constexpr int NV = 25;
constexpr int NW = 20;

struct VecF3 {
    uint32_t a = 0; // bit d = 1 iff trit d == 1
    uint32_t b = 0; // bit d = 1 iff trit d == 2
    bool operator==(const VecF3& o) const { return a == o.a && b == o.b; }
    bool operator!=(const VecF3& o) const { return a != o.a || b != o.b; }
};

inline VecF3 neg_f3(VecF3 x) { return {x.b, x.a}; }

inline VecF3 add_f3(VecF3 x, VecF3 y) {
    uint32_t zx = ~(x.a | x.b);
    uint32_t zy = ~(y.a | y.b);
    return {
        (x.a & zy) | (zx & y.a) | (x.b & y.b),
        (x.b & zy) | (zx & y.b) | (x.a & y.a)
    };
}

inline VecF3 sub_f3(VecF3 x, VecF3 y) { return add_f3(x, neg_f3(y)); }
inline bool is_zero_f3(VecF3 x) { return (x.a | x.b) == 0; }

inline int canon_sign_f3(VecF3& x) {
    uint32_t nz = x.a | x.b;
    if (!nz) return 0;
    uint32_t lsb = nz & (~nz + 1u);
    if (x.b & lsb) {
        std::swap(x.a, x.b);
        return -1;
    }
    return 1;
}

inline VecF3 canon_copy_f3(VecF3 x) {
    canon_sign_f3(x);
    return x;
}

struct Triple {
    VecF3 u, v, w; // u and v are kept canonical
};

inline void normalize_triple(Triple& t) {
    if (canon_sign_f3(t.u) < 0) t.w = neg_f3(t.w);
    if (canon_sign_f3(t.v) < 0) t.w = neg_f3(t.w);
}

inline int match_w_sign(const VecF3& x, const VecF3& y) {
    if (x.a == y.a && x.b == y.b) return 1;
    if (x.a == y.b && x.b == y.a) return -1;
    return 0;
}

struct FlipEdge {
    uint16_t i, j;
    uint8_t axis; // 0: u==u, 1: v==v, 2: w==+-w
};

bool verify_f3_455(const std::vector<Triple>& s) {
    // Accumulate mod 3 directly on 10,000 entries
    std::array<uint8_t, NU * NV * NW> T{};
    for (const auto& t : s) {
        uint32_t um = t.u.a | t.u.b;
        uint32_t vm = t.v.a | t.v.b;
        uint32_t wm = t.w.a | t.w.b;
        uint32_t u_iter = um;
        while (u_iter) {
            int a = __builtin_ctz(u_iter);
            u_iter &= u_iter - 1;
            int ua = ((t.u.a >> a) & 1u) ? 1 : 2;
            uint32_t v_iter = vm;
            while (v_iter) {
                int b = __builtin_ctz(v_iter);
                v_iter &= v_iter - 1;
                int vb = ((t.v.a >> b) & 1u) ? 1 : 2;
                int uavb = (ua * vb) % 3;
                uint8_t* row = &T[(a * NV + b) * NW];
                uint32_t w_iter = wm;
                while (w_iter) {
                    int c = __builtin_ctz(w_iter);
                    w_iter &= w_iter - 1;
                    int wc = ((t.w.a >> c) & 1u) ? 1 : 2;
                    row[c] = static_cast<uint8_t>((row[c] + uavb * wc) % 3);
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
                uint8_t expected = (i == i2 && j == j2 && k == k2) ? 1 : 0;
                if (T[(a * NV + b) * NW + c] != expected) return false;
            }
        }
    }
    return true;
}

std::vector<Triple> load_f3_from_txt(const std::string& path) {
    std::ifstream ifs(path);
    if (!ifs) {
        std::cerr << "Failed to open " << path << "\n";
        std::exit(1);
    }
    std::vector<Triple> res;
    std::string line;
    auto set_trit = [](VecF3& v, int idx, int val) {
        int m = ((val % 3) + 3) % 3;
        if (m == 1) v.a |= (1u << idx);
        else if (m == 2) v.b |= (1u << idx);
    };
    while (std::getline(ifs, line)) {
        if (line.empty()) continue;
        std::replace(line.begin(), line.end(), ';', ' ');
        std::istringstream iss(line);
        Triple t;
        for (int i = 0; i < NU; ++i) { int x; iss >> x; set_trit(t.u, i, x); }
        for (int i = 0; i < NV; ++i) { int x; iss >> x; set_trit(t.v, i, x); }
        for (int i = 0; i < NW; ++i) { int x; iss >> x; set_trit(t.w, i, x); }
        if (!iss) continue;
        normalize_triple(t);
        res.push_back(t);
    }
    return res;
}

void save_f3_scheme(const std::string& path, const std::vector<Triple>& s) {
    std::ofstream ofs(path);
    auto emit = [&](const VecF3& v, int len) {
        for (int i = 0; i < len; ++i) {
            int val = ((v.a >> i) & 1u) ? 1 : (((v.b >> i) & 1u) ? -1 : 0);
            ofs << (i ? " " : "") << val;
        }
    };
    for (const auto& t : s) {
        emit(t.u, NU); ofs << " ; ";
        emit(t.v, NV); ofs << " ; ";
        emit(t.w, NW); ofs << "\n";
    }
}

uint64_t scheme_hash(std::vector<Triple> s) {
    std::sort(s.begin(), s.end(), [](const Triple& x, const Triple& y) {
        if (x.u.a != y.u.a) return x.u.a < y.u.a;
        if (x.u.b != y.u.b) return x.u.b < y.u.b;
        if (x.v.a != y.v.a) return x.v.a < y.v.a;
        if (x.v.b != y.v.b) return x.v.b < y.v.b;
        if (x.w.a != y.w.a) return x.w.a < y.w.a;
        return x.w.b < y.w.b;
    });
    uint64_t h = 0x123456789abcdef0ULL;
    for (const auto& t : s) {
        uint64_t xu = (static_cast<uint64_t>(t.u.a) << 32) | t.u.b;
        uint64_t xv = (static_cast<uint64_t>(t.v.a) << 32) | t.v.b;
        uint64_t xw = (static_cast<uint64_t>(t.w.a) << 32) | t.w.b;
        uint64_t x = xu ^ (xv * 0x9e3779b97f4a7c15ULL) ^ (xw * 0xbf58476d1ce4e5b9ULL);
        h ^= x + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        h *= 0x94d049bb133111ebULL;
    }
    return h;
}

bool reduce_f3(std::vector<Triple>& s) {
    bool changed_any = false;
    while (true) {
        bool changed = false;
        for (size_t i = 0; i < s.size();) {
            if (is_zero_f3(s[i].u) || is_zero_f3(s[i].v) || is_zero_f3(s[i].w)) {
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
                    s[i].w = add_f3(s[i].w, s[j].w);
                    s[j] = s.back(); s.pop_back();
                    changed = true; break;
                }
                int sw = match_w_sign(s[i].w, s[j].w);
                if (sw != 0 && s[i].u == s[j].u) {
                    s[i].v = (sw > 0) ? add_f3(s[i].v, s[j].v) : sub_f3(s[i].v, s[j].v);
                    normalize_triple(s[i]);
                    s[j] = s.back(); s.pop_back();
                    changed = true; break;
                }
                if (sw != 0 && s[i].v == s[j].v) {
                    s[i].u = (sw > 0) ? add_f3(s[i].u, s[j].u) : sub_f3(s[i].u, s[j].u);
                    normalize_triple(s[i]);
                    s[j] = s.back(); s.pop_back();
                    changed = true; break;
                }
            }
        }
        if (changed) { changed_any = true; continue; }

        // Mod-3 subspace linear-dependence reduction within equal-slot groups of >= 3 triples
        auto check_groups = [&](int axis) -> bool {
            std::vector<uint16_t> idx(s.size());
            for (size_t i = 0; i < s.size(); ++i) idx[i] = static_cast<uint16_t>(i);
            auto key = [&](uint16_t i) -> uint64_t {
                VecF3 v = (axis == 0) ? s[i].u : ((axis == 1) ? s[i].v : canon_copy_f3(s[i].w));
                return (static_cast<uint64_t>(v.a) << 32) | v.b;
            };
            std::sort(idx.begin(), idx.end(), [&](uint16_t a, uint16_t b) { return key(a) < key(b); });

            for (size_t p = 0; p < idx.size();) {
                size_t q = p + 1;
                uint64_t k = key(idx[p]);
                while (q < idx.size() && key(idx[q]) == k) ++q;
                size_t gsize = q - p;
                if (gsize >= 3) {
                    VecF3 w_canon = (axis == 2) ? canon_copy_f3(s[idx[p]].w) : VecF3{};
                    for (int sub = 0; sub < 2; ++sub) {
                        std::array<uint8_t, 25> basis_exists{};
                        std::array<VecF3, 25> basis_vec{};
                        std::array<std::vector<uint8_t>, 25> basis_comb;
                        for (size_t gi = 0; gi < gsize; ++gi) {
                            uint16_t id = idx[p + gi];
                            VecF3 vec = (axis == 0) ? ((sub == 0) ? s[id].v : s[id].w)
                                      : ((axis == 1) ? ((sub == 0) ? s[id].u : s[id].w)
                                                     : ((sub == 0) ? s[id].u : s[id].v));
                            VecF3 x = vec;
                            std::vector<uint8_t> comb(gsize, 0);
                            comb[gi] = 1;
                            bool reduced_to_zero = false;
                            while (true) {
                                uint32_t nz = x.a | x.b;
                                if (!nz) { reduced_to_zero = true; break; }
                                int pos = __builtin_ctz(nz);
                                uint8_t t = ((x.a >> pos) & 1u) ? 1 : 2;
                                if (basis_exists[pos]) {
                                    uint8_t mult = (t == 1) ? 2 : 1; // t + mult*1 == 0 mod 3
                                    x = (mult == 1) ? add_f3(x, basis_vec[pos]) : sub_f3(x, basis_vec[pos]);
                                    for (size_t m = 0; m < gsize; ++m) {
                                        if (basis_comb[pos][m]) {
                                            comb[m] = static_cast<uint8_t>((comb[m] + mult * basis_comb[pos][m]) % 3);
                                        }
                                    }
                                } else {
                                    if (t == 2) {
                                        x = neg_f3(x);
                                        for (size_t m = 0; m < gsize; ++m) {
                                            if (comb[m]) comb[m] = static_cast<uint8_t>(3 - comb[m]);
                                        }
                                    }
                                    basis_exists[pos] = 1;
                                    basis_vec[pos] = x;
                                    basis_comb[pos] = std::move(comb);
                                    break;
                                }
                            }
                            if (reduced_to_zero) {
                                // vec[id] = sum_{m < gi} ((3 - comb[m]) % 3) * vec[m]
                                int sid_w = (axis == 2) ? match_w_sign(s[id].w, w_canon) : 1;
                                VecF3 add_src = (axis == 0) ? ((sub == 0) ? s[id].w : s[id].v)
                                              : ((axis == 1) ? ((sub == 0) ? s[id].w : s[id].u)
                                                             : ((sub == 0) ? s[id].v : s[id].u));
                                for (size_t m = 0; m < gi; ++m) {
                                    if (!comb[m]) continue;
                                    uint8_t c_m = static_cast<uint8_t>((3 - comb[m]) % 3);
                                    uint16_t oid = idx[p + m];
                                    int so_w = (axis == 2) ? match_w_sign(s[oid].w, w_canon) : 1;
                                    int eff = (c_m == 1) ? 1 : 2;
                                    if (sid_w * so_w < 0) eff = (eff == 1) ? 2 : 1;
                                    VecF3* dst = (axis == 0) ? ((sub == 0) ? &s[oid].w : &s[oid].v)
                                               : ((axis == 1) ? ((sub == 0) ? &s[oid].w : &s[oid].u)
                                                              : ((sub == 0) ? &s[oid].v : &s[oid].u));
                                    *dst = (eff == 1) ? add_f3(*dst, add_src) : sub_f3(*dst, add_src);
                                    normalize_triple(s[oid]);
                                }
                                s[id] = s.back();
                                s.pop_back();
                                return true;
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
            if (match_w_sign(s[i].w, s[j].w) != 0) edges.push_back({i, j, 2});
        }
    }
}

bool update_edges_pair(const std::vector<Triple>& s, std::vector<FlipEdge>& edges, uint16_t a, uint16_t b) {
    if (is_zero_f3(s[a].u) || is_zero_f3(s[a].v) || is_zero_f3(s[a].w) ||
        is_zero_f3(s[b].u) || is_zero_f3(s[b].v) || is_zero_f3(s[b].w)) {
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
        if (match_w_sign(s[x].w, s[y].w) != 0) { edges.push_back({x, y, 2}); ++m; }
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

inline void apply_flip_mode(Triple& ti, Triple& tj, uint8_t axis, int mode) {
    // Assumes ti and tj match strictly on `axis` (for axis==2, negate tj.w and tj.u if sign==-1 first)
    if (axis == 0) {
        if (mode == 0) { ti.v = add_f3(ti.v, tj.v); tj.w = sub_f3(tj.w, ti.w); }
        else if (mode == 1) { ti.v = sub_f3(ti.v, tj.v); tj.w = add_f3(tj.w, ti.w); }
        else if (mode == 2) { ti.w = add_f3(ti.w, tj.w); tj.v = sub_f3(tj.v, ti.v); }
        else { ti.w = sub_f3(ti.w, tj.w); tj.v = add_f3(tj.v, ti.v); }
    } else if (axis == 1) {
        if (mode == 0) { ti.u = add_f3(ti.u, tj.u); tj.w = sub_f3(tj.w, ti.w); }
        else if (mode == 1) { ti.u = sub_f3(ti.u, tj.u); tj.w = add_f3(tj.w, ti.w); }
        else if (mode == 2) { ti.w = add_f3(ti.w, tj.w); tj.u = sub_f3(tj.u, ti.u); }
        else { ti.w = sub_f3(ti.w, tj.w); tj.u = add_f3(tj.u, ti.u); }
    } else {
        if (match_w_sign(ti.w, tj.w) < 0) {
            tj.w = neg_f3(tj.w);
            tj.u = neg_f3(tj.u);
        }
        if (mode == 0) { ti.u = add_f3(ti.u, tj.u); tj.v = sub_f3(tj.v, ti.v); }
        else if (mode == 1) { ti.u = sub_f3(ti.u, tj.u); tj.v = add_f3(tj.v, ti.v); }
        else if (mode == 2) { ti.v = add_f3(ti.v, tj.v); tj.u = sub_f3(tj.u, ti.u); }
        else { ti.v = sub_f3(ti.v, tj.v); tj.u = add_f3(tj.u, ti.u); }
    }
    normalize_triple(ti);
    normalize_triple(tj);
}

bool try_reducing_flip(std::vector<Triple>& s, const std::vector<FlipEdge>& edges) {
    size_t n = s.size();
    for (const auto& e : edges) {
        uint16_t i = e.i, j = e.j;
        for (int mode = 0; mode < 4; ++mode) {
            Triple ti = s[i], tj = s[j];
            apply_flip_mode(ti, tj, e.axis, mode);
            bool reduces = is_zero_f3(ti.u) || is_zero_f3(ti.v) || is_zero_f3(ti.w) ||
                           is_zero_f3(tj.u) || is_zero_f3(tj.v) || is_zero_f3(tj.w);
            if (!reduces) {
                for (size_t k = 0; k < n; ++k) {
                    if (k == i || k == j) continue;
                    int m_ik = (ti.u == s[k].u) + (ti.v == s[k].v) + (match_w_sign(ti.w, s[k].w) != 0);
                    int m_jk = (tj.u == s[k].u) + (tj.v == s[k].v) + (match_w_sign(tj.w, s[k].w) != 0);
                    if (m_ik >= 2 || m_jk >= 2) { reduces = true; break; }
                }
            }
            if (reduces) {
                s[i] = ti;
                s[j] = tj;
                reduce_f3(s);
                return true;
            }
        }
    }
    return false;
}

bool plus_move_f3(std::vector<Triple>& s, std::mt19937_64& rng) {
    size_t n = s.size();
    if (n < 2) return false;
    for (int tries = 0; tries < 16; ++tries) {
        size_t i = rng() % n;
        size_t j = rng() % (n - 1);
        if (j >= i) ++j;
        Triple ti = s[i], tj = s[j];
        if (rng() & 1) { tj.u = neg_f3(tj.u); tj.w = neg_f3(tj.w); }
        if (rng() & 1) { tj.v = neg_f3(tj.v); tj.w = neg_f3(tj.w); }
        int axis = rng() % 3;
        Triple a, b, c;
        if (axis == 0) {
            a = {ti.u, ti.v, sub_f3(ti.w, tj.w)};
            b = {sub_f3(tj.u, ti.u), tj.v, tj.w};
            c = {ti.u, add_f3(ti.v, tj.v), tj.w};
        } else if (axis == 1) {
            a = {ti.u, sub_f3(ti.v, tj.v), ti.w};
            b = {tj.u, tj.v, sub_f3(tj.w, ti.w)};
            c = {add_f3(ti.u, tj.u), tj.v, ti.w};
        } else {
            a = {sub_f3(ti.u, tj.u), ti.v, ti.w};
            b = {tj.u, sub_f3(tj.v, ti.v), ti.w};
            c = {tj.u, ti.v, add_f3(ti.w, tj.w)};
        }
        if (is_zero_f3(a.u) || is_zero_f3(a.v) || is_zero_f3(a.w) ||
            is_zero_f3(b.u) || is_zero_f3(b.v) || is_zero_f3(b.w) ||
            is_zero_f3(c.u) || is_zero_f3(c.v) || is_zero_f3(c.w)) continue;
        normalize_triple(a);
        normalize_triple(b);
        normalize_triple(c);
        s[i] = a;
        s[j] = b;
        s.push_back(c);
        return true;
    }
    return false;
}

inline uint64_t enc_f3(VecF3 v) {
    return (static_cast<uint64_t>(v.a) << 32) | v.b;
}

bool targeted_plus_move_f3(std::vector<Triple>& s, std::mt19937_64& rng, bool& hit_target) {
    hit_target = false;
    size_t n = s.size();
    if (n < 2) return false;
    std::unordered_set<uint64_t> su, sv, sw;
    su.reserve(n * 2); sv.reserve(n * 2); sw.reserve(n * 2);
    for (const auto& t : s) {
        su.insert(enc_f3(t.u));
        sv.insert(enc_f3(t.v));
        sw.insert(enc_f3(canon_copy_f3(t.w)));
    }
    struct TCand { uint16_t i, j; uint8_t smask, axis; };
    std::vector<TCand> cands;
    cands.reserve(256);
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = i + 1; j < n; ++j) {
            for (uint8_t sm = 0; sm < 4; ++sm) {
                Triple tj = s[j];
                if (sm & 1) { tj.u = neg_f3(tj.u); tj.w = neg_f3(tj.w); }
                if (sm & 2) { tj.v = neg_f3(tj.v); tj.w = neg_f3(tj.w); }
                VecF3 du_m = sub_f3(tj.u, s[i].u), du_p = add_f3(s[i].u, tj.u);
                VecF3 dv_p = add_f3(s[i].v, tj.v), dv_m = sub_f3(s[i].v, tj.v);
                VecF3 dw_m = sub_f3(s[i].w, tj.w), dw_p = add_f3(s[i].w, tj.w);
                bool nz0 = !is_zero_f3(dw_m) && !is_zero_f3(du_m) && !is_zero_f3(dv_p);
                bool nz1 = !is_zero_f3(dv_m) && !is_zero_f3(dw_m) && !is_zero_f3(du_p);
                bool nz2 = !is_zero_f3(du_m) && !is_zero_f3(dv_m) && !is_zero_f3(dw_p);
                if (nz0 && (sw.count(enc_f3(canon_copy_f3(dw_m))) || su.count(enc_f3(canon_copy_f3(du_m))) || sv.count(enc_f3(canon_copy_f3(dv_p))))) {
                    cands.push_back({static_cast<uint16_t>(i), static_cast<uint16_t>(j), sm, 0});
                }
                if (nz1 && (sv.count(enc_f3(canon_copy_f3(dv_m))) || sw.count(enc_f3(canon_copy_f3(dw_m))) || su.count(enc_f3(canon_copy_f3(du_p))))) {
                    cands.push_back({static_cast<uint16_t>(i), static_cast<uint16_t>(j), sm, 1});
                }
                if (nz2 && (su.count(enc_f3(canon_copy_f3(du_m))) || sv.count(enc_f3(canon_copy_f3(dv_m))) || sw.count(enc_f3(canon_copy_f3(dw_p))))) {
                    cands.push_back({static_cast<uint16_t>(i), static_cast<uint16_t>(j), sm, 2});
                }
            }
        }
    }
    if (!cands.empty()) {
        const auto& pc = cands[rng() % cands.size()];
        Triple ti = s[pc.i], tj = s[pc.j];
        if (pc.smask & 1) { tj.u = neg_f3(tj.u); tj.w = neg_f3(tj.w); }
        if (pc.smask & 2) { tj.v = neg_f3(tj.v); tj.w = neg_f3(tj.w); }
        Triple a, b, c;
        if (pc.axis == 0) {
            a = {ti.u, ti.v, sub_f3(ti.w, tj.w)};
            b = {sub_f3(tj.u, ti.u), tj.v, tj.w};
            c = {ti.u, add_f3(ti.v, tj.v), tj.w};
        } else if (pc.axis == 1) {
            a = {ti.u, sub_f3(ti.v, tj.v), ti.w};
            b = {tj.u, tj.v, sub_f3(tj.w, ti.w)};
            c = {add_f3(ti.u, tj.u), tj.v, ti.w};
        } else {
            a = {sub_f3(ti.u, tj.u), ti.v, ti.w};
            b = {tj.u, sub_f3(tj.v, tj.v), ti.w};
            c = {tj.u, ti.v, add_f3(ti.w, tj.w)};
        }
        normalize_triple(a); normalize_triple(b); normalize_triple(c);
        s[pc.i] = a; s[pc.j] = b; s.push_back(c);
        hit_target = true;
        return true;
    }
    return plus_move_f3(s, rng);
}

struct PoolEntry {
    std::vector<Triple> s;
    size_t edges = 0;
};

size_t count_edges_f3(const std::vector<Triple>& s) {
    size_t n = s.size(), e = 0;
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = i + 1; j < n; ++j) {
            if (s[i].u == s[j].u) ++e;
            if (s[i].v == s[j].v) ++e;
            if (match_w_sign(s[i].w, s[j].w) != 0) ++e;
        }
    }
    return e;
}

void self_test_f3() {
    for (int x = 0; x < 3; ++x) {
        VecF3 vx{x == 1 ? 1u : 0u, x == 2 ? 1u : 0u};
        for (int y = 0; y < 3; ++y) {
            VecF3 vy{y == 1 ? 1u : 0u, y == 2 ? 1u : 0u};
            VecF3 s = add_f3(vx, vy);
            int sv = (s.a & 1u) ? 1 : ((s.b & 1u) ? 2 : 0);
            assert(sv == (x + y) % 3);
            assert((s.a & s.b) == 0);
            VecF3 d = sub_f3(vx, vy);
            int dv = (d.a & 1u) ? 1 : ((d.b & 1u) ? 2 : 0);
            assert(dv == ((x - y) % 3 + 3) % 3);
        }
    }
}

} // namespace

int main(int argc, char** argv) {
    self_test_f3();
    if (argc < 4) {
        std::cerr << "Usage: flip_f3 <out_dir> <seconds> <start1.txt> [start2.txt ...]\n";
        return 2;
    }
    std::string out_dir = argv[1];
    double max_seconds = std::atof(argv[2]);
    std::filesystem::create_directories(out_dir);

    std::vector<std::vector<Triple>> starts;
    int min_start_rank = 999999;
    std::vector<Triple> best_init;
    for (int a = 3; a < argc; ++a) {
        auto s = load_f3_from_txt(argv[a]);
        reduce_f3(s);
        if (!verify_f3_455(s)) {
            std::cerr << "ERROR: start scheme " << argv[a] << " failed F3 <4,5,5> verification!\n";
            return 1;
        }
        std::vector<FlipEdge> ed;
        rebuild_edges(s, ed);
        std::cout << "Loaded " << argv[a] << ": F3 rank=" << s.size() << ", initial_edges=" << ed.size() << "\n";
        if (static_cast<int>(s.size()) < min_start_rank) {
            min_start_rank = static_cast<int>(s.size());
            best_init = s;
        }
        starts.push_back(std::move(s));
    }

    std::atomic<int> global_best_rank{min_start_rank};
    int saved_best_rank = 999999;
    std::vector<PoolEntry> best_pool{{best_init, count_edges_f3(best_init)}};
    std::vector<PoolEntry> plus1_pool;
    std::unordered_set<uint64_t> pool_hashes{scheme_hash(best_init)};
    std::unordered_set<uint64_t> saved_hashes;
    std::array<int, 160> saved_per_rank{};
    std::atomic<uint64_t> total_flips{0};
    std::atomic<uint64_t> total_saved{0};
    std::atomic<uint64_t> total_targeted_plus{0};

    auto t0 = std::chrono::steady_clock::now();

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        int nthreads = omp_get_num_threads();
        std::mt19937_64 rng(0x3f2e1d0c9b8a7654ULL ^ (static_cast<uint64_t>(tid + 1) * 0x9e3779b97f4a7c15ULL));
        std::vector<Triple> cur = starts[tid % starts.size()];
        std::vector<Triple> local_best_scheme = cur;
        int local_best_rank = static_cast<int>(cur.size());
        bool switched_second = false;
        std::vector<FlipEdge> edges;
        rebuild_edges(cur, edges);
        uint64_t since_improve = 0;
        uint64_t local_flips = 0;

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
                    if (verify_f3_455(sc)) {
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
                    if (new_best || verify_f3_455(sc)) {
                        saved_hashes.insert(h);
                        ++saved_per_rank[r];
                        should_save = true;
                    }
                }
            }
            if (save_milestone) {
                save_f3_scheme(out_dir + "/best_r" + std::to_string(r) + ".txt", sc);
            }
            if (should_save) {
                uint64_t id = total_saved.fetch_add(1) + 1;
                std::string fn = out_dir + "/f3_r" + std::to_string(r) + "_" + std::to_string(id) + ".txt";
                save_f3_scheme(fn, sc);
            }
            if (new_best) {
                std::cout << "[t=" << elapsed << "s, tid=" << tid << "] NEW F3 BEST rank=" << r
                          << " (edges=" << n_edges << ")" << std::endl;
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

            if (!in_warmup && local_flips > 0 && (local_flips % 1000) == 0) {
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
                int mode = static_cast<int>(rng() & 3);
                apply_flip_mode(cur[i], cur[j], e.axis, mode);
                ++local_flips;
                ++since_improve;

                bool need_reduce = update_edges_pair(cur, edges, i, j);
                if (need_reduce || (local_flips & 31) == 0) {
                    if (reduce_f3(cur)) {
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
                    } else if ((local_flips & 31) == 0) {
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
            } else {
                bool hit = false;
                if (static_cast<int>(cur.size()) < max_walk_rank && targeted_plus_move_f3(cur, rng, hit)) {
                    if (hit) total_targeted_plus.fetch_add(1, std::memory_order_relaxed);
                    reduce_f3(cur);
                    rebuild_edges(cur, edges);
                } else {
                    since_improve = 200000;
                }
            }

            if (since_improve > 0 && (since_improve % 1500 == 0) && static_cast<int>(cur.size()) < ref_best + 5) {
                bool hit = false;
                if (targeted_plus_move_f3(cur, rng, hit)) {
                    if (hit) total_targeted_plus.fetch_add(1, std::memory_order_relaxed);
                    if (reduce_f3(cur)) {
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

            if ((local_flips & 0x3FFF) == 0) {
                total_flips.fetch_add(local_flips, std::memory_order_relaxed);
                local_flips = 0;
            }
        }
        total_flips.fetch_add(local_flips, std::memory_order_relaxed);
    }

    auto elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "Done F3 in " << elapsed << "s. Best F3 rank=" << global_best_rank.load()
              << ", total_flips=" << total_flips.load()
              << ", targeted_plus_hits=" << total_targeted_plus.load()
              << ", candidates_saved=" << total_saved.load() << "\n";
    for (int r = 60; r <= 75; ++r) {
        if (saved_per_rank[r] > 0) {
            std::cout << "  rank " << r << ": " << saved_per_rank[r] << " candidates\n";
        }
    }
    return 0;
}
