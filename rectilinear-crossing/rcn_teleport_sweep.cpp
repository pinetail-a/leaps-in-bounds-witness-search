#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <numbers>
#include <numeric>
#include <random>
#include <string>
#include <vector>

using i64 = int64_t;
using u64 = uint64_t;
using i128 = __int128_t;
using u128 = __uint128_t;

static constexpr i64 MAX_COORD = 10000000000000000LL; // 1e16: safe for i64 diff and __int128 orient

struct Point {
    i64 x = 0;
    i64 y = 0;
    bool operator==(const Point& o) const { return x == o.x && y == o.y; }
};

static inline i128 orient128(const Point& a, const Point& b, const Point& c) {
    return (i128)(b.x - a.x) * (i128)(c.y - a.y) - (i128)(b.y - a.y) * (i128)(c.x - a.x);
}

static inline int norm_dir(const Point& from, const Point& to, i64& ux, i64& uy) {
    i64 dx = to.x - from.x;
    i64 dy = to.y - from.y;
    if (dy < 0 || (dy == 0 && dx < 0)) {
        ux = -dx;
        uy = -dy;
        return -1;
    }
    ux = dx;
    uy = dy;
    return 1;
}

static inline bool dir_less(i64 ux1, i64 uy1, i64 ux2, i64 uy2) {
    return (i128)ux1 * (i128)uy2 - (i128)uy1 * (i128)ux2 > 0;
}

static inline bool dir_equal(i64 ux1, i64 uy1, i64 ux2, i64 uy2) {
    return (i128)ux1 * (i128)uy2 == (i128)uy1 * (i128)ux2;
}

// Exact comparison of two positive rationals an/ad < bn/bd using 256-bit product
static inline void mul_u128_to_u256(u128 a, u128 b, u128& hi, u128& lo) {
    u64 a0 = (u64)a, a1 = (u64)(a >> 64);
    u64 b0 = (u64)b, b1 = (u64)(b >> 64);
    u128 p00 = (u128)a0 * b0;
    u128 p01 = (u128)a0 * b1;
    u128 p10 = (u128)a1 * b0;
    u128 p11 = (u128)a1 * b1;
    u128 mid = (p00 >> 64) + (u64)p01 + (u64)p10;
    lo = (p00 & 0xFFFFFFFFFFFFFFFFULL) | (mid << 64);
    hi = p11 + (p01 >> 64) + (p10 >> 64) + (mid >> 64);
}

static inline int cmp_u256(u128 ah, u128 al, u128 bh, u128 bl) {
    if (ah != bh) return (ah < bh) ? -1 : 1;
    if (al != bl) return (al < bl) ? -1 : 1;
    return 0;
}

static inline int cmp_frac(u128 an, u128 ad, u128 bn, u128 bd) {
    u128 lh, ll, rh, rl;
    mul_u128_to_u256(an, bd, lh, ll);
    mul_u128_to_u256(bn, ad, rh, rl);
    return cmp_u256(lh, ll, rh, rl);
}

struct SweepEvent {
    u64 key;        // IEEE-754 double bit pattern of positive |t|
    uint16_t i;
    uint16_t j;
    int16_t d_ij;
    int8_t s;       // +1 or -1: delta_{ij} changes by 2*s when crossing outward
    u128 abs_num;
    u128 abs_den;
};

struct CellCandidate {
    i64 cr;
    long double t_lo;
    long double t_hi;
    bool neg_ray;   // true if point is q0 - abs_t * d
    Point dir;
    Point q0;
};

struct PairInfo {
    uint16_t i;
    uint16_t j;
    int16_t d_ij;
    int8_t s;       // -sgn(num_ij)
    i128 num_ij;
    u128 abs_num;
};

struct RCNState {
    int n = 0;
    std::vector<Point> pts;
    // delta[i * n + j] = 2 * left(i, j) - (n - 2), skew-symmetric
    std::vector<int16_t> delta;
    i64 crossings = 0;

    i64 comb3(i64 m) const {
        if (m < 3) return 0;
        return m * (m - 1) * (m - 2) / 6;
    }

    bool rebuild() {
        delta.assign(n * n, 0);
        struct Dir { i64 ux, uy; int sign; int id; };
        std::vector<Dir> dirs;
        dirs.reserve(n - 1);

        for (int i = 0; i < n; ++i) {
            if (std::abs(pts[i].x) > MAX_COORD || std::abs(pts[i].y) > MAX_COORD) return false;
            dirs.clear();
            for (int j = 0; j < n; ++j) {
                if (i == j) continue;
                if (pts[i] == pts[j]) return false;
                i64 ux, uy;
                int s = norm_dir(pts[i], pts[j], ux, uy);
                dirs.push_back({ux, uy, s, j});
            }
            std::sort(dirs.begin(), dirs.end(), [](const Dir& a, const Dir& b) {
                return dir_less(a.ux, a.uy, b.ux, b.uy);
            });
            for (int a = 0; a + 1 < (int)dirs.size(); ++a) {
                if (dir_equal(dirs[a].ux, dirs[a].uy, dirs[a + 1].ux, dirs[a + 1].uy)) {
                    return false;
                }
            }
            int m = (int)dirs.size();
            int tot_pos = 0;
            for (const auto& d : dirs) if (d.sign > 0) tot_pos++;
            int tot_neg = m - tot_pos;
            int pref_pos = 0, pref_neg = 0;
            for (int a = 0; a < m; ++a) {
                const auto& e = dirs[a];
                int suf_pos = tot_pos - pref_pos - (e.sign > 0 ? 1 : 0);
                int suf_neg = tot_neg - pref_neg - (e.sign < 0 ? 1 : 0);
                int lcnt = (e.sign > 0) ? (suf_pos + pref_neg) : (suf_neg + pref_pos);
                delta[i * n + e.id] = (int16_t)(2 * lcnt - (n - 2));
                if (e.sign > 0) pref_pos++;
                else pref_neg++;
            }
        }

        i64 sum_d2 = 0;
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                i64 d = delta[i * n + j];
                sum_d2 += d * d;
            }
        }
        crossings = (sum_d2 - 3 * comb3(n)) / 4;
        return true;
    }

    // Exact O(n^4) brute-force verification via triangle containment
    i64 verify_bruteforce() const {
        for (int i = 0; i < n; ++i) {
            if (std::abs(pts[i].x) > MAX_COORD || std::abs(pts[i].y) > MAX_COORD) return -1;
            for (int j = i + 1; j < n; ++j) {
                if (pts[i] == pts[j]) return -1;
            }
        }
        i64 inside = 0;
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                for (int k = j + 1; k < n; ++k) {
                    i128 o = orient128(pts[i], pts[j], pts[k]);
                    if (o == 0) return -1; // collinear
                    int a = i, b = j, c = k;
                    if (o < 0) std::swap(b, c);
                    for (int s = 0; s < n; ++s) {
                        if (s == a || s == b || s == c) continue;
                        if (orient128(pts[a], pts[b], pts[s]) > 0 &&
                            orient128(pts[b], pts[c], pts[s]) > 0 &&
                            orient128(pts[c], pts[a], pts[s]) > 0) {
                            inside++;
                        }
                    }
                }
            }
        }
        i128 c4 = (i128)n * (n - 1) * (n - 2) * (n - 3) / 24;
        return (i64)c4 - inside;
    }

    bool eval_point(int p, const Point& q, i64& new_cr, std::vector<int16_t>& new_dp) const {
        if (std::abs(q.x) > MAX_COORD || std::abs(q.y) > MAX_COORD) return false;
        if (q == pts[p]) {
            new_cr = crossings;
            new_dp.resize(n);
            for (int i = 0; i < n; ++i) new_dp[i] = delta[p * n + i];
            return true;
        }

        struct Dir { i64 ux, uy; int sign; int id; };
        thread_local std::vector<Dir> dirs;
        dirs.clear();
        dirs.reserve(n - 1);

        for (int i = 0; i < n; ++i) {
            if (i == p) continue;
            if (q == pts[i]) return false;
            i64 ux, uy;
            int s = norm_dir(q, pts[i], ux, uy);
            dirs.push_back({ux, uy, s, i});
        }
        std::sort(dirs.begin(), dirs.end(), [](const Dir& a, const Dir& b) {
            return dir_less(a.ux, a.uy, b.ux, b.uy);
        });
        for (int a = 0; a + 1 < (int)dirs.size(); ++a) {
            if (dir_equal(dirs[a].ux, dirs[a].uy, dirs[a + 1].ux, dirs[a + 1].uy)) {
                return false;
            }
        }

        new_dp.assign(n, 0);
        int m = (int)dirs.size();
        int tot_pos = 0;
        for (const auto& d : dirs) if (d.sign > 0) tot_pos++;
        int tot_neg = m - tot_pos;
        int pref_pos = 0, pref_neg = 0;
        i64 sum_d2_diff = 0;

        for (int a = 0; a < m; ++a) {
            const auto& e = dirs[a];
            int suf_pos = tot_pos - pref_pos - (e.sign > 0 ? 1 : 0);
            int suf_neg = tot_neg - pref_neg - (e.sign < 0 ? 1 : 0);
            int lcnt = (e.sign > 0) ? (suf_pos + pref_neg) : (suf_neg + pref_pos);
            int16_t nd = (int16_t)(2 * lcnt - (n - 2));
            new_dp[e.id] = nd;
            i64 od = delta[p * n + e.id];
            sum_d2_diff += (i64)nd * nd - od * od;
            if (e.sign > 0) pref_pos++;
            else pref_neg++;
        }

        const Point& old_p = pts[p];
        for (int i = 0; i < n; ++i) {
            if (i == p) continue;
            const Point& pi = pts[i];
            const int16_t* row = &delta[i * n];
            for (int j = i + 1; j < n; ++j) {
                if (j == p) continue;
                i128 oq = orient128(pi, pts[j], q);
                if (oq == 0) return false;
                i128 op = orient128(pi, pts[j], old_p);
                if ((op > 0) != (oq > 0)) {
                    i64 s = (oq > 0) ? 1 : -1;
                    i64 d = row[j];
                    sum_d2_diff += 4 * s * d + 4;
                }
            }
        }

        new_cr = crossings + sum_d2_diff / 4;
        return true;
    }

    bool commit_move(int p, const Point& q) {
        thread_local std::vector<int16_t> new_dp;
        i64 new_cr = 0;
        if (!eval_point(p, q, new_cr, new_dp)) return false;
        if (q == pts[p]) return true;

        const Point old_p = pts[p];
        for (int i = 0; i < n; ++i) {
            if (i == p) continue;
            const Point& pi = pts[i];
            for (int j = i + 1; j < n; ++j) {
                if (j == p) continue;
                i128 op = orient128(pi, pts[j], old_p);
                i128 oq = orient128(pi, pts[j], q);
                if ((op > 0) != (oq > 0)) {
                    int16_t diff = (oq > 0) ? 2 : -2;
                    delta[i * n + j] += diff;
                    delta[j * n + i] -= diff;
                }
            }
        }
        for (int i = 0; i < n; ++i) {
            if (i == p) continue;
            delta[p * n + i] = new_dp[i];
            delta[i * n + p] = -new_dp[i];
        }
        pts[p] = q;
        crossings = new_cr;
        return true;
    }

    bool scale_coords(i64 factor) {
        if (factor <= 1) return true;
        for (const auto& pt : pts) {
            if (std::abs(pt.x) > MAX_COORD / factor || std::abs(pt.y) > MAX_COORD / factor) {
                return false;
            }
        }
        for (auto& pt : pts) {
            pt.x *= factor;
            pt.y *= factor;
        }
        return rebuild();
    }

    void center_coords() {
        i128 sx = 0, sy = 0;
        for (const auto& pt : pts) {
            sx += pt.x;
            sy += pt.y;
        }
        i64 cx = (i64)(sx / n);
        i64 cy = (i64)(sy / n);
        for (auto& pt : pts) {
            pt.x -= cx;
            pt.y -= cy;
        }
    }

    i64 max_abs_coord() const {
        i64 mx = 0;
        for (const auto& pt : pts) {
            mx = std::max(mx, std::max(std::abs(pt.x), std::abs(pt.y)));
        }
        return mx;
    }
};

static double bbox_scale(const std::vector<Point>& pts) {
    i64 minx = pts[0].x, maxx = pts[0].x, miny = pts[0].y, maxy = pts[0].y;
    for (const auto& p : pts) {
        minx = std::min(minx, p.x);
        maxx = std::max(maxx, p.x);
        miny = std::min(miny, p.y);
        maxy = std::max(maxy, p.y);
    }
    return std::max(10.0, (double)std::max(maxx - minx, maxy - miny));
}

static bool load_points(const std::string& path, std::vector<Point>& pts) {
    std::ifstream in(path);
    if (!in) return false;
    int n = 0;
    if (!(in >> n) || n <= 0) return false;
    pts.resize(n);
    for (int i = 0; i < n; ++i) {
        if (!(in >> pts[i].x >> pts[i].y)) return false;
    }
    return true;
}

static bool save_points(const std::string& path, const std::vector<Point>& pts) {
    std::ofstream out(path);
    if (!out) return false;
    out << pts.size() << "\n";
    for (const auto& p : pts) {
        out << p.x << " " << p.y << "\n";
    }
    return true;
}

// Fast 4-pass 8-bit LSB radix sort on upper 32 bits of positive IEEE-754 double key,
// followed by exact 256-bit rational insertion sort cleanup.
static void sort_events(std::vector<SweepEvent>& ev) {
    size_t m = ev.size();
    if (m <= 1) return;
    if (m > 48) {
        thread_local std::vector<SweepEvent> tmp;
        tmp.resize(m);
        SweepEvent* src = ev.data();
        SweepEvent* dst = tmp.data();
        for (int pass = 0; pass < 4; ++pass) {
            int shift = 32 + pass * 8;
            uint32_t cnt[256] = {};
            for (size_t i = 0; i < m; ++i) {
                cnt[(src[i].key >> shift) & 0xFF]++;
            }
            uint32_t pref = 0;
            for (int b = 0; b < 256; ++b) {
                uint32_t c = cnt[b];
                cnt[b] = pref;
                pref += c;
            }
            for (size_t i = 0; i < m; ++i) {
                dst[cnt[(src[i].key >> shift) & 0xFF]++] = src[i];
            }
            std::swap(src, dst);
        }
    }
    for (size_t i = 1; i < m; ++i) {
        SweepEvent cur = ev[i];
        size_t j = i;
        while (j > 0) {
            const SweepEvent& prev = ev[j - 1];
            bool less = false;
            if (cur.key != prev.key) {
                less = (cur.key < prev.key);
            } else {
                less = (cmp_frac(cur.abs_num, cur.abs_den, prev.abs_num, prev.abs_den) < 0);
            }
            if (!less) break;
            ev[j] = prev;
            j--;
        }
        ev[j] = cur;
    }
}

struct SweepWorkspace {
    std::vector<Point> u;
    std::vector<PairInfo> pairs;
    std::vector<i128> c_vals;
    std::vector<SweepEvent> pos_ev;
    std::vector<SweepEvent> neg_ev;
    std::vector<int16_t> dp_base;
    std::vector<int16_t> dp_work;
    std::vector<int16_t> tmp_dp;
};

static bool prepare_sweep_base(const RCNState& st, int p, Point& q0, bool is_teleport,
                               i64& cr_base, SweepWorkspace& ws) {
    int n = st.n;
    if (!is_teleport) {
        q0 = st.pts[p];
        cr_base = st.crossings;
        ws.dp_base.resize(n);
        for (int i = 0; i < n; ++i) ws.dp_base[i] = st.delta[p * n + i];
    } else {
        if (!st.eval_point(p, q0, cr_base, ws.dp_base)) {
            bool ok = false;
            for (int dx = -2; dx <= 2 && !ok; ++dx) {
                for (int dy = -2; dy <= 2 && !ok; ++dy) {
                    Point cand{q0.x + dx, q0.y + dy};
                    if (st.eval_point(p, cand, cr_base, ws.dp_base)) {
                        q0 = cand;
                        ok = true;
                    }
                }
            }
            if (!ok) return false;
        }
    }

    ws.u.resize(n);
    for (int i = 0; i < n; ++i) {
        if (i == p) continue;
        ws.u[i] = Point{st.pts[i].x - q0.x, st.pts[i].y - q0.y};
    }

    ws.pairs.clear();
    ws.pairs.reserve((n - 1) * (n - 2) / 2);
    const Point& old_p = st.pts[p];

    for (int i = 0; i < n; ++i) {
        if (i == p) continue;
        for (int j = i + 1; j < n; ++j) {
            if (j == p) continue;
            i128 num = (i128)ws.u[i].x * (i128)ws.u[j].y - (i128)ws.u[i].y * (i128)ws.u[j].x;
            if (num == 0) return false;
            int16_t d_ij = st.delta[i * n + j];
            if (is_teleport) {
                i128 op = orient128(st.pts[i], st.pts[j], old_p);
                int s0 = (op > 0) ? 1 : -1;
                int sq = (num > 0) ? 1 : -1;
                d_ij = (int16_t)(d_ij + (sq - s0));
            }
            int8_t s = (num > 0) ? -1 : 1;
            u128 anum = (num >= 0) ? (u128)num : (u128)(-num);
            ws.pairs.push_back({(uint16_t)i, (uint16_t)j, d_ij, s, num, anum});
        }
    }
    return true;
}

static void sweep_direction(const RCNState& st, int p, const Point& q0, const Point& d,
                            i64 cr_base, SweepWorkspace& ws,
                            std::vector<CellCandidate>& out_cells,
                            bool skip_origin_cell, int keep_top) {
    int n = st.n;
    if (d.x == 0 && d.y == 0) return;

    ws.c_vals.resize(n);
    for (int i = 0; i < n; ++i) {
        if (i == p) continue;
        ws.c_vals[i] = (i128)ws.u[i].x * (i128)d.y - (i128)ws.u[i].y * (i128)d.x;
    }

    ws.pos_ev.clear();
    ws.neg_ev.clear();
    ws.pos_ev.reserve(ws.pairs.size());
    ws.neg_ev.reserve(ws.pairs.size());

    for (const auto& pr : ws.pairs) {
        i128 den = ws.c_vals[pr.j] - ws.c_vals[pr.i];
        if (den == 0) continue;
        bool pos = ((pr.num_ij > 0) != (den > 0));
        u128 aden = (den >= 0) ? (u128)den : (u128)(-den);
        double abs_t = (double)((long double)pr.abs_num / (long double)aden);
        if (!(abs_t > 0.0) || !std::isfinite(abs_t)) continue;
        u64 key = std::bit_cast<u64>(abs_t);
        if (pos) {
            ws.pos_ev.push_back({key, pr.i, pr.j, pr.d_ij, pr.s, pr.abs_num, aden});
        } else {
            ws.neg_ev.push_back({key, pr.i, pr.j, pr.d_ij, pr.s, pr.abs_num, aden});
        }
    }

    sort_events(ws.pos_ev);
    sort_events(ws.neg_ev);

    auto push_cand = [&](i64 cr, long double lo, long double hi, bool neg_ray) {
        // Check if within coord bounds roughly
        long double tmid = 0.5L * (lo + hi);
        long double sx = (long double)q0.x + (neg_ray ? -tmid : tmid) * (long double)d.x;
        long double sy = (long double)q0.y + (neg_ray ? -tmid : tmid) * (long double)d.y;
        if (std::fabsl(sx) > (long double)MAX_COORD * 0.99L ||
            std::fabsl(sy) > (long double)MAX_COORD * 0.99L) {
            return;
        }
        if ((int)out_cells.size() < keep_top) {
            out_cells.push_back({cr, lo, hi, neg_ray, d, q0});
            return;
        }
        int worst = 0;
        for (int k = 1; k < (int)out_cells.size(); ++k) {
            if (out_cells[k].cr > out_cells[worst].cr ||
                (out_cells[k].cr == out_cells[worst].cr &&
                 (out_cells[k].t_hi - out_cells[k].t_lo) < (out_cells[worst].t_hi - out_cells[worst].t_lo))) {
                worst = k;
            }
        }
        if (cr < out_cells[worst].cr ||
            (cr == out_cells[worst].cr && (hi - lo) > (out_cells[worst].t_hi - out_cells[worst].t_lo))) {
            out_cells[worst] = {cr, lo, hi, neg_ray, d, q0};
        }
    };

    auto run_ray = [&](const std::vector<SweepEvent>& ev, bool neg_ray) {
        size_t m = ev.size();
        if (m == 0) {
            if (!skip_origin_cell) push_cand(cr_base, 0.0L, 1.0L, neg_ray);
            return;
        }
        ws.dp_work = ws.dp_base;
        i64 cur_cr = cr_base;
        if (!skip_origin_cell) {
            long double t0 = (long double)ev[0].abs_num / (long double)ev[0].abs_den;
            if (t0 > 0.0L) push_cand(cur_cr, 0.0L, t0, neg_ray);
        }

        size_t idx = 0;
        while (idx < m) {
            size_t end = idx + 1;
            while (end < m &&
                   ev[end].key == ev[idx].key &&
                   cmp_frac(ev[end].abs_num, ev[end].abs_den, ev[idx].abs_num, ev[idx].abs_den) == 0) {
                end++;
            }
            for (size_t k = idx; k < end; ++k) {
                const auto& e = ev[k];
                int i = e.i, j = e.j;
                i64 s = e.s;
                cur_cr += 3 + s * ((i64)e.d_ij + (i64)ws.dp_work[i] - (i64)ws.dp_work[j]);
                ws.dp_work[i] += (int16_t)(2 * s);
                ws.dp_work[j] -= (int16_t)(2 * s);
            }
            long double t_lo = (long double)ev[idx].abs_num / (long double)ev[idx].abs_den;
            long double t_hi = (end < m)
                ? ((long double)ev[end].abs_num / (long double)ev[end].abs_den)
                : (t_lo * 1.35L + 1.0L);
            if (t_hi > t_lo) {
                push_cand(cur_cr, t_lo, t_hi, neg_ray);
            }
            idx = end;
        }
    };

    run_ray(ws.pos_ev, false);
    run_ray(ws.neg_ev, true);
}

// Materialize a CellCandidate onto the integer grid and verify with exact eval_point.
// If exact integer point fails to reach cand.cr AND allow_zoom is true AND cand.cr < zoom_threshold,
// tries power-of-2 coordinate zoom to capture sub-integer thin cells!
static bool realize_cell(RCNState& st, int p, const CellCandidate& cand,
                         Point& out_q, i64& out_cr, SweepWorkspace& ws,
                         bool allow_zoom, i64 zoom_threshold) {
    auto try_at = [&](long double t_val, bool try_neighbors) -> bool {
        long double signed_t = cand.neg_ray ? -t_val : t_val;
        long double fx = (long double)cand.q0.x + signed_t * (long double)cand.dir.x;
        long double fy = (long double)cand.q0.y + signed_t * (long double)cand.dir.y;
        if (!std::isfinite(fx) || !std::isfinite(fy)) return false;
        if (std::fabsl(fx) > (long double)MAX_COORD || std::fabsl(fy) > (long double)MAX_COORD) return false;
        Point base{(i64)std::llround(fx), (i64)std::llround(fy)};
        if (st.eval_point(p, base, out_cr, ws.tmp_dp) && out_cr <= cand.cr) {
            out_q = base;
            return true;
        }
        if (try_neighbors) {
            static const int dxs[8] = {-1, 1, 0, 0, -1, -1, 1, 1};
            static const int dys[8] = {0, 0, -1, 1, -1, 1, -1, 1};
            for (int k = 0; k < 8; ++k) {
                Point nb{base.x + dxs[k], base.y + dys[k]};
                i64 ncr = 0;
                if (st.eval_point(p, nb, ncr, ws.tmp_dp) && ncr <= cand.cr) {
                    out_q = nb;
                    out_cr = ncr;
                    return true;
                }
            }
        }
        return false;
    };

    long double t_mid = 0.5L * (cand.t_lo + cand.t_hi);
    if (try_at(t_mid, true)) return true;
    long double t_13 = cand.t_lo + (cand.t_hi - cand.t_lo) / 3.0L;
    long double t_23 = cand.t_lo + 2.0L * (cand.t_hi - cand.t_lo) / 3.0L;
    if (try_at(t_13, false)) return true;
    if (try_at(t_23, false)) return true;

    // Fallback: try exact midpoint even if slightly worse than cand.cr (only if still <= zoom_threshold)
    {
        long double signed_t = cand.neg_ray ? -t_mid : t_mid;
        long double fx = (long double)cand.q0.x + signed_t * (long double)cand.dir.x;
        long double fy = (long double)cand.q0.y + signed_t * (long double)cand.dir.y;
        if (std::isfinite(fx) && std::isfinite(fy) &&
            std::fabsl(fx) <= (long double)MAX_COORD && std::fabsl(fy) <= (long double)MAX_COORD) {
            Point base{(i64)std::llround(fx), (i64)std::llround(fy)};
            i64 ncr = 0;
            if (st.eval_point(p, base, ncr, ws.tmp_dp) && ncr < zoom_threshold) {
                out_q = base;
                out_cr = ncr;
                return true;
            }
        }
    }

    // Sub-integer thin-cell auto-zoom!
    if (allow_zoom && cand.cr < zoom_threshold) {
        long double dt = cand.t_hi - cand.t_lo;
        long double span_step = std::max(std::fabsl((long double)cand.dir.x),
                                         std::fabsl((long double)cand.dir.y));
        long double cell_w = dt * span_step;
        if (cell_w > 0.0L) {
            i64 mult = 2;
            while (mult < 4096 && cell_w * (long double)mult < 8.0L) {
                mult *= 2;
            }
            i64 mx = st.max_abs_coord();
            if (mx > 0 && mx <= MAX_COORD / mult) {
                RCNState zoomed = st;
                if (zoomed.scale_coords(mult) && zoomed.crossings == st.crossings) {
                    long double signed_t = cand.neg_ray ? -t_mid : t_mid;
                    long double fx = (long double)cand.q0.x * mult + signed_t * ((long double)cand.dir.x * mult);
                    long double fy = (long double)cand.q0.y * mult + signed_t * ((long double)cand.dir.y * mult);
                    if (std::isfinite(fx) && std::isfinite(fy) &&
                        std::fabsl(fx) <= (long double)MAX_COORD &&
                        std::fabsl(fy) <= (long double)MAX_COORD) {
                        Point zq{(i64)std::llround(fx), (i64)std::llround(fy)};
                        i64 zcr = 0;
                        if (zoomed.eval_point(p, zq, zcr, ws.tmp_dp) && zcr <= cand.cr) {
                            st = std::move(zoomed);
                            out_q = zq;
                            out_cr = zcr;
                            return true;
                        }
                    }
                }
            }
        }
    }

    return false;
}

static Point random_unit_dir(std::mt19937_64& rng) {
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    double th = u01(rng) * std::numbers::pi; // [0, pi) since both +t and -t are swept
    i64 dx = (i64)std::llround(1e6 * std::cos(th));
    i64 dy = (i64)std::llround(1e6 * std::sin(th));
    if (dx == 0 && dy == 0) dx = 1000000;
    return Point{dx, dy};
}

// Collect nearest `k` point indices to `pts[p]` (or to `center`)
static void get_nearest_indices(const RCNState& st, int exclude_p, const Point& center,
                                int k, std::vector<int>& out) {
    thread_local std::vector<std::pair<i128, int>> dists;
    dists.clear();
    dists.reserve(st.n);
    for (int i = 0; i < st.n; ++i) {
        if (i == exclude_p) continue;
        i128 dx = st.pts[i].x - center.x;
        i128 dy = st.pts[i].y - center.y;
        dists.push_back({dx * dx + dy * dy, i});
    }
    int take = std::min(k, (int)dists.size());
    std::partial_sort(dists.begin(), dists.begin() + take, dists.end(),
                      [](const auto& a, const auto& b) { return a.first < b.first; });
    out.resize(take);
    for (int i = 0; i < take; ++i) out[i] = dists[i].second;
}

static void build_directions_for_point(const RCNState& st, int p, const Point& center,
                                       int num_filament, int num_rand,
                                       std::mt19937_64& rng, std::vector<Point>& dirs) {
    dirs.clear();
    if (num_filament > 0) {
        thread_local std::vector<int> nbrs;
        get_nearest_indices(st, p, center, num_filament, nbrs);
        for (int idx : nbrs) {
            i64 dx = st.pts[idx].x - center.x;
            i64 dy = st.pts[idx].y - center.y;
            // Scale down huge directions slightly to keep t sane, or keep exact
            if (dx != 0 || dy != 0) {
                dirs.push_back({dx, dy});
                dirs.push_back({-dy, dx});
            }
        }
    }
    for (int r = 0; r < num_rand; ++r) {
        dirs.push_back(random_unit_dir(rng));
    }
}

static Point propose_teleport_base(const RCNState& st, int p, double span, std::mt19937_64& rng) {
    int n = st.n;
    auto pick = [&]() {
        int idx;
        do { idx = (int)(rng() % n); } while (idx == p);
        return idx;
    };
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    int kind = (int)(rng() % 3);
    double cx = 0, cy = 0;
    if (kind == 0) {
        int a = pick();
        cx = (double)st.pts[a].x;
        cy = (double)st.pts[a].y;
    } else if (kind == 1) {
        int a = pick(), b = pick();
        cx = 0.5 * ((double)st.pts[a].x + (double)st.pts[b].x);
        cy = 0.5 * ((double)st.pts[a].y + (double)st.pts[b].y);
    } else {
        int a = pick(), b = pick(), c = pick();
        cx = ((double)st.pts[a].x + (double)st.pts[b].x + (double)st.pts[c].x) / 3.0;
        cy = ((double)st.pts[a].y + (double)st.pts[b].y + (double)st.pts[c].y) / 3.0;
    }
    double r = std::exp(u01(rng) * std::log(std::max(10.0, span * 0.04)));
    double th = u01(rng) * 2.0 * std::numbers::pi;
    i64 qx = std::clamp((i64)std::llround(cx + r * std::cos(th)), -MAX_COORD + 10, MAX_COORD - 10);
    i64 qy = std::clamp((i64)std::llround(cy + r * std::sin(th)), -MAX_COORD + 10, MAX_COORD - 10);
    return Point{qx, qy};
}

int main(int argc, char** argv) {
    // Usage: rcn_teleport_sweep <input.txt> [output.txt] [seconds] [seed] [mode] [init_scale]
    // mode: 0=cyclic_sa+teleport, 1=heavy_2opt+ils, 2=pure_polish_zoom, 3=verify_bruteforce
    if (argc < 2) {
        std::cerr << "Usage: rcn_teleport_sweep <input> [output] [seconds] [seed] [mode] [init_scale]\n";
        return 1;
    }
    std::string in_path = argv[1];
    std::vector<Point> init_pts;
    if (!load_points(in_path, init_pts)) {
        std::cerr << "Failed to load " << in_path << "\n";
        return 1;
    }

    RCNState st;
    st.n = (int)init_pts.size();
    st.pts = init_pts;
    if (!st.rebuild()) {
        std::cout << "INVALID\n";
        return 2;
    }

    int mode = (argc >= 6) ? std::stoi(argv[5]) : 0;
    if (mode == 3) {
        i64 bf = st.verify_bruteforce();
        if (bf < 0 || bf != st.crossings) {
            std::cout << "INVALID_BF bf=" << bf << " fast=" << st.crossings << "\n";
            return 2;
        }
        std::cout << bf << "\n";
        return 0;
    }

    if (argc < 5) {
        std::cerr << "Missing arguments\n";
        return 1;
    }
    std::string out_path = argv[2];
    double max_sec = std::stod(argv[3]);
    uint64_t seed = std::stoull(argv[4]);
    int init_scale = (argc >= 7) ? std::stoi(argv[6]) : 1;

    i64 init_crossings = st.crossings;
    // Center coordinates to maximize zoom headroom while preserving crossing count
    st.center_coords();
    if (!st.rebuild() || st.crossings != init_crossings) {
        std::cerr << "CENTERING FAILED!\n";
        return 3;
    }

    if (init_scale) {
        i64 mx = st.max_abs_coord();
        i64 mult = 1;
        while (mx > 0 && mx * mult < 5000000000LL && mult < 1024 && (mx * (mult * 2)) <= MAX_COORD / 100) {
            mult *= 2;
        }
        if (mult > 1) {
            RCNState scaled = st;
            if (scaled.scale_coords(mult) && scaled.crossings == init_crossings) {
                st = std::move(scaled);
            }
        }
    }

    RCNState best = st;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    SweepWorkspace ws;
    std::vector<CellCandidate> cands;
    std::vector<Point> dirs;
    std::vector<int> nbrs;

    auto t0 = std::chrono::steady_clock::now();
    auto last_best_t = t0;
    i64 sweeps_done = 0;
    i64 moves_committed = 0;
    i64 eject_wins = 0;
    i64 teleport_wins = 0;
    double span = bbox_scale(st.pts);

    auto record_best = [&](const RCNState& cand_st) {
        if (cand_st.crossings >= best.crossings) return;
        RCNState chk = cand_st;
        if (!chk.rebuild() || chk.crossings != cand_st.crossings) {
            std::cerr << "REBUILD MISMATCH BEFORE SAVE!\n";
            std::exit(3);
        }
        i64 bf = chk.verify_bruteforce();
        if (bf != chk.crossings) {
            std::cerr << "BRUTEFORCE MISMATCH BEFORE SAVE! bf=" << bf << " fast=" << chk.crossings << "\n";
            std::exit(3);
        }
        best = std::move(chk);
        last_best_t = std::chrono::steady_clock::now();
        save_points(out_path, best.pts);
    };

    // Helper: run multi-direction sweep for point p from q0, return top cells across all directions
    auto run_sweep_batch = [&](const RCNState& cur_st, int p, Point q0, bool is_teleport,
                               const std::vector<Point>& batch_dirs,
                               std::vector<CellCandidate>& best_cells,
                               bool skip_origin, int keep_top) -> bool {
        i64 cr_base = 0;
        if (!prepare_sweep_base(cur_st, p, q0, is_teleport, cr_base, ws)) return false;
        best_cells.clear();
        thread_local std::vector<CellCandidate> dir_cells;
        for (const auto& d : batch_dirs) {
            dir_cells.clear();
            sweep_direction(cur_st, p, q0, d, cr_base, ws, dir_cells, skip_origin, keep_top);
            sweeps_done++;
            for (const auto& c : dir_cells) {
                best_cells.push_back(c);
            }
        }
        if (best_cells.empty()) return false;
        std::sort(best_cells.begin(), best_cells.end(), [](const CellCandidate& a, const CellCandidate& b) {
            if (a.cr != b.cr) return a.cr < b.cr;
            return (a.t_hi - a.t_lo) > (b.t_hi - b.t_lo);
        });
        if ((int)best_cells.size() > keep_top) best_cells.resize(keep_top);
        return true;
    };

    auto bounce_2d = [&](RCNState& cur_st, int p, const Point& orig_dir) {
        Point perp{-orig_dir.y, orig_dir.x};
        std::vector<Point> bdirs = {
            perp,
            {orig_dir.x + perp.x / 4, orig_dir.y + perp.y / 4},
            {orig_dir.x - perp.x / 4, orig_dir.y - perp.y / 4}
        };
        std::vector<CellCandidate> bcands;
        if (run_sweep_batch(cur_st, p, cur_st.pts[p], false, bdirs, bcands, true, 2)) {
            if (bcands[0].cr <= cur_st.crossings) {
                Point bq;
                i64 bcr = 0;
                if (realize_cell(cur_st, p, bcands[0], bq, bcr, ws, true, best.crossings)) {
                    if (bcr <= cur_st.crossings && cur_st.commit_move(p, bq)) {
                        moves_committed++;
                        if (cur_st.crossings < best.crossings) record_best(cur_st);
                    }
                }
            }
        }
    };

    if (mode == 2) {
        // Mode 2: Exhaustive T=0 Multi-Ray Polish + 2D Bounce + Thin-Cell Auto-Zoom
        std::vector<int> perm(st.n);
        std::iota(perm.begin(), perm.end(), 0);
        int pass = 0;
        while (true) {
            double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (elapsed >= max_sec) break;

            std::shuffle(perm.begin(), perm.end(), rng);
            bool any_improved = false;
            for (int p : perm) {
                elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (elapsed >= max_sec) break;

                build_directions_for_point(st, p, st.pts[p], 6, 4, rng, dirs);
                if (run_sweep_batch(st, p, st.pts[p], false, dirs, cands, true, 3)) {
                    for (const auto& cand : cands) {
                        if (cand.cr > st.crossings) break;
                        Point q;
                        i64 ncr = 0;
                        if (realize_cell(st, p, cand, q, ncr, ws, true, best.crossings)) {
                            if (ncr < st.crossings || (ncr == st.crossings && u01(rng) < 0.25)) {
                                bool strict = (ncr < st.crossings);
                                if (st.commit_move(p, q)) {
                                    moves_committed++;
                                    if (strict) {
                                        any_improved = true;
                                        if (st.crossings < best.crossings) record_best(st);
                                        bounce_2d(st, p, cand.dir);
                                    }
                                    break;
                                }
                            }
                        }
                    }
                }
            }
            if (!any_improved) {
                // Teleport exploration on a random point to nudge plateau
                int p = (int)(rng() % st.n);
                Point q0 = propose_teleport_base(st, p, span, rng);
                build_directions_for_point(st, p, q0, 2, 4, rng, dirs);
                if (run_sweep_batch(st, p, q0, true, dirs, cands, false, 2)) {
                    Point q;
                    i64 ncr = 0;
                    if (cands[0].cr <= st.crossings &&
                        realize_cell(st, p, cands[0], q, ncr, ws, true, best.crossings)) {
                        if (ncr <= st.crossings && st.commit_move(p, q)) {
                            moves_committed++;
                            if (st.crossings < best.crossings) {
                                teleport_wins++;
                                record_best(st);
                            }
                        }
                    }
                }
            }
            if ((pass & 7) == 7) {
                i64 exp_cr = st.crossings;
                if (!st.rebuild() || st.crossings != exp_cr) return 3;
                span = bbox_scale(st.pts);
            }
            pass++;
        }
    } else {
        // Mode 0 (Cyclic SA + Teleport + 2D Bounce) or Mode 1 (Heavy 2-Opt Ejection + Delete-k ILS)
        double cycle_len = (mode == 0) ? std::min(60.0, std::max(15.0, max_sec * 0.25))
                                       : std::min(45.0, std::max(15.0, max_sec * 0.25));
        i64 moves_since_imp = 0;
        i64 iter = 0;

        while (true) {
            auto now = std::chrono::steady_clock::now();
            double elapsed = std::chrono::duration<double>(now - t0).count();
            if (elapsed >= max_sec) break;

            if ((moves_committed & 4095) == 4095) {
                i64 exp_cr = st.crossings;
                if (!st.rebuild() || st.crossings != exp_cr) {
                    std::cerr << "PERIODIC REBUILD MISMATCH!\n";
                    return 3;
                }
                span = bbox_scale(st.pts);
                moves_committed++;
            }

            double frac_total = elapsed / max_sec;
            double T = 0.0;
            if (frac_total < 0.82) {
                double cyc_frac = std::fmod(elapsed / cycle_len, 1.0);
                if (cyc_frac < 0.78) {
                    double t_max = (mode == 0) ? 1.8 : 1.2;
                    T = t_max * std::pow(0.03, cyc_frac / 0.78);
                } else {
                    T = 0.0; // cycle-end polish
                }
            } else {
                T = 0.0; // final 18% pure T=0 polish
            }

            // Reset if drifted too far or stalled
            if (st.crossings > best.crossings + 32 || moves_since_imp > 3500) {
                st = best;
                span = bbox_scale(st.pts);
                moves_since_imp = 0;
            }

            double r_act = u01(rng);
            double p_eject = (mode == 1) ? 0.45 : 0.05;
            double p_ruin = (mode == 1) ? 0.12 : 0.02;
            double p_tele = (mode == 1) ? 0.10 : 0.14;

            if (r_act < p_eject) {
                // 2-Opt Ejection Chain: kick p1 to a distinct low-cost cell, then sweep neighbors of old_p1 & q1
                int p1 = (int)(rng() % st.n);
                Point old_p1 = st.pts[p1];
                build_directions_for_point(st, p1, old_p1, 2, 2, rng, dirs);
                if (run_sweep_batch(st, p1, old_p1, false, dirs, cands, true, 4)) {
                    RCNState snap = st;
                    bool won = false;
                    for (const auto& c1 : cands) {
                        if (c1.cr > snap.crossings + 4) break;
                        Point q1;
                        i64 cr1 = 0;
                        if (!realize_cell(st, p1, c1, q1, cr1, ws, false, best.crossings)) continue;
                        if (cr1 > snap.crossings + 5) continue;
                        if (!st.commit_move(p1, q1)) continue;
                        moves_committed++;

                        if (st.crossings < snap.crossings) {
                            won = true;
                            if (st.crossings < best.crossings) {
                                eject_wins++;
                                record_best(st);
                            }
                            break;
                        }

                        // Collect candidate second points: nearest to old_p1 + nearest to q1 + 4 random
                        thread_local std::vector<int> p2_list;
                        p2_list.clear();
                        get_nearest_indices(st, p1, old_p1, 5, nbrs);
                        for (int x : nbrs) p2_list.push_back(x);
                        get_nearest_indices(st, p1, q1, 5, nbrs);
                        for (int x : nbrs) {
                            if (std::find(p2_list.begin(), p2_list.end(), x) == p2_list.end()) {
                                p2_list.push_back(x);
                            }
                        }
                        for (int k = 0; k < 4; ++k) {
                            int rx = (int)(rng() % st.n);
                            if (rx != p1 && std::find(p2_list.begin(), p2_list.end(), rx) == p2_list.end()) {
                                p2_list.push_back(rx);
                            }
                        }

                        std::vector<CellCandidate> cands2;
                        for (int p2 : p2_list) {
                            build_directions_for_point(st, p2, st.pts[p2], 1, 1, rng, dirs);
                            if (!run_sweep_batch(st, p2, st.pts[p2], false, dirs, cands2, true, 1)) continue;
                            if (cands2[0].cr < snap.crossings ||
                                (cands2[0].cr == snap.crossings && u01(rng) < 0.30)) {
                                Point q2;
                                i64 cr2 = 0;
                                if (realize_cell(st, p2, cands2[0], q2, cr2, ws, true, best.crossings)) {
                                    if (cr2 < snap.crossings || (cr2 == snap.crossings && u01(rng) < 0.30)) {
                                        if (st.commit_move(p2, q2)) {
                                            moves_committed++;
                                            if (st.crossings < snap.crossings) {
                                                eject_wins++;
                                                moves_since_imp = 0;
                                                if (st.crossings < best.crossings) record_best(st);
                                            }
                                            won = true;
                                            break;
                                        }
                                    }
                                }
                            }
                        }
                        if (won) break;
                        st = snap; // restore for next c1
                    }
                    if (!won) st = std::move(snap);
                }
            } else if (r_act < p_eject + p_ruin) {
                // Delete-k Cluster Ruin-and-Recreate via Teleport Sweep
                RCNState snap = st;
                int k_ruin = (u01(rng) < 0.3) ? 3 : 2;
                int seed_p = (int)(rng() % st.n);
                get_nearest_indices(st, seed_p, st.pts[seed_p], k_ruin - 1, nbrs);
                std::vector<int> ruined = {seed_p};
                for (int x : nbrs) ruined.push_back(x);

                // Teleport each ruined point to a fresh cell via multi-ray teleport sweep
                for (int rp : ruined) {
                    CellCandidate best_tele{};
                    best_tele.cr = std::numeric_limits<i64>::max();
                    for (int t_try = 0; t_try < 3; ++t_try) {
                        Point q0 = propose_teleport_base(st, rp, span, rng);
                        build_directions_for_point(st, rp, q0, 1, 2, rng, dirs);
                        if (run_sweep_batch(st, rp, q0, true, dirs, cands, false, 1)) {
                            if (cands[0].cr < best_tele.cr) best_tele = cands[0];
                        }
                    }
                    if (best_tele.cr < std::numeric_limits<i64>::max()) {
                        Point q;
                        i64 ncr = 0;
                        if (realize_cell(st, rp, best_tele, q, ncr, ws, false, best.crossings)) {
                            if (st.commit_move(rp, q)) moves_committed++;
                        }
                    }
                }
                // Local relaxation sweep on ruined points + their neighbors
                for (int step = 0; step < 18; ++step) {
                    int rp = (step < k_ruin * 3) ? ruined[step % k_ruin] : (int)(rng() % st.n);
                    build_directions_for_point(st, rp, st.pts[rp], 2, 1, rng, dirs);
                    if (run_sweep_batch(st, rp, st.pts[rp], false, dirs, cands, true, 1)) {
                        if (cands[0].cr <= st.crossings) {
                            Point q;
                            i64 ncr = 0;
                            if (realize_cell(st, rp, cands[0], q, ncr, ws, true, best.crossings)) {
                                if (ncr <= st.crossings && st.commit_move(rp, q)) moves_committed++;
                            }
                        }
                    }
                }
                i64 diff = st.crossings - snap.crossings;
                bool keep = (diff < 0) || (diff == 0 && u01(rng) < 0.4) ||
                            (T > 0.0 && diff <= 8 && u01(rng) < std::exp(-(double)diff / T));
                if (keep) {
                    if (st.crossings < best.crossings) record_best(st);
                    if (diff < 0) moves_since_imp = 0;
                } else {
                    st = std::move(snap);
                }
            } else if (r_act < p_eject + p_ruin + p_tele) {
                // Global Teleport Line-Sweep for single point p
                int p = (int)(rng() % st.n);
                Point q0 = propose_teleport_base(st, p, span, rng);
                build_directions_for_point(st, p, q0, 2, 3, rng, dirs);
                if (run_sweep_batch(st, p, q0, true, dirs, cands, false, 3)) {
                    for (const auto& cand : cands) {
                        i64 diff = cand.cr - st.crossings;
                        bool accept = (diff <= 0) ||
                                      (T > 0.0 && diff <= 8 && u01(rng) < std::exp(-(double)diff / T));
                        if (!accept) break;
                        Point q;
                        i64 ncr = 0;
                        if (realize_cell(st, p, cand, q, ncr, ws, true, best.crossings)) {
                            i64 ediff = ncr - st.crossings;
                            if (ediff <= 0 || (T > 0.0 && ediff <= 8 && u01(rng) < std::exp(-(double)ediff / T))) {
                                if (st.commit_move(p, q)) {
                                    moves_committed++;
                                    if (ediff < 0) moves_since_imp = 0;
                                    if (st.crossings < best.crossings) {
                                        teleport_wins++;
                                        record_best(st);
                                    }
                                    if (ediff <= 0) bounce_2d(st, p, cand.dir);
                                    break;
                                }
                            }
                        }
                    }
                }
            } else {
                // Standard Local Filament + Random Line-Sweep + 2D Bounce
                int p = (int)(rng() % st.n);
                build_directions_for_point(st, p, st.pts[p], 2, 2, rng, dirs);
                if (run_sweep_batch(st, p, st.pts[p], false, dirs, cands, true, 3)) {
                    for (const auto& cand : cands) {
                        i64 diff = cand.cr - st.crossings;
                        bool accept = (diff <= 0) ||
                                      (T > 0.0 && diff <= 8 && u01(rng) < std::exp(-(double)diff / T));
                        if (!accept) break;
                        if (diff == 0 && u01(rng) > 0.35) continue; // avoid spinning on equal cells endlessly
                        Point q;
                        i64 ncr = 0;
                        if (realize_cell(st, p, cand, q, ncr, ws, true, best.crossings)) {
                            i64 ediff = ncr - st.crossings;
                            if (ediff <= 0 || (T > 0.0 && ediff <= 8 && u01(rng) < std::exp(-(double)ediff / T))) {
                                if (st.commit_move(p, q)) {
                                    moves_committed++;
                                    if (ediff < 0) moves_since_imp = 0;
                                    if (st.crossings < best.crossings) record_best(st);
                                    if (ediff <= 0 && u01(rng) < 0.45) bounce_2d(st, p, cand.dir);
                                    break;
                                }
                            }
                        }
                    }
                }
            }
            moves_since_imp++;
            iter++;
        }
    }

    // Final exact verification before exiting
    i64 final_c = best.crossings;
    if (!best.rebuild() || best.crossings != final_c) {
        std::cerr << "FINAL REBUILD MISMATCH!\n";
        return 4;
    }
    i64 bf = best.verify_bruteforce();
    if (bf != final_c) {
        std::cerr << "FINAL BRUTEFORCE MISMATCH! bf=" << bf << " fast=" << final_c << "\n";
        return 4;
    }
    save_points(out_path, best.pts);
    std::cout << "n=" << best.n << " init=" << init_crossings << " final=" << best.crossings
              << " sweeps=" << sweeps_done << " commits=" << moves_committed
              << " eject_wins=" << eject_wins << " tele_wins=" << teleport_wins << "\n";
    return 0;
}
