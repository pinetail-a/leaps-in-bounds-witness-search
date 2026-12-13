#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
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

static constexpr i64 MAX_COORD = 10000000000000000LL; // 1e16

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

static inline int cmp_frac(u128 an, u128 ad, u128 bn, u128 bd) {
    u128 lh, ll, rh, rl;
    mul_u128_to_u256(an, bd, lh, ll);
    mul_u128_to_u256(bn, ad, rh, rl);
    if (lh != rh) return (lh < rh) ? -1 : 1;
    if (ll != rl) return (ll < rl) ? -1 : 1;
    return 0;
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

static i64 eval_full(const std::vector<Point>& pts, std::vector<int16_t>* out_delta = nullptr) {
    int n = (int)pts.size();
    std::vector<int16_t> delta(n * n, 0);
    struct Dir { i64 ux, uy; int sign; int id; };
    std::vector<Dir> dirs;
    dirs.reserve(n - 1);

    for (int i = 0; i < n; ++i) {
        if (std::abs(pts[i].x) > MAX_COORD || std::abs(pts[i].y) > MAX_COORD) return -1;
        dirs.clear();
        for (int j = 0; j < n; ++j) {
            if (i == j) continue;
            if (pts[i] == pts[j]) return -1;
            i64 ux, uy;
            int s = norm_dir(pts[i], pts[j], ux, uy);
            dirs.push_back({ux, uy, s, j});
        }
        std::sort(dirs.begin(), dirs.end(), [](const Dir& a, const Dir& b) {
            return dir_less(a.ux, a.uy, b.ux, b.uy);
        });
        for (int a = 0; a + 1 < (int)dirs.size(); ++a) {
            if (dir_equal(dirs[a].ux, dirs[a].uy, dirs[a + 1].ux, dirs[a + 1].uy)) return -1;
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
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j) {
            i64 d = delta[i * n + j];
            sum_d2 += d * d;
        }
    i64 c3 = (i64)n * (n - 1) * (n - 2) / 6;
    if (out_delta) *out_delta = std::move(delta);
    return (sum_d2 - 3 * c3) / 4;
}

static int cmd_del1(int argc, char** argv) {
    if (argc < 5) return 1;
    std::vector<Point> pts;
    if (!load_points(argv[2], pts)) return 1;
    std::string prefix = argv[3];
    int top_k = std::stoi(argv[4]);
    int n1 = (int)pts.size();

    struct Res { i64 cr; int drop_idx; };
    std::vector<Res> results;
    std::vector<Point> sub;
    sub.reserve(n1 - 1);
    for (int drop = 0; drop < n1; ++drop) {
        sub.clear();
        for (int i = 0; i < n1; ++i) if (i != drop) sub.push_back(pts[i]);
        i64 cr = eval_full(sub);
        if (cr >= 0) results.push_back({cr, drop});
    }
    std::sort(results.begin(), results.end(), [](const Res& a, const Res& b) { return a.cr < b.cr; });
    int out_cnt = std::min(top_k, (int)results.size());
    for (int k = 0; k < out_cnt; ++k) {
        sub.clear();
        for (int i = 0; i < n1; ++i) if (i != results[k].drop_idx) sub.push_back(pts[i]);
        std::string out_path = prefix + "_" + std::to_string(k) + ".txt";
        save_points(out_path, sub);
        std::cout << "del1[" << k << "] n=" << (n1 - 1) << " cr=" << results[k].cr
                  << " dropped=" << results[k].drop_idx << " -> " << out_path << "\n";
    }
    return 0;
}

struct SweepEvent {
    u64 key;
    uint16_t i, j;
    int16_t d_ij;
    int8_t s;
    u128 abs_num, abs_den;
};

static void sort_events(std::vector<SweepEvent>& ev) {
    std::sort(ev.begin(), ev.end(), [](const SweepEvent& a, const SweepEvent& b) {
        if (a.key != b.key) return a.key < b.key;
        return cmp_frac(a.abs_num, a.abs_den, b.abs_num, b.abs_den) < 0;
    });
}

static int cmd_ins1(int argc, char** argv) {
    if (argc < 6) return 1;
    std::vector<Point> base;
    if (!load_points(argv[2], base)) return 1;
    std::string out_path = argv[3];
    int num_lines = std::stoi(argv[4]);
    uint64_t seed = std::stoull(argv[5]);

    int n0 = (int)base.size();
    int n = n0 + 1;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    // Build augmented array where index n0 is the inserted point
    std::vector<Point> pts = base;
    pts.push_back({0, 0});

    i64 minx = base[0].x, maxx = base[0].x, miny = base[0].y, maxy = base[0].y;
    double cx = 0, cy = 0;
    for (const auto& p : base) {
        minx = std::min(minx, p.x); maxx = std::max(maxx, p.x);
        miny = std::min(miny, p.y); maxy = std::max(maxy, p.y);
        cx += (double)p.x; cy += (double)p.y;
    }
    cx /= n0; cy /= n0;
    double span = std::max(100.0, (double)std::max(maxx - minx, maxy - miny));

    i64 best_cr = std::numeric_limits<i64>::max();
    Point best_q{0, 0};

    std::vector<Point> u(n0);
    std::vector<int16_t> dp_base(n), dp_work(n);
    std::vector<i128> c_vals(n0);
    std::vector<SweepEvent> pos_ev, neg_ev;

    for (int li = 0; li < num_lines; ++li) {
        // Choose base point q0 near a point, midpoint, centroid, or random inside bbox
        Point q0{};
        int kind = li % 4;
        if (kind == 0) {
            int a = (int)(rng() % n0);
            double r = std::exp(u01(rng) * std::log(std::max(10.0, span * 0.03)));
            double th = u01(rng) * 2.0 * std::numbers::pi;
            q0 = {base[a].x + (i64)std::llround(r * std::cos(th)),
                  base[a].y + (i64)std::llround(r * std::sin(th))};
        } else if (kind == 1) {
            int a = (int)(rng() % n0), b = (int)(rng() % n0);
            q0 = {(base[a].x + base[b].x) / 2 + (i64)(rng() % 21) - 10,
                  (base[a].y + base[b].y) / 2 + (i64)(rng() % 21) - 10};
        } else if (kind == 2) {
            q0 = {(i64)std::llround(cx + (u01(rng) - 0.5) * span * 0.25),
                  (i64)std::llround(cy + (u01(rng) - 0.5) * span * 0.25)};
        } else {
            q0 = {(i64)std::llround(minx + u01(rng) * (maxx - minx)),
                  (i64)std::llround(miny + u01(rng) * (maxy - miny))};
        }

        pts[n0] = q0;
        std::vector<int16_t> delta;
        i64 cr0 = eval_full(pts, &delta);
        if (cr0 < 0) continue;
        if (cr0 < best_cr) { best_cr = cr0; best_q = q0; }

        for (int i = 0; i < n0; ++i) {
            u[i] = {base[i].x - q0.x, base[i].y - q0.y};
            dp_base[i] = delta[n0 * n + i];
        }
        dp_base[n0] = 0;

        // Sweep 4 directions through this q0
        for (int di = 0; di < 4; ++di) {
            Point d{};
            if (di < 2) {
                int nbr = (int)(rng() % n0);
                i64 dx = base[nbr].x - q0.x, dy = base[nbr].y - q0.y;
                if (dx == 0 && dy == 0) { dx = 1000000; dy = 1; }
                d = (di == 0) ? Point{dx, dy} : Point{-dy, dx};
            } else {
                double th = u01(rng) * std::numbers::pi;
                d = {(i64)std::llround(1e6 * std::cos(th)), (i64)std::llround(1e6 * std::sin(th))};
                if (d.x == 0 && d.y == 0) d.x = 1000000;
            }

            for (int i = 0; i < n0; ++i) {
                c_vals[i] = (i128)u[i].x * (i128)d.y - (i128)u[i].y * (i128)d.x;
            }
            pos_ev.clear();
            neg_ev.clear();
            for (int i = 0; i < n0; ++i) {
                for (int j = i + 1; j < n0; ++j) {
                    i128 num = (i128)u[i].x * (i128)u[j].y - (i128)u[i].y * (i128)u[j].x;
                    i128 den = c_vals[j] - c_vals[i];
                    if (num == 0 || den == 0) continue;
                    bool pos = ((num > 0) != (den > 0));
                    u128 anum = (num >= 0) ? (u128)num : (u128)(-num);
                    u128 aden = (den >= 0) ? (u128)den : (u128)(-den);
                    double abs_t = (double)((long double)anum / (long double)aden);
                    if (!(abs_t > 0.0) || !std::isfinite(abs_t)) continue;
                    u64 key = std::bit_cast<u64>(abs_t);
                    int8_t s = (num > 0) ? -1 : 1;
                    int16_t d_ij = delta[i * n + j];
                    if (pos) pos_ev.push_back({key, (uint16_t)i, (uint16_t)j, d_ij, s, anum, aden});
                    else neg_ev.push_back({key, (uint16_t)i, (uint16_t)j, d_ij, s, anum, aden});
                }
            }
            sort_events(pos_ev);
            sort_events(neg_ev);

            auto scan = [&](const std::vector<SweepEvent>& ev, bool neg_ray) {
                dp_work = dp_base;
                i64 cur_cr = cr0;
                size_t m = ev.size(), idx = 0;
                i64 local_best_cr = std::numeric_limits<i64>::max();
                long double local_lo = 0, local_hi = 0;
                while (idx < m) {
                    size_t end = idx + 1;
                    while (end < m && ev[end].key == ev[idx].key &&
                           cmp_frac(ev[end].abs_num, ev[end].abs_den, ev[idx].abs_num, ev[idx].abs_den) == 0) {
                        end++;
                    }
                    for (size_t k = idx; k < end; ++k) {
                        const auto& e = ev[k];
                        i64 s = e.s;
                        cur_cr += 3 + s * ((i64)e.d_ij + (i64)dp_work[e.i] - (i64)dp_work[e.j]);
                        dp_work[e.i] += (int16_t)(2 * s);
                        dp_work[e.j] -= (int16_t)(2 * s);
                    }
                    long double t_lo = (long double)ev[idx].abs_num / (long double)ev[idx].abs_den;
                    long double t_hi = (end < m)
                        ? ((long double)ev[end].abs_num / (long double)ev[end].abs_den)
                        : (t_lo * 1.25L + 1.0L);
                    if (t_hi > t_lo && cur_cr < local_best_cr) {
                        local_best_cr = cur_cr;
                        local_lo = t_lo;
                        local_hi = t_hi;
                    }
                    idx = end;
                }
                if (local_best_cr < best_cr) {
                    long double t_mid = 0.5L * (local_lo + local_hi);
                    long double st = neg_ray ? -t_mid : t_mid;
                    long double fx = (long double)q0.x + st * (long double)d.x;
                    long double fy = (long double)q0.y + st * (long double)d.y;
                    if (std::isfinite(fx) && std::isfinite(fy) &&
                        std::fabsl(fx) < (long double)MAX_COORD * 0.9L &&
                        std::fabsl(fy) < (long double)MAX_COORD * 0.9L) {
                        Point cand{(i64)std::llround(fx), (i64)std::llround(fy)};
                        pts[n0] = cand;
                        i64 ecr = eval_full(pts);
                        if (ecr >= 0 && ecr < best_cr) {
                            best_cr = ecr;
                            best_q = cand;
                        }
                    }
                }
            };
            scan(pos_ev, false);
            scan(neg_ev, true);
        }
    }

    pts[n0] = best_q;
    i64 final_cr = eval_full(pts);
    if (final_cr != best_cr || final_cr < 0) {
        std::cerr << "ins1 failed to find valid point!\n";
        return 2;
    }
    save_points(out_path, pts);
    std::cout << "ins1 n=" << n << " cr=" << final_cr << " -> " << out_path << "\n";
    return 0;
}

static int cmd_proj(int argc, char** argv) {
    if (argc < 6) return 1;
    std::vector<Point> pts;
    if (!load_points(argv[2], pts)) return 1;
    std::string prefix = argv[3];
    int num_out = std::stoi(argv[4]);
    uint64_t seed = std::stoull(argv[5]);
    int n = (int)pts.size();

    i64 orig_cr = eval_full(pts);
    if (orig_cr < 0) return 2;

    double cx = 0, cy = 0;
    for (const auto& p : pts) { cx += (double)p.x; cy += (double)p.y; }
    cx /= n; cy /= n;

    // 1) Projective-cut check across 72 angles x 9 cut fractions
    i64 best_cut_cr = orig_cr;
    std::vector<Point> best_cut_pts;
    for (int ai = 0; ai < 72; ++ai) {
        double th = (double)ai * std::numbers::pi / 72.0;
        double ct = std::cos(th), st = std::sin(th);
        std::vector<double> rx(n), ry(n);
        double min_rx = 1e100, max_rx = -1e100;
        for (int i = 0; i < n; ++i) {
            double dx = (double)pts[i].x - cx;
            double dy = (double)pts[i].y - cy;
            rx[i] = dx * ct - dy * st;
            ry[i] = dx * st + dy * ct;
            min_rx = std::min(min_rx, rx[i]);
            max_rx = std::max(max_rx, rx[i]);
        }
        double rspan = max_rx - min_rx;
        if (rspan <= 0) continue;
        for (int fi = 1; fi <= 9; ++fi) {
            double cut = min_rx + (0.1 * fi) * rspan;
            std::vector<std::pair<double, double>> raw(n);
            double mx = 0;
            bool ok = true;
            for (int i = 0; i < n; ++i) {
                double den = rx[i] - cut;
                if (std::abs(den) < 1e-6 * rspan) { ok = false; break; }
                raw[i] = {rx[i] / den, ry[i] / den};
                mx = std::max(mx, std::max(std::abs(raw[i].first), std::abs(raw[i].second)));
            }
            if (!ok || mx <= 0) continue;
            double scale = 1e9 / mx;
            std::vector<Point> cand(n);
            for (int i = 0; i < n; ++i) {
                cand[i] = {(i64)std::llround(raw[i].first * scale), (i64)std::llround(raw[i].second * scale)};
            }
            i64 cr = eval_full(cand);
            if (cr >= 0 && cr < best_cut_cr) {
                best_cut_cr = cr;
                best_cut_pts = std::move(cand);
            }
        }
    }
    if (!best_cut_pts.empty()) {
        std::string cut_path = prefix + "_cut.txt";
        save_points(cut_path, best_cut_pts);
        std::cout << "proj_cut IMPROVED n=" << n << " " << orig_cr << " -> " << best_cut_cr
                  << " -> " << cut_path << "\n";
    }

    // 2) Outside-hull projective stretch remappings (preserve crossing number!)
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    int saved = 0;
    for (int attempt = 0; attempt < num_out * 6 && saved < num_out; ++attempt) {
        double th = (2.0 * std::numbers::pi * attempt) / std::max(1, num_out) + (u01(rng) - 0.5) * 0.25;
        double ct = std::cos(th), st = std::sin(th);
        std::vector<double> rx(n), ry(n);
        double min_rx = 1e100, max_rx = -1e100;
        for (int i = 0; i < n; ++i) {
            double dx = (double)pts[i].x - cx;
            double dy = (double)pts[i].y - cy;
            rx[i] = dx * ct - dy * st;
            ry[i] = dx * st + dy * ct;
            min_rx = std::min(min_rx, rx[i]);
            max_rx = std::max(max_rx, rx[i]);
        }
        double rspan = max_rx - min_rx;
        if (rspan <= 0) continue;
        // Place L_inf just outside min_rx (distance 0.03..0.35 of rspan) to stretch that arm strongly
        double eps = rspan * (0.03 + 0.32 * u01(rng));
        std::vector<std::pair<double, double>> raw(n);
        double mx = 0;
        for (int i = 0; i < n; ++i) {
            double den = (rx[i] - min_rx) + eps;
            raw[i] = {rspan / den, ry[i] / den};
            mx = std::max(mx, std::max(std::abs(raw[i].first), std::abs(raw[i].second)));
        }
        if (mx <= 0) continue;
        double scale = 1e9 / mx;
        std::vector<Point> cand(n);
        for (int i = 0; i < n; ++i) {
            cand[i] = {(i64)std::llround(raw[i].first * scale), (i64)std::llround(raw[i].second * scale)};
        }
        i64 cr = eval_full(cand);
        if (cr == orig_cr) {
            std::string p_out = prefix + "_out" + std::to_string(saved) + ".txt";
            save_points(p_out, cand);
            saved++;
        }
    }
    std::cout << "proj_out n=" << n << " orig=" << orig_cr << " saved=" << saved << "\n";
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: rcn_xseed <del1|ins1|proj> ...\n";
        return 1;
    }
    std::string cmd = argv[1];
    if (cmd == "del1") return cmd_del1(argc, argv);
    if (cmd == "ins1") return cmd_ins1(argc, argv);
    if (cmd == "proj") return cmd_proj(argc, argv);
    std::cerr << "Unknown cmd: " << cmd << "\n";
    return 1;
}
