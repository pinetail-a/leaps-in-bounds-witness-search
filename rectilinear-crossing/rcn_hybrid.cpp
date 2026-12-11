#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <array>
#include <algorithm>
#include <random>
#include <cmath>
#include <cstring>
#include <chrono>
#include <iomanip>
#include <omp.h>

using namespace std;

using i64 = long long;
using i128 = __int128_t;
using ld = long double;

struct Pt { i64 x, y; };

static inline i128 orient(const Pt& a, const Pt& b, const Pt& c) {
    return (i128)(b.x - a.x) * (c.y - a.y) - (i128)(b.y - a.y) * (c.x - a.x);
}

bool compute_all_L(const vector<Pt>& P, vector<int>& L, i64& cr_out) {
    int n = P.size();
    L.assign(n * n, 0);
    i64 sum_LR = 0;
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            if (P[i].x == P[j].x && P[i].y == P[j].y) return false;
            int lcnt = 0;
            for (int m = 0; m < n; ++m) {
                if (m == i || m == j) continue;
                i128 o = orient(P[i], P[j], P[m]);
                if (o == 0) return false;
                if (o > 0) ++lcnt;
            }
            L[i * n + j] = lcnt;
            L[j * n + i] = (n - 2) - lcnt;
            sum_LR += (i64)lcnt * (n - 2 - lcnt);
        }
    }
    i64 c4 = (i64)n * (n - 1) * (n - 2) * (n - 3) / 24;
    cr_out = 3 * c4 - sum_LR;
    return true;
}

bool eval_move_exact(const vector<Pt>& P, const vector<int>& L, int k, const Pt& q, i64& delta_out) {
    int n = P.size();
    Pt pk = P[k];
    int new_Lk[128] = {0};
    i64 sum_LR_diff = 0;
    for (int i = 0; i < n; ++i) {
        if (i == k) continue;
        if (P[i].x == q.x && P[i].y == q.y) return false;
        for (int j = i + 1; j < n; ++j) {
            if (j == k) continue;
            i128 oq = orient(P[i], P[j], q);
            if (oq == 0) return false;
            if (oq > 0) new_Lk[i]++;
            else new_Lk[j]++;
            i128 op = orient(P[i], P[j], pk);
            bool p_left = (op > 0), q_left = (oq > 0);
            if (p_left != q_left) {
                int l_old = L[i * n + j], r_old = (n - 2) - l_old;
                int l_new = q_left ? (l_old + 1) : (l_old - 1), r_new = (n - 2) - l_new;
                sum_LR_diff += (i64)l_new * r_new - (i64)l_old * r_old;
            }
        }
    }
    for (int i = 0; i < n; ++i) {
        if (i == k) continue;
        int l_old = L[k * n + i], r_old = (n - 2) - l_old;
        int l_new = new_Lk[i], r_new = (n - 2) - l_new;
        sum_LR_diff += (i64)l_new * r_new - (i64)l_old * r_old;
    }
    delta_out = -sum_LR_diff;
    return true;
}

void apply_move(vector<Pt>& P, vector<int>& L, int k, const Pt& q) {
    int n = P.size();
    Pt pk = P[k];
    int new_Lk[128] = {0};
    for (int i = 0; i < n; ++i) {
        if (i == k) continue;
        for (int j = i + 1; j < n; ++j) {
            if (j == k) continue;
            i128 oq = orient(P[i], P[j], q);
            if (oq > 0) new_Lk[i]++;
            else new_Lk[j]++;
            i128 op = orient(P[i], P[j], pk);
            if ((op > 0) != (oq > 0)) {
                int l_new = (oq > 0) ? (L[i * n + j] + 1) : (L[i * n + j] - 1);
                L[i * n + j] = l_new;
                L[j * n + i] = (n - 2) - l_new;
            }
        }
    }
    for (int i = 0; i < n; ++i) {
        if (i == k) continue;
        L[k * n + i] = new_Lk[i];
        L[i * n + k] = (n - 2) - new_Lk[i];
    }
    P[k] = q;
}

struct Event {
    ld t;
    int delta;
    bool operator<(const Event& o) const { return t < o.t; }
};

bool load_pts_file(const string& path, vector<Pt>& P) {
    ifstream in(path);
    if (!in) return false;
    P.clear();
    string line;
    bool is_yml = (path.size() >= 4 && path.substr(path.size() - 4) == ".yml");
    bool in_data = !is_yml;
    while (getline(in, line)) {
        if (is_yml) {
            if (line.find("data: |") != string::npos) { in_data = true; continue; }
            if (in_data && !line.empty() && line[0] != ' ' && line[0] != '\t') { in_data = false; continue; }
        }
        if (in_data) {
            stringstream ss(line);
            string tok;
            while (ss >> tok) {
                auto comma = tok.find(',');
                if (comma != string::npos)
                    P.push_back({stoll(tok.substr(0, comma)), stoll(tok.substr(comma + 1))});
            }
        }
    }
    return !P.empty();
}

void save_points(const string& path, const vector<Pt>& P) {
    ofstream out(path);
    for (auto& p : P) out << p.x << "," << p.y << "\n";
}

i64 max_abs_coord(const vector<Pt>& P) {
    i64 mx = 0;
    for (auto& p : P) mx = max(mx, max(abs(p.x), abs(p.y)));
    return mx;
}

// Find m nearest neighbors of P[k]
vector<int> nearest_neighbors(const vector<Pt>& P, int k, int m) {
    int n = P.size();
    vector<pair<ld, int>> d;
    d.reserve(n - 1);
    for (int i = 0; i < n; ++i) {
        if (i == k) continue;
        ld dx = (ld)(P[i].x - P[k].x), dy = (ld)(P[i].y - P[k].y);
        d.push_back({dx * dx + dy * dy, i});
    }
    int take = min(m, (int)d.size());
    nth_element(d.begin(), d.begin() + take, d.end());
    sort(d.begin(), d.begin() + take);
    vector<int> res;
    res.reserve(take);
    for (int i = 0; i < take; ++i) res.push_back(d[i].second);
    return res;
}

// Filament-guided long-double Ray Sweep with SA / uphill kick support
bool filament_ray_sweep(vector<Pt>& P, vector<int>& L, i64& cr, int k,
                        double T, int force_kick_max,
                        mt19937_64& rng, vector<Event>& ev_pos, vector<Event>& ev_neg, vector<i128>& s_val) {
    int n = P.size();
    Pt pk = P[k];
    i64 dx = 0, dy = 0;
    int mode = rng() % 20;
    if (mode < 8) {
        // 40%: Filament direction along nearest neighbor (with tiny angular jitter)
        auto nn = nearest_neighbors(P, k, 6);
        int j = nn[rng() % nn.size()];
        ld vx = (ld)(P[j].x - pk.x), vy = (ld)(P[j].y - pk.y);
        ld ang = atan2(vy, vx) + uniform_real_distribution<ld>(-0.15L, 0.15L)(rng);
        dx = (i64)llround(cos(ang) * 1e9L);
        dy = (i64)llround(sin(ang) * 1e9L);
    } else if (mode < 12) {
        // 20%: Perpendicular to nearest neighbor (cutting across filament)
        auto nn = nearest_neighbors(P, k, 5);
        int j = nn[rng() % nn.size()];
        ld vx = (ld)(P[j].x - pk.x), vy = (ld)(P[j].y - pk.y);
        ld ang = atan2(vy, vx) + M_PI_2 + uniform_real_distribution<ld>(-0.15L, 0.15L)(rng);
        dx = (i64)llround(cos(ang) * 1e9L);
        dy = (i64)llround(sin(ang) * 1e9L);
    } else if (mode < 17) {
        // 25%: Uniform random angle
        ld ang = uniform_real_distribution<ld>(0.0L, M_PI)(rng);
        dx = (i64)llround(cos(ang) * 1e9L);
        dy = (i64)llround(sin(ang) * 1e9L);
    } else {
        // 15%: Parallel to a random edge (P[a] -> P[b])
        int a = rng() % n, b = rng() % n; if (a == b) b = (b + 1) % n;
        ld vx = (ld)(P[b].x - P[a].x), vy = (ld)(P[b].y - P[a].y);
        ld len = hypot(vx, vy);
        if (len < 1.0L) return false;
        dx = (i64)llround((vx / len) * 1e9L);
        dy = (i64)llround((vy / len) * 1e9L);
    }
    if (dx == 0 && dy == 0) return false;

    for (int i = 0; i < n; ++i) {
        if (i == k) continue;
        s_val[i] = (i128)(P[i].x - pk.x) * dy - (i128)(P[i].y - pk.y) * dx;
        if (s_val[i] == 0) return false;
    }

    ev_pos.clear(); ev_neg.clear();
    for (int i = 0; i < n; ++i) {
        if (i == k) continue;
        bool si_pos = (s_val[i] > 0);
        for (int j = i + 1; j < n; ++j) {
            if (j == k) continue;
            i128 b = s_val[j] - s_val[i];
            if (b == 0) continue;
            i128 a = orient(P[i], P[j], pk);
            ld t = -(ld)a / (ld)b;
            int l_ij = L[i * n + j];
            int l_Q = (a > 0) ? (l_ij - 1) : l_ij;
            int r_Q = (n - 3) - l_Q;
            int delta = l_Q - r_Q;
            if (si_pos != (s_val[j] > 0)) delta = -delta;
            if (b < 0) delta = -delta;
            if (t > 0) ev_pos.push_back({t, delta});
            else ev_neg.push_back({-t, -delta});
        }
    }
    sort(ev_pos.begin(), ev_pos.end());
    sort(ev_neg.begin(), ev_neg.end());

    int best_d = 1;
    ld best_t = 0.0L;
    ld d0_t = 0.0L; int d0_cnt = 0;
    ld d1_t = 0.0L; int d1_cnt = 0;
    ld d2_t = 0.0L; int d2_cnt = 0;
    ld kick_t = 0.0L; int kick_cnt = 0;

    auto scan_ray = [&](const vector<Event>& ev, ld sign) {
        int cur = 0, sz = ev.size();
        for (int i = 0; i < sz; ++i) {
            cur += ev[i].delta;
            if (i + 1 < sz && ev[i + 1].t - ev[i].t < 1e-16L * max(1.0L, ev[i].t)) continue;
            ld t_lo = ev[i].t;
            ld t_hi = (i + 1 < sz) ? ev[i + 1].t : (ev[i].t * 1.15L + 1e-3L);
            ld t_mid = 0.5L * (t_lo + t_hi);
            ld nx = (ld)pk.x + sign * t_mid * (ld)dx;
            ld ny = (ld)pk.y + sign * t_mid * (ld)dy;
            if (fabsl(nx) > 1e15L || fabsl(ny) > 1e15L) break;

            if (cur < best_d) {
                best_d = cur; best_t = sign * t_mid;
            } else if (force_kick_max > 0 && cur > 0 && cur <= force_kick_max) {
                ++kick_cnt; if (rng() % kick_cnt == 0) kick_t = sign * t_mid;
            } else if (cur == 0) {
                ++d0_cnt; if (rng() % d0_cnt == 0) d0_t = sign * t_mid;
            } else if (T > 0.0 && cur == 1) {
                ++d1_cnt; if (rng() % d1_cnt == 0) d1_t = sign * t_mid;
            } else if (T > 0.0 && cur == 2) {
                ++d2_cnt; if (rng() % d2_cnt == 0) d2_t = sign * t_mid;
            }
        }
    };
    scan_ray(ev_pos, 1.0L);
    scan_ray(ev_neg, -1.0L);

    ld chosen_t = 0.0L;
    int expected_d = 999;
    if (best_d < 0) {
        chosen_t = best_t; expected_d = best_d;
    } else if (force_kick_max > 0 && kick_cnt > 0) {
        chosen_t = kick_t; expected_d = force_kick_max;
    } else if (d0_cnt > 0 && (rng() % 3 == 0)) {
        chosen_t = d0_t; expected_d = 0;
    } else if (T > 0.0 && d1_cnt > 0 && uniform_real_distribution<double>(0.0, 1.0)(rng) < exp(-1.0 / T) * 0.25) {
        chosen_t = d1_t; expected_d = 1;
    } else if (T > 0.0 && d2_cnt > 0 && uniform_real_distribution<double>(0.0, 1.0)(rng) < exp(-2.0 / T) * 0.15) {
        chosen_t = d2_t; expected_d = 2;
    }
    if (expected_d == 999) return false;

    ld fx = (ld)pk.x + chosen_t * (ld)dx;
    ld fy = (ld)pk.y + chosen_t * (ld)dy;
    Pt cands[5] = {
        {(i64)llround(fx), (i64)llround(fy)},
        {(i64)floor(fx),   (i64)floor(fy)},
        {(i64)ceil(fx),    (i64)floor(fy)},
        {(i64)floor(fx),   (i64)ceil(fy)},
        {(i64)ceil(fx),    (i64)ceil(fy)}
    };
    int ntry = (expected_d < 0) ? 5 : 1;
    for (int c = 0; c < ntry; ++c) {
        Pt q = cands[c];
        if (abs(q.x) > 1000000000000000LL || abs(q.y) > 1000000000000000LL) continue;
        i64 exact_delta = 0;
        if (eval_move_exact(P, L, k, q, exact_delta)) {
            if (exact_delta <= expected_d) {
                apply_move(P, L, k, q);
                cr += exact_delta;
                return true;
            }
        }
    }
    return false;
}

// Weapon 2: Close-pair simultaneous rotation / coupled shift (pure 2-point move!)
bool try_pair_rotation(vector<Pt>& P, vector<int>& L, i64& cr, int a, int b, mt19937_64& rng) {
    Pt pa = P[a], pb = P[b];
    ld mx = 0.5L * ((ld)pa.x + (ld)pb.x);
    ld my = 0.5L * ((ld)pa.y + (ld)pb.y);
    ld vx = (ld)pa.x - mx, vy = (ld)pa.y - my;
    ld ang = uniform_real_distribution<ld>(0.15L, M_PI - 0.15L)(rng);
    ld scale = exp(uniform_real_distribution<ld>(-0.4L, 0.4L)(rng));
    ld ca = cos(ang) * scale, sa = sin(ang) * scale;
    Pt qa{(i64)llround(mx + vx * ca - vy * sa), (i64)llround(my + vx * sa + vy * ca)};
    Pt qb{(i64)llround(mx - vx * ca + vy * sa), (i64)llround(my - vx * sa - vy * ca)};
    if (abs(qa.x) > 1000000000000000LL || abs(qa.y) > 1000000000000000LL) return false;
    if (abs(qb.x) > 1000000000000000LL || abs(qb.y) > 1000000000000000LL) return false;

    i64 da = 0, db = 0;
    if (!eval_move_exact(P, L, a, qa, da)) return false;
    apply_move(P, L, a, qa);
    if (!eval_move_exact(P, L, b, qb, db)) {
        apply_move(P, L, a, pa);
        return false;
    }
    if (da + db < 0) {
        apply_move(P, L, b, qb);
        cr += (da + db);
        return true;
    } else {
        apply_move(P, L, a, pa);
        return false;
    }
}

bool projective_remap(const vector<Pt>& P_in, vector<Pt>& P_out, mt19937_64& rng) {
    int n = P_in.size();
    ld cx = 0, cy = 0;
    for (auto& p : P_in) { cx += p.x; cy += p.y; }
    cx /= n; cy /= n;
    ld rad = 1.0L;
    for (auto& p : P_in) rad = max(rad, hypot((ld)p.x - cx, (ld)p.y - cy));

    ld ang = uniform_real_distribution<ld>(0.0L, 2.0L * M_PI)(rng);
    ld ux = cos(ang), uy = sin(ang);
    ld max_proj = -1e18L;
    for (auto& p : P_in) {
        ld pr = (((ld)p.x - cx) * ux + ((ld)p.y - cy) * uy) / rad;
        if (pr > max_proj) max_proj = pr;
    }
    ld eps = exp(uniform_real_distribution<ld>(log(0.015L), log(0.5L))(rng));
    ld D = max_proj + eps;

    vector<pair<ld, ld>> tmp(n);
    ld mxx = 0;
    for (int i = 0; i < n; ++i) {
        ld X = ((ld)P_in[i].x - cx) / rad;
        ld Y = ((ld)P_in[i].y - cy) / rad;
        ld denom = D - (ux * X + uy * Y);
        if (denom <= 1e-12L) return false;
        ld nx = X / denom, ny = Y / denom;
        tmp[i] = {nx, ny};
        mxx = max(mxx, max(fabsl(nx), fabsl(ny)));
    }
    ld sc = 1e13L / max(1e-12L, mxx);
    P_out.resize(n);
    for (int i = 0; i < n; ++i)
        P_out[i] = {(i64)llround(tmp[i].first * sc), (i64)llround(tmp[i].second * sc)};
    return true;
}

int main(int argc, char** argv) {
    if (argc < 4) return 1;
    string in_path = argv[1], out_path = argv[2];
    double seconds = stod(argv[3]);

    vector<Pt> P0;
    if (!load_pts_file(in_path, P0)) return 1;
    int n = P0.size();
    vector<int> L0; i64 cr0 = 0;
    if (!compute_all_L(P0, L0, cr0)) return 1;

    i64 mx = max_abs_coord(P0);
    i64 scale = 1;
    while (mx * scale * 2 <= 100000000000000LL && scale < 1024) scale *= 2;
    for (auto& p : P0) { p.x *= scale; p.y *= scale; }

    i64 global_best_cr = cr0;
    vector<Pt> global_best_P = P0;
    auto t_start = chrono::steady_clock::now();

    #pragma omp parallel num_threads(2)
    {
        int tid = omp_get_thread_num();
        mt19937_64 rng(88888888ULL + tid * 7654321ULL + n * 4099ULL);
        vector<Event> ev_pos, ev_neg;
        ev_pos.reserve(n * n / 2);
        ev_neg.reserve(n * n / 2);
        vector<i128> s_val(n);

        if (tid == 0) {
            // Thread 0: Filament-Guided long-double Ray-Sweep SA + Close-Pair Rotations
            vector<Pt> P = P0; vector<int> L = L0; i64 cr = cr0;
            while (true) {
                double el = chrono::duration<double>(chrono::steady_clock::now() - t_start).count();
                if (el >= seconds) break;
                double cycle_pos = fmod(el, 4.0) / 4.0;
                double T = (cycle_pos < 0.6) ? (1.8 * pow(0.06, cycle_pos / 0.6)) : 0.0;
                if (cr > global_best_cr + 10 || (T == 0.0 && cr > global_best_cr + 4)) {
                    #pragma omp critical
                    { P = global_best_P; compute_all_L(P, L, cr); }
                }
                for (int step = 0; step < 32; ++step) {
                    int k = rng() % n;
                    if (step % 8 == 0) {
                        // Try a pure 2-point close-pair rotation!
                        auto nn = nearest_neighbors(P, k, 3);
                        int b = nn[rng() % nn.size()];
                        if (try_pair_rotation(P, L, cr, k, b, rng)) {
                            if (cr < global_best_cr) {
                                #pragma omp critical
                                {
                                    if (cr < global_best_cr) {
                                        global_best_cr = cr; global_best_P = P;
                                        save_points(out_path, global_best_P);
                                    }
                                }
                            }
                        }
                    }
                    filament_ray_sweep(P, L, cr, k, T, 0, rng, ev_pos, ev_neg, s_val);
                    if (cr < global_best_cr) {
                        #pragma omp critical
                        {
                            if (cr < global_best_cr) {
                                global_best_cr = cr; global_best_P = P;
                                save_points(out_path, global_best_P);
                            }
                        }
                    }
                }
            }
        } else {
            // Thread 1: Projective Remapping + 2-3 Point Cluster Ruin-and-Recreate via Filament Ray Sweep
            while (chrono::duration<double>(chrono::steady_clock::now() - t_start).count() < seconds) {
                vector<Pt> P;
                #pragma omp critical
                { P = global_best_P; }

                // 50% projective stretch first, 50% direct cluster ruin-and-recreate
                if (rng() & 1) {
                    vector<Pt> P_proj;
                    if (projective_remap(P, P_proj, rng)) {
                        vector<int> Ltmp; i64 crtmp = 0;
                        if (compute_all_L(P_proj, Ltmp, crtmp) && crtmp <= global_best_cr + 4) {
                            P = move(P_proj);
                        }
                    }
                }
                vector<int> L; i64 cr = 0;
                if (!compute_all_L(P, L, cr)) continue;

                // Perform 6 rounds of 2-point Kick-and-Sweep Ejection Chains on this projective frame
                for (int rr = 0; rr < 6; ++rr) {
                    if (chrono::duration<double>(chrono::steady_clock::now() - t_start).count() >= seconds) break;
                    vector<Pt> P_save = P; vector<int> L_save = L; i64 cr_save = cr;

                    int k1 = rng() % n;
                    auto nn = nearest_neighbors(P, k1, 8);
                    // Kick k1 (and 50% of time also its nearest neighbor) uphill by +1..+8
                    filament_ray_sweep(P, L, cr, k1, 0.0, 2 + (rng() % 7), rng, ev_pos, ev_neg, s_val);
                    if (rng() & 1) {
                        filament_ray_sweep(P, L, cr, nn[0], 0.0, 2 + (rng() % 5), rng, ev_pos, ev_neg, s_val);
                    }

                    // Greedy Filament Ray-Sweep polish on cluster
                    for (int s = 0; s < 45; ++s) {
                        int tgt = (s % 4 == 0) ? k1 : nn[rng() % nn.size()];
                        filament_ray_sweep(P, L, cr, tgt, 0.0, 0, rng, ev_pos, ev_neg, s_val);
                        if (cr < cr_save) break;
                    }
                    if (cr < cr_save) {
                        // Deep polish!
                        for (int s = 0; s < 80; ++s)
                            filament_ray_sweep(P, L, cr, rng() % n, 0.0, 0, rng, ev_pos, ev_neg, s_val);
                        if (cr < global_best_cr) {
                            #pragma omp critical
                            {
                                if (cr < global_best_cr) {
                                    global_best_cr = cr; global_best_P = P;
                                    save_points(out_path, global_best_P);
                                }
                            }
                        }
                    } else {
                        P = move(P_save); L = move(L_save); cr = cr_save;
                    }
                }
            }
        }
    }

    if (global_best_cr < cr0) {
        vector<int> Lchk; i64 crchk = 0;
        bool ok = compute_all_L(global_best_P, Lchk, crchk);
        cout << "n=" << setw(3) << n << ": " << cr0 << " -> " << crchk
             << " (GAIN=" << (cr0 - crchk) << ", verified=" << ok << ")" << flush << endl;
    } else {
        cout << "n=" << setw(3) << n << ": " << cr0 << " (no change)" << flush << endl;
    }
    return 0;
}
