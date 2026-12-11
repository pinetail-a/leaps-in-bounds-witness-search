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
                int l_old = L[i * n + j];
                int r_old = (n - 2) - l_old;
                int l_new = q_left ? (l_old + 1) : (l_old - 1);
                int r_new = (n - 2) - l_new;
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
    double t;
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
                if (comma != string::npos) {
                    P.push_back({stoll(tok.substr(0, comma)), stoll(tok.substr(comma + 1))});
                }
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

// Run a single Ray Sweep for point k.
// If max_accept_delta == 0: accepts strictly improving (< 0) or random plateau (== 0, with prob 1/3).
// If max_accept_delta > 0: accepts a random cell with delta in [1, max_accept_delta] (for uphill kick!), or any < 0 immediately.
bool one_ray_sweep(vector<Pt>& P, vector<int>& L, i64& cr, int k, int max_accept_delta,
                   mt19937_64& rng, vector<Event>& ev_pos, vector<Event>& ev_neg, vector<i128>& s_val) {
    int n = P.size();
    Pt pk = P[k];
    i64 dx, dy;
    int mode = rng() % 10;
    if (mode < 6) {
        double ang = uniform_real_distribution<double>(0.0, M_PI)(rng);
        dx = (i64)llround(cos(ang) * 1e9);
        dy = (i64)llround(sin(ang) * 1e9);
    } else if (mode < 8) {
        int j = rng() % n; if (j == k) j = (j + 1) % n;
        dx = P[j].x - pk.x + (i64)(rng() % 2001) - 1000;
        dy = P[j].y - pk.y + (i64)(rng() % 2001) - 1000;
    } else {
        int a = rng() % n, b = rng() % n; if (a == b) b = (b + 1) % n;
        dx = -(P[b].y - P[a].y);
        dy = (P[b].x - P[a].x);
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
            double t = -(double)a / (double)b;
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
    double best_t = 0.0;
    bool found_improve = false;
    double alt_t = 0.0;
    int alt_seen = 0;

    auto scan_ray = [&](const vector<Event>& ev, double sign) {
        int cur = 0, sz = ev.size();
        for (int i = 0; i < sz; ++i) {
            cur += ev[i].delta;
            if (i + 1 < sz && ev[i + 1].t - ev[i].t < 1e-13 * max(1.0, ev[i].t)) continue;
            double t_lo = ev[i].t;
            double t_hi = (i + 1 < sz) ? ev[i + 1].t : (ev[i].t * 1.15 + 1e-3);
            double t_mid = 0.5 * (t_lo + t_hi);
            double nx = (double)pk.x + sign * t_mid * (double)dx;
            double ny = (double)pk.y + sign * t_mid * (double)dy;
            if (fabs(nx) > 1e15 || fabs(ny) > 1e15) break;

            if (cur < best_d) {
                best_d = cur; best_t = sign * t_mid; found_improve = (cur < 0);
            } else if (!found_improve) {
                if (max_accept_delta == 0 && cur == 0) {
                    ++alt_seen;
                    if (rng() % alt_seen == 0) alt_t = sign * t_mid;
                } else if (max_accept_delta > 0 && cur > 0 && cur <= max_accept_delta) {
                    ++alt_seen;
                    if (rng() % alt_seen == 0) alt_t = sign * t_mid;
                }
            }
        }
    };
    scan_ray(ev_pos, 1.0);
    scan_ray(ev_neg, -1.0);

    double chosen_t = 0.0; bool want_move = false;
    if (found_improve) { chosen_t = best_t; want_move = true; }
    else if (alt_seen > 0 && (max_accept_delta > 0 || (rng() % 3 == 0))) { chosen_t = alt_t; want_move = true; }
    if (!want_move) return false;

    double fx = (double)pk.x + chosen_t * (double)dx;
    double fy = (double)pk.y + chosen_t * (double)dy;
    Pt cands[5] = {
        {(i64)llround(fx), (i64)llround(fy)},
        {(i64)floor(fx),   (i64)floor(fy)},
        {(i64)ceil(fx),    (i64)floor(fy)},
        {(i64)floor(fx),   (i64)ceil(fy)},
        {(i64)ceil(fx),    (i64)ceil(fy)}
    };
    int ntry = found_improve ? 5 : 1;
    for (int c = 0; c < ntry; ++c) {
        Pt q = cands[c];
        if (abs(q.x) > 1000000000000000LL || abs(q.y) > 1000000000000000LL) continue;
        i64 exact_delta = 0;
        if (eval_move_exact(P, L, k, q, exact_delta)) {
            if (exact_delta < 0 || (!found_improve && exact_delta <= max_accept_delta)) {
                apply_move(P, L, k, q);
                cr += exact_delta;
                return true;
            }
        }
    }
    return false;
}

// Method A: Outside-hull projective stretch (preserves order type, magnifies one peripheral cluster)
bool projective_remap(const vector<Pt>& P_in, vector<Pt>& P_out, mt19937_64& rng) {
    int n = P_in.size();
    // Center and normalize to [-1, 1]
    double cx = 0, cy = 0;
    for (auto& p : P_in) { cx += p.x; cy += p.y; }
    cx /= n; cy /= n;
    double rad = 1.0;
    for (auto& p : P_in) rad = max(rad, hypot(p.x - cx, p.y - cy));

    // Pick a random direction (ux, uy) and place line at infinity at distance D > max_proj
    double ang = uniform_real_distribution<double>(0.0, 2.0 * M_PI)(rng);
    double ux = cos(ang), uy = sin(ang);
    double max_proj = -1e18;
    for (auto& p : P_in) {
        double pr = ((p.x - cx) * ux + (p.y - cy) * uy) / rad;
        if (pr > max_proj) max_proj = pr;
    }
    // Line at infinity: ux*X + uy*Y = D, where D = max_proj + eps (eps in [0.02, 0.4])
    double eps = exp(uniform_real_distribution<double>(log(0.02), log(0.5))(rng));
    double D = max_proj + eps;

    vector<pair<double, double>> tmp(n);
    double mxx = 0;
    for (int i = 0; i < n; ++i) {
        double X = (P_in[i].x - cx) / rad;
        double Y = (P_in[i].y - cy) / rad;
        double denom = D - (ux * X + uy * Y);
        if (denom <= 1e-9) return false;
        double nx = X / denom;
        double ny = Y / denom;
        tmp[i] = {nx, ny};
        mxx = max(mxx, max(fabs(nx), fabs(ny)));
    }
    double sc = 1e13 / max(1e-9, mxx);
    P_out.resize(n);
    for (int i = 0; i < n; ++i) {
        P_out[i] = {(i64)llround(tmp[i].first * sc), (i64)llround(tmp[i].second * sc)};
    }
    return true;
}

int main(int argc, char** argv) {
    if (argc < 4) {
        cerr << "Usage: rcn_advanced <in_file> <out_file> <seconds>" << endl;
        return 1;
    }
    string in_path = argv[1], out_path = argv[2];
    double seconds = stod(argv[3]);

    vector<Pt> P0;
    if (!load_pts_file(in_path, P0)) { cerr << "Failed to load " << in_path << endl; return 1; }
    int n = P0.size();
    vector<int> L0; i64 cr0 = 0;
    if (!compute_all_L(P0, L0, cr0)) { cerr << "Collinear init!" << endl; return 1; }

    i64 mx = max_abs_coord(P0);
    i64 scale = 1;
    while (mx * scale * 2 <= 100000000000000LL && scale < 1024) scale *= 2;
    for (auto& p : P0) { p.x *= scale; p.y *= scale; }

    i64 global_best_cr = cr0;
    vector<Pt> global_best_P = P0;
    auto t_start = chrono::steady_clock::now();

    // Thread 0: 2-Point Kick-and-Sweep (Ejection Chain: uphill kick +1..+6 then targeted nearest-neighbor Ray Sweeps)
    // Thread 1: Projective Remapping + Ray Sweep Polish (restarts from projective images of global_best_P)
    #pragma omp parallel num_threads(2)
    {
        int tid = omp_get_thread_num();
        mt19937_64 rng(2026121199ULL + tid * 31415927ULL + n * 1009ULL);
        vector<Event> ev_pos, ev_neg;
        ev_pos.reserve(n * n / 2);
        ev_neg.reserve(n * n / 2);
        vector<i128> s_val(n);

        if (tid == 0) {
            // === METHOD B: 2-Point Kick-and-Sweep Ejection Chains ===
            vector<Pt> P = P0;
            vector<int> L = L0;
            i64 cr = cr0;
            int iter = 0;
            while (chrono::duration<double>(chrono::steady_clock::now() - t_start).count() < seconds) {
                ++iter;
                if (cr > global_best_cr) {
                    #pragma omp critical
                    {
                        if (cr > global_best_cr) {
                            P = global_best_P;
                            compute_all_L(P, L, cr);
                        }
                    }
                }
                // Snapshot before kick
                vector<Pt> P_save = P;
                vector<int> L_save = L;
                i64 cr_save = cr;

                // Step 1: Kick 1 or 2 points uphill by +1..+8
                int k1 = rng() % n;
                int kick_budget = 2 + (rng() % 7); // 2..8
                if (!one_ray_sweep(P, L, cr, k1, kick_budget, rng, ev_pos, ev_neg, s_val)) continue;

                // Find 10 nearest neighbors of P[k1] (and old P_save[k1])
                vector<pair<double, int>> dists;
                dists.reserve(n);
                for (int i = 0; i < n; ++i) {
                    if (i == k1) continue;
                    double d1 = hypot((double)(P[i].x - P[k1].x), (double)(P[i].y - P[k1].y));
                    double d2 = hypot((double)(P[i].x - P_save[k1].x), (double)(P[i].y - P_save[k1].y));
                    dists.push_back({min(d1, d2), i});
                }
                sort(dists.begin(), dists.end());

                // Step 2: Targeted greedy Ray Sweeps on nearest neighbors + k1
                int polish_steps = 36;
                for (int s = 0; s < polish_steps; ++s) {
                    int target = (s % 4 == 0) ? k1 : dists[rng() % min(12, (int)dists.size())].second;
                    one_ray_sweep(P, L, cr, target, 0, rng, ev_pos, ev_neg, s_val);
                    if (cr < cr_save) break;
                }

                // If improved (or tied with different geometry 10% of time), keep; else revert!
                if (cr < cr_save) {
                    // Extra greedy polish when we break into a new basin!
                    for (int s = 0; s < 60; ++s) {
                        one_ray_sweep(P, L, cr, rng() % n, 0, rng, ev_pos, ev_neg, s_val);
                    }
                    #pragma omp critical
                    {
                        if (cr < global_best_cr) {
                            global_best_cr = cr;
                            global_best_P = P;
                            save_points(out_path, global_best_P);
                        }
                    }
                } else if (cr == cr_save && (rng() % 5 == 0)) {
                    // Accept plateau jump to keep drifting
                } else {
                    P = move(P_save);
                    L = move(L_save);
                    cr = cr_save;
                }
            }
        } else {
            // === METHOD A: Projective Remapping + Ray Sweep Polish ===
            int round = 0;
            while (chrono::duration<double>(chrono::steady_clock::now() - t_start).count() < seconds) {
                ++round;
                vector<Pt> base_P;
                #pragma omp critical
                { base_P = global_best_P; }

                vector<Pt> P_proj;
                if (!projective_remap(base_P, P_proj, rng)) continue;
                vector<int> L; i64 cr = 0;
                if (!compute_all_L(P_proj, L, cr)) continue;
                // Only proceed if rounding preserved cr within +4 (clean projective image)
                if (cr > global_best_cr + 4) continue;

                // Polish the projectively stretched set with Ray Sweep!
                for (int s = 0; s < 600; ++s) {
                    if ((s & 63) == 0 && chrono::duration<double>(chrono::steady_clock::now() - t_start).count() >= seconds) break;
                    one_ray_sweep(P_proj, L, cr, rng() % n, 0, rng, ev_pos, ev_neg, s_val);
                    if (cr < global_best_cr) {
                        #pragma omp critical
                        {
                            if (cr < global_best_cr) {
                                global_best_cr = cr;
                                global_best_P = P_proj;
                                save_points(out_path, global_best_P);
                            }
                        }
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
