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

// Exact Eisenstein 120-degree integer rotation
static inline Pt rot1(const Pt& p) { return {-p.y, p.x - p.y}; }
static inline Pt rot2(const Pt& p) { return {p.y - p.x, -p.x}; }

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

// Compute convex hull (must have size 3 for these optimal sets)
vector<int> convex_hull_idx(const vector<Pt>& P) {
    int n = P.size();
    vector<int> idx(n);
    for (int i = 0; i < n; ++i) idx[i] = i;
    sort(idx.begin(), idx.end(), [&](int a, int b) {
        return P[a].x < P[b].x || (P[a].x == P[b].x && P[a].y < P[b].y);
    });
    vector<int> lo, hi;
    for (int i : idx) {
        while (lo.size() >= 2 && orient(P[lo[lo.size()-2]], P[lo.back()], P[i]) <= 0) lo.pop_back();
        lo.push_back(i);
    }
    for (int j = n - 1; j >= 0; --j) {
        int i = idx[j];
        while (hi.size() >= 2 && orient(P[hi[hi.size()-2]], P[hi.back()], P[i]) <= 0) hi.pop_back();
        hi.push_back(i);
    }
    lo.pop_back(); hi.pop_back();
    lo.insert(lo.end(), hi.begin(), hi.end());
    return lo;
}

// Extract 3 wings via barycentric coords wrt hull triangle, build 3 C3-symmetric seeds
vector<vector<Pt>> build_c3_seeds(const vector<Pt>& P, i64 M = 100000000000LL) {
    int n = P.size();
    int k = n / 3;
    bool has_center = (n % 3 == 1);
    vector<vector<Pt>> seeds;
    auto hull = convex_hull_idx(P);
    if (hull.size() != 3) return seeds;

    Pt H0 = P[hull[0]], H1 = P[hull[1]], H2 = P[hull[2]];
    double area = (double)orient(H0, H1, H2);
    if (fabs(area) < 1e-9) return seeds;

    // Barycentric coordinates (l0, l1, l2) for each point
    struct BPt { double l0, l1, l2; Pt eisen; };
    vector<BPt> bp(n);
    for (int i = 0; i < n; ++i) {
        double l0 = (double)orient(H1, H2, P[i]) / area;
        double l1 = (double)orient(H2, H0, P[i]) / area;
        double l2 = 1.0 - l0 - l1;
        i64 ex = (i64)llround(M * (l0 - l2));
        i64 ey = (i64)llround(M * (l1 - l2));
        bp[i] = {l0, l1, l2, {ex, ey}};
    }

    // For each wing w in {0, 1, 2}, pick the k points with largest lambda_w
    for (int w = 0; w < 3; ++w) {
        vector<pair<double, int>> ord(n);
        for (int i = 0; i < n; ++i) {
            double val = (w == 0) ? bp[i].l0 : (w == 1 ? bp[i].l1 : bp[i].l2);
            ord[i] = {-val, i};
        }
        sort(ord.begin(), ord.end());
        vector<Pt> S;
        S.reserve(n);
        for (int j = 0; j < k; ++j) {
            Pt p = bp[ord[j].second].eisen;
            // Ensure p != (0,0)
            if (p.x == 0 && p.y == 0) p.x = 1;
            S.push_back(p);
            S.push_back(rot1(p));
            S.push_back(rot2(p));
        }
        if (has_center) S.push_back({0, 0});
        // Check collinearity; if collinear, add tiny jitter to orbits
        mt19937_64 rng(12345 + w * 999);
        vector<int> Ltmp; i64 crtmp;
        for (int tries = 0; tries < 20; ++tries) {
            if (compute_all_L(S, Ltmp, crtmp)) {
                seeds.push_back(S);
                break;
            }
            for (int j = 0; j < k; ++j) {
                Pt p = S[3*j];
                p.x += (i64)(rng() % 2001) - 1000;
                p.y += (i64)(rng() % 2001) - 1000;
                S[3*j] = p; S[3*j+1] = rot1(p); S[3*j+2] = rot2(p);
            }
        }
    }
    return seeds;
}

// Optimize C3-symmetric point set by moving entire orbits {3j, 3j+1, 3j+2} together!
void optimize_c3_orbits(vector<Pt>& P, i64& cr, double seconds, mt19937_64& rng) {
    int n = P.size();
    int k = n / 3;
    vector<int> L;
    if (!compute_all_L(P, L, cr)) return;

    auto t_start = chrono::steady_clock::now();
    double max_rad = 1.0;
    for (auto& p : P) max_rad = max(max_rad, hypot((double)p.x, (double)p.y));

    long long iters = 0;
    while (true) {
        if ((iters & 127) == 0) {
            if (chrono::duration<double>(chrono::steady_clock::now() - t_start).count() >= seconds) break;
        }
        ++iters;
        int j = rng() % k;
        Pt p0 = P[3*j];
        // Log-uniform step size from 1 to max_rad * 0.5
        double log_r = uniform_real_distribution<double>(0.0, log(max_rad * 0.5))(rng);
        double r = exp(log_r);
        double ang = uniform_real_distribution<double>(0.0, 2.0 * M_PI)(rng);
        Pt q0{p0.x + (i64)llround(r * cos(ang)), p0.y + (i64)llround(r * sin(ang))};
        if (q0.x == 0 && q0.y == 0) continue;
        if (abs(q0.x) > 100000000000000LL || abs(q0.y) > 100000000000000LL) continue;
        Pt q1 = rot1(q0), q2 = rot2(q0);

        // Evaluate 3-point orbit move sequentially on a lightweight copy of L?
        // Actually applying 3 moves and reverting if worse is super clean!
        Pt old0 = P[3*j], old1 = P[3*j+1], old2 = P[3*j+2];
        i64 d0 = 0, d1 = 0, d2 = 0;
        if (!eval_move_exact(P, L, 3*j, q0, d0)) continue;
        apply_move(P, L, 3*j, q0);
        if (!eval_move_exact(P, L, 3*j+1, q1, d1)) {
            apply_move(P, L, 3*j, old0);
            continue;
        }
        apply_move(P, L, 3*j+1, q1);
        if (!eval_move_exact(P, L, 3*j+2, q2, d2)) {
            apply_move(P, L, 3*j+1, old1);
            apply_move(P, L, 3*j, old0);
            continue;
        }
        i64 tot_d = d0 + d1 + d2;
        if (tot_d <= 0) {
            apply_move(P, L, 3*j+2, q2);
            cr += tot_d;
        } else {
            apply_move(P, L, 3*j+1, old1);
            apply_move(P, L, 3*j, old0);
        }
    }
}

int main(int argc, char** argv) {
    if (argc < 4) return 1;
    string in_path = argv[1], out_path = argv[2];
    double secs = stod(argv[3]);

    vector<Pt> P0;
    if (!load_pts_file(in_path, P0)) return 1;
    int n = P0.size();
    vector<int> L0; i64 cr0 = 0;
    compute_all_L(P0, L0, cr0);

    auto seeds = build_c3_seeds(P0);
    if (seeds.empty()) {
        cout << "n=" << setw(3) << n << ": no 3-vertex hull" << endl;
        return 0;
    }

    i64 best_c3_cr = 1e18;
    vector<Pt> best_c3_P;
    for (int w = 0; w < (int)seeds.size(); ++w) {
        vector<int> Ltmp; i64 cr_init = 0;
        compute_all_L(seeds[w], Ltmp, cr_init);
        mt19937_64 rng(55555 + n * 101 + w * 997);
        vector<Pt> S = seeds[w];
        i64 cr_opt = cr_init;
        optimize_c3_orbits(S, cr_opt, secs / seeds.size(), rng);
        if (cr_opt < best_c3_cr) {
            best_c3_cr = cr_opt;
            best_c3_P = S;
        }
    }
    cout << "n=" << setw(3) << n << ": cur_best=" << cr0
         << " | best_C3_sym=" << best_c3_cr
         << " (gap=" << (best_c3_cr - cr0 >= 0 ? "+" : "") << (best_c3_cr - cr0) << ")" << flush << endl;
    if (best_c3_cr <= cr0 + 40) {
        save_points(out_path, best_c3_P);
    }
    return 0;
}
