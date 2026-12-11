#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <algorithm>
#include <iomanip>

using namespace std;
using i64 = long long;
using i128 = __int128_t;
struct Pt { i64 x, y; };

static inline i128 orient(const Pt& a, const Pt& b, const Pt& c) {
    return (i128)(b.x - a.x) * (c.y - a.y) - (i128)(b.y - a.y) * (c.x - a.x);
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

// Compute exact cr(P) and exact cr(P \ {k}) for ALL k in O(n^3)!
// Wait: cr(P \ {k}) = 3*C(n-1, 4) - sum_{i<j, i,j != k} L^k_{ij} * R^k_{ij}
// where L^k_{ij} = L_{ij} - [orient(i,j,k) > 0]
void best_deletions(const vector<Pt>& P, i64& cr_full, int& best_k, i64& best_cr_del) {
    int n = P.size();
    vector<int> L(n * n, 0);
    i64 sum_LR = 0;
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            int lcnt = 0;
            for (int m = 0; m < n; ++m) {
                if (m == i || m == j) continue;
                if (orient(P[i], P[j], P[m]) > 0) ++lcnt;
            }
            L[i * n + j] = lcnt;
            L[j * n + i] = (n - 2) - lcnt;
            sum_LR += (i64)lcnt * (n - 2 - lcnt);
        }
    }
    i64 c4 = (i64)n * (n - 1) * (n - 2) * (n - 3) / 24;
    cr_full = 3 * c4 - sum_LR;

    // For each k, compute sum_{i<j, i,j!=k} L^k_{ij} * R^k_{ij}
    // Start from sum_LR, subtract terms involving k, and adjust terms not involving k!
    vector<i64> sum_LR_del(n, sum_LR);
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            int l = L[i * n + j], r = (n - 2) - l;
            i64 term = (i64)l * r;
            sum_LR_del[i] -= term;
            sum_LR_del[j] -= term;
            // If m is on LEFT of (i,j): l_new = l-1, r_new = r -> diff = -r
            // If m is on RIGHT of (i,j): l_new = l, r_new = r-1 -> diff = -l
            for (int m = 0; m < n; ++m) {
                if (m == i || m == j) continue;
                if (orient(P[i], P[j], P[m]) > 0) sum_LR_del[m] -= r;
                else sum_LR_del[m] -= l;
            }
        }
    }
    i64 c4_del = (i64)(n - 1) * (n - 2) * (n - 3) * (n - 4) / 24;
    best_cr_del = 1e18; best_k = -1;
    for (int k = 0; k < n; ++k) {
        i64 cr_k = 3 * c4_del - sum_LR_del[k];
        if (cr_k < best_cr_del) { best_cr_del = cr_k; best_k = k; }
    }
}

int main(int argc, char** argv) {
    if (argc < 4) return 1;
    string path_np1 = argv[1];
    i64 cur_best_n = stoll(argv[2]);
    string out_del = argv[3];

    vector<Pt> P;
    if (!load_pts_file(path_np1, P)) return 1;
    i64 cr_full = 0, best_cr_del = 0; int best_k = -1;
    best_deletions(P, cr_full, best_k, best_cr_del);
    i64 gap = best_cr_del - cur_best_n;
    if (gap <= 30) {
        cout << "HOT SEED! n=" << (P.size() - 1) << " from (n+1)=" << P.size()
             << ": del_cr=" << best_cr_del << " vs cur=" << cur_best_n
             << " (gap=" << (gap >= 0 ? "+" : "") << gap << ")" << endl;
        ofstream out(out_del);
        for (int i = 0; i < (int)P.size(); ++i)
            if (i != best_k) out << P[i].x << "," << P[i].y << "\n";
    }
    return 0;
}
