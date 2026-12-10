#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

using namespace std;

// Check if appending col at right end of C creates any monochromatic 4-AP.
inline bool ok_right(const vector<int8_t>& C, int8_t col) {
    int N = (int)C.size();
    const int8_t* p = C.data();
    int max_d = N / 3;
    for (int d = 1; d <= max_d; ++d) {
        if (p[N - d] == col && p[N - 2 * d] == col && p[N - 3 * d] == col) return false;
    }
    return true;
}

int dfs_right(vector<int8_t>& C, int r, int depth_left, int& nodes_left, vector<int8_t>& best_ext) {
    if (depth_left == 0 || nodes_left <= 0) return 0;
    int best_len = 0;
    for (int c = 0; c < r; ++c) {
        if (nodes_left <= 0) break;
        if (ok_right(C, (int8_t)c)) {
            --nodes_left;
            C.push_back((int8_t)c);
            vector<int8_t> sub;
            int slen = dfs_right(C, r, depth_left - 1, nodes_left, sub);
            C.pop_back();
            if (1 + slen > best_len) {
                best_len = 1 + slen;
                best_ext.clear();
                best_ext.push_back((int8_t)c);
                best_ext.insert(best_ext.end(), sub.begin(), sub.end());
            }
        }
    }
    return best_len;
}

long long full_verify_4(const vector<int8_t>& C) {
    int N = (int)C.size();
    const int8_t* p = C.data();
    long long bad = 0;
    int max_d = (N - 1) / 3;
    for (int d = 1; d <= max_d; ++d) {
        int limit = N - 3 * d;
        for (int a = 0; a < limit; ++a) {
            int8_t c0 = p[a];
            if (p[a + d] == c0 && p[a + 2 * d] == c0 && p[a + 3 * d] == c0) ++bad;
        }
    }
    return bad;
}

int main(int argc, char** argv) {
    string base_path = "/working_dir/c_236368a2a388cc0f/repo/certificates/van-der-waerden/van-der-waerden-6-4-lower-9779.txt";
    string out_path = "out_10_4_pal.txt";
    double time_limit = (argc > 1) ? atof(argv[1]) : 25.0;
    int best_target = (argc > 2) ? atoi(argv[2]) : 48902;

    ifstream f(base_path);
    vector<int8_t> base;
    char ch;
    while (f.get(ch)) {
        if (ch >= '0' && ch <= '9') base.push_back((int8_t)(ch - '0'));
    }
    int B = (int)base.size(); // 9778
    vector<int8_t> base_rev = base;
    reverse(base_rev.begin(), base_rev.end());

    // Build the 10 3-element subsets of Z_5, and for each residue j in 0..4 the 6 color indices containing j
    array<vector<int8_t>, 5> res_colors;
    int cid = 0;
    for (int a = 0; a < 5; ++a)
        for (int b = a + 1; b < 5; ++b)
            for (int c = b + 1; c < 5; ++c) {
                res_colors[a].push_back((int8_t)cid);
                res_colors[b].push_back((int8_t)cid);
                res_colors[c].push_back((int8_t)cid);
                ++cid;
            }

    mt19937_64 rng(20261209);
    auto t0 = chrono::steady_clock::now();

    int best_len = best_target;
    vector<int8_t> best_C;
    int trials = 0;

    vector<int8_t> C(5 * B);
    while (true) {
        double elapsed = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        if (elapsed >= time_limit) break;
        ++trials;

        // Randomize per-residue bijection of the 6 colors + optional reversal + optional cyclic shift of base!
        array<array<int8_t, 6>, 5> perm;
        array<int, 5> rev_flag;
        for (int j = 0; j < 5; ++j) {
            vector<int8_t> p = res_colors[j];
            shuffle(p.begin(), p.end(), rng);
            for (int i = 0; i < 6; ++i) perm[j][i] = p[i];
            rev_flag[j] = rng() & 1;
        }

        C.resize(5 * B);
        for (int j = 0; j < 5; ++j) {
            const auto& src = rev_flag[j] ? base_rev : base;
            const auto& pj = perm[j];
            for (int q = 0; q < B; ++q) {
                C[5 * q + j] = pj[src[q]];
            }
        }

        // Fast right DFS (depth up to 16, node cap 200)
        int nodes_r = 200;
        vector<int8_t> ext_r;
        int lr = dfs_right(C, 10, 16, nodes_r, ext_r);
        for (int8_t c : ext_r) C.push_back(c);

        // Reverse and do left DFS
        reverse(C.begin(), C.end());
        int nodes_l = 200;
        vector<int8_t> ext_l;
        int ll = dfs_right(C, 10, 16, nodes_l, ext_l);
        for (int8_t c : ext_l) C.push_back(c);

        int tot = (int)C.size();
        if (tot > best_len) {
            // Try deeper DFS on both sides!
            int nodes_l2 = 2000;
            vector<int8_t> ext_l2;
            int ll2 = dfs_right(C, 10, 20, nodes_l2, ext_l2);
            for (int8_t c : ext_l2) C.push_back(c);

            reverse(C.begin(), C.end());
            int nodes_r2 = 2000;
            vector<int8_t> ext_r2;
            int lr2 = dfs_right(C, 10, 20, nodes_r2, ext_r2);
            for (int8_t c : ext_r2) C.push_back(c);

            tot = (int)C.size();
            best_len = tot;
            best_C = C;
            printf("  [%.2fs trial=%d] NEW BEST W(10,4): N=%d (bound >= %d, +%d over 48903) [R=%d, L=%d]\n",
                   elapsed, trials, best_len, best_len + 1, best_len - 48902, lr + lr2, ll + ll2);
            fflush(stdout);
        }
    }

    printf("Done %d trials: best N=%d (bound >= %d)\n", trials, best_len, best_len + 1);
    if (!best_C.empty()) {
        long long bad = full_verify_4(best_C);
        printf("full_verify_4 bad=%lld\n", bad);
        if (bad == 0) {
            ofstream out(out_path);
            for (int8_t c : best_C) out.put((char)('0' + c));
            out.put('\n');
        }
    }
    return 0;
}
