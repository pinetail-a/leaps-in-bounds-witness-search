#include <bits/stdc++.h>
using namespace std;

// Fast incremental-cost Simulated Annealing for ternary covering codes K_3(n, R) <= K
// Supports n <= 12 (3^12 = 531,441)

int N, R, K, V;
int pow3[16];
vector<int> cov;
vector<int> uncov_list, uncov_pos;
int num_uncov = 0;

// Precomputed ball offsets around 0? In GF(3)^n, addition mod 3 isn't plain integer addition.
// Instead, recursively enumerate all words at distance <= R from a word c[]!
inline void add_uncov(int idx) {
    uncov_pos[idx] = num_uncov;
    uncov_list[num_uncov++] = idx;
}

inline void rem_uncov(int idx) {
    int p = uncov_pos[idx];
    int last = uncov_list[--num_uncov];
    uncov_list[p] = last;
    uncov_pos[last] = p;
    uncov_pos[idx] = -1;
}

inline void touch_inc(int idx) {
    if (cov[idx]++ == 0) rem_uncov(idx);
}

inline void touch_dec(int idx) {
    if (--cov[idx] == 0) add_uncov(idx);
}

// Recursively enumerate all words at distance <= rem_r from base (encoded by c[])
void dfs_inc(const uint8_t *c, int pos, int rem_r, int idx) {
    touch_inc(idx);
    if (rem_r == 0) return;
    for (int i = pos; i < N; i++) {
        int base_i = idx - c[i] * pow3[i];
        int d1 = (c[i] == 0) ? 1 : 0;
        int d2 = (c[i] == 2) ? 1 : 2;
        dfs_inc(c, i + 1, rem_r - 1, base_i + d1 * pow3[i]);
        dfs_inc(c, i + 1, rem_r - 1, base_i + d2 * pow3[i]);
    }
}

void dfs_dec(const uint8_t *c, int pos, int rem_r, int idx) {
    touch_dec(idx);
    if (rem_r == 0) return;
    for (int i = pos; i < N; i++) {
        int base_i = idx - c[i] * pow3[i];
        int d1 = (c[i] == 0) ? 1 : 0;
        int d2 = (c[i] == 2) ? 1 : 2;
        dfs_dec(c, i + 1, rem_r - 1, base_i + d1 * pow3[i]);
        dfs_dec(c, i + 1, rem_r - 1, base_i + d2 * pow3[i]);
    }
}

// Fast 1-coordinate change: c[coord] changes from old_v to new_v.
// Only words x with x[coord] == old_v at distance EXACTLY R from c_old leave the ball,
// and only words x with x[coord] == new_v at distance EXACTLY R from c_new enter the ball!
// Wait: let's check!
// Let d' = dist(x, c) on coordinates != coord.
// If x[coord] == old_v: dist_old = d', dist_new = d' + 1. Leaves iff d' == R!
// If x[coord] == new_v: dist_old = d' + 1, dist_new = d'. Enters iff d' == R!
// If x[coord] == third: dist_old = d' + 1, dist_new = d' + 1. No change!
// That's SO CLEAN and EXACT!
void dfs_exact_flip(const uint8_t *c, int coord, int skip_i, int rem_r, int idx_old, int idx_new) {
    if (rem_r == 0) {
        touch_dec(idx_old);
        touch_inc(idx_new);
        return;
    }
    for (int i = skip_i; i < N; i++) {
        if (i == coord) continue;
        // Remaining coords available (excluding coord):
        int avail = (N - 1 - i) - (coord > i ? 1 : 0);
        if (avail + 1 < rem_r) break;
        int p = pow3[i];
        int ci = c[i];
        int d1 = (ci == 0) ? 1 : 0;
        int d2 = (ci == 2) ? 1 : 2;
        int diff1 = (d1 - ci) * p;
        int diff2 = (d2 - ci) * p;
        dfs_exact_flip(c, coord, i + 1, rem_r - 1, idx_old + diff1, idx_new + diff1);
        dfs_exact_flip(c, coord, i + 1, rem_r - 1, idx_old + diff2, idx_new + diff2);
    }
}

inline int encode(const uint8_t *c) {
    int idx = 0;
    for (int i = 0; i < N; i++) idx += c[i] * pow3[i];
    return idx;
}

int main(int argc, char **argv) {
    if (argc < 6) {
        cerr << "Usage: " << argv[0] << " n R K time_sec seed [T_init]\n";
        return 1;
    }
    N = atoi(argv[1]);
    R = atoi(argv[2]);
    K = atoi(argv[3]);
    double time_sec = atof(argv[4]);
    uint64_t seed = stoull(argv[5]);
    double T_init = (argc >= 7) ? atof(argv[6]) : 3.0;

    pow3[0] = 1;
    for (int i = 1; i <= N; i++) pow3[i] = pow3[i - 1] * 3;
    V = pow3[N];

    cov.assign(V, 0);
    uncov_list.resize(V);
    uncov_pos.assign(V, -1);
    num_uncov = 0;
    for (int i = 0; i < V; i++) add_uncov(i);

    mt19937_64 rng(seed);
    vector<array<uint8_t, 16>> code(K);
    vector<int> code_idx(K);
    for (int w = 0; w < K; w++) {
        for (int i = 0; i < N; i++) code[w][i] = rng() % 3;
        code_idx[w] = encode(code[w].data());
        dfs_inc(code[w].data(), 0, R, code_idx[w]);
    }

    int best_uncov = num_uncov;
    vector<array<uint8_t, 16>> best_code = code;
    auto t0 = chrono::steady_clock::now();
    uniform_real_distribution<double> u01(0.0, 1.0);

    double T = T_init;
    const double T_min = 0.12;
    long long iters = 0;
    long long no_imp = 0;

    cerr << "Start K3(" << N << "," << R << ") <= " << K << " (V=" << V << ") init_uncov=" << num_uncov << "\n";

    while (num_uncov > 0) {
        if ((iters & 2047) == 0) {
            double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            if (el >= time_sec) break;
        }
        iters++;

        int w, coord, old_v, new_v;
        // 70% guided move: pick random uncovered word, pick a codeword and move 1 differing coord toward it
        // 30% pure random 1-coord flip
        if (rng() % 10 < 7) {
            int u = uncov_list[rng() % num_uncov];
            uint8_t uw[16];
            int tmp = u;
            for (int i = 0; i < N; i++) { uw[i] = tmp % 3; tmp /= 3; }
            // Sample 4 random codewords and pick closest to u
            int best_w = -1, best_d = 999;
            for (int s = 0; s < 4; s++) {
                int cand = rng() % K;
                int dist = 0;
                for (int i = 0; i < N; i++) dist += (code[cand][i] != uw[i]);
                if (dist < best_d) { best_d = dist; best_w = cand; }
            }
            w = best_w;
            int diffs[16], nd = 0;
            for (int i = 0; i < N; i++) if (code[w][i] != uw[i]) diffs[nd++] = i;
            if (nd == 0) continue;
            coord = diffs[rng() % nd];
            old_v = code[w][coord];
            new_v = uw[coord];
        } else {
            w = rng() % K;
            coord = rng() % N;
            old_v = code[w][coord];
            new_v = (old_v + 1 + (rng() & 1)) % 3;
        }

        int old_uncov = num_uncov;
        int old_idx = code_idx[w];
        int new_idx = old_idx + (new_v - old_v) * pow3[coord];
        dfs_exact_flip(code[w].data(), coord, 0, R, old_idx, new_idx);
        int delta = num_uncov - old_uncov;

        if (delta <= 0 || u01(rng) < exp(-delta / T)) {
            code[w][coord] = (uint8_t)new_v;
            code_idx[w] = new_idx;
            if (num_uncov < best_uncov) {
                best_uncov = num_uncov;
                best_code = code;
                no_imp = 0;
                double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                cerr << fixed << setprecision(2) << "[" << el << "s it=" << iters << " T=" << T << "] best_uncov=" << best_uncov << "\n";
                if (best_uncov == 0) break;
            }
        } else {
            // Revert!
            dfs_exact_flip(code[w].data(), coord, 0, R, new_idx, old_idx);
        }

        no_imp++;
        if ((iters & 63) == 0) {
            T *= 0.997;
            if (T < T_min) T = T_min;
        }
        if (no_imp > 150000) {
            T = T_init * 0.7;
            no_imp = 0;
        }
    }

    double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cerr << "Done iters=" << iters << " (" << (long long)(iters / max(0.01, el)) << " it/s) best_uncov=" << best_uncov << "\n";
    if (best_uncov == 0) {
        cout << "SOLVED K3(" << N << "," << R << ") <= " << K << "\n";
        for (int w = 0; w < K; w++) {
            for (int i = 0; i < N; i++) cout << (int)best_code[w][i];
            cout << "\n";
        }
    }
    return 0;
}
