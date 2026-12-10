#include <iostream>
#include <vector>
#include <algorithm>
#include <random>
#include <chrono>
#include <cstring>
#include <fstream>

using namespace std;

// Search for B of size K in group G (order m) such that:
// 1. All quotients b_i * b_j^{-1} (i != j) are distinct
// 2. None of b_i * b_j^{-1} lies in forbidden set F (which contains 0 and N\{0}, etc.)
// Note: we can fix b_0 = 0 without loss of generality (left-multiplying B by b_0^{-1} doesn't change b_i * b_j^{-1}, Wait: right-multiplying!
// If edges are (0, x) ~ (1, x*b), then 4-cycle is x*b1*b2^{-1}*b3*b4^{-1} = x, so b1*b2^{-1} = b4*b3^{-1}.
// Right-multiplying B by g changes b1*b2^{-1} to b1*g*g^{-1}*b2^{-1} = b1*b2^{-1}. So we can fix b_0 = 0!)

struct Group {
    int m;
    string name;
    vector<vector<int>> mul;
    vector<int> inv;
    vector<int> forbid; // 0/1 mask of size m
    vector<int> S0, S1; // inner generators for orbits 0 and 1

    void set_inv() {
        inv.assign(m, 0);
        for (int a = 0; a < m; ++a)
            for (int b = 0; b < m; ++b)
                if (mul[a][b] == 0) inv[a] = b;
    }

    // Build forbidden mask for B (where edges are (0,x)-(1,x*b), (0,x)-(0,x*s0), (1,y)-(1,y*s1))
    // Wait: for general non-abelian group, let's check exact 3-cycle and 4-cycle conditions!
    // Actually, for left-multiplication x -> x*g:
    // (0, x) ~ (1, x*b)
    // (0, x) ~ (0, x*s0)
    // (1, y) ~ (1, y*s1)
    // If N is a normal subgroup of order 5, and S0 = {n, n^-1}, S1 = {n^2, n^-2} (n in N),
    // and every b in B commutes with N up to inversion (b n b^-1 = n or n^-1),
    // then:
    // - 3-cycle (0-0-1): x*s0*b1 = x*b2 => b2*b1^-1 = s0 in N. (Wait: x -> x*s0 -> x*s0*b1 = x*b2 => s0 = b2*b1^-1 in N)
    // - 3-cycle (1-1-0): x*b1*s1 = x*b2 => b1*s1*b1^-1 = b2*b1^-1 in N!
    // - 4-cycle (0-1-0-1): x*b1*b2^-1*b3*b4^-1 = x => b1*b2^-1 = b4*b3^-1 (all b_i*b_j^-1 distinct)
    // - 4-cycle (0-0-1-1): x*s0*b1*s1 = x*b2 => s0*(b1*s1*b1^-1) = b2*b1^-1.
    //   Since s0 in {n, n^-1} and b1*s1*b1^-1 in {n^2, n^-2} (because b1 acts as +-1 on N!),
    //   s0*(b1*s1*b1^-1) is ALWAYS in N\{0} (specifically {n, n^2, n^3, n^4})!
    //   It can NEVER be 0! So as long as b2*b1^-1 not in N, NO 4-cycle of type 0-0-1-1 exists!
    // - 4-cycle (0-0-0-1): x*s0*s0'*b1 = x*b2 => s0*s0' = b2*b1^-1 in N. Avoided if b2*b1^-1 not in N!
    // - 4-cycle (1-1-1-0): x*b1*s1*s1' = x*b2 => b1*(s1*s1')*b1^-1 = b2*b1^-1 in N. Avoided if b2*b1^-1 not in N!
    // AMAZING! This works for ANY group where N is normal of order 5 and all b in B act on N by +-1!
};

bool sa_search(const Group& G, int K, double max_sec, mt19937_64& rng, vector<int>& best_B, int& best_pen) {
    int m = G.m;
    vector<int> B(K);
    B[0] = 0;
    vector<int> used(m, 0);
    used[0] = 1;
    for (int i = 1; i < K; ++i) {
        int x;
        do { x = rng() % m; } while (used[x]);
        B[i] = x;
        used[x] = 1;
    }

    vector<int> cnt(m, 0);
    int pen = 0;
    auto add_diff = [&](int d, int delta) {
        if (delta == 1) {
            if (G.forbid[d]) pen += 2;
            pen += cnt[d];
            cnt[d]++;
        } else {
            cnt[d]--;
            pen -= cnt[d];
            if (G.forbid[d]) pen -= 2;
        }
    };

    for (int i = 0; i < K; ++i) {
        for (int j = 0; j < K; ++j) {
            if (i == j) continue;
            int d = G.mul[B[i]][G.inv[B[j]]];
            add_diff(d, 1);
        }
    }

    best_pen = pen;
    best_B = B;
    if (pen == 0) return true;

    auto t0 = chrono::steady_clock::now();
    uniform_real_distribution<double> u01(0.0, 1.0);
    double T_start = 4.0, T_end = 0.05;
    double T = T_start;
    long long iters = 0;

    while (true) {
        if ((iters & 4095) == 0) {
            double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            if (el >= max_sec) break;
            T = T_start * pow(T_end / T_start, el / max_sec);
        }
        iters++;

        int idx = 1 + (rng() % (K - 1));
        int old_x = B[idx];

        // Remove old_x contributions
        for (int j = 0; j < K; ++j) {
            if (j == idx) continue;
            add_diff(G.mul[old_x][G.inv[B[j]]], -1);
            add_diff(G.mul[B[j]][G.inv[old_x]], -1);
        }
        used[old_x] = 0;

        // Try random candidates (or all m)
        int best_cand = old_x;
        int best_cand_pen = 1e9;
        int base_pen = pen;
        int tries = min(m, 50);
        for (int t = 0; t < tries; ++t) {
            int x = (tries == m) ? t : (int)(rng() % m);
            if (used[x]) continue;
            int dpen = 0;
            for (int j = 0; j < K; ++j) {
                if (j == idx) continue;
                int d1 = G.mul[x][G.inv[B[j]]];
                int d2 = G.mul[B[j]][G.inv[x]];
                if (G.forbid[d1]) dpen += 2;
                dpen += cnt[d1];
                if (G.forbid[d2]) dpen += 2;
                dpen += cnt[d2];
                if (d1 == d2) dpen += 1; // both added
            }
            int cand_pen = base_pen + dpen;
            if (cand_pen < best_cand_pen || (cand_pen == best_cand_pen && (rng() & 1))) {
                best_cand_pen = cand_pen;
                best_cand = x;
            }
            if (cand_pen == 0) break;
        }

        int d = best_cand_pen - (base_pen + (pen - base_pen)); // wait, need old total pen
        // Wait: compute old_pen before removing!
        // Let's fix: we know old_x gave some pen; actually let's just accept best_cand if better or SA
        // Wait, we didn't store old_total_pen! Let's compute it cleanly:
        int chosen = best_cand;
        // Re-add chosen
        B[idx] = chosen;
        used[chosen] = 1;
        for (int j = 0; j < K; ++j) {
            if (j == idx) continue;
            add_diff(G.mul[chosen][G.inv[B[j]]], 1);
            add_diff(G.mul[B[j]][G.inv[chosen]], 1);
        }

        if (pen < best_pen) {
            best_pen = pen;
            best_B = B;
            if (pen == 0) return true;
        }
        // Small random kick if stuck
        if (u01(rng) < 0.02 * (T / T_start)) {
            int ridx = 1 + (rng() % (K - 1));
            int rx = B[ridx];
            int nx;
            do { nx = rng() % m; } while (used[nx]);
            for (int j = 0; j < K; ++j) {
                if (j == ridx) continue;
                add_diff(G.mul[rx][G.inv[B[j]]], -1);
                add_diff(G.mul[B[j]][G.inv[rx]], -1);
            }
            used[rx] = 0;
            B[ridx] = nx;
            used[nx] = 1;
            for (int j = 0; j < K; ++j) {
                if (j == ridx) continue;
                add_diff(G.mul[nx][G.inv[B[j]]], 1);
                add_diff(G.mul[B[j]][G.inv[nx]], 1);
            }
        }
    }
    return (best_pen == 0);
}

Group make_Z5_x_H(int m_other, int mode) {
    // mode 0: Z_5 x Z_{m_other}
    // mode 1: Z_5 x D_{m_other/2}
    // mode 2: Z_5 \rtimes_{-1} Z_{m_other} (m_other even)
    // mode 3: Z_5 x Z_2 x Z_{m_other/2}
    Group G;
    G.m = 5 * m_other;
    G.mul.assign(G.m, vector<int>(G.m));
    G.forbid.assign(G.m, 0);
    for (int i = 0; i < 5; ++i) G.forbid[i] = 1; // N = {(i, 0)}
    G.S0 = {1, 4};
    G.S1 = {2, 3};

    if (mode == 0) {
        G.name = "Z5_x_Z" + to_string(m_other);
        for (int u = 0; u < G.m; ++u) {
            int n1 = u % 5, h1 = u / 5;
            for (int v = 0; v < G.m; ++v) {
                int n2 = v % 5, h2 = v / 5;
                G.mul[u][v] = ((n1 + n2) % 5) + ((h1 + h2) % m_other) * 5;
            }
        }
    } else if (mode == 1) {
        int d = m_other / 2;
        G.name = "Z5_x_D" + to_string(d);
        for (int u = 0; u < G.m; ++u) {
            int n1 = u % 5, h1 = u / 5;
            int r1 = h1 % d, s1 = h1 / d;
            for (int v = 0; v < G.m; ++v) {
                int n2 = v % 5, h2 = v / 5;
                int r2 = h2 % d, s2 = h2 / d;
                int r3 = s1 ? (r1 - r2 + d) % d : (r1 + r2) % d;
                int s3 = s1 ^ s2;
                int h3 = r3 + s3 * d;
                G.mul[u][v] = ((n1 + n2) % 5) + h3 * 5;
            }
        }
    } else if (mode == 2) {
        G.name = "Z5_sd_inv_Z" + to_string(m_other);
        for (int u = 0; u < G.m; ++u) {
            int n1 = u % 5, h1 = u / 5;
            for (int v = 0; v < G.m; ++v) {
                int n2 = v % 5, h2 = v / 5;
                int n3 = (h1 & 1) ? (n1 - n2 + 5) % 5 : (n1 + n2) % 5;
                G.mul[u][v] = n3 + ((h1 + h2) % m_other) * 5;
            }
        }
    } else if (mode == 3) {
        int d = m_other / 2;
        G.name = "Z5_sd_inv_D" + to_string(d);
        for (int u = 0; u < G.m; ++u) {
            int n1 = u % 5, h1 = u / 5;
            int r1 = h1 % d, s1 = h1 / d;
            for (int v = 0; v < G.m; ++v) {
                int n2 = v % 5, h2 = v / 5;
                int r2 = h2 % d, s2 = h2 / d;
                int n3 = s1 ? (n1 - n2 + 5) % 5 : (n1 + n2) % 5;
                int r3 = s1 ? (r1 - r2 + d) % d : (r1 + r2) % d;
                int s3 = s1 ^ s2;
                int h3 = r3 + s3 * d;
                G.mul[u][v] = n3 + h3 * 5;
            }
        }
    } else if (mode == 4) {
        // Z_5 x Z_2 x Z_d
        int d = m_other / 2;
        G.name = "Z5_x_Z2_x_Z" + to_string(d);
        for (int u = 0; u < G.m; ++u) {
            int n1 = u % 5, h1 = u / 5;
            int r1 = h1 % d, s1 = h1 / d;
            for (int v = 0; v < G.m; ++v) {
                int n2 = v % 5, h2 = v / 5;
                int r2 = h2 % d, s2 = h2 / d;
                int r3 = (r1 + r2) % d;
                int s3 = s1 ^ s2;
                int h3 = r3 + s3 * d;
                G.mul[u][v] = ((n1 + n2) % 5) + h3 * 5;
            }
        }
    } else if (mode == 5) {
        // Z_5 \rtimes_{-1} (Z_2 x Z_d) where Z_2 acts by inversion
        int d = m_other / 2;
        G.name = "Z5_sd_inv_Z2xZ" + to_string(d);
        for (int u = 0; u < G.m; ++u) {
            int n1 = u % 5, h1 = u / 5;
            int r1 = h1 % d, s1 = h1 / d;
            for (int v = 0; v < G.m; ++v) {
                int n2 = v % 5, h2 = v / 5;
                int r2 = h2 % d, s2 = h2 / d;
                int n3 = s1 ? (n1 - n2 + 5) % 5 : (n1 + n2) % 5;
                int r3 = (r1 + r2) % d;
                int s3 = s1 ^ s2;
                int h3 = r3 + s3 * d;
                G.mul[u][v] = n3 + h3 * 5;
            }
        }
    }
    G.set_inv();
    return G;
}

void save_bicayley(const Group& G, const vector<int>& B, const string& path) {
    int m = G.m;
    int n = 2 * m;
    int k = (int)B.size() + 2;
    ofstream out(path);
    out << n << " " << k << "\n";
    // Orbit 0 inner edges (S0 = {1, 4})
    for (int x = 0; x < m; ++x) {
        for (int s : G.S0) {
            int y = G.mul[x][s];
            if (x < y) out << x << " " << y << "\n";
        }
    }
    // Orbit 1 inner edges (S1 = {2, 3})
    for (int x = 0; x < m; ++x) {
        for (int s : G.S1) {
            int y = G.mul[x][s];
            if (x < y) out << (m + x) << " " << (m + y) << "\n";
        }
    }
    // Cross edges
    for (int x = 0; x < m; ++x) {
        for (int b : B) {
            int y = G.mul[x][b];
            out << x << " " << (m + y) << "\n";
        }
    }
}

int main(int argc, char** argv) {
    int K = stoi(argv[1]);       // |B| = k - 2
    int m_other = stoi(argv[2]); // m = 5 * m_other, n = 10 * m_other
    double sec = stod(argv[3]);
    string out_prefix = argv[4];

    mt19937_64 rng(777);
    for (int mode = 0; mode <= 5; ++mode) {
        if (mode >= 1 && (m_other % 2 != 0)) continue;
        Group G = make_Z5_x_H(m_other, mode);
        vector<int> best_B;
        int best_pen = 1e9;
        bool ok = sa_search(G, K, sec, rng, best_B, best_pen);
        cout << G.name << " (n=" << (2 * G.m) << ", k=" << (K + 2) << "): best_pen=" << best_pen << (ok ? " SUCCESS!" : "") << endl;
        if (ok) {
            string path = out_prefix + "_" + G.name + ".edges";
            save_bicayley(G, best_B, path);
            cout << "Saved to " << path << endl;
            cout << "B =";
            for (int b : best_B) cout << " " << b;
            cout << endl;
            return 0;
        }
    }
    return 2;
}
