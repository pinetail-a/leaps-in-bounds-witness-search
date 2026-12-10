#include <iostream>
#include <vector>
#include <algorithm>
#include <random>
#include <chrono>
#include <cstring>
#include <fstream>
#include <cmath>

using namespace std;

struct Group {
    int m;
    string name;
    vector<vector<int>> mul;
    vector<int> inv;
    vector<int> forbid;
    vector<int> S0, S1;

    void set_inv() {
        inv.assign(m, 0);
        for (int a = 0; a < m; ++a)
            for (int b = 0; b < m; ++b)
                if (mul[a][b] == 0) inv[a] = b;
    }
};

Group make_group_100(int id) {
    Group G;
    G.m = 100;
    G.mul.assign(100, vector<int>(100));
    G.forbid.assign(100, 0);

    if (id == 0) {
        // Z_100, N = {0, 20, 40, 60, 80}
        G.name = "Z100";
        for (int a = 0; a < 100; ++a)
            for (int b = 0; b < 100; ++b) G.mul[a][b] = (a + b) % 100;
        for (int i = 0; i < 5; ++i) G.forbid[i * 20] = 1;
        G.S0 = {20, 80}; G.S1 = {40, 60};
    } else if (id == 1) {
        // D_50 = Z_50 \rtimes_{-1} Z_2, N = {0, 10, 20, 30, 40} in Z_50
        G.name = "D50";
        for (int u = 0; u < 100; ++u) {
            int r1 = u % 50, s1 = u / 50;
            for (int v = 0; v < 100; ++v) {
                int r2 = v % 50, s2 = v / 50;
                int r3 = s1 ? (r1 - r2 + 50) % 50 : (r1 + r2) % 50;
                G.mul[u][v] = r3 + (s1 ^ s2) * 50;
            }
        }
        for (int i = 0; i < 5; ++i) G.forbid[i * 10] = 1;
        G.S0 = {10, 40}; G.S1 = {20, 30};
    } else if (id == 2) {
        // Z_50 x Z_2
        G.name = "Z50_x_Z2";
        for (int u = 0; u < 100; ++u) {
            int r1 = u % 50, s1 = u / 50;
            for (int v = 0; v < 100; ++v) {
                int r2 = v % 50, s2 = v / 50;
                G.mul[u][v] = ((r1 + r2) % 50) + (s1 ^ s2) * 50;
            }
        }
        for (int i = 0; i < 5; ++i) G.forbid[i * 10] = 1;
        G.S0 = {10, 40}; G.S1 = {20, 30};
    } else if (id == 3) {
        // Z_25 \rtimes_{-1} Z_4
        G.name = "Z25_sd_inv_Z4";
        for (int u = 0; u < 100; ++u) {
            int r1 = u % 25, s1 = u / 25;
            for (int v = 0; v < 100; ++v) {
                int r2 = v % 25, s2 = v / 25;
                int r3 = (s1 & 1) ? (r1 - r2 + 25) % 25 : (r1 + r2) % 25;
                G.mul[u][v] = r3 + ((s1 + s2) % 4) * 25;
            }
        }
        for (int i = 0; i < 5; ++i) G.forbid[i * 5] = 1;
        G.S0 = {5, 20}; G.S1 = {10, 15};
    } else if (id == 4) {
        // Z_5 x Z_20
        G.name = "Z5_x_Z20";
        for (int u = 0; u < 100; ++u) {
            int n1 = u % 5, h1 = u / 5;
            for (int v = 0; v < 100; ++v) {
                int n2 = v % 5, h2 = v / 5;
                G.mul[u][v] = ((n1 + n2) % 5) + ((h1 + h2) % 20) * 5;
            }
        }
        for (int i = 0; i < 5; ++i) G.forbid[i] = 1;
        G.S0 = {1, 4}; G.S1 = {2, 3};
    } else if (id == 5) {
        // Z_5 x Z_2 x Z_10 (= Z_5^2 x Z_2^2)
        G.name = "Z5_x_Z2_x_Z10";
        for (int u = 0; u < 100; ++u) {
            int n1 = u % 5, h1 = u / 5;
            int r1 = h1 % 10, s1 = h1 / 10;
            for (int v = 0; v < 100; ++v) {
                int n2 = v % 5, h2 = v / 5;
                int r2 = h2 % 10, s2 = h2 / 10;
                G.mul[u][v] = ((n1 + n2) % 5) + (((r1 + r2) % 10) + (s1 ^ s2) * 10) * 5;
            }
        }
        for (int i = 0; i < 5; ++i) G.forbid[i] = 1;
        G.S0 = {1, 4}; G.S1 = {2, 3};
    } else if (id == 6) {
        // Z_5 x F_20 (F_20 = Z_5 \rtimes_2 Z_4)
        G.name = "Z5_x_F20";
        int pwr[4] = {1, 2, 4, 3};
        for (int u = 0; u < 100; ++u) {
            int n1 = u % 5, h1 = u / 5;
            int a1 = h1 % 5, b1 = h1 / 5;
            for (int v = 0; v < 100; ++v) {
                int n2 = v % 5, h2 = v / 5;
                int a2 = h2 % 5, b2 = h2 / 5;
                int a3 = (a1 + pwr[b1] * a2) % 5;
                int b3 = (b1 + b2) % 4;
                G.mul[u][v] = ((n1 + n2) % 5) + (a3 + b3 * 5) * 5;
            }
        }
        for (int i = 0; i < 5; ++i) G.forbid[i] = 1;
        G.S0 = {1, 4}; G.S1 = {2, 3};
    } else if (id == 7) {
        // Z_5 x Dic_5 (Z_5 \rtimes_{-1} Z_4)
        G.name = "Z5_x_Dic5";
        for (int u = 0; u < 100; ++u) {
            int n1 = u % 5, h1 = u / 5;
            int a1 = h1 % 5, b1 = h1 / 5;
            for (int v = 0; v < 100; ++v) {
                int n2 = v % 5, h2 = v / 5;
                int a2 = h2 % 5, b2 = h2 / 5;
                int a3 = (b1 & 1) ? (a1 - a2 + 5) % 5 : (a1 + a2) % 5;
                int b3 = (b1 + b2) % 4;
                G.mul[u][v] = ((n1 + n2) % 5) + (a3 + b3 * 5) * 5;
            }
        }
        for (int i = 0; i < 5; ++i) G.forbid[i] = 1;
        G.S0 = {1, 4}; G.S1 = {2, 3};
    } else if (id == 8) {
        // Z_5 \rtimes_{-1} F_20
        G.name = "Z5_sd_inv_F20";
        int pwr[4] = {1, 2, 4, 3};
        for (int u = 0; u < 100; ++u) {
            int n1 = u % 5, h1 = u / 5;
            int a1 = h1 % 5, b1 = h1 / 5;
            for (int v = 0; v < 100; ++v) {
                int n2 = v % 5, h2 = v / 5;
                int a2 = h2 % 5, b2 = h2 / 5;
                int n3 = (b1 & 1) ? (n1 - n2 + 5) % 5 : (n1 + n2) % 5;
                int a3 = (a1 + pwr[b1] * a2) % 5;
                int b3 = (b1 + b2) % 4;
                G.mul[u][v] = n3 + (a3 + b3 * 5) * 5;
            }
        }
        for (int i = 0; i < 5; ++i) G.forbid[i] = 1;
        G.S0 = {1, 4}; G.S1 = {2, 3};
    } else if (id == 9) {
        // Z_5 \rtimes_{-1} Dic_5
        G.name = "Z5_sd_inv_Dic5";
        for (int u = 0; u < 100; ++u) {
            int n1 = u % 5, h1 = u / 5;
            int a1 = h1 % 5, b1 = h1 / 5;
            for (int v = 0; v < 100; ++v) {
                int n2 = v % 5, h2 = v / 5;
                int a2 = h2 % 5, b2 = h2 / 5;
                int n3 = (b1 & 1) ? (n1 - n2 + 5) % 5 : (n1 + n2) % 5;
                int a3 = (b1 & 1) ? (a1 - a2 + 5) % 5 : (a1 + a2) % 5;
                int b3 = (b1 + b2) % 4;
                G.mul[u][v] = n3 + (a3 + b3 * 5) * 5;
            }
        }
        for (int i = 0; i < 5; ++i) G.forbid[i] = 1;
        G.S0 = {1, 4}; G.S1 = {2, 3};
    } else if (id == 10) {
        // Z_5 x D_10
        G.name = "Z5_x_D10";
        for (int u = 0; u < 100; ++u) {
            int n1 = u % 5, h1 = u / 5;
            int r1 = h1 % 10, s1 = h1 / 10;
            for (int v = 0; v < 100; ++v) {
                int n2 = v % 5, h2 = v / 5;
                int r2 = h2 % 10, s2 = h2 / 10;
                int r3 = s1 ? (r1 - r2 + 10) % 10 : (r1 + r2) % 10;
                G.mul[u][v] = ((n1 + n2) % 5) + (r3 + (s1 ^ s2) * 10) * 5;
            }
        }
        for (int i = 0; i < 5; ++i) G.forbid[i] = 1;
        G.S0 = {1, 4}; G.S1 = {2, 3};
    } else if (id == 11) {
        // Z_5 \rtimes_{-1} (Z_2 x Z_10)
        G.name = "Z5_sd_inv_Z2xZ10";
        for (int u = 0; u < 100; ++u) {
            int n1 = u % 5, h1 = u / 5;
            int r1 = h1 % 10, s1 = h1 / 10;
            for (int v = 0; v < 100; ++v) {
                int n2 = v % 5, h2 = v / 5;
                int r2 = h2 % 10, s2 = h2 / 10;
                int n3 = s1 ? (n1 - n2 + 5) % 5 : (n1 + n2) % 5;
                G.mul[u][v] = n3 + (((r1 + r2) % 10) + (s1 ^ s2) * 10) * 5;
            }
        }
        for (int i = 0; i < 5; ++i) G.forbid[i] = 1;
        G.S0 = {1, 4}; G.S1 = {2, 3};
    } else if (id == 12) {
        // Z_101 (n = 202), S0 = {1, 100}, S1 = {2, 99}, forbid = {0,1,2,3,4,97,98,99,100}
        G.m = 101;
        G.name = "Z101_n202";
        G.mul.assign(101, vector<int>(101));
        G.forbid.assign(101, 0);
        for (int a = 0; a < 101; ++a)
            for (int b = 0; b < 101; ++b) G.mul[a][b] = (a + b) % 101;
        for (int d : {0, 1, 2, 3, 4, 97, 98, 99, 100}) G.forbid[d] = 1;
        G.S0 = {1, 100}; G.S1 = {2, 99};
    }
    G.set_inv();
    return G;
}

bool sa_search(const Group& G, int K, int restarts, double sec_per, mt19937_64& rng, vector<int>& global_best_B, int& global_best_pen) {
    int m = G.m;
    global_best_pen = 1e9;
    uniform_real_distribution<double> u01(0.0, 1.0);

    for (int rep = 0; rep < restarts; ++rep) {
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

        for (int i = 0; i < K; ++i)
            for (int j = 0; j < K; ++j)
                if (i != j) add_diff(G.mul[B[i]][G.inv[B[j]]], 1);

        if (pen < global_best_pen) { global_best_pen = pen; global_best_B = B; }
        if (pen == 0) return true;

        auto t0 = chrono::steady_clock::now();
        double T_start = 2.5, T_end = 0.15;
        double T = T_start;
        long long iters = 0;

        while (true) {
            if ((iters & 4095) == 0) {
                double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                if (el >= sec_per) break;
                T = T_start * pow(T_end / T_start, el / sec_per);
            }
            iters++;

            int idx = 1 + (rng() % (K - 1));
            int old_x = B[idx];
            int old_pen = pen;

            // Remove old_x
            for (int j = 0; j < K; ++j) {
                if (j == idx) continue;
                add_diff(G.mul[old_x][G.inv[B[j]]], -1);
                add_diff(G.mul[B[j]][G.inv[old_x]], -1);
            }
            used[old_x] = 0;

            int x;
            do { x = rng() % m; } while (used[x]);

            int dpen = 0;
            for (int j = 0; j < K; ++j) {
                if (j == idx) continue;
                int d1 = G.mul[x][G.inv[B[j]]];
                int d2 = G.mul[B[j]][G.inv[x]];
                if (G.forbid[d1]) dpen += 2;
                dpen += cnt[d1];
                if (G.forbid[d2]) dpen += 2;
                dpen += cnt[d2];
                if (d1 == d2) dpen += 1;
            }
            int new_pen = pen + dpen;
            int delta = new_pen - old_pen;

            int chosen = (delta <= 0 || u01(rng) < exp(-(double)delta / T)) ? x : old_x;
            B[idx] = chosen;
            used[chosen] = 1;
            for (int j = 0; j < K; ++j) {
                if (j == idx) continue;
                add_diff(G.mul[chosen][G.inv[B[j]]], 1);
                add_diff(G.mul[B[j]][G.inv[chosen]], 1);
            }

            if (pen < global_best_pen) {
                global_best_pen = pen;
                global_best_B = B;
                if (pen == 0) return true;
            }
        }
    }
    return (global_best_pen == 0);
}

void save_bicayley(const Group& G, const vector<int>& B, const string& path) {
    int m = G.m;
    int n = 2 * m;
    int k = (int)B.size() + 2;
    ofstream out(path);
    out << n << " " << k << "\n";
    for (int x = 0; x < m; ++x)
        for (int s : G.S0) {
            int y = G.mul[x][s];
            if (x < y) out << x << " " << y << "\n";
        }
    for (int x = 0; x < m; ++x)
        for (int s : G.S1) {
            int y = G.mul[x][s];
            if (x < y) out << (m + x) << " " << (m + y) << "\n";
        }
    for (int x = 0; x < m; ++x)
        for (int b : B)
            out << x << " " << (m + G.mul[x][b]) << "\n";
}

int main(int argc, char** argv) {
    int id_start = stoi(argv[1]);
    int id_end = stoi(argv[2]);
    int restarts = stoi(argv[3]);
    double sec_per = stod(argv[4]);
    uint64_t seed = (argc >= 6) ? stoull(argv[5]) : 12345;
    mt19937_64 rng(seed);

    for (int id = id_start; id <= id_end; ++id) {
        Group G = make_group_100(id);
        vector<int> best_B;
        int best_pen = 1e9;
        bool ok = sa_search(G, 10, restarts, sec_per, rng, best_B, best_pen);
        cout << "[" << id << "] " << G.name << " (n=" << (2 * G.m) << ", k=12): best_pen=" << best_pen << (ok ? " SUCCESS!!!" : "") << endl;
        if (ok) {
            string path = "WIN_12_5_" + G.name + ".edges";
            save_bicayley(G, best_B, path);
            cout << "SAVED TO " << path << "\nB =";
            for (int b : best_B) cout << " " << b;
            cout << endl;
            return 0;
        }
    }
    return 2;
}
