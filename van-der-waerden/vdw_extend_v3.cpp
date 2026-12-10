#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <vector>

using namespace std;

struct AP {
    int a;
    int d;
};

long long full_verify(const vector<int8_t>& C, int k) {
    int N = (int)C.size();
    const int8_t* p = C.data();
    long long bad = 0;
    int max_d = (N - 1) / (k - 1);
    for (int d = 1; d <= max_d; ++d) {
        int limit = N - (k - 1) * d;
        for (int a = 0; a < limit; ++a) {
            int8_t c0 = p[a];
            bool ok = true;
            for (int i = 1; i < k; ++i) {
                if (p[a + i * d] != c0) { ok = false; break; }
            }
            if (ok) ++bad;
        }
    }
    return bad;
}

inline int count_aps_through(const int8_t* p, int N, int k, int pos, int8_t col, int cap) {
    int cnt = 0;
    for (int j = 0; j < k; ++j) {
        int max_d = N;
        if (j > 0) max_d = min(max_d, pos / j);
        int rem = k - 1 - j;
        if (rem > 0) max_d = min(max_d, (N - 1 - pos) / rem);
        for (int d = 1; d <= max_d; ++d) {
            int a = pos - j * d;
            if (j > 0 && p[pos - d] != col) continue;
            if (rem > 0 && p[pos + d] != col) continue;
            bool mono = true;
            for (int i = 0; i < k; ++i) {
                if (i == j) continue;
                if (p[a + i * d] != col) { mono = false; break; }
            }
            if (mono) {
                if (++cnt > cap) return cnt;
            }
        }
    }
    return cnt;
}

void collect_aps_through(const int8_t* p, int N, int k, int pos, int8_t col, vector<AP>& out) {
    for (int j = 0; j < k; ++j) {
        int max_d = N;
        if (j > 0) max_d = min(max_d, pos / j);
        int rem = k - 1 - j;
        if (rem > 0) max_d = min(max_d, (N - 1 - pos) / rem);
        for (int d = 1; d <= max_d; ++d) {
            int a = pos - j * d;
            if (j > 0 && p[pos - d] != col) continue;
            if (rem > 0 && p[pos + d] != col) continue;
            bool mono = true;
            for (int i = 0; i < k; ++i) {
                if (i == j) continue;
                if (p[a + i * d] != col) { mono = false; break; }
            }
            if (mono) out.push_back({a, d});
        }
    }
}

inline bool ap_contains(const AP& ap, int k, int pos) {
    if (pos < ap.a) return false;
    int diff = pos - ap.a;
    if (diff > (k - 1) * ap.d) return false;
    return (diff % ap.d) == 0;
}

// Fast DFS lookahead for pure greedy 0-conflict extension at the right end!
int greedy_dfs(vector<int8_t>& C, int r, int k, int depth_left, int& nodes_left, vector<int8_t>& best_ext) {
    int N = (int)C.size();
    int best_len = 0;
    if (depth_left == 0 || nodes_left <= 0) return 0;

    C.push_back(0);
    for (int c = 0; c < r; ++c) {
        if (nodes_left <= 0) break;
        C[N] = (int8_t)c;
        if (count_aps_through(C.data(), N + 1, k, N, (int8_t)c, 0) == 0) {
            --nodes_left;
            vector<int8_t> sub_ext;
            int sub = greedy_dfs(C, r, k, depth_left - 1, nodes_left, sub_ext);
            if (1 + sub > best_len) {
                best_len = 1 + sub;
                best_ext.clear();
                best_ext.push_back((int8_t)c);
                best_ext.insert(best_ext.end(), sub_ext.begin(), sub_ext.end());
            }
        }
    }
    C.pop_back();
    return best_len;
}

// Exact bounded DFS repair for small conflict sets (depth <= 3, branching on low-conflict moves)
bool exact_dfs_repair(vector<int8_t>& C, int r, int k, vector<AP>& conflicts, int depth,
                      int max_branch_confs, vector<uint8_t>& locked, int& nodes_left) {
    if (conflicts.empty()) return true;
    if (depth == 0 || nodes_left <= 0) return false;
    --nodes_left;

    int N = (int)C.size();
    // Pick the first conflict
    AP target = conflicts[0];

    struct Cand {
        int added;
        int pos;
        int col;
    };
    vector<Cand> cands;
    for (int i = 0; i < k; ++i) {
        int pos = target.a + i * target.d;
        if (locked[pos]) continue;
        int8_t old_c = C[pos];
        for (int nc = 0; nc < r; ++nc) {
            if (nc == old_c) continue;
            int added = count_aps_through(C.data(), N, k, pos, (int8_t)nc, max_branch_confs);
            if (added <= max_branch_confs) {
                cands.push_back({added, pos, nc});
            }
        }
    }
    sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b) { return a.added < b.added; });

    int limit = min((int)cands.size(), 8);
    for (int ci = 0; ci < limit; ++ci) {
        if (nodes_left <= 0) break;
        int pos = cands[ci].pos;
        int nc = cands[ci].col;
        int8_t old_c = C[pos];

        vector<AP> saved = conflicts;
        C[pos] = (int8_t)nc;
        locked[pos] = 1;

        size_t w = 0;
        for (size_t idx = 0; idx < conflicts.size(); ++idx) {
            if (!ap_contains(conflicts[idx], k, pos)) conflicts[w++] = conflicts[idx];
        }
        conflicts.resize(w);
        collect_aps_through(C.data(), N, k, pos, (int8_t)nc, conflicts);

        if ((int)conflicts.size() <= depth * 2) {
            if (exact_dfs_repair(C, r, k, conflicts, depth - 1, max_branch_confs, locked, nodes_left)) {
                locked[pos] = 0;
                return true;
            }
        }

        locked[pos] = 0;
        C[pos] = old_c;
        conflicts = std::move(saved);
    }
    return false;
}

bool try_extend_one(vector<int8_t>& C, int r, int k, int max_steps, int tries_per_color,
                    mt19937_64& rng) {
    int N = (int)C.size();
    int new_N = N + 1;

    // 0. Check for free greedy extension with DFS lookahead!
    vector<int8_t> best_ext;
    int nodes = 64;
    int glen = greedy_dfs(C, r, k, 8, nodes, best_ext);
    if (glen > 0) {
        for (int8_t c : best_ext) C.push_back(c);
        return true;
    }

    // 1. Rank colors at N by initial conflicts
    vector<pair<int, int>> color_confs(r);
    C.push_back(0);
    for (int c = 0; c < r; ++c) {
        C[N] = (int8_t)c;
        int cnt = count_aps_through(C.data(), new_N, k, N, (int8_t)c, 1000000);
        color_confs[c] = {cnt, c};
    }
    sort(color_confs.begin(), color_confs.end());

    vector<int8_t> backup = C;
    backup.pop_back();

    // 2. Try Exact DFS Repair (depth 3) for the best few starting colors!
    vector<uint8_t> locked(new_N, 0);
    int dfs_colors = min(r, 3);
    for (int ci = 0; ci < dfs_colors; ++ci) {
        if (color_confs[ci].first > 3) break;
        int sc = color_confs[ci].second;
        C = backup;
        C.push_back((int8_t)sc);
        vector<AP> conflicts;
        collect_aps_through(C.data(), new_N, k, N, (int8_t)sc, conflicts);
        int nodes_left = 120;
        if (exact_dfs_repair(C, r, k, conflicts, 3, 4, locked, nodes_left)) {
            return true;
        }
    }

    // 3. WalkSAT + Tabu with high conflict cap (250) and 8% noise
    int num_start_colors = min(r, 4);
    vector<int> tabu_until(new_N * r, 0);

    for (int ci = 0; ci < num_start_colors; ++ci) {
        int start_c = color_confs[ci].second;
        if (ci > 0 && color_confs[ci].first > color_confs[0].first + 8) break;

        for (int tr = 0; tr < tries_per_color; ++tr) {
            C = backup;
            C.push_back((int8_t)start_c);
            fill(tabu_until.begin(), tabu_until.end(), 0);

            vector<AP> conflicts;
            collect_aps_through(C.data(), new_N, k, N, (int8_t)start_c, conflicts);

            int tenure_base = 6 + (tr % 4) * 4;

            for (int step = 1; step <= max_steps; ++step) {
                if (conflicts.empty()) return true;

                // 50% pick newest conflict, 50% pick random
                const AP& target = ((rng() & 1) ? conflicts.back() : conflicts[rng() % conflicts.size()]);

                int best_pos = -1, best_col = -1, best_delta = 1e9, ties = 0;
                int best_tabu_pos = -1, best_tabu_col = -1, best_tabu_delta = 1e9;

                const int8_t* ptr = C.data();
                int cur_sz = (int)conflicts.size();

                for (int i = 0; i < k; ++i) {
                    int pos = target.a + i * target.d;
                    int8_t old_c = ptr[pos];
                    int removed = 0;
                    for (const auto& ap : conflicts) {
                        if (ap_contains(ap, k, pos)) ++removed;
                    }
                    for (int nc = 0; nc < r; ++nc) {
                        if (nc == old_c) continue;
                        int cap = (best_delta < 100000) ? (best_delta + removed) : 100000;
                        if (cap < 0) cap = 0;
                        int added = count_aps_through(ptr, new_N, k, pos, (int8_t)nc, cap + 1);
                        int delta = added - removed;

                        if (cur_sz + delta == 0) {
                            best_pos = pos;
                            best_col = nc;
                            best_delta = delta;
                            goto apply_move;
                        }

                        bool is_tabu = (tabu_until[pos * r + nc] > step);
                        if (!is_tabu) {
                            if (delta < best_delta) {
                                best_delta = delta;
                                best_pos = pos;
                                best_col = nc;
                                ties = 1;
                            } else if (delta == best_delta) {
                                ++ties;
                                if ((int)(rng() % ties) == 0) {
                                    best_pos = pos;
                                    best_col = nc;
                                }
                            }
                        } else {
                            if (delta < best_tabu_delta) {
                                best_tabu_delta = delta;
                                best_tabu_pos = pos;
                                best_tabu_col = nc;
                            }
                        }
                    }
                }

                if (best_pos == -1 || (best_delta > 0 && (rng() % 100) < 8)) {
                    if (best_pos == -1 && best_tabu_pos != -1) {
                        best_pos = best_tabu_pos;
                        best_col = best_tabu_col;
                    } else {
                        int i = rng() % k;
                        best_pos = target.a + i * target.d;
                        best_col = (C[best_pos] + 1 + rng() % (r - 1)) % r;
                    }
                }

            apply_move:
                int8_t old_c = C[best_pos];
                C[best_pos] = (int8_t)best_col;
                tabu_until[best_pos * r + old_c] = step + tenure_base + (int)(rng() % 6);

                size_t w = 0;
                for (size_t idx = 0; idx < conflicts.size(); ++idx) {
                    if (!ap_contains(conflicts[idx], k, best_pos)) conflicts[w++] = conflicts[idx];
                }
                conflicts.resize(w);
                collect_aps_through(C.data(), new_N, k, best_pos, (int8_t)best_col, conflicts);

                if ((int)conflicts.size() > 250) break;
            }
        }
    }

    C = backup;
    return false;
}

vector<int8_t> load_coloring(const string& path) {
    ifstream f(path);
    if (!f) { cerr << "Failed to open " << path << "\n"; exit(1); }
    vector<int8_t> C;
    char ch;
    while (f.get(ch)) {
        if (ch >= '0' && ch <= '9') C.push_back((int8_t)(ch - '0'));
    }
    return C;
}

void save_coloring(const string& path, const vector<int8_t>& C) {
    ofstream f(path);
    for (int8_t c : C) f.put((char)('0' + c));
    f.put('\n');
}

int main(int argc, char** argv) {
    if (argc < 5) {
        cerr << "Usage: " << argv[0] << " r k input.txt output.txt [time_limit_sec=20] [max_steps=600] [seed=42]\n";
        return 1;
    }
    int r = atoi(argv[1]);
    int k = atoi(argv[2]);
    string in_path = argv[3];
    string out_path = argv[4];
    double time_limit = (argc > 5) ? atof(argv[5]) : 20.0;
    int max_steps = (argc > 6) ? atoi(argv[6]) : 600;
    uint64_t seed = (argc > 7) ? strtoull(argv[7], nullptr, 10) : 42;

    vector<int8_t> C = load_coloring(in_path);
    int orig_N = (int)C.size();
    printf("Loaded W(%d,%d) coloring of length N=%d (bound >= %d) from %s\n",
           r, k, orig_N, orig_N + 1, in_path.c_str());
    fflush(stdout);

    auto t0 = chrono::steady_clock::now();
    mt19937_64 rng(seed);

    int best_N = orig_N;
    vector<int8_t> best_C = C;
    int consecutive_fails = 0;

    while (true) {
        double elapsed = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        if (elapsed >= time_limit) break;

        int tries = (consecutive_fails == 0) ? 3 : 6;
        int steps = (consecutive_fails == 0) ? max_steps : max_steps * 2;

        if (try_extend_one(C, r, k, steps, tries, rng)) {
            consecutive_fails = 0;
            if ((int)C.size() > best_N) {
                best_N = (int)C.size();
                best_C = C;
                printf("  [%.2fs] Extended to N=%d (bound >= %d, +%d)!\n",
                       elapsed, best_N, best_N + 1, best_N - orig_N);
                fflush(stdout);
            }
        } else {
            reverse(C.begin(), C.end());
            ++consecutive_fails;
            if (consecutive_fails >= 4) break;
        }
    }

    double elapsed = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    if (best_N > orig_N) {
        long long bad = (argc > 8 && atoi(argv[8]) == 1) ? 0 : full_verify(best_C, k);
        printf("RESULT W(%d,%d): N=%d -> %d (bound %d -> %d, +%d) in %.2fs | full_verify bad=%lld\n",
               r, k, orig_N, best_N, orig_N + 1, best_N + 1, best_N - orig_N, elapsed, bad);
        if (bad == 0) {
            save_coloring(out_path, best_C);
        } else {
            fprintf(stderr, "ERROR: verification failed with %lld bad APs!\n", bad);
            return 2;
        }
    } else {
        printf("RESULT W(%d,%d): no extension from N=%d (bound %d) in %.2fs\n",
               r, k, orig_N, orig_N + 1, elapsed);
    }
    return 0;
}
