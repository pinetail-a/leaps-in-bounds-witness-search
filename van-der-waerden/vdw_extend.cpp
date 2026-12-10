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

// Check if coloring C[0..N-1] has ANY monochromatic k-AP. Returns number of conflicts (0 = valid).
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

// Count monochromatic k-APs containing pos if C[pos] were set to col.
// Early-stops if count > cap.
inline int count_aps_through(const int8_t* p, int N, int k, int pos, int8_t col, int cap) {
    int cnt = 0;
    for (int j = 0; j < k; ++j) {
        int max_d = N;
        if (j > 0) max_d = min(max_d, pos / j);
        int rem = k - 1 - j;
        if (rem > 0) max_d = min(max_d, (N - 1 - pos) / rem);
        for (int d = 1; d <= max_d; ++d) {
            int a = pos - j * d;
            // Fast check for the two closest neighbors first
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

// Collect all monochromatic k-APs containing pos assuming C[pos] == col.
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

// Try to extend C by 1 element at the right end using WalkSAT/Tabu local recoloring.
// Returns true if C is extended to length N+1 with 0 conflicts.
bool try_extend_one(vector<int8_t>& C, int r, int k, int max_steps, int tries_per_color,
                    mt19937_64& rng, bool verbose = false) {
    int N = (int)C.size();
    int new_N = N + 1;

    // 1. Check how many conflicts each color c creates at position N
    vector<pair<int, int>> color_confs(r);
    C.push_back(0);
    for (int c = 0; c < r; ++c) {
        C[N] = (int8_t)c;
        int cnt = count_aps_through(C.data(), new_N, k, N, (int8_t)c, 1000000);
        color_confs[c] = {cnt, c};
    }
    sort(color_confs.begin(), color_confs.end());

    // Free greedy extension!
    if (color_confs[0].first == 0) {
        // Pick randomly among all 0-conflict colors
        int zero_cnt = 0;
        while (zero_cnt < r && color_confs[zero_cnt].first == 0) ++zero_cnt;
        int chosen = color_confs[rng() % zero_cnt].second;
        C[N] = (int8_t)chosen;
        return true;
    }

    // Save backup of valid coloring of length N
    vector<int8_t> backup = C;
    backup.pop_back();

    // Try starting from colors with fewest initial conflicts
    int num_start_colors = min(r, 4);
    vector<int> tabu_until(new_N * r, 0);

    for (int ci = 0; ci < num_start_colors; ++ci) {
        int start_c = color_confs[ci].second;
        if (ci > 0 && color_confs[ci].first > color_confs[0].first + 3) break;

        for (int tr = 0; tr < tries_per_color; ++tr) {
            C = backup;
            C.push_back((int8_t)start_c);
            fill(tabu_until.begin(), tabu_until.end(), 0);

            vector<AP> conflicts;
            collect_aps_through(C.data(), new_N, k, N, (int8_t)start_c, conflicts);

            int tenure_base = 5 + (tr % 3) * 4;
            int min_conf = (int)conflicts.size();

            for (int step = 1; step <= max_steps; ++step) {
                if (conflicts.empty()) {
                    return true;
                }
                // Pick a conflicting AP (prefer random)
                const AP& target = conflicts[rng() % conflicts.size()];

                int best_pos = -1;
                int best_col = -1;
                int best_delta = 1e9;
                int ties = 0;

                int best_tabu_pos = -1;
                int best_tabu_col = -1;
                int best_tabu_delta = 1e9;

                const int8_t* ptr = C.data();
                int cur_sz = (int)conflicts.size();

                for (int i = 0; i < k; ++i) {
                    int pos = target.a + i * target.d;
                    int8_t old_c = ptr[pos];
                    // Count how many current conflicts contain pos
                    int removed = 0;
                    for (const auto& ap : conflicts) {
                        if (ap_contains(ap, k, pos)) ++removed;
                    }
                    for (int nc = 0; nc < r; ++nc) {
                        if (nc == old_c) continue;
                        // Cap search at best_delta + removed + 1 to save time
                        int cap = (best_delta < 100000) ? (best_delta + removed) : 100000;
                        if (cap < 0) cap = 0;
                        int added = count_aps_through(ptr, new_N, k, pos, (int8_t)nc, cap + 1);
                        int delta = added - removed;

                        // Aspiration: if this solves all conflicts, take it immediately!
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

                // Small random noise move (3%) if stuck
                if (best_pos == -1 || (best_delta > 0 && (rng() % 100) < 3)) {
                    if (best_pos == -1 && best_tabu_pos != -1) {
                        best_pos = best_tabu_pos;
                        best_col = best_tabu_col;
                    } else if (best_pos == -1) {
                        int i = rng() % k;
                        best_pos = target.a + i * target.d;
                        best_col = (C[best_pos] + 1 + rng() % (r - 1)) % r;
                    }
                }

            apply_move:
                int8_t old_c = C[best_pos];
                C[best_pos] = (int8_t)best_col;
                tabu_until[best_pos * r + old_c] = step + tenure_base + (int)(rng() % 5);

                // Update conflicts incrementally
                size_t w = 0;
                for (size_t idx = 0; idx < conflicts.size(); ++idx) {
                    if (!ap_contains(conflicts[idx], k, best_pos)) {
                        conflicts[w++] = conflicts[idx];
                    }
                }
                conflicts.resize(w);
                collect_aps_through(C.data(), new_N, k, best_pos, (int8_t)best_col, conflicts);

                if ((int)conflicts.size() < min_conf) {
                    min_conf = (int)conflicts.size();
                }
                // Abort if conflicts explode
                if ((int)conflicts.size() > 60) break;
            }
            if (verbose) {
                fprintf(stderr, "  [N=%d c=%d tr=%d] failed (min_conf=%d)\n", N, start_c, tr, min_conf);
            }
        }
    }

    // Restore original coloring
    C = backup;
    return false;
}

vector<int8_t> load_coloring(const string& path) {
    ifstream f(path);
    if (!f) {
        cerr << "Failed to open " << path << "\n";
        exit(1);
    }
    vector<int8_t> C;
    char ch;
    while (f.get(ch)) {
        if (ch >= '0' && ch <= '9') {
            C.push_back((int8_t)(ch - '0'));
        }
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
        cerr << "Usage: " << argv[0] << " r k input.txt output.txt [time_limit_sec=20] [max_steps=400] [seed=42]\n";
        return 1;
    }
    int r = atoi(argv[1]);
    int k = atoi(argv[2]);
    string in_path = argv[3];
    string out_path = argv[4];
    double time_limit = (argc > 5) ? atof(argv[5]) : 20.0;
    int max_steps = (argc > 6) ? atoi(argv[6]) : 400;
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
                if ((best_N - orig_N) <= 10 || (best_N - orig_N) % 10 == 0) {
                    printf("  [%.2fs] Extended to N=%d (bound >= %d, +%d)!\n",
                           elapsed, best_N, best_N + 1, best_N - orig_N);
                    fflush(stdout);
                }
            }
        } else {
            // Flip to try the other end!
            reverse(C.begin(), C.end());
            ++consecutive_fails;
            if (consecutive_fails >= 4) {
                // Both ends stuck even with deeper search -> try even deeper once, then stop
                if (try_extend_one(C, r, k, max_steps * 5, 10, rng)) {
                    consecutive_fails = 0;
                    if ((int)C.size() > best_N) {
                        best_N = (int)C.size();
                        best_C = C;
                        printf("  [%.2fs] Deep extended to N=%d (bound >= %d, +%d)!\n",
                               elapsed, best_N, best_N + 1, best_N - orig_N);
                        fflush(stdout);
                    }
                } else {
                    break;
                }
            }
        }
    }

    double elapsed = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    if (best_N > orig_N) {
        long long bad = full_verify(best_C, k);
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
