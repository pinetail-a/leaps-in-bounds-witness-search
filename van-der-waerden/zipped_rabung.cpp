#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <omp.h>
#include <vector>

using namespace std;

bool is_prime(int n) {
    if (n < 2) return false;
    if (n % 2 == 0) return n == 2;
    for (int i = 3; (long long)i * i <= n; i += 2)
        if (n % i == 0) return false;
    return true;
}

int pow_mod(long long a, int e, int mod) {
    long long r = 1;
    a %= mod;
    while (e > 0) {
        if (e & 1) r = (r * a) % mod;
        a = (a * a) % mod;
        e >>= 1;
    }
    return (int)r;
}

int primitive_root(int p) {
    int phi = p - 1;
    vector<int> facs;
    int t = phi;
    for (int i = 2; i * i <= t; ++i) {
        if (t % i == 0) {
            facs.push_back(i);
            while (t % i == 0) t /= i;
        }
    }
    if (t > 1) facs.push_back(t);
    for (int g = 2; g < p; ++g) {
        bool ok = true;
        for (int f : facs) {
            if (pow_mod(g, phi / f, p) == 1) { ok = false; break; }
        }
        if (ok) return g;
    }
    return -1;
}

// Compute dlog[x] = log_g(x) mod r for x in 1..p-1, dlog[0] = -1
void build_dlog(int p, int g, int r, vector<int8_t>& dlog) {
    dlog.assign(p, -1);
    long long cur = 1;
    for (int e = 0; e < p - 1; ++e) {
        dlog[cur] = (int8_t)(e % r);
        cur = (cur * g) % p;
    }
}

// Check if dlog + pattern delta[0..k-1] has any monochromatic k-window (skipping y+i == 0 mod p).
// Wait: if strict_zero == true, we ALSO forbid (k-1)-monochromatic windows touching 0 (so multiples of p can be ANY color!).
// If strict_zero == false, we only forbid k-term nonzero monochromatic windows (multiples of p colored by backtracking later).
inline bool check_pattern(const vector<int8_t>& dlog, int p, int r, int k,
                          const int8_t* delta, bool strict_zero) {
    // Windows starting at y in [0, p-1]
    // First check the k windows that touch 0: y = 0, p-1, p-2, ..., p-(k-1)
    if (strict_zero) {
        for (int s = 0; s < k; ++s) {
            int y = (p - s) % p; // so y + s == 0 mod p
            int8_t c0 = -1;
            bool mono = true;
            for (int i = 0; i < k; ++i) {
                int idx = y + i;
                if (idx >= p) idx -= p;
                if (idx == 0) continue;
                int8_t c = dlog[idx] + delta[i];
                if (c >= r) c -= r;
                if (c0 == -1) c0 = c;
                else if (c != c0) { mono = false; break; }
            }
            if (mono) return false;
        }
    }
    // Nonzero windows: y = 1 .. p - k
    int limit = p - k;
    const int8_t* dl = dlog.data();
    for (int y = 1; y <= limit; ++y) {
        int8_t c0 = dl[y] + delta[0];
        if (c0 >= r) c0 -= r;
        bool mono = true;
        for (int i = 1; i < k; ++i) {
            int8_t c = dl[y + i] + delta[i];
            if (c >= r) c -= r;
            if (c != c0) { mono = false; break; }
        }
        if (mono) return false;
    }
    return true;
}


bool is_valid_s(const vector<int8_t>& s, int m, int k) {
    int L = (k - 1) * m;
    for (int d = 1; d * (k - 1) < L; ++d) {
        for (int a = 0; a + (k - 1) * d < L; ++a) {
            int8_t c0 = s[a % m];
            bool mono = true;
            for (int i = 1; i < k; ++i) {
                if (s[(a + i * d) % m] != c0) { mono = false; break; }
            }
            if (mono) return false;
        }
    }
    return true;
}

// Generate unique patterns delta[0..k-1] (normalized with delta[0]=0) for a given offset vector s[0..m-1]
vector<vector<int8_t>> get_patterns(const vector<int8_t>& s, int m, int r, int k) {
    vector<vector<int8_t>> pats;
    for (int dm = 0; dm < m; ++dm) {
        for (int xm = 0; xm < m; ++xm) {
            vector<int8_t> d(k);
            int8_t base = s[xm];
            for (int i = 0; i < k; ++i) {
                int v = (s[(xm + i * dm) % m] - base) % r;
                if (v < 0) v += r;
                d[i] = (int8_t)v;
            }
            pats.push_back(d);
        }
    }
    sort(pats.begin(), pats.end());
    pats.erase(unique(pats.begin(), pats.end()), pats.end());
    return pats;
}

int main(int argc, char** argv) {
    if (argc < 6) {
        cerr << "Usage: " << argv[0] << " r k best_lo m_max p_max [strict_zero=1]\n";
        return 1;
    }
    int r = atoi(argv[1]);
    int k = atoi(argv[2]);
    long long best_lo = atoll(argv[3]);
    int m_max = atoi(argv[4]);
    int p_max = atoi(argv[5]);
    bool strict_zero = (argc > 6) ? (atoi(argv[6]) != 0) : true;

    // Collect all primes p <= p_max with p == 1 mod r
    vector<int> primes;
    for (int p = r + 1; p <= p_max; p += r) {
        if (is_prime(p)) primes.push_back(p);
    }

    printf("Searching Zipped Rabung: W(%d,%d) > %lld | m<=%d, p<=%d (%zu primes), strict_zero=%d\n",
           r, k, best_lo, m_max, p_max, primes.size(), (int)strict_zero);
    fflush(stdout);

    // Precompute candidate offset vectors s for each m in 1..m_max:
    // 1. All homomorphisms s(j) = (c * j) mod r where (c * m) % r == 0 (tiny number of patterns!)
    // 2. For small m (where r^(m-1) <= 500), ALL s with s[0]=0!
    struct Config {
        int m;
        vector<int8_t> s;
        vector<vector<int8_t>> pats;
    };
    vector<Config> configs;
    for (int m = 1; m <= m_max; ++m) {
        // Check if we can enumerate all s with s[0]=0
        long long total = 1;
        for (int i = 1; i < m && total <= 2000; ++i) total *= r;
        if (total <= 2000) {
            vector<int8_t> s(m, 0);
            for (long long mask = 0; mask < total; ++mask) {
                long long tmp = mask;
                for (int i = 1; i < m; ++i) { s[i] = (int8_t)(tmp % r); tmp /= r; }
                if (!is_valid_s(s, m, k)) continue;
                auto pats = get_patterns(s, m, r, k);
                // Keep only if it has <= 12 patterns (fast!)
                if ((int)pats.size() <= 24) {
                    configs.push_back({m, s, pats});
                }
            }
        } else {
            // Only homomorphisms and 2-value step functions
            for (int c = 1; c < r; ++c) {
                if ((c * m) % r == 0) {
                    vector<int8_t> s(m);
                    for (int j = 0; j < m; ++j) s[j] = (int8_t)((c * j) % r);
                    if (!is_valid_s(s, m, k)) continue;
                auto pats = get_patterns(s, m, r, k);
                    configs.push_back({m, s, pats});
                }
            }
            // Also try [0, 0, ..., 0, c] for c in 1..r-1
            for (int c = 1; c < r; ++c) {
                vector<int8_t> s(m, 0);
                s[m - 1] = (int8_t)c;
                if (!is_valid_s(s, m, k)) continue;
                auto pats = get_patterns(s, m, r, k);
                if (is_valid_s(s, m, k) && (int)pats.size() <= 20) configs.push_back({m, s, pats});
            }
        }
    }

    // Group configs by m, sort descending by m
    sort(configs.begin(), configs.end(), [](const Config& a, const Config& b) {
        if (a.m != b.m) return a.m > b.m;
        return a.pats.size() < b.pats.size();
    });

    vector<int8_t> zero_pat(k, 0);
    long long best_found = best_lo;

    #pragma omp parallel for schedule(dynamic, 4) num_threads(2)
    for (int pi = (int)primes.size() - 1; pi >= 0; --pi) {
        int p = primes[pi];
        if ((long long)(k - 1) * m_max * p + 2 <= best_found) continue;

        int g = primitive_root(p);
        vector<int8_t> dlog;
        build_dlog(p, g, r, dlog);

        // Must pass zero pattern (d_m = 0) first!
        if (!check_pattern(dlog, p, r, k, zero_pat.data(), strict_zero)) continue;

        for (const auto& cfg : configs) {
            if (p % cfg.m == 0) continue;
            long long val = (long long)(k - 1) * cfg.m * p + 2;
            if (val <= best_found) continue;

            bool ok = true;
            for (const auto& pat : cfg.pats) {
                if (pat == zero_pat) continue;
                if (!check_pattern(dlog, p, r, k, pat.data(), strict_zero)) {
                    ok = false;
                    break;
                }
            }
            if (ok) {
                #pragma omp critical
                {
                    if (val > best_found) {
                        best_found = val;
                        printf("  *** HIT! W(%d,%d) >= %lld (beat %lld by +%lld) : p=%d g=%d m=%d s=[",
                               r, k, val, best_lo, val - best_lo, p, g, cfg.m);
                        for (int i = 0; i < cfg.m; ++i) printf("%s%d", i ? "," : "", (int)cfg.s[i]);
                        printf("] (pats=%zu)\n", cfg.pats.size());
                        fflush(stdout);
                    }
                }
                break; // largest m for this p found
            }
        }
    }

    printf("Done W(%d,%d): best_found = %lld (vs %lld)\n\n", r, k, best_found, best_lo);
    return 0;
}
