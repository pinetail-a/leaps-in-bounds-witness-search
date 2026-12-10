#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <time.h>

static inline int comb4(int n) {
    if (n < 4) return 0;
    return n * (n - 1) * (n - 2) * (n - 3) / 24;
}

int count_k44(uint16_t row[14]) {
    int tot = 0;
    for (int r1 = 0; r1 < 14; r1++) {
        for (int r2 = r1 + 1; r2 < 14; r2++) {
            uint16_t m12 = row[r1] & row[r2];
            if (__builtin_popcount(m12) < 4) continue;
            for (int r3 = r2 + 1; r3 < 14; r3++) {
                uint16_t m123 = m12 & row[r3];
                if (__builtin_popcount(m123) < 4) continue;
                for (int r4 = r3 + 1; r4 < 14; r4++) {
                    int c = __builtin_popcount(m123 & row[r4]);
                    if (c >= 4) tot += comb4(c);
                }
            }
        }
    }
    return tot;
}

int delta_k44(uint16_t row[14], int r, int c) {
    // Flipping (r, c)
    int was1 = (row[r] >> c) & 1;
    int d = 0;
    // Only 4-tuples containing r and where all 4 have bit c!
    // Wait: if was1 == 1, flipping to 0 removes bit c from all 4-tuples containing r where all other 3 had bit c.
    // Let's just compute cost of all 4-tuples containing r before and after!
    int before = 0, after = 0;
    uint16_t row_r_new = row[r] ^ (1 << c);
    for (int r1 = 0; r1 < 14; r1++) if (r1 != r) {
        uint16_t m1_b = row[r] & row[r1];
        uint16_t m1_a = row_r_new & row[r1];
        if (__builtin_popcount(m1_b | m1_a) < 4) continue;
        for (int r2 = r1 + 1; r2 < 14; r2++) if (r2 != r) {
            uint16_t m2_b = m1_b & row[r2];
            uint16_t m2_a = m1_a & row[r2];
            if (__builtin_popcount(m2_b | m2_a) < 4) continue;
            for (int r3 = r2 + 1; r3 < 14; r3++) if (r3 != r) {
                int cb = __builtin_popcount(m2_b & row[r3]);
                int ca = __builtin_popcount(m2_a & row[r3]);
                if (cb >= 4) before += comb4(cb);
                if (ca >= 4) after += comb4(ca);
            }
        }
    }
    return after - before;
}

int main(int argc, char **argv) {
    int target = argc > 1 ? atoi(argv[1]) : 130;
    srand(time(NULL) + target);
    uint16_t row[14] = {0};
    int ones = 0;
    while (ones < target) {
        int r = rand() % 14, c = rand() % 14;
        if (!((row[r] >> c) & 1)) { row[r] |= (1 << c); ones++; }
    }
    int cur = count_k44(row);
    int best = cur;
    double T = 2.0;
    for (int step = 0; step < 300000; step++) {
        if (cur == 0) {
            printf("FOUND target=%d at step %d!\n", target, step);
            return 0;
        }
        // Pick a 1 and a 0 and swap!
        int r1, c1, r0, c0;
        do { r1 = rand() % 14; c1 = rand() % 14; } while (!((row[r1] >> c1) & 1));
        do { r0 = rand() % 14; c0 = rand() % 14; } while ((row[r0] >> c0) & 1);
        int d1 = delta_k44(row, r1, c1);
        row[r1] ^= (1 << c1);
        int d0 = delta_k44(row, r0, c0);
        int d = d1 + d0;
        if (d <= 0 || ((double)rand() / RAND_MAX) < exp(-d / T)) {
            row[r0] ^= (1 << c0);
            cur += d;
            if (cur < best) best = cur;
        } else {
            row[r1] ^= (1 << c1);
        }
        if (step % 1000 == 0) T *= 0.99;
        if (T < 0.05) T = 0.5;
    }
    printf("target=%d: best K44 = %d\n", target, best);
    return 0;
}
