// Hadamard maximal determinant n=65, 3-normalized search.
// nu(H) = max over row triples {a,b,c} of sum_i |(Hc)_i|,
//   c_j = H[a][j]*H[b][j]*H[c][j]   (triple rows contribute 0)
// OS lift det = 2^64 * mu * 16^31, mu=(128+nu)/4. Incumbent mu=152 (nu=480).
//
// THEORY: 3-normalize: other 61 rows have block sums (t,t,t,t), t even,
// row sum s=4t, s multiple of 8. sum s_i^2 = 64^2 over 61 rows.
// With u_i=|s_i|/8: sum u_i^2=64, nu=8*sum u_i. sum u_i=61 is impossible
// (sum(u^2-u)=3 has no solution in nonnegative integers), so nu values near
// the top are ...,448,464,480,496 (step 16). Cap nu<=496 (spectrum
// 0^3,8^60,16^1), and beating mu=152 needs nu=496 exactly (mu=156),
// not merely nu>=484. nu=480 spectrum: 0^6,8^56,16^2 (incl. triple zeros).
//
// Modes:
//   deterministic <seed>
//   gs_sa    <group> <secs> <seed>   Goethals-Seidel SA, group order 16
//   gs_mitm  <group> <secs> <seed>   uniform sampling of GS seq quadruples
//                                    via PAF-vector meet-in-the-middle
//   doubling <secs> <seed>           [[A,B],[A,-B]], A,B Hadamard-32 variants
//   direct   <target_nu> <secs> <seed>  SA on 3-normalized form, fixed
//                                    block-sum spectrum
// Groups: Z16, Z8xZ2, Z4xZ4, Z4xZ2xZ2, Z2^4
#include <bits/stdc++.h>
using namespace std;

static string nowstr() {
  time_t t = time(nullptr); char buf[64];
  strftime(buf, sizeof buf, "%Y-%m-%dT%H:%M:%S%z", localtime(&t));
  return buf;
}
using Rows = array<uint64_t, 64>;  // bit j set <=> entry -1
struct NuRes { int nu; array<int,3> triple; map<int,int> spectrum; };
static NuRes nuMax(const Rows &rb) {
  NuRes best{-1, {0,0,0}, {}};
  for (int a = 0; a < 64; a++) for (int b = a+1; b < 64; b++) {
    uint64_t ab = rb[a] ^ rb[b];
    for (int c = b+1; c < 64; c++) {
      uint64_t cc = ab ^ rb[c];
      int nu = 0;
      for (int i = 0; i < 64; i++) nu += abs(64 - 2*__builtin_popcountll(rb[i] ^ cc));
      if (nu > best.nu) { best.nu = nu; best.triple = {a,b,c}; if (nu >= 496) goto done; }
    }
  }
 done:
  auto [a,b,c] = best.triple;
  uint64_t cc = rb[a] ^ rb[b] ^ rb[c];
  int check = 0;
  for (int i = 0; i < 64; i++) {
    int s = 64 - 2*__builtin_popcountll(rb[i] ^ cc);
    best.spectrum[abs(s)]++; check += abs(s);
  }
  if (check != best.nu) { fprintf(stderr, "FATAL nu mismatch %d vs %d\n", check, best.nu); exit(2); }
  return best;
}
static bool isHadamard(const Rows &rb) {
  for (int i = 0; i < 64; i++) for (int k = 0; k < 64; k++) {
    int s = 64 - 2*__builtin_popcountll(rb[i] ^ rb[k]);
    if (s != (i == k ? 64 : 0)) return false;
  }
  return true;
}
static string spectrumStr(const map<int,int> &sp) {
  string s; for (auto &kv : sp) { if (!s.empty()) s += ","; s += to_string(kv.first) + "^" + to_string(kv.second); }
  return s;
}
static string distStr(const map<int,long long> &d) {
  string s; for (auto &kv : d) { if (!s.empty()) s += " "; s += to_string(kv.first) + "^" + to_string(kv.second); }
  return s;
}
using MatI = vector<vector<int>>;
static Rows rowsOf(const MatI &H) {
  Rows rb{}; rb.fill(0);
  for (int i = 0; i < 64; i++) for (int j = 0; j < 64; j++) if (H[i][j] < 0) rb[i] |= 1ULL << j;
  return rb;
}
static void saveMatrix(const string &path, const Rows &rb, const string &header) {
  FILE *f = fopen(path.c_str(), "w");
  if (!f) { fprintf(stderr, "FATAL cannot write %s\n", path.c_str()); exit(2); }
  fprintf(f, "# %s\n", header.c_str());
  for (int i = 0; i < 64; i++) {
    for (int j = 0; j < 64; j++) fputc((rb[i] >> j & 1ULL) ? '-' : '+', f);
    fputc('\n', f);
  }
  fclose(f);
  printf("[%s] SAVED %s (%s)\n", nowstr().c_str(), path.c_str(), header.c_str()); fflush(stdout);
}
// Report one named matrix; returns nu. Fatal if not Hadamard.
static int reportH(const string &label, const MatI &H) {
  Rows rb = rowsOf(H);
  bool ok = isHadamard(rb);
  NuRes r = nuMax(rb);
  printf("[%s] %s hadamard=%d triples=41664 nu_max=%d mu=%.1f best_triple=%d,%d,%d spectrum={%s}\n",
         nowstr().c_str(), label.c_str(), (int)ok, r.nu, (128.0 + r.nu) / 4,
         r.triple[0], r.triple[1], r.triple[2], spectrumStr(r.spectrum).c_str());
  fflush(stdout);
  if (!ok) { fprintf(stderr, "FATAL not Hadamard: %s\n", label.c_str()); exit(2); }
  if (r.nu >= 480) saveMatrix("best65_" + label + "_" + to_string(r.nu) + ".txt", rb, label + " nu=" + to_string(r.nu));
  return r.nu;
}

// ---------- small Hadamard matrices (int) ----------
static MatI sylvester(int n) {
  MatI H = {{1}};
  while ((int)H.size() < n) {
    int m = H.size(); MatI G(2*m, vector<int>(2*m));
    for (int i = 0; i < m; i++) for (int j = 0; j < m; j++) {
      G[i][j] = H[i][j]; G[i][m+j] = H[i][j]; G[m+i][j] = H[i][j]; G[m+i][m+j] = -H[i][j];
    }
    H = G;
  }
  return H;
}
static MatI paleyI(int p) {  // order p+1, p=31 -> 32
  vector<int> qr(p, 0); for (int i = 1; i < p; i++) qr[i*i % p] = 1;
  auto chi = [&](int x) { x = ((x % p) + p) % p; return x == 0 ? 0 : (qr[x] ? 1 : -1); };
  MatI H(p+1, vector<int>(p+1, 0)); H[0][0] = 1;
  for (int j = 0; j < p; j++) { H[0][1+j] = 1; H[1+j][0] = -1; }
  for (int i = 0; i < p; i++) for (int j = 0; j < p; j++) H[1+i][1+j] = chi(j - i) + (i == j);
  return H;
}
static MatI kronecker(const MatI &A, const MatI &B) {
  int n = A.size(), m = B.size(); MatI H(n*m, vector<int>(n*m));
  for (int i = 0; i < n; i++) for (int j = 0; j < n; j++)
    for (int a = 0; a < m; a++) for (int b = 0; b < m; b++)
      H[i*m+a][j*m+b] = A[i][j] * B[a][b];
  return H;
}
static MatI transposeI(const MatI &H) {
  int n = H.size(); MatI T(n, vector<int>(n));
  for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) T[i][j] = H[j][i];
  return T;
}
static MatI randEquiv(const MatI &H, mt19937_64 &rng) {
  int n = H.size(); vector<int> rp(n), cp(n); iota(rp.begin(), rp.end(), 0); iota(cp.begin(), cp.end(), 0);
  shuffle(rp.begin(), rp.end(), rng); shuffle(cp.begin(), cp.end(), rng);
  vector<int> rs(n), cs(n);
  for (int i = 0; i < n; i++) { rs[i] = (rng() & 1) ? 1 : -1; cs[i] = (rng() & 1) ? 1 : -1; }
  MatI G(n, vector<int>(n));
  for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) G[i][j] = rs[i] * cs[j] * H[rp[i]][cp[j]];
  return G;
}

// ---------- groups of order 16, GS / Williamson ----------
struct Group {
  string name; vector<int> dims; int add[16][16]; int neg[16]; vector<int> reps;
};
static Group makeGroup(const string &name, vector<int> dims) {
  Group G; G.name = name; G.dims = dims;
  auto coords = [&](int x) { vector<int> c; for (int d : dims) { c.push_back(x % d); x /= d; } return c; };
  auto encode = [&](vector<int> c) { int x = 0, mul = 1; for (size_t i = 0; i < dims.size(); i++) { x += c[i] * mul; mul *= dims[i]; } return x; };
  for (int x = 0; x < 16; x++) {
    auto cx = coords(x); vector<int> cn = cx;
    for (size_t i = 0; i < dims.size(); i++) cn[i] = (dims[i] - cx[i]) % dims[i];
    G.neg[x] = encode(cn);
    for (int y = 0; y < 16; y++) {
      auto cy = coords(y); vector<int> cs = cx;
      for (size_t i = 0; i < dims.size(); i++) cs[i] = (cx[i] + cy[i]) % dims[i];
      G.add[x][y] = encode(cs);
    }
  }
  vector<int> seen(16, 0);
  for (int h = 1; h < 16; h++) if (!seen[h]) { G.reps.push_back(h); seen[h] = 1; seen[G.neg[h]] = 1; }
  return G;
}
static Group groupByName(const string &name) {
  if (name == "Z16") return makeGroup(name, {16});
  if (name == "Z8xZ2") return makeGroup(name, {8, 2});
  if (name == "Z4xZ4") return makeGroup(name, {4, 4});
  if (name == "Z4xZ2xZ2") return makeGroup(name, {4, 2, 2});
  if (name == "Z2^4") return makeGroup(name, {2, 2, 2, 2});
  fprintf(stderr, "unknown group %s\n", name.c_str()); exit(2);
}
// seq[q][g] in {+1,-1}; GS array blocks:
// A_{x,y}=a[y-x], BR_{x,y}=b[-x-y], B^T R_{x,y}=b[x+y]
static Rows gsRows(const Group &G, const int seq[4][16]) {
  auto blk = [&](int q, int kind, int x, int y) -> int {
    if (kind == 0) return seq[q][G.add[y][G.neg[x]]];
    if (kind == 1) return seq[q][G.neg[G.add[x][y]]];
    return seq[q][G.add[x][y]];
  };
  static const int spec[4][4][3] = {
    {{0,0,1},{1,1,1},{2,1,1},{3,1,1}},
    {{1,1,-1},{0,0,1},{3,2,-1},{2,2,1}},
    {{2,1,-1},{3,2,1},{0,0,1},{1,2,-1}},
    {{3,1,-1},{2,2,-1},{1,2,1},{0,0,1}}};
  Rows rb{}; rb.fill(0);
  for (int bi = 0; bi < 4; bi++) for (int bj = 0; bj < 4; bj++)
    for (int x = 0; x < 16; x++) for (int y = 0; y < 16; y++) {
      int v = spec[bi][bj][2] * blk(spec[bi][bj][0], spec[bi][bj][1], x, y);
      if (v < 0) rb[bi*16+x] |= 1ULL << (bj*16+y);
    }
  return rb;
}
static Rows willRows(const Group &G, const int seq[4][16]) {
  static const int spec[4][4][2] = {
    {{0,1},{1,1},{2,1},{3,1}}, {{1,-1},{0,1},{3,-1},{2,1}},
    {{2,-1},{3,1},{0,1},{1,-1}}, {{3,-1},{2,-1},{1,1},{0,1}}};
  Rows rb{}; rb.fill(0);
  for (int bi = 0; bi < 4; bi++) for (int bj = 0; bj < 4; bj++)
    for (int x = 0; x < 16; x++) for (int y = 0; y < 16; y++) {
      int v = spec[bi][bj][1] * seq[spec[bi][bj][0]][G.add[y][G.neg[x]]];
      if (v < 0) rb[bi*16+x] |= 1ULL << (bj*16+y);
    }
  return rb;
}
static Rows transposeRows(const Rows &rb) {
  Rows T{}; T.fill(0);
  for (int i = 0; i < 64; i++) for (int j = 0; j < 64; j++)
    if (rb[i] >> j & 1ULL) T[j] |= 1ULL << i;
  return T;
}
static string seqStr(const int seq[4][16]) {
  string s; for (int q = 0; q < 4; q++) { if (q) s += '/'; for (int i = 0; i < 16; i++) s += seq[q][i] > 0 ? '+' : '-'; }
  return s;
}
static void seqFromMasks(const int masks[4], int seq[4][16]) {
  for (int q = 0; q < 4; q++) for (int i = 0; i < 16; i++) seq[q][i] = ((masks[q] >> i) & 1) ? 1 : -1;
}

// ---------- deterministic families ----------
static void deterministic(uint64_t seed) {
  mt19937_64 rng(seed);
  printf("[%s] === deterministic families seed=%llu ===\n", nowstr().c_str(), (unsigned long long)seed);
  printf("THEORY cap nu<=496; nu in {...,448,464,480,496} near top; record needs nu=496 (mu=156); incumbent mu=152 (nu=480)\n");
  reportH("Sylvester64", sylvester(64));
  reportH("Kron_H8xH8", kronecker(sylvester(8), sylvester(8)));
  reportH("Kron_Syl16xH4", kronecker(sylvester(16), sylvester(4)));
  reportH("Kron_Paley32xH2", kronecker(paleyI(31), sylvester(2)));
  reportH("Kron_Syl32xH2", kronecker(sylvester(32), sylvester(2)));

  // Bent Maiorana-McFarland: f(x,y)=<x,pi(y)>+g(y), H_{u,v}=(-1)^{f(u xor v)}
  {
    map<int,long long> dist; int best = -1; int N = 20000;
    for (int trial = 0; trial < N; trial++) {
      int pi[8] = {0,1,2,3,4,5,6,7}; shuffle(pi, pi+8, rng);
      int g[8]; for (int i = 0; i < 8; i++) g[i] = rng() & 1;
      auto f = [&](int u) { int x = u >> 3, y = u & 7; return (__builtin_popcount(x & pi[y]) & 1) ^ g[y]; };
      Rows rb{}; rb.fill(0);
      for (int u = 0; u < 64; u++) for (int v = 0; v < 64; v++) if (f(u ^ v)) rb[u] |= 1ULL << v;
      if (trial < 5 && !isHadamard(rb)) { fprintf(stderr, "FATAL bentMM not Hadamard\n"); exit(2); }
      int nu = nuMax(rb).nu; dist[nu]++; best = max(best, nu);
    }
    printf("[%s] BentMM random pi,g N=%d nu dist: %s best=%d\n", nowstr().c_str(), N, distStr(dist).c_str(), best);
  }
  // Bent monomials over GF(64), f(x)=Tr(a x^d), H_{u,v}=(-1)^{f(u+v)}
  {
    // GF(2^6) mod x^6+x+1
    auto mul = [](int a, int b) {
      int r = 0; while (b) { if (b & 1) r ^= a; b >>= 1; a <<= 1; if (a & 64) a ^= 0b1000011; }
      return r & 63;
    };
    auto pw = [&](int a, int e) { int r = 1; while (e) { if (e & 1) r = mul(r, a); a = mul(a, a); e >>= 1; } return r; };
    auto tr = [&](int a) { int s = 0, x = a; for (int i = 0; i < 6; i++) { s ^= x; x = mul(x, x); } return s & 1; };
    map<int,long long> dist; int had = 0, tot = 0; string examples;
    for (int d = 1; d <= 62; d++) for (int a = 1; a < 64; a++) {
      tot++;
      int fv[64]; for (int x = 0; x < 64; x++) fv[x] = tr(mul(a, pw(x, d)));
      Rows rb{}; rb.fill(0);
      for (int u = 0; u < 64; u++) for (int v = 0; v < 64; v++) if (fv[u ^ v]) rb[u] |= 1ULL << v;
      if (!isHadamard(rb)) continue;
      had++; int nu = nuMax(rb).nu; dist[nu]++;
      if ((int)examples.size() < 200) examples += " d=" + to_string(d) + ",a=" + to_string(a) + ":nu" + to_string(nu);
    }
    printf("[%s] BentMonomial GF64 Tr(a x^d): %d/%d Hadamard, nu dist: %s examples:%s\n",
           nowstr().c_str(), had, tot, distStr(dist).c_str(), examples.c_str());
  }
  // Williamson m=16 exhaustive (symmetric seqs, MITM)
  {
    struct S { array<int,16> a; array<int,8> paf; };
    vector<S> seqs;
    for (int mask = 0; mask < 512; mask++) {
      S s; int bit[9]; for (int k = 0; k < 9; k++) bit[k] = ((mask >> k) & 1) ? 1 : -1;
      s.a[0] = bit[0]; s.a[8] = bit[8];
      for (int k = 1; k <= 7; k++) { s.a[k] = bit[k]; s.a[16-k] = bit[k]; }
      for (int sh = 1; sh <= 8; sh++) { int v = 0; for (int i = 0; i < 16; i++) v += s.a[i] * s.a[(i+sh) % 16]; s.paf[sh-1] = v; }
      seqs.push_back(s);
    }
    map<array<int,8>, vector<pair<int,int>>> mp;
    for (int i = 0; i < 512; i++) for (int j = i; j < 512; j++) {
      array<int,8> v; for (int k = 0; k < 8; k++) v[k] = seqs[i].paf[k] + seqs[j].paf[k];
      mp[v].push_back({i, j});
    }
    set<array<int,4>> quadset;
    for (auto &kv : mp) {
      array<int,8> need; for (int k = 0; k < 8; k++) need[k] = -kv.first[k];
      auto it = mp.find(need); if (it == mp.end()) continue;
      for (auto p1 : kv.second) for (auto p2 : it->second) {
        array<int,4> q = {p1.first, p1.second, p2.first, p2.second};
        sort(q.begin(), q.end()); quadset.insert(q);
      }
    }
    Group Z16 = groupByName("Z16");
    map<string, map<int,long long>> dist; map<string,int> best; map<string,string> bestseq;
    map<int,long long> shiftDist; int shiftBest = -1;
    for (auto q : quadset) {
      int seq[4][16]; for (int t = 0; t < 4; t++) for (int i = 0; i < 16; i++) seq[t][i] = seqs[q[t]].a[i];
      vector<pair<string,Rows>> hs = {{"Williamson", willRows(Z16, seq)},
                                      {"Williamson^T", transposeRows(willRows(Z16, seq))},
                                      {"GSsym", gsRows(Z16, seq)},
                                      {"GSsym^T", transposeRows(gsRows(Z16, seq))}};
      for (auto &pr : hs) {
        if (!isHadamard(pr.second)) { fprintf(stderr, "FATAL %s not Hadamard\n", pr.first.c_str()); exit(2); }
        int nu = nuMax(pr.second).nu; dist[pr.first][nu]++;
        if (nu > best[pr.first]) { best[pr.first] = nu; bestseq[pr.first] = seqStr(seq); }
      }
      // 16 random relative shifts, GS only (shifted seqs lose symmetry)
      for (int t = 0; t < 16; t++) {
        int sh[4] = {0, (int)(rng() % 16), (int)(rng() % 16), (int)(rng() % 16)};
        int s2[4][16]; for (int qq = 0; qq < 4; qq++) for (int i = 0; i < 16; i++) s2[qq][i] = seq[qq][(i + sh[qq]) % 16];
        int nu = nuMax(gsRows(Z16, s2)).nu; shiftDist[nu]++; shiftBest = max(shiftBest, nu);
      }
    }
    printf("[%s] Williamson m=16 exhaustive: %zu quads (sorted seq indices, a0 sign free; per-seq sign flips already in enumeration)\n",
           nowstr().c_str(), quadset.size());
    for (auto &kv : dist)
      printf("[%s]   %s best=%d dist: %s bestseq=%s\n", nowstr().c_str(), kv.first.c_str(), best[kv.first],
             distStr(kv.second).c_str(), bestseq[kv.first].c_str());
    printf("[%s]   GSsym random relative shifts (16/quad) best=%d dist: %s\n",
           nowstr().c_str(), shiftBest, distStr(shiftDist).c_str());
  }
  // Kronecker with H16 / H32 variants from Williamson/GS small cases + bent
  {
    // H16 bases: Sylvester, bentMM16 random x20, Williamson m=4 quads
    vector<pair<string,MatI>> h16;
    h16.push_back({"Syl16", sylvester(16)});
    for (int t = 0; t < 20; t++) {
      int pi[4] = {0,1,2,3}; shuffle(pi, pi+4, rng); int g[4];
      for (int i = 0; i < 4; i++) g[i] = rng() & 1;
      MatI H(16, vector<int>(16));
      auto f = [&](int u) { int x = u >> 2, y = u & 3; return (__builtin_popcount(x & pi[y]) & 1) ^ g[y]; };
      for (int u = 0; u < 16; u++) for (int v = 0; v < 16; v++) H[u][v] = f(u ^ v) ? -1 : 1;
      h16.push_back({"BentMM16_" + to_string(t), H});
    }
    // Williamson m=4: symmetric seqs a=(a0,a1,a2,a1), 8 seqs, PAF shifts1,2
    {
      struct S { array<int,4> a; array<int,2> paf; };
      vector<S> ss;
      for (int mask = 0; mask < 8; mask++) {
        S s; s.a = {((mask&1)?1:-1), ((mask&2)?1:-1), ((mask&4)?1:-1), ((mask&2)?1:-1)};
        for (int sh = 1; sh <= 2; sh++) { int v = 0; for (int i = 0; i < 4; i++) v += s.a[i] * s.a[(i+sh)%4]; s.paf[sh-1] = v; }
        ss.push_back(s);
      }
      int cnt = 0;
      for (int i = 0; i < 8; i++) for (int j = 0; j < 8; j++) for (int k = 0; k < 8; k++) for (int l = 0; l < 8; l++) {
        bool ok = true;
        for (int t = 0; t < 2; t++) if (ss[i].paf[t] + ss[j].paf[t] + ss[k].paf[t] + ss[l].paf[t] != 0) ok = false;
        if (!ok) continue;
        cnt++;
        if (cnt > 40) continue;
        int seq[4][4]; const S* arr[4] = {&ss[i], &ss[j], &ss[k], &ss[l]};
        for (int q = 0; q < 4; q++) for (int x = 0; x < 4; x++) seq[q][x] = arr[q]->a[x];
        // Williamson array order16
        auto circ = [&](int q, int x, int y) { return seq[q][(y - x + 4) % 4]; };
        static const int spec[4][4][2] = {{{0,1},{1,1},{2,1},{3,1}},{{1,-1},{0,1},{3,-1},{2,1}},{{2,-1},{3,1},{0,1},{1,-1}},{{3,-1},{2,-1},{1,1},{0,1}}};
        MatI H(16, vector<int>(16));
        for (int bi = 0; bi < 4; bi++) for (int bj = 0; bj < 4; bj++)
          for (int x = 0; x < 4; x++) for (int y = 0; y < 4; y++)
            H[bi*4+x][bj*4+y] = spec[bi][bj][1] * circ(spec[bi][bj][0], x, y);
        h16.push_back({"Will16_" + to_string(cnt), H});
      }
      printf("[%s] Williamson m=4 ordered quads=%d (first 40 used as H16 bases)\n", nowstr().c_str(), cnt);
    }
    map<int,long long> dist; int best = -1; string bestName;
    for (auto &pr : h16) {
      int nu = reportH("Kron_" + pr.first + "xH4", kronecker(pr.second, sylvester(4)));
      dist[nu]++; if (nu > best) { best = nu; bestName = pr.first; }
    }
    printf("[%s] Kronecker H16xH4: %zu bases best=%d (%s) dist: %s\n",
           nowstr().c_str(), h16.size(), best, bestName.c_str(), distStr(dist).c_str());
    // H32 bases x H2: Sylvester, Paley, Kron H16xH2 (above bases), transpose Paley
    vector<pair<string,MatI>> h32 = {{"Syl32", sylvester(32)}, {"Paley32", paleyI(31)}, {"Paley32T", transposeI(paleyI(31))}};
    for (auto &pr : h16) h32.push_back({pr.first + "xH2", kronecker(pr.second, sylvester(2))});
    dist.clear(); best = -1;
    for (auto &pr : h32) {
      int nu = reportH("Kron_" + pr.first + "xH2", kronecker(pr.second, sylvester(2)));
      dist[nu]++; if (nu > best) { best = nu; bestName = pr.first; }
    }
    printf("[%s] Kronecker H32xH2: %zu bases best=%d (%s) dist: %s\n",
           nowstr().c_str(), h32.size(), best, bestName.c_str(), distStr(dist).c_str());
  }
  // Weaving samples: W_{i,j} = Hs[i][j] * A_i (row) or Hs[i][j] * B_j (col),
  // A_i/B_j random equivalence representatives of base_t.
  {
    struct Cfg { int s, t; MatI bs, bt; string name; };
    vector<Cfg> cfgs = {{8,8,sylvester(8),sylvester(8),"8x8"},
                        {16,4,sylvester(16),sylvester(4),"16x4"},
                        {4,16,sylvester(4),sylvester(16),"4x16"},
                        {32,2,paleyI(31),sylvester(2),"32x2Paley"},
                        {2,32,sylvester(2),paleyI(31),"2x32Paley"},
                        {2,32,sylvester(2),sylvester(32),"2x32Syl"}};
    for (auto &cfg : cfgs) for (int mode = 0; mode < 2; mode++) {
      map<int,long long> dist; int N = 2000;
      for (int trial = 0; trial < N; trial++) {
        MatI Hs = randEquiv(cfg.bs, rng);
        vector<MatI> A; for (int i = 0; i < cfg.s; i++) A.push_back(randEquiv(cfg.bt, rng));
        MatI W(64, vector<int>(64));
        for (int i = 0; i < cfg.s; i++) for (int j = 0; j < cfg.s; j++) {
          const MatI &blk = (mode == 0 ? A[i] : A[j]);
          for (int x = 0; x < cfg.t; x++) for (int y = 0; y < cfg.t; y++)
            W[i*cfg.t+x][j*cfg.t+y] = Hs[i][j] * blk[x][y];
        }
        Rows rb = rowsOf(W);
        if (trial < 3 && !isHadamard(rb)) { fprintf(stderr, "FATAL weave not Hadamard\n"); exit(2); }
        dist[nuMax(rb).nu]++;
      }
      printf("[%s] Weave %s mode=%s N=%d nu dist: %s\n", nowstr().c_str(), cfg.name.c_str(),
             mode == 0 ? "row" : "col", N, distStr(dist).c_str());
      fflush(stdout);
    }
  }
  printf("[%s] === deterministic done ===\n", nowstr().c_str()); fflush(stdout);
}

// ---------- GS SA ----------
static bool saSolve(const Group &G, mt19937_64 &rng, int seq[4][16], long long &steps) {
  int R = G.reps.size();
  for (int restart = 0; restart < 100000; restart++) {
    for (int q = 0; q < 4; q++) for (int i = 0; i < 16; i++) seq[q][i] = (rng() & 1) ? 1 : -1;
    int T[16] = {0};
    for (int q = 0; q < 4; q++) for (int ri = 0; ri < R; ri++) {
      int h = G.reps[ri], v = 0;
      for (int g = 0; g < 16; g++) v += seq[q][g] * seq[q][G.add[g][h]];
      T[ri] += v;
    }
    long long E = 0; for (int ri = 0; ri < R; ri++) E += (long long)T[ri] * T[ri];
    const int maxSteps = 300000;
    for (int step = 0; step < maxSteps && E > 0; step++) {
      steps++;
      double temp = 16.0 * pow(0.05 / 16.0, (double)step / maxSteps);
      int q = rng() % 4, p = rng() % 16, delta[16] = {0};
      for (int ri = 0; ri < R; ri++) {
        int h = G.reps[ri];
        delta[ri] = -2 * seq[q][p] * (seq[q][G.add[p][h]] + seq[q][G.add[p][G.neg[h]]]);
      }
      long long dE = 0;
      for (int ri = 0; ri < R; ri++) { long long nt = T[ri] + delta[ri]; dE += nt*nt - (long long)T[ri]*T[ri]; }
      if (dE <= 0 || uniform_real_distribution<double>(0,1)(rng) < exp(-(double)dE / temp)) {
        for (int ri = 0; ri < R; ri++) T[ri] += delta[ri];
        E += dE; seq[q][p] *= -1;
      }
    }
    if (E == 0) return true;
  }
  return false;
}
static void gs_sa(const string &gname, double secs, uint64_t seed) {
  Group G = groupByName(gname); mt19937_64 rng(seed);
  printf("[%s] === GS SA group=%s secs=%.0f seed=%llu reps=%zu ===\n",
         nowstr().c_str(), gname.c_str(), secs, (unsigned long long)seed, G.reps.size()); fflush(stdout);
  auto t0 = chrono::steady_clock::now();
  map<int,long long> dist, distT; long long sols = 0, steps = 0; int best = -1; string bestSeq;
  while (chrono::duration<double>(chrono::steady_clock::now() - t0).count() < secs) {
    int seq[4][16];
    if (!saSolve(G, rng, seq, steps)) { printf("SA FAIL\n"); break; }
    sols++;
    Rows rb = gsRows(G, seq);
    if (sols <= 20 || sols % 1000 == 0) {
      if (!isHadamard(rb)) { fprintf(stderr, "FATAL GS SA not Hadamard\n"); exit(2); }
    }
    NuRes r = nuMax(rb); dist[r.nu]++;
    if (sols % 10 == 0) distT[nuMax(transposeRows(rb)).nu]++;
    if (r.nu > best) {
      best = r.nu; bestSeq = seqStr(seq);
      printf("[%s] GS SA %s sol=%lld new best nu=%d triple=%d,%d,%d spectrum={%s} seq=%s elapsed=%.1f\n",
             nowstr().c_str(), gname.c_str(), sols, best, r.triple[0], r.triple[1], r.triple[2],
             spectrumStr(r.spectrum).c_str(), bestSeq.c_str(),
             chrono::duration<double>(chrono::steady_clock::now() - t0).count()); fflush(stdout);
      if (best >= 480) saveMatrix("best65_gs_sa_" + gname + "_" + to_string(best) + ".txt", rb,
                                   "GS SA " + gname + " seq=" + bestSeq);
    }
  }
  double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
  printf("[%s] GS SA %s DONE sols=%lld steps=%lld elapsed=%.1f rate=%.1f/s best=%d bestseq=%s\n",
         nowstr().c_str(), gname.c_str(), sols, steps, el, sols / el, best, bestSeq.c_str());
  printf("[%s] GS SA %s nu dist: %s\n", nowstr().c_str(), gname.c_str(), distStr(dist).c_str());
  printf("[%s] GS SA %s GS^T (every 10th) nu dist: %s\n", nowstr().c_str(), gname.c_str(), distStr(distT).c_str());
  fflush(stdout);
}

// ---------- GS MITM uniform sampler ----------
struct Hash128 {
  size_t operator()(unsigned __int128 x) const {
    uint64_t lo = (uint64_t)x, hi = (uint64_t)(x >> 64);
    return std::hash<uint64_t>{}(lo * 1000000007ULL ^ hi);
  }
};
static void gs_mitm(const string &gname, double secs, uint64_t seed) {
  Group G = groupByName(gname); mt19937_64 rng(seed);
  int R = G.reps.size();
  printf("[%s] === GS MITM group=%s secs=%.0f seed=%llu reps=%d building sampler ===\n",
         nowstr().c_str(), gname.c_str(), secs, (unsigned long long)seed, R); fflush(stdout);
  auto tb = chrono::steady_clock::now();
  // PAF vector per seq mask, bucket by vector
  unordered_map<unsigned __int128, int, Hash128> vecIndex;
  vector<vector<int>> buckets; vector<array<int,16>> vecVals;
  for (int mask = 0; mask < 65536; mask++) {
    int a[16]; for (int i = 0; i < 16; i++) a[i] = ((mask >> i) & 1) ? 1 : -1;
    unsigned __int128 key = 0; array<int,16> vals{}; vals.fill(0);
    for (int ri = 0; ri < R; ri++) {
      int h = G.reps[ri], v = 0;
      for (int g = 0; g < 16; g++) v += a[g] * a[G.add[g][h]];
      vals[ri] = v; key |= (unsigned __int128)(v + 16) << (6 * ri);
    }
    auto it = vecIndex.find(key);
    int idx;
    if (it == vecIndex.end()) { idx = buckets.size(); vecIndex[key] = idx; buckets.push_back({}); vecVals.push_back(vals); }
    else idx = it->second;
    buckets[idx].push_back(mask);
  }
  int V = buckets.size();
  // vector pairs sorted by pair-sum key (7 bits per rep, offset 32)
  struct PairE { unsigned __int128 key; uint16_t i, j; };
  vector<PairE> pairs; pairs.reserve((size_t)V * V);
  auto pairKey = [&](int i, int j) {
    unsigned __int128 key = 0;
    for (int ri = 0; ri < R; ri++) key |= (unsigned __int128)(vecVals[i][ri] + vecVals[j][ri] + 32) << (7 * ri);
    return key;
  };
  for (int i = 0; i < V; i++) for (int j = 0; j < V; j++) pairs.push_back({pairKey(i, j), (uint16_t)i, (uint16_t)j});
  sort(pairs.begin(), pairs.end(), [](const PairE &a, const PairE &b) { return a.key < b.key; });
  unordered_map<unsigned __int128, pair<int,int>, Hash128> rangeMap;
  rangeMap.reserve(pairs.size() / 4);
  for (size_t s = 0; s < pairs.size(); ) {
    size_t e = s; while (e < pairs.size() && pairs[e].key == pairs[s].key) e++;
    rangeMap[pairs[s].key] = {(int)s, (int)e}; s = e;
  }
  // vector quadruples with weight = product of bucket sizes (uniform over seq quads)
  struct Quad { uint16_t v[4]; long double cum; };
  vector<Quad> quads; quads.reserve(300000);
  long double totalW = 0;
  for (auto &pe : pairs) {
    unsigned __int128 need = 0;
    for (int ri = 0; ri < R; ri++) {
      int field = (int)((pe.key >> (7 * ri)) & 127);
      need |= (unsigned __int128)(64 - field) << (7 * ri);
    }
    auto it = rangeMap.find(need);
    if (it == rangeMap.end()) continue;
    for (int t = it->second.first; t < it->second.second; t++) {
      Quad q; q.v[0] = pe.i; q.v[1] = pe.j; q.v[2] = pairs[t].i; q.v[3] = pairs[t].j;
      long double w = (long double)buckets[q.v[0]].size() * buckets[q.v[1]].size() *
                      buckets[q.v[2]].size() * buckets[q.v[3]].size();
      totalW += w; q.cum = totalW; quads.push_back(q);
    }
  }
  pairs.clear(); pairs.shrink_to_fit(); rangeMap.clear();
  printf("[%s] GS MITM %s sampler built: PAF vecs=%d vector quads=%zu seq quads=%.6Le build=%.1fs\n",
         nowstr().c_str(), gname.c_str(), V, quads.size(), totalW,
         chrono::duration<double>(chrono::steady_clock::now() - tb).count()); fflush(stdout);
  if (quads.empty()) { fprintf(stderr, "FATAL no GS quads for %s\n", gname.c_str()); exit(2); }

  auto t0 = chrono::steady_clock::now();
  map<int,long long> dist, distT; long long trials = 0; int best = -1; string bestSeq; int bestSeqArr[4][16];
  double lastLog = 0;
  while (true) {
    double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    if (el >= secs) break;
    if (el - lastLog >= 60) {
      lastLog = el;
      printf("[%s] GS MITM %s progress trials=%lld elapsed=%.0f rate=%.0f/s best=%d dist: %s\n",
             nowstr().c_str(), gname.c_str(), trials, el, trials / max(el, 1.0), best, distStr(dist).c_str());
      fflush(stdout);
    }
    long double r = uniform_real_distribution<long double>(0, totalW)(rng);
    int lo = 0, hi = (int)quads.size() - 1;
    while (lo < hi) { int mid = (lo + hi) / 2; if (quads[mid].cum <= r) lo = mid + 1; else hi = mid; }
    int masks[4];
    for (int q = 0; q < 4; q++) { auto &bk = buckets[quads[lo].v[q]]; masks[q] = bk[rng() % bk.size()]; }
    int seq[4][16]; seqFromMasks(masks, seq);
    Rows rb = gsRows(G, seq);
    trials++;
    if (trials <= 20 || trials % 100000 == 0) {
      if (!isHadamard(rb)) { fprintf(stderr, "FATAL GS MITM not Hadamard\n"); exit(2); }
    }
    NuRes res = nuMax(rb); dist[res.nu]++;
    if (trials % 100 == 0) distT[nuMax(transposeRows(rb)).nu]++;
    if (res.nu > best) {
      best = res.nu; bestSeq = seqStr(seq); memcpy(bestSeqArr, seq, sizeof seq);
      printf("[%s] GS MITM %s trial=%lld new best nu=%d triple=%d,%d,%d spectrum={%s} seq=%s elapsed=%.1f\n",
             nowstr().c_str(), gname.c_str(), trials, best, res.triple[0], res.triple[1], res.triple[2],
             spectrumStr(res.spectrum).c_str(), bestSeq.c_str(), el); fflush(stdout);
      if (best >= 480) saveMatrix("best65_gs_mitm_" + gname + "_" + to_string(best) + ".txt", rb,
                                   "GS MITM " + gname + " seq=" + bestSeq);
      if (best >= 496) printf("[%s] *** WIN nu=496 mu=156 GS MITM %s seq=%s ***\n",
                              nowstr().c_str(), gname.c_str(), bestSeq.c_str());
    }
  }
  double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
  printf("[%s] GS MITM %s DONE trials=%lld elapsed=%.1f rate=%.0f/s best=%d bestseq=%s\n",
         nowstr().c_str(), gname.c_str(), trials, el, trials / el, best, bestSeq.c_str());
  printf("[%s] GS MITM %s nu dist: %s\n", nowstr().c_str(), gname.c_str(), distStr(dist).c_str());
  printf("[%s] GS MITM %s GS^T (every 100th) nu dist: %s\n", nowstr().c_str(), gname.c_str(), distStr(distT).c_str());
  // Transforms of best seq: transpose, exhaustive relative translations,
  // sign flips, seq permutations, reversal (seq[g]->seq[-g]).
  if (best > 0) {
    map<int,long long> td; int tbest = -1;
    auto evalSeq = [&](const int seq[4][16]) {
      int nu = nuMax(gsRows(G, seq)).nu; td[nu]++; tbest = max(tbest, nu);
      int nut = nuMax(transposeRows(gsRows(G, seq))).nu; td[nut]++; tbest = max(tbest, nut);
    };
    evalSeq(bestSeqArr);
    for (int t1 = 0; t1 < 16; t1++) for (int t2 = 0; t2 < 16; t2++) for (int t3 = 0; t3 < 16; t3++) {
      int tt[4] = {0, t1, t2, t3}; int s2[4][16];
      for (int q = 0; q < 4; q++) for (int g = 0; g < 16; g++) s2[q][g] = bestSeqArr[q][G.add[g][tt[q]]];
      evalSeq(s2);
    }
    for (int signs = 0; signs < 16; signs++) {
      int s2[4][16];
      for (int q = 0; q < 4; q++) for (int g = 0; g < 16; g++) s2[q][g] = ((signs >> q) & 1) ? -bestSeqArr[q][g] : bestSeqArr[q][g];
      evalSeq(s2);
    }
    array<int,4> perm = {0,1,2,3};
    do {
      int s2[4][16];
      for (int q = 0; q < 4; q++) for (int g = 0; g < 16; g++) s2[q][g] = bestSeqArr[perm[q]][g];
      evalSeq(s2);
    } while (next_permutation(perm.begin(), perm.end()));
    for (int revMask = 0; revMask < 16; revMask++) {
      int s2[4][16];
      for (int q = 0; q < 4; q++) for (int g = 0; g < 16; g++)
        s2[q][g] = ((revMask >> q) & 1) ? bestSeqArr[q][G.neg[g]] : bestSeqArr[q][g];
      evalSeq(s2);
    }
    printf("[%s] GS MITM %s best-seq transforms (translations4096+signs+perms+reversals, x2 transpose) best=%d dist: %s\n",
           nowstr().c_str(), gname.c_str(), tbest, distStr(td).c_str());
  }
  fflush(stdout);
}

// ---------- doubling [[A,B],[A,-B]] ----------
using Rows32 = array<uint32_t, 32>;
static Rows32 rows32Of(const MatI &H) {
  Rows32 r{}; r.fill(0);
  for (int i = 0; i < 32; i++) for (int j = 0; j < 32; j++) if (H[i][j] < 0) r[i] |= 1u << j;
  return r;
}
static Rows32 randEquiv32(const Rows32 &H, mt19937_64 &rng, string *desc = nullptr) {
  int rp[32], cp[32]; iota(rp, rp+32, 0); iota(cp, cp+32, 0);
  shuffle(rp, rp+32, rng); shuffle(cp, cp+32, rng);
  uint32_t colSign = (uint32_t)rng();  // bit j set: flip column j
  Rows32 G;
  for (int i = 0; i < 32; i++) {
    uint32_t row = H[rp[i]], out = 0;
    for (int j = 0; j < 32; j++) if (row >> cp[j] & 1u) out |= 1u << j;
    out ^= colSign;
    if (rng() & 1) out = ~out;
    G[i] = out;
  }
  if (desc) {
    *desc = "rp="; for (int i = 0; i < 32; i++) *desc += to_string(rp[i]) + ",";
    *desc += " cp="; for (int i = 0; i < 32; i++) *desc += to_string(cp[i]) + ",";
    *desc += " colSign=" + to_string(colSign);
  }
  return G;
}
// GS-32 sampler (m=8, Z8) via PAF MITM, returns seq masks
struct GS32Sampler {
  vector<vector<int>> buckets; vector<array<int,4>> quads; vector<long double> cum; long double totalW = 0;
  GS32Sampler() {
    map<array<int,4>, int> idx;
    for (int mask = 0; mask < 256; mask++) {
      int a[8]; for (int i = 0; i < 8; i++) a[i] = ((mask >> i) & 1) ? 1 : -1;
      array<int,4> p;
      for (int s = 1; s <= 4; s++) { int v = 0; for (int i = 0; i < 8; i++) v += a[i] * a[(i+s)%8]; p[s-1] = v; }
      auto it = idx.find(p); int id;
      if (it == idx.end()) { id = buckets.size(); idx[p] = id; buckets.push_back({}); }
      else id = it->second;
      buckets[id].push_back(mask);
    }
    // vector values list
    vector<array<int,4>> vals(buckets.size());
    for (auto &kv : idx) vals[kv.second] = kv.first;
    map<array<int,4>, vector<pair<int,int>>> pairmp;
    for (size_t i = 0; i < vals.size(); i++) for (size_t j = 0; j < vals.size(); j++) {
      array<int,4> s; for (int k = 0; k < 4; k++) s[k] = vals[i][k] + vals[j][k];
      pairmp[s].push_back({(int)i, (int)j});
    }
    for (auto &kv : pairmp) {
      array<int,4> need; for (int k = 0; k < 4; k++) need[k] = -kv.first[k];
      auto it = pairmp.find(need); if (it == pairmp.end()) continue;
      for (auto p1 : kv.second) for (auto p2 : it->second) {
        quads.push_back({p1.first, p1.second, p2.first, p2.second});
        long double w = (long double)buckets[p1.first].size() * buckets[p1.second].size() *
                        buckets[p2.first].size() * buckets[p2.second].size();
        totalW += w; cum.push_back(totalW);
      }
    }
  }
  Rows32 sample(mt19937_64 &rng, string *desc = nullptr) {
    long double r = uniform_real_distribution<long double>(0, totalW)(rng);
    int lo = 0, hi = (int)quads.size() - 1;
    while (lo < hi) { int mid = (lo + hi) / 2; if (cum[mid] <= r) lo = mid + 1; else hi = mid; }
    int seq[4][8]; string sd;
    for (int q = 0; q < 4; q++) {
      auto &bk = buckets[quads[lo][q]]; int mask = bk[rng() % bk.size()];
      if (q) sd += '/';
      for (int i = 0; i < 8; i++) { seq[q][i] = ((mask >> i) & 1) ? 1 : -1; sd += seq[q][i] > 0 ? '+' : '-'; }
    }
    if (desc) *desc = "GS32seq=" + sd;
    // GS array m=8
    auto blk = [&](int q, int kind, int x, int y) -> int {
      if (kind == 0) return seq[q][(y - x + 8) % 8];
      if (kind == 1) return seq[q][((-x - y) % 8 + 8) % 8];
      return seq[q][(x + y) % 8];
    };
    static const int spec[4][4][3] = {
      {{0,0,1},{1,1,1},{2,1,1},{3,1,1}}, {{1,1,-1},{0,0,1},{3,2,-1},{2,2,1}},
      {{2,1,-1},{3,2,1},{0,0,1},{1,2,-1}}, {{3,1,-1},{2,2,-1},{1,2,1},{0,0,1}}};
    Rows32 rb{}; rb.fill(0);
    for (int bi = 0; bi < 4; bi++) for (int bj = 0; bj < 4; bj++)
      for (int x = 0; x < 8; x++) for (int y = 0; y < 8; y++)
        if (spec[bi][bj][2] * blk(spec[bi][bj][0], spec[bi][bj][1], x, y) < 0)
          rb[bi*8+x] |= 1u << (bj*8+y);
    return rb;
  }
};
static void doubling(double secs, uint64_t seed) {
  mt19937_64 rng(seed);
  printf("[%s] === doubling [[A,B],[A,-B]] secs=%.0f seed=%llu ===\n",
         nowstr().c_str(), secs, (unsigned long long)seed); fflush(stdout);
  Rows32 paley = rows32Of(paleyI(31)), syl = rows32Of(sylvester(32));
  Rows32 kron = rows32Of(kronecker(sylvester(16), sylvester(2)));
  GS32Sampler gs32;
  printf("[%s] GS32 sampler: PAF vecs=%zu vector quads=%zu seq quads=%.6Le\n",
         nowstr().c_str(), gs32.buckets.size(), gs32.quads.size(), gs32.totalW); fflush(stdout);
  // weave32 base: [[P16,B],[P16,-B]] with B equiv Syl16, resampled per use below via lambda
  auto weave32 = [&](string *desc) -> Rows32 {
    MatI B = randEquiv(sylvester(16), rng);
    MatI P = sylvester(16); MatI W(32, vector<int>(32));
    for (int i = 0; i < 16; i++) for (int j = 0; j < 16; j++) {
      W[i][j] = P[i][j]; W[i][16+j] = B[i][j]; W[16+i][j] = P[i][j]; W[16+i][16+j] = -B[i][j];
    }
    if (desc) *desc = "weave32(Syl16,randEquivSyl16)";
    return rows32Of(W);
  };
  struct TypeInfo { string name; int weight; map<int,long long> dist; long long trials = 0; int best = -1; };
  vector<TypeInfo> types = {
    {"Paley/PaleyEq", 40, {}, 0, -1}, {"Paley/SylEq", 2, {}, 0, -1},
    {"Syl/PaleyEq", 2, {}, 0, -1}, {"GS32/GS32Eq", 10, {}, 0, -1},
    {"Paley/GS32Eq", 20, {}, 0, -1}, {"GS32/PaleyEq", 20, {}, 0, -1},
    {"Weave32/Weave32Eq", 2, {}, 0, -1}, {"Kron32/PaleyEq", 2, {}, 0, -1}};
  int totW = 0; for (auto &t : types) totW += t.weight;
  auto t0 = chrono::steady_clock::now();
  long long trials = 0; int best = -1; double lastLog = 0;
  while (true) {
    double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    if (el >= secs) break;
    if (el - lastLog >= 60) {
      lastLog = el;
      printf("[%s] doubling progress trials=%lld elapsed=%.0f rate=%.0f/s best=%d\n",
             nowstr().c_str(), trials, el, trials / max(el, 1.0), best);
      for (auto &t : types) printf("[%s]   %s trials=%lld best=%d dist: %s\n",
             nowstr().c_str(), t.name.c_str(), t.trials, t.best, distStr(t.dist).c_str());
      fflush(stdout);
    }
    int pick = rng() % totW, ti = 0;
    while (pick >= types[ti].weight) { pick -= types[ti].weight; ti++; }
    Rows32 A, Bbase; string descA, descB;
    switch (ti) {
      case 0: A = paley; Bbase = paley; descA = "Paley32"; descB = "Paley32"; break;
      case 1: A = paley; Bbase = syl; descA = "Paley32"; descB = "Syl32"; break;
      case 2: A = syl; Bbase = paley; descA = "Syl32"; descB = "Paley32"; break;
      case 3: A = gs32.sample(rng, &descA); Bbase = gs32.sample(rng, &descB); break;
      case 4: A = paley; descA = "Paley32"; Bbase = gs32.sample(rng, &descB); break;
      case 5: A = gs32.sample(rng, &descA); Bbase = paley; descB = "Paley32"; break;
      case 6: A = weave32(&descA); Bbase = weave32(&descB); break;
      default: A = kron; Bbase = paley; descA = "KronSyl16xH2"; descB = "Paley32"; break;
    }
    string eqDesc;
    Rows32 B = randEquiv32(Bbase, rng, &eqDesc);
    Rows rb{};
    for (int i = 0; i < 32; i++) {
      rb[i] = (uint64_t)A[i] | ((uint64_t)B[i] << 32);
      rb[32+i] = (uint64_t)A[i] | ((uint64_t)(~B[i]) << 32);
    }
    trials++; types[ti].trials++;
    if (trials <= 20 || trials % 100000 == 0) {
      if (!isHadamard(rb)) { fprintf(stderr, "FATAL doubling not Hadamard type=%s\n", types[ti].name.c_str()); exit(2); }
    }
    NuRes r = nuMax(rb); types[ti].dist[r.nu]++; types[ti].best = max(types[ti].best, r.nu);
    if (r.nu > best) {
      best = r.nu;
      printf("[%s] doubling trial=%lld type=%s new best nu=%d triple=%d,%d,%d spectrum={%s} A=%s B=%s Bequiv[%s] elapsed=%.1f\n",
             nowstr().c_str(), trials, types[ti].name.c_str(), best, r.triple[0], r.triple[1], r.triple[2],
             spectrumStr(r.spectrum).c_str(), descA.c_str(), descB.c_str(), eqDesc.c_str(), el);
      fflush(stdout);
      if (best >= 480) saveMatrix("best65_doubling_" + to_string(best) + ".txt", rb,
                                   "doubling " + types[ti].name + " A=" + descA + " B=" + descB + " Bequiv[" + eqDesc + "]");
      if (best >= 496) printf("[%s] *** WIN nu=496 mu=156 doubling type=%s ***\n", nowstr().c_str(), types[ti].name.c_str());
    }
  }
  double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
  printf("[%s] doubling DONE trials=%lld elapsed=%.1f rate=%.0f/s best=%d\n",
         nowstr().c_str(), trials, el, trials / el, best);
  for (auto &t : types) printf("[%s]   %s trials=%lld best=%d dist: %s\n",
         nowstr().c_str(), t.name.c_str(), t.trials, t.best, distStr(t.dist).c_str());
  fflush(stdout);
}

// ---------- direct 3-normalized SA ----------
static void direct_sa(int target, double secs, uint64_t seed) {
  vector<int> tabs;  // |t| per other row, block sum; row sum = 4t (t>=0 wlog)
  if (target == 496) { tabs.assign(60, 2); tabs.push_back(4); }
  else if (target == 480) { tabs.assign(56, 2); tabs.push_back(4); tabs.push_back(4); for (int i = 0; i < 3; i++) tabs.push_back(0); }
  else if (target == 464) { tabs.assign(52, 2); for (int i = 0; i < 3; i++) tabs.push_back(4); for (int i = 0; i < 6; i++) tabs.push_back(0); }
  else { fprintf(stderr, "direct target must be 464/480/496\n"); exit(2); }
  int sumabs = 0, sumsq = 0; for (int t : tabs) { sumabs += t; sumsq += t * t; }
  printf("[%s] === direct 3-normalized SA target nu=%d (sum|t|=%d sum t^2=%d rows=%zu) secs=%.0f seed=%llu ===\n",
         nowstr().c_str(), target, sumabs, sumsq, tabs.size(), secs, (unsigned long long)seed); fflush(stdout);
  mt19937_64 rng(seed);
  auto t0 = chrono::steady_clock::now();
  long long totalSteps = 0; int restart = 0; long long globalBest = LLONG_MAX;
  while (chrono::duration<double>(chrono::steady_clock::now() - t0).count() < secs) {
    restart++;
    int x[61][64];
    for (int i = 0; i < 61; i++) for (int b = 0; b < 4; b++) {
      int nplus = (16 + tabs[i]) / 2; vector<int> v(16, -1);
      for (int k = 0; k < nplus; k++) v[k] = 1;
      shuffle(v.begin(), v.end(), rng);
      for (int k = 0; k < 16; k++) x[i][b*16+k] = v[k];
    }
    int G[61][61] = {};
    for (int i = 0; i < 61; i++) for (int k = 0; k < 61; k++) {
      int s = 0; for (int j = 0; j < 64; j++) s += x[i][j] * x[k][j]; G[i][k] = s;
    }
    long long E = 0; for (int i = 0; i < 61; i++) for (int k = i+1; k < 61; k++) E += (long long)G[i][k] * G[i][k];
    const int maxSteps = 20000000;
    long long bestE = E;
    for (int step = 0; step < maxSteps && E > 0; step++) {
      if ((step & 0xFFFFF) == 0 && chrono::duration<double>(chrono::steady_clock::now() - t0).count() >= secs) break;
      totalSteps++;
      double temp = 24.0 * pow(0.02 / 24.0, (double)step / maxSteps);
      int i = rng() % 61, b = rng() % 4;
      int pp[16], mm[16], np = 0, nm = 0;
      for (int k = 0; k < 16; k++) { int j = b*16+k; if (x[i][j] > 0) pp[np++] = j; else mm[nm++] = j; }
      if (!np || !nm) continue;
      int p = pp[rng() % np], q = mm[rng() % nm];
      long long dE = 0; int dG[61];
      for (int k = 0; k < 61; k++) {
        if (k == i) { dG[k] = 0; continue; }
        dG[k] = -2 * x[k][p] + 2 * x[k][q];
        long long ng = G[i][k] + dG[k]; dE += ng*ng - (long long)G[i][k] * G[i][k];
      }
      if (dE <= 0 || uniform_real_distribution<double>(0,1)(rng) < exp(-(double)dE / temp)) {
        for (int k = 0; k < 61; k++) { G[i][k] += dG[k]; G[k][i] += dG[k]; }
        x[i][p] = -1; x[i][q] = 1; E += dE; bestE = min(bestE, E);
      }
    }
    globalBest = min(globalBest, bestE);
    printf("[%s] direct target=%d restart=%d bestE=%lld E=%lld elapsed=%.1f steps=%lld\n",
           nowstr().c_str(), target, restart, bestE, E,
           chrono::duration<double>(chrono::steady_clock::now() - t0).count(), totalSteps); fflush(stdout);
    if (E == 0) {
      // Build full 3-normalized H: top rows patterns ++++/--+-/-+--/+--- blocks
      MatI H(64, vector<int>(64));
      const int pat[3][4] = {{1,-1,-1,1},{1,-1,1,-1},{1,1,-1,-1}};
      for (int i = 0; i < 3; i++) for (int b = 0; b < 4; b++)
        for (int k = 0; k < 16; k++) H[i][b*16+k] = pat[i][b];
      for (int i = 0; i < 61; i++) for (int j = 0; j < 64; j++) H[3+i][j] = x[i][j];
      int nu = reportH("direct" + to_string(target), H);
      printf("[%s] *** direct FOUND target=%d nu_max=%d ***\n", nowstr().c_str(), target, nu);
      if (nu >= 480) saveMatrix("best65_direct_" + to_string(nu) + ".txt", rowsOf(H),
                                 "direct 3-normalized target=" + to_string(target));
      return;
    }
  }
  printf("[%s] direct target=%d DONE restarts=%d steps=%lld globalBestE=%lld (E=0 would be a Hadamard with nu>=%d)\n",
         nowstr().c_str(), target, restart, totalSteps, globalBest, target);
  fflush(stdout);
}

// ---------- base sequences BS(m,16-m) -> T-sequences -> GS Z16 ----------
static void base_seq(int m, double secs, uint64_t seed) {
  int n = 16 - m;
  if (m < n || n < 1) { fprintf(stderr, "base_seq needs 8<=m<=15\n"); exit(2); }
  mt19937_64 rng(seed);
  printf("[%s] === base sequences BS(%d,%d) -> T-seq -> GS Z16 secs=%.0f seed=%llu ===\n",
         nowstr().c_str(), m, n, secs, (unsigned long long)seed); fflush(stdout);
  Group Z16 = groupByName("Z16");
  auto t0 = chrono::steady_clock::now();
  map<int,long long> dist, distT; long long sols = 0, steps = 0, restarts = 0;
  int best = -1; string bestDesc;
  // seqs: A,B len m; C,D len n. NAF sum zero for shifts 1..m-1.
  int lens[4] = {m, m, n, n};
  while (chrono::duration<double>(chrono::steady_clock::now() - t0).count() < secs) {
    restarts++;
    int a[4][16] = {};
    for (int q = 0; q < 4; q++) for (int i = 0; i < lens[q]; i++) a[q][i] = (rng() & 1) ? 1 : -1;
    auto naf = [&](int q, int s) {
      int v = 0; for (int i = 0; i + s < lens[q]; i++) v += a[q][i] * a[q][i+s]; return v;
    };
    int T[16] = {0};
    for (int s = 1; s < m; s++) for (int q = 0; q < 4; q++) T[s] += naf(q, s);
    long long E = 0; for (int s = 1; s < m; s++) E += (long long)T[s] * T[s];
    const int maxSteps = 200000;
    for (int step = 0; step < maxSteps && E > 0; step++) {
      steps++;
      double temp = 6.0 * pow(0.02 / 6.0, (double)step / maxSteps);
      int q = rng() % 4, p = rng() % lens[q];
      int oldNaf[16]; for (int s = 1; s < m; s++) oldNaf[s] = naf(q, s);
      a[q][p] *= -1;
      long long dE = 0; int delta[16] = {0};
      for (int s = 1; s < m; s++) {
        delta[s] = naf(q, s) - oldNaf[s];
        long long nt = T[s] + delta[s]; dE += nt*nt - (long long)T[s]*T[s];
      }
      if (dE <= 0 || uniform_real_distribution<double>(0,1)(rng) < exp(-(double)dE / temp)) {
        for (int s = 1; s < m; s++) T[s] += delta[s];
        E += dE;
      } else a[q][p] *= -1;
    }
    if (E != 0) continue;
    sols++;
    // T-sequences length16, then Q,R,S,T binary seqs (TS -> BS(16,16))
    int TT[4][16] = {};
    for (int i = 0; i < m; i++) { TT[0][i] = (a[0][i] + a[1][i]) / 2; TT[1][i] = (a[0][i] - a[1][i]) / 2; }
    for (int i = 0; i < n; i++) { TT[2][m+i] = (a[2][i] + a[3][i]) / 2; TT[3][m+i] = (a[2][i] - a[3][i]) / 2; }
    int seq[4][16];
    for (int i = 0; i < 16; i++) {
      seq[0][i] = TT[0][i] + TT[1][i] + TT[2][i] + TT[3][i];
      seq[1][i] = TT[0][i] + TT[1][i] - TT[2][i] - TT[3][i];
      seq[2][i] = TT[0][i] - TT[1][i] + TT[2][i] - TT[3][i];
      seq[3][i] = TT[0][i] - TT[1][i] - TT[2][i] + TT[3][i];
    }
    Rows rb = gsRows(Z16, seq);
    if (sols <= 20 || sols % 1000 == 0) {
      if (!isHadamard(rb)) { fprintf(stderr, "FATAL base_seq GS not Hadamard m=%d\n", m); exit(2); }
    }
    NuRes r = nuMax(rb); dist[r.nu]++;
    if (sols % 10 == 0) distT[nuMax(transposeRows(rb)).nu]++;
    if (r.nu > best) {
      best = r.nu;
      string desc;
      for (int q = 0; q < 4; q++) { if (q) desc += '/'; for (int i = 0; i < lens[q]; i++) desc += a[q][i] > 0 ? '+' : '-'; }
      bestDesc = desc;
      printf("[%s] BS(%d,%d) sol=%lld new best nu=%d spectrum={%s} seqs=%s elapsed=%.1f\n",
             nowstr().c_str(), m, n, sols, best, spectrumStr(r.spectrum).c_str(), desc.c_str(),
             chrono::duration<double>(chrono::steady_clock::now() - t0).count()); fflush(stdout);
      if (best >= 480) saveMatrix("best65_base_seq_" + to_string(m) + "_" + to_string(best) + ".txt", rb,
                                   "BS(" + to_string(m) + "," + to_string(n) + ") seqs=" + desc);
    }
  }
  double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
  printf("[%s] BS(%d,%d) DONE sols=%lld restarts=%lld steps=%lld elapsed=%.1f rate=%.1f/s best=%d bestseqs=%s\n",
         nowstr().c_str(), m, n, sols, restarts, steps, el, sols / el, best, bestDesc.c_str());
  printf("[%s] BS(%d,%d) nu dist: %s\n", nowstr().c_str(), m, n, distStr(dist).c_str());
  printf("[%s] BS(%d,%d) GS^T (every 10th) nu dist: %s\n", nowstr().c_str(), m, n, distStr(distT).c_str());
  fflush(stdout);
}

// ---------- symmetric-seq SA (Williamson over group) ----------
static void gs_sa_sym(const string &gname, double secs, uint64_t seed) {
  Group G = groupByName(gname); mt19937_64 rng(seed);
  // orbits under g -> -g
  vector<vector<int>> orbits; vector<int> seen(16, 0);
  for (int g = 0; g < 16; g++) if (!seen[g]) {
    vector<int> o = {g}; seen[g] = 1;
    if (G.neg[g] != g) { o.push_back(G.neg[g]); seen[G.neg[g]] = 1; }
    orbits.push_back(o);
  }
  printf("[%s] === symmetric SA group=%s secs=%.0f seed=%llu orbits=%zu ===\n",
         nowstr().c_str(), gname.c_str(), secs, (unsigned long long)seed, orbits.size()); fflush(stdout);
  auto t0 = chrono::steady_clock::now();
  map<string, map<int,long long>> dist; long long sols = 0, steps = 0;
  map<string,int> best; string bestSeq;
  int R = G.reps.size();
  while (chrono::duration<double>(chrono::steady_clock::now() - t0).count() < secs) {
    int seq[4][16];
    for (int q = 0; q < 4; q++) for (auto &o : orbits) {
      int v = (rng() & 1) ? 1 : -1; for (int g : o) seq[q][g] = v;
    }
    auto pafSeq = [&](int q, int out[16]) {
      for (int ri = 0; ri < R; ri++) {
        int h = G.reps[ri], v = 0;
        for (int g = 0; g < 16; g++) v += seq[q][g] * seq[q][G.add[g][h]];
        out[ri] = v;
      }
    };
    int T[16] = {0};
    for (int q = 0; q < 4; q++) { int o[16]; pafSeq(q, o); for (int ri = 0; ri < R; ri++) T[ri] += o[ri]; }
    long long E = 0; for (int ri = 0; ri < R; ri++) E += (long long)T[ri] * T[ri];
    const int maxSteps = 300000;
    for (int step = 0; step < maxSteps && E > 0; step++) {
      steps++;
      double temp = 16.0 * pow(0.05 / 16.0, (double)step / maxSteps);
      int q = rng() % 4; auto &o = orbits[rng() % orbits.size()];
      int oldP[16]; pafSeq(q, oldP);
      for (int g : o) seq[q][g] *= -1;
      int newP[16]; pafSeq(q, newP);
      long long dE = 0; int delta[16] = {0};
      for (int ri = 0; ri < R; ri++) {
        delta[ri] = newP[ri] - oldP[ri];
        long long nt = T[ri] + delta[ri]; dE += nt*nt - (long long)T[ri]*T[ri];
      }
      if (dE <= 0 || uniform_real_distribution<double>(0,1)(rng) < exp(-(double)dE / temp)) {
        for (int ri = 0; ri < R; ri++) T[ri] += delta[ri];
        E += dE;
      } else for (int g : o) seq[q][g] *= -1;
    }
    if (E != 0) continue;
    sols++;
    vector<pair<string,Rows>> hs = {{"Williamson", willRows(G, seq)},
                                    {"Williamson^T", transposeRows(willRows(G, seq))},
                                    {"GSsym", gsRows(G, seq)},
                                    {"GSsym^T", transposeRows(gsRows(G, seq))}};
    for (auto &pr : hs) {
      if (sols <= 20 && !isHadamard(pr.second)) {
        fprintf(stderr, "FATAL sym %s %s not Hadamard\n", gname.c_str(), pr.first.c_str()); exit(2);
      }
      int nu = nuMax(pr.second).nu; dist[pr.first][nu]++;
      if (nu > best[pr.first]) {
        best[pr.first] = nu;
        if (pr.first == "Williamson") bestSeq = seqStr(seq);
        printf("[%s] symSA %s sol=%lld %s new best nu=%d seq=%s elapsed=%.1f\n",
               nowstr().c_str(), gname.c_str(), sols, pr.first.c_str(), nu, seqStr(seq).c_str(),
               chrono::duration<double>(chrono::steady_clock::now() - t0).count()); fflush(stdout);
        if (nu >= 480) saveMatrix("best65_sym_" + gname + "_" + pr.first + "_" + to_string(nu) + ".txt",
                                   pr.second, "symSA " + gname + " " + pr.first + " seq=" + seqStr(seq));
      }
    }
  }
  double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
  printf("[%s] symSA %s DONE sols=%lld steps=%lld elapsed=%.1f rate=%.1f/s bestWilliamsonSeq=%s\n",
         nowstr().c_str(), gname.c_str(), sols, steps, el, sols / el, bestSeq.c_str());
  for (auto &kv : dist)
    printf("[%s] symSA %s %s best=%d dist: %s\n", nowstr().c_str(), gname.c_str(), kv.first.c_str(),
           best[kv.first], distStr(kv.second).c_str());
  fflush(stdout);
}

int main(int argc, char **argv) {
  if (argc < 2) { fprintf(stderr, "usage: %s deterministic|gs_sa|gs_mitm|doubling|direct ...\n", argv[0]); return 2; }
  string mode = argv[1];
  if (mode == "deterministic") deterministic(argc > 2 ? stoull(argv[2]) : 1);
  else if (mode == "gs_sa") gs_sa(argv[2], atof(argv[3]), stoull(argv[4]));
  else if (mode == "gs_mitm") gs_mitm(argv[2], atof(argv[3]), stoull(argv[4]));
  else if (mode == "doubling") doubling(atof(argv[2]), stoull(argv[3]));
  else if (mode == "direct") direct_sa(atoi(argv[2]), atof(argv[3]), stoull(argv[4]));
  else if (mode == "base_seq") base_seq(atoi(argv[2]), atof(argv[3]), stoull(argv[4]));
  else if (mode == "gs_sa_sym") gs_sa_sym(argv[2], atof(argv[3]), stoull(argv[4]));
  else { fprintf(stderr, "unknown mode %s\n", mode.c_str()); return 2; }
  return 0;
}
