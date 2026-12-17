// Hadamard maximal determinant n=73, 3-normalized search.
// nu(H) = max over row triples {a,b,c} of sum_i |(Hc)_i|,
//   c_j = H[a][j]*H[b][j]*H[c][j]   (triple rows contribute 0)
// OS lift det = 2^72 * mu * 18^35, mu=(144+nu)/4. Incumbent mu=178 (nu=568).
//
// THEORY: 3-normalize H72: other 69 rows have block sums (t,t,t,t) over the
// four column blocks of 18, t even, row sum s=4t, s multiple of 8.
// sum s_i^2 = 72^2 over 69 rows. With u_i=|s_i|/8: sum u_i^2=81,
// nu=8*sum u_i. sum(u^2-u)=81-sum u must be even, so sum u is odd;
// cap sum u=73 (nu=584, spectrum |s|: 16^4,8^65, mu=182), next attainable
// sum u=71 (nu=568, mu=178 = incumbent). So nu near top is {...,552,568,584}
// (step 16) and beating mu=178 needs nu=584 exactly, not merely nu>=572.
//
// Modes:
//   deterministic <seed>
//   gs_mitm <group18> <secs> <seed>   rejection-MITM GS seq quads, m=18
//   gs_sa   <group18> <secs> <seed>   Goethals-Seidel SA, m=18
//   gs_sa_sym <group18> <secs> <seed> symmetric seq SA (Williamson m=18)
//   base_seq <m> <secs> <seed>        BS(m,18-m) -> T-seq -> GS Z18 (Turyn)
//   doubling <secs> <seed>            [[A,B],[A,-B]] A,B H36 variants + weave
//   bicirc <group36> <secs> <seed>    [[A,B],[-B^T,A^T]] group-developed 36
// Groups18: Z18, Z6xZ3. Groups36: Z36, Z18xZ2, Z12xZ3, Z6xZ6, Z9xZ2xZ2.
#include <bits/stdc++.h>
using namespace std;

static string nowstr() {
  time_t t = time(nullptr); char buf[64];
  strftime(buf, sizeof buf, "%Y-%m-%dT%H:%M:%S%z", localtime(&t));
  return buf;
}
static double elapsedSince(chrono::steady_clock::time_point t0) {
  return chrono::duration<double>(chrono::steady_clock::now() - t0).count();
}
// Rows72: bit j set <=> entry -1. j<64 in w[0], else w[1].
struct Row72 { uint64_t w[2]; };
using Rows = array<Row72, 72>;
struct NuRes { int nu; array<int,3> triple; map<int,int> spectrum; };
static NuRes nuMax(const Rows &rb) {
  NuRes best{-1, {0,0,0}, {}};
  for (int a = 0; a < 72; a++) for (int b = a+1; b < 72; b++) {
    uint64_t ab0 = rb[a].w[0] ^ rb[b].w[0], ab1 = rb[a].w[1] ^ rb[b].w[1];
    for (int c = b+1; c < 72; c++) {
      uint64_t c0 = ab0 ^ rb[c].w[0], c1 = ab1 ^ rb[c].w[1];
      int nu = 0;
      for (int i = 0; i < 72; i++)
        nu += abs(72 - 2*(__builtin_popcountll(rb[i].w[0] ^ c0) +
                          __builtin_popcountll(rb[i].w[1] ^ c1)));
      if (nu > best.nu) { best.nu = nu; best.triple = {a,b,c}; if (nu >= 584) goto done; }
    }
  }
 done:
  auto [a,b,c] = best.triple;
  uint64_t c0 = rb[a].w[0]^rb[b].w[0]^rb[c].w[0], c1 = rb[a].w[1]^rb[b].w[1]^rb[c].w[1];
  int check = 0;
  for (int i = 0; i < 72; i++) {
    int s = 72 - 2*(__builtin_popcountll(rb[i].w[0]^c0) + __builtin_popcountll(rb[i].w[1]^c1));
    best.spectrum[abs(s)]++; check += abs(s);
  }
  if (check != best.nu) { fprintf(stderr, "FATAL nu mismatch %d vs %d\n", check, best.nu); exit(2); }
  return best;
}
static bool isHadamard(const Rows &rb) {
  for (int i = 0; i < 72; i++) for (int k = 0; k < 72; k++) {
    int s = 72 - 2*(__builtin_popcountll(rb[i].w[0]^rb[k].w[0]) +
                    __builtin_popcountll(rb[i].w[1]^rb[k].w[1]));
    if (s != (i == k ? 72 : 0)) return false;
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
static Rows rowsOf(const MatI &H) {  // H 72x72
  Rows rb; for (auto &r : rb) r.w[0] = r.w[1] = 0;
  for (int i = 0; i < 72; i++) for (int j = 0; j < 72; j++)
    if (H[i][j] < 0) rb[i].w[j/64] |= 1ULL << (j%64);
  return rb;
}
static void saveMatrix(const string &path, const Rows &rb, const string &header) {
  FILE *f = fopen(path.c_str(), "w");
  if (!f) { fprintf(stderr, "FATAL cannot write %s\n", path.c_str()); exit(2); }
  fprintf(f, "# %s\n", header.c_str());
  for (int i = 0; i < 72; i++) {
    for (int j = 0; j < 72; j++) fputc((rb[i].w[j/64] >> (j%64) & 1ULL) ? '-' : '+', f);
    fputc('\n', f);
  }
  fclose(f);
  printf("[%s] SAVED %s (%s)\n", nowstr().c_str(), path.c_str(), header.c_str()); fflush(stdout);
}
static Rows transposeRows(const Rows &rb) {
  Rows T; for (auto &r : T) r.w[0] = r.w[1] = 0;
  for (int i = 0; i < 72; i++) for (int j = 0; j < 72; j++)
    if (rb[i].w[j/64] >> (j%64) & 1ULL) T[j].w[i/64] |= 1ULL << (i%64);
  return T;
}
// Report one named matrix; returns nu. Fatal if not Hadamard.
static int reportH(const string &label, const MatI &H, bool saveAlways=false) {
  Rows rb = rowsOf(H);
  bool ok = isHadamard(rb);
  NuRes r = nuMax(rb);
  printf("[%s] %s hadamard=%d triples=59640 nu_max=%d mu=%.1f best_triple=%d,%d,%d spectrum={%s}\n",
         nowstr().c_str(), label.c_str(), (int)ok, r.nu, (144.0 + r.nu) / 4,
         r.triple[0], r.triple[1], r.triple[2], spectrumStr(r.spectrum).c_str());
  fflush(stdout);
  if (!ok) { fprintf(stderr, "FATAL not Hadamard: %s\n", label.c_str()); exit(2); }
  if (saveAlways || r.nu >= 552)
    saveMatrix("best73_" + label + "_" + to_string(r.nu) + ".txt", rb,
               label + " nu=" + to_string(r.nu));
  return r.nu;
}

// ---------- small Hadamard matrices ----------
static MatI paleyI(int p) {  // order p+1, p=71 -> 72
  vector<int> qr(p, 0); for (int i = 1; i < p; i++) qr[i*i % p] = 1;
  auto chi = [&](int x) { x = ((x % p) + p) % p; return x == 0 ? 0 : (qr[x] ? 1 : -1); };
  MatI H(p+1, vector<int>(p+1, 0)); H[0][0] = 1;
  for (int j = 0; j < p; j++) { H[0][1+j] = 1; H[1+j][0] = -1; }
  for (int i = 0; i < p; i++) for (int j = 0; j < p; j++) H[1+i][1+j] = chi(j - i) + (i == j);
  return H;
}
static MatI paleyII36() {  // q=17 conference C order18, H36
  int q = 17; vector<int> qr(q, 0); for (int i = 1; i < q; i++) qr[i*i % q] = 1;
  auto chi = [&](int x) { x = ((x % q) + q) % q; return x == 0 ? 0 : (qr[x] ? 1 : -1); };
  int n = q + 1; MatI C(n, vector<int>(n, 0));
  for (int j = 0; j < q; j++) { C[0][1+j] = 1; C[1+j][0] = 1; }
  for (int i = 0; i < q; i++) for (int j = 0; j < q; j++) C[1+i][1+j] = chi(j - i);
  MatI H(36, vector<int>(36));
  for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
    int d = (i == j);
    H[i][j] = C[i][j] + d; H[i][n+j] = C[i][j] - d;
    H[n+i][j] = C[i][j] - d; H[n+i][n+j] = -C[i][j] - d;
  }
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
static bool isHadamardI(const MatI &H) {
  int n = H.size();
  for (int i = 0; i < n; i++) for (int k = 0; k < n; k++) {
    int s = 0; for (int j = 0; j < n; j++) s += H[i][j] * H[k][j];
    if (s != (i == k ? n : 0)) return false;
  }
  return true;
}

// ---------- abelian groups, GS / Williamson / other arrays ----------
struct Group {
  string name; vector<int> dims; int n;
  vector<vector<int>> add; vector<int> neg, reps;
};
static Group makeGroup(const string &name, vector<int> dims) {
  Group G; G.name = name; G.dims = dims; G.n = 1;
  for (int d : dims) G.n *= d;
  auto coords = [&](int x) { vector<int> c; for (int d : dims) { c.push_back(x % d); x /= d; } return c; };
  auto encode = [&](vector<int> c) { int x = 0, mul = 1; for (size_t i = 0; i < dims.size(); i++) { x += c[i] * mul; mul *= dims[i]; } return x; };
  G.add.assign(G.n, vector<int>(G.n)); G.neg.assign(G.n, 0);
  for (int x = 0; x < G.n; x++) {
    auto cx = coords(x); vector<int> cn = cx;
    for (size_t i = 0; i < dims.size(); i++) cn[i] = (dims[i] - cx[i]) % dims[i];
    G.neg[x] = encode(cn);
    for (int y = 0; y < G.n; y++) {
      auto cy = coords(y); vector<int> cs = cx;
      for (size_t i = 0; i < dims.size(); i++) cs[i] = (cx[i] + cy[i]) % dims[i];
      G.add[x][y] = encode(cs);
    }
  }
  vector<int> seen(G.n, 0);
  for (int h = 1; h < G.n; h++) if (!seen[h]) { G.reps.push_back(h); seen[h] = 1; seen[G.neg[h]] = 1; }
  return G;
}
static Group groupByName(const string &name) {
  if (name == "Z18") return makeGroup(name, {18});
  if (name == "Z6xZ3") return makeGroup(name, {6, 3});
  if (name == "Z36") return makeGroup(name, {36});
  if (name == "Z18xZ2") return makeGroup(name, {18, 2});
  if (name == "Z12xZ3") return makeGroup(name, {12, 3});
  if (name == "Z6xZ6") return makeGroup(name, {6, 6});
  if (name == "Z9xZ2xZ2") return makeGroup(name, {9, 2, 2});
  if (name == "Z9") return makeGroup(name, {9});
  if (name == "Z3xZ3") return makeGroup(name, {3, 3});
  fprintf(stderr, "unknown group %s\n", name.c_str()); exit(2);
}
// seq[4][g] for group order m; total order 4m must be 72 (m=18) or 36 (m=9).
// kind: 0: a[y-x]  1: a[-x-y] (BR)  2: a[x+y] (B^T R)  3: a[x-y]
struct ArraySpec { string name; int spec[4][4][3]; };
static vector<ArraySpec> arraySpecs() {
  vector<ArraySpec> v;
  v.push_back({"GS", {{{0,0,1},{1,1,1},{2,1,1},{3,1,1}},
                      {{1,1,-1},{0,0,1},{3,2,-1},{2,2,1}},
                      {{2,1,-1},{3,2,1},{0,0,1},{1,2,-1}},
                      {{3,1,-1},{2,2,-1},{1,2,1},{0,0,1}}}});
  v.push_back({"Williamson", {{{0,0,1},{1,0,1},{2,0,1},{3,0,1}},
                              {{1,0,-1},{0,0,1},{3,0,-1},{2,0,1}},
                              {{2,0,-1},{3,0,1},{0,0,1},{1,0,-1}},
                              {{3,0,-1},{2,0,-1},{1,0,1},{0,0,1}}}});
  // Note: Kharaghani-type Williamson uses the same array form as Williamson
  // above (relaxed symmetry conditions); it is covered by gs_sa_sym +
  // Williamson array and by trying that array on general GS seqs.
  v.push_back({"WTquat", {{{0,0,1},{1,0,1},{2,0,1},{3,0,1}},
                          {{1,0,-1},{0,0,1},{3,0,1},{2,0,-1}},
                          {{2,0,-1},{3,0,-1},{0,0,1},{1,0,1}},
                          {{3,0,-1},{2,0,1},{1,0,-1},{0,0,1}}}});
  return v;
}
static MatI arrayMatI(const Group &G, const vector<vector<int>> &seq, const ArraySpec &AS) {
  int m = G.n; MatI H(4*m, vector<int>(4*m));
  auto blk = [&](int q, int kind, int x, int y) -> int {
    if (kind == 0) return seq[q][G.add[y][G.neg[x]]];
    if (kind == 1) return seq[q][G.neg[G.add[x][y]]];
    if (kind == 2) return seq[q][G.add[x][y]];
    return seq[q][G.add[x][G.neg[y]]];
  };
  for (int bi = 0; bi < 4; bi++) for (int bj = 0; bj < 4; bj++)
    for (int x = 0; x < m; x++) for (int y = 0; y < m; y++)
      H[bi*m+x][bj*m+y] = AS.spec[bi][bj][2] * blk(AS.spec[bi][bj][0], AS.spec[bi][bj][1], x, y);
  return H;
}
static Rows arrayRows72(const Group &G, const vector<vector<int>> &seq, const ArraySpec &AS) {
  return rowsOf(arrayMatI(G, seq, AS));
}
static string seqStr(const vector<vector<int>> &seq) {
  string s;
  for (size_t q = 0; q < seq.size(); q++) { if (q) s += '/'; for (int v : seq[q]) s += v > 0 ? '+' : '-'; }
  return s;
}
// Evaluate GS (+transpose every tEvery) and, every aEvery-th solution, the
// other arrays (Hadamard-checked; arrays failing 200 checks are dropped).
struct ArrayEval {
  string tag; long long sols = 0; int tEvery = 20, aEvery = 20;
  map<string, map<int,long long>> dist; map<string,int> best;
  map<string,long long> arrTried, arrOk; map<string,bool> arrDead;
  string bestSeq; int globalBest = -1;
  void eval(const Group &G, const vector<vector<int>> &seq, double el) {
    sols++;
    auto specs = arraySpecs();
    for (size_t ai = 0; ai < specs.size(); ai++) {
      bool isGS = (ai == 0);
      if (!isGS && (sols % aEvery != 0 || arrDead[specs[ai].name])) continue;
      Rows rb = arrayRows72(G, seq, specs[ai]);
      if (!isGS) {
        arrTried[specs[ai].name]++;
        if (!isHadamard(rb)) {
          if (arrTried[specs[ai].name] >= 200 && arrOk[specs[ai].name] == 0) {
            arrDead[specs[ai].name] = true;
            printf("[%s] %s array %s: 0/200 Hadamard, dropped\n", nowstr().c_str(), tag.c_str(), specs[ai].name.c_str());
            fflush(stdout);
          }
          continue;
        }
        arrOk[specs[ai].name]++;
      } else if (sols <= 20 || sols % 10000 == 0) {
        if (!isHadamard(rb)) { fprintf(stderr, "FATAL %s GS not Hadamard\n", tag.c_str()); exit(2); }
      }
      NuRes r = nuMax(rb);
      dist[specs[ai].name][r.nu]++;
      if (r.nu > best[specs[ai].name]) {
        best[specs[ai].name] = r.nu;
        printf("[%s] %s sol=%lld %s new best nu=%d triple=%d,%d,%d spectrum={%s} seq=%s elapsed=%.1f\n",
               nowstr().c_str(), tag.c_str(), sols, specs[ai].name.c_str(), r.nu,
               r.triple[0], r.triple[1], r.triple[2], spectrumStr(r.spectrum).c_str(),
               seqStr(seq).c_str(), el);
        fflush(stdout);
        if (r.nu >= 552) saveMatrix("best73_" + tag + "_" + specs[ai].name + "_" + to_string(r.nu) + ".txt",
                                    rb, tag + " " + specs[ai].name + " seq=" + seqStr(seq));
        if (r.nu >= 584) printf("[%s] *** WIN nu=584 mu=182 %s %s seq=%s ***\n",
                                nowstr().c_str(), tag.c_str(), specs[ai].name.c_str(), seqStr(seq).c_str());
      }
      globalBest = max(globalBest, r.nu);
      if (isGS && sols % tEvery == 0) {
        int nut = nuMax(transposeRows(rb)).nu;
        dist["GS^T"][nut]++; best["GS^T"] = max(best["GS^T"], nut);
        globalBest = max(globalBest, nut);
      }
    }
  }
  void summary(double el) {
    printf("[%s] %s DONE sols=%lld elapsed=%.1f rate=%.1f/s globalBest=%d\n",
           nowstr().c_str(), tag.c_str(), sols, el, sols / max(el, 1e-9), globalBest);
    for (auto &kv : dist)
      printf("[%s] %s %s best=%d dist: %s\n", nowstr().c_str(), tag.c_str(), kv.first.c_str(),
             best[kv.first], distStr(kv.second).c_str());
    for (auto &kv : arrTried)
      printf("[%s] %s array %s hadamard %lld/%lld\n", nowstr().c_str(), tag.c_str(),
             kv.first.c_str(), arrOk[kv.first], kv.second);
    fflush(stdout);
  }
};

// ---------- deterministic families ----------
static void deterministic(uint64_t seed) {
  mt19937_64 rng(seed);
  printf("[%s] === deterministic families seed=%llu ===\n", nowstr().c_str(), (unsigned long long)seed);
  printf("THEORY cap nu<=584; nu near top in {...,552,568,584}; record needs nu=584 (mu=182); incumbent mu=178 (nu=568)\n");
  fflush(stdout);
  MatI P71 = paleyI(71);
  reportH("PaleyI71", P71, true);
  reportH("PaleyI71T", transposeI(P71));
  MatI P36 = paleyII36();
  printf("[%s] PaleyII36 hadamard=%d\n", nowstr().c_str(), (int)isHadamardI(P36)); fflush(stdout);
  MatI H2 = {{1,1},{1,-1}};
  reportH("Kron_PaleyII36xH2", kronecker(P36, H2));
  reportH("Kron_H2xPaleyII36", kronecker(H2, P36));
  reportH("Kron_PaleyII36TxH2", kronecker(transposeI(P36), H2));
  auto dbl = [&](const MatI &A, const MatI &B) {
    MatI H(72, vector<int>(72));
    for (int i = 0; i < 36; i++) for (int j = 0; j < 36; j++) {
      H[i][j] = A[i][j]; H[i][36+j] = B[i][j]; H[36+i][j] = A[i][j]; H[36+i][36+j] = -B[i][j];
    }
    return H;
  };
  reportH("Dbl_P36_P36", dbl(P36, P36));
  reportH("Dbl_P36_P36T", dbl(P36, transposeI(P36)));
  reportH("Dbl_P36T_P36", dbl(transposeI(P36), P36));
  // Weaving samples: s=2,t=36 and s=36,t=2, row/col modes.
  struct Cfg { int s, t; MatI bs, bt; string name; };
  vector<Cfg> cfgs = {{2,36,H2,P36,"2x36PaleyII"}, {36,2,P36,H2,"36x2PaleyII"}};
  for (auto &cfg : cfgs) for (int mode = 0; mode < 2; mode++) {
    map<int,long long> dist; int N = 2000, best = -1;
    for (int trial = 0; trial < N; trial++) {
      MatI Hs = randEquiv(cfg.bs, rng);
      vector<MatI> A;
      for (int i = 0; i < cfg.s; i++) A.push_back(randEquiv(cfg.bt, rng));
      MatI W(72, vector<int>(72));
      for (int i = 0; i < cfg.s; i++) for (int j = 0; j < cfg.s; j++) {
        const MatI &blk = (mode == 0 ? A[i] : A[j]);
        for (int x = 0; x < cfg.t; x++) for (int y = 0; y < cfg.t; y++)
          W[i*cfg.t+x][j*cfg.t+y] = Hs[i][j] * blk[x][y];
      }
      Rows rb = rowsOf(W);
      if (trial < 3 && !isHadamard(rb)) { fprintf(stderr, "FATAL weave not Hadamard\n"); exit(2); }
      int nu = nuMax(rb).nu; dist[nu]++; best = max(best, nu);
    }
    printf("[%s] Weave %s mode=%s N=%d best=%d nu dist: %s\n", nowstr().c_str(), cfg.name.c_str(),
           mode == 0 ? "row" : "col", N, best, distStr(dist).c_str());
    fflush(stdout);
  }
  printf("[%s] === deterministic done ===\n", nowstr().c_str()); fflush(stdout);
}

// ---------- GS MITM rejection sampler (m=18) ----------
static void gs_mitm(const string &gname, double secs, uint64_t seed) {
  Group G = groupByName(gname); mt19937_64 rng(seed);
  int R = G.reps.size();
  printf("[%s] === GS MITM(rejection) group=%s secs=%.0f seed=%llu reps=%d building sampler ===\n",
         nowstr().c_str(), gname.c_str(), secs, (unsigned long long)seed, R); fflush(stdout);
  auto tb = chrono::steady_clock::now();
  int M = 1 << 18;
  vector<array<int8_t,9>> paf(M);
  unordered_map<uint64_t, vector<int>> buckets;
  buckets.reserve(8192);
  for (int mask = 0; mask < M; mask++) {
    int a[18]; for (int i = 0; i < 18; i++) a[i] = ((mask >> i) & 1) ? 1 : -1;
    uint64_t key = 0;
    for (int ri = 0; ri < R; ri++) {
      int h = G.reps[ri], v = 0;
      for (int g = 0; g < 18; g++) v += a[g] * a[G.add[g][h]];
      paf[mask][ri] = (int8_t)v;
      key |= (uint64_t)(v + 18) << (6 * ri);
    }
    buckets[key].push_back(mask);
  }
  printf("[%s] GS MITM %s sampler built: PAF vecs=%zu build=%.1fs\n",
         nowstr().c_str(), gname.c_str(), buckets.size(), elapsedSince(tb)); fflush(stdout);
  ArrayEval ev; ev.tag = "gs_mitm_" + gname;
  auto t0 = chrono::steady_clock::now();
  long long attempts = 0; double lastLog = 0;
  vector<vector<int>> bestSeq;
  while (true) {
    double el = elapsedSince(t0);
    if (el >= secs) break;
    if (el - lastLog >= 60) {
      lastLog = el;
      printf("[%s] GS MITM %s progress attempts=%lld sols=%lld elapsed=%.0f solrate=%.0f/s best=%d distGS: %s\n",
             nowstr().c_str(), gname.c_str(), attempts, ev.sols, el, ev.sols / max(el,1.0),
             ev.globalBest, distStr(ev.dist["GS"]).c_str());
      fflush(stdout);
    }
    int masks[3];
    for (int q = 0; q < 3; q++) masks[q] = rng() % M;
    attempts++;
    uint64_t need = 0; bool bad = false;
    for (int ri = 0; ri < R; ri++) {
      int v = -(paf[masks[0]][ri] + paf[masks[1]][ri] + paf[masks[2]][ri]);
      if (v < -18 || v > 18) { bad = true; break; }
      need |= (uint64_t)(v + 18) << (6 * ri);
    }
    if (bad) continue;
    auto it = buckets.find(need);
    if (it == buckets.end()) continue;
    int m4[4] = {masks[0], masks[1], masks[2], it->second[rng() % it->second.size()]};
    shuffle(m4, m4 + 4, rng);
    vector<vector<int>> seq(4, vector<int>(18));
    for (int q = 0; q < 4; q++) for (int i = 0; i < 18; i++)
      seq[q][i] = ((m4[q] >> i) & 1) ? 1 : -1;
    int before = ev.globalBest;
    ev.eval(G, seq, el);
    if (ev.globalBest > before) bestSeq = seq;
  }
  double el = elapsedSince(t0);
  printf("[%s] GS MITM %s attempts=%lld hitrate=%.6f\n", nowstr().c_str(), gname.c_str(),
         attempts, (double)ev.sols / max(attempts, 1LL));
  ev.summary(el);
  // Transforms of best seq: exhaustive relative translations, signs, perms, reversals.
  if (!bestSeq.empty()) {
    map<int,long long> td; int tbest = -1;
    auto evalSeq = [&](const vector<vector<int>> &s2) {
      int nu = nuMax(arrayRows72(G, s2, arraySpecs()[0])).nu; td[nu]++; tbest = max(tbest, nu);
      int nut = nuMax(transposeRows(arrayRows72(G, s2, arraySpecs()[0]))).nu; td[nut]++; tbest = max(tbest, nut);
    };
    for (int t1 = 0; t1 < 18; t1++) for (int t2 = 0; t2 < 18; t2++) for (int t3 = 0; t3 < 18; t3++) {
      int tt[4] = {0, t1, t2, t3};
      vector<vector<int>> s2(4, vector<int>(18));
      for (int q = 0; q < 4; q++) for (int g = 0; g < 18; g++) s2[q][g] = bestSeq[q][G.add[g][tt[q]]];
      evalSeq(s2);
    }
    printf("[%s] GS MITM %s best-seq relative translations (5832 x2 transpose) best=%d dist: %s\n",
           nowstr().c_str(), gname.c_str(), tbest, distStr(td).c_str());
    fflush(stdout);
  }
}


// ---------- symmetric-seq MITM (Williamson m=18) ----------
static void gs_mitm_sym(const string &gname, double secs, uint64_t seed) {
  Group G = groupByName(gname); mt19937_64 rng(seed);
  int R = G.reps.size();
  printf("[%s] === GS MITM sym(Williamson) group=%s secs=%.0f seed=%llu reps=%d building sampler ===\n",
         nowstr().c_str(), gname.c_str(), secs, (unsigned long long)seed, R); fflush(stdout);
  int M = 1 << 18;
  vector<array<int8_t,9>> paf(M);
  unordered_map<uint64_t, vector<int>> buckets;
  vector<int> symMasks;
  for (int mask = 0; mask < M; mask++) {
    int a[18]; for (int i = 0; i < 18; i++) a[i] = ((mask >> i) & 1) ? 1 : -1;
    bool sym = true;
    for (int i = 0; i < 18; i++) if (a[i] != a[G.neg[i]]) { sym = false; break; }
    if (!sym) continue;
    symMasks.push_back(mask);
    uint64_t key = 0;
    for (int ri = 0; ri < R; ri++) {
      int h = G.reps[ri], v = 0;
      for (int g = 0; g < 18; g++) v += a[g] * a[G.add[g][h]];
      paf[mask][ri] = (int8_t)v;
      key |= (uint64_t)(v + 18) << (6 * ri);
    }
    buckets[key].push_back(mask);
  }
  printf("[%s] GS MITM sym %s sampler built: sym seqs=%zu PAF vecs=%zu\n",
         nowstr().c_str(), gname.c_str(), symMasks.size(), buckets.size()); fflush(stdout);
  ArrayEval ev; ev.tag = "gs_mitm_sym_" + gname; ev.aEvery = 1; ev.tEvery = 20;
  auto t0 = chrono::steady_clock::now();
  long long attempts = 0; double lastLog = 0;
  while (true) {
    double el = elapsedSince(t0);
    if (el >= secs) break;
    if (el - lastLog >= 60) {
      lastLog = el;
      printf("[%s] GS MITM sym %s progress attempts=%lld sols=%lld elapsed=%.0f best=%d distWilliamson: %s\n",
             nowstr().c_str(), gname.c_str(), attempts, ev.sols, el, ev.globalBest,
             distStr(ev.dist["Williamson"]).c_str());
      fflush(stdout);
    }
    int masks[3];
    for (int q = 0; q < 3; q++) masks[q] = symMasks[rng() % symMasks.size()];
    attempts++;
    uint64_t need = 0; bool bad = false;
    for (int ri = 0; ri < R; ri++) {
      int v = -(paf[masks[0]][ri] + paf[masks[1]][ri] + paf[masks[2]][ri]);
      if (v < -18 || v > 18) { bad = true; break; }
      need |= (uint64_t)(v + 18) << (6 * ri);
    }
    if (bad) continue;
    auto it = buckets.find(need);
    if (it == buckets.end()) continue;
    int m4[4] = {masks[0], masks[1], masks[2], it->second[rng() % it->second.size()]};
    shuffle(m4, m4 + 4, rng);
    vector<vector<int>> seq(4, vector<int>(18));
    for (int q = 0; q < 4; q++) for (int i = 0; i < 18; i++)
      seq[q][i] = ((m4[q] >> i) & 1) ? 1 : -1;
    ev.eval(G, seq, el);
  }
  printf("[%s] GS MITM sym %s attempts=%lld hitrate=%.6f\n", nowstr().c_str(), gname.c_str(),
         attempts, (double)ev.sols / max(attempts, 1LL));
  ev.summary(elapsedSince(t0));
}

// ---------- GS SA (plain and symmetric) ----------
static void gs_sa(const string &gname, double secs, uint64_t seed, bool sym) {
  Group G = groupByName(gname); mt19937_64 rng(seed);
  int R = G.reps.size();
  vector<vector<int>> orbits;
  if (sym) {
    vector<int> seen(18, 0);
    for (int g = 0; g < 18; g++) if (!seen[g]) {
      vector<int> o = {g}; seen[g] = 1;
      if (G.neg[g] != g) { o.push_back(G.neg[g]); seen[G.neg[g]] = 1; }
      orbits.push_back(o);
    }
  } else for (int g = 0; g < 18; g++) orbits.push_back({g});
  printf("[%s] === GS SA%s group=%s secs=%.0f seed=%llu reps=%d orbits=%zu ===\n",
         nowstr().c_str(), sym ? " sym(Williamson)" : "", gname.c_str(), secs,
         (unsigned long long)seed, R, orbits.size()); fflush(stdout);
  ArrayEval ev; ev.tag = string(sym ? "gs_sa_sym_" : "gs_sa_") + gname;
  if (sym) { ev.aEvery = 1; ev.tEvery = 1; }
  auto t0 = chrono::steady_clock::now();
  long long steps = 0, restarts = 0; double lastLog = 0;
  while (elapsedSince(t0) < secs) {
    double el = elapsedSince(t0);
    if (el - lastLog >= 60) {
      lastLog = el;
      printf("[%s] GS SA%s %s progress sols=%lld restarts=%lld elapsed=%.0f best=%d distGS: %s\n",
             nowstr().c_str(), sym ? " sym" : "", gname.c_str(), ev.sols, restarts, el,
             ev.globalBest, distStr(ev.dist["GS"]).c_str());
      fflush(stdout);
    }
    restarts++;
    vector<vector<int>> seq(4, vector<int>(18));
    for (int q = 0; q < 4; q++) for (auto &o : orbits) {
      int v = (rng() & 1) ? 1 : -1; for (int g : o) seq[q][g] = v;
    }
    auto pafSeq = [&](int q, int out[9]) {
      for (int ri = 0; ri < R; ri++) {
        int h = G.reps[ri], v = 0;
        for (int g = 0; g < 18; g++) v += seq[q][g] * seq[q][G.add[g][h]];
        out[ri] = v;
      }
    };
    int T[9] = {0};
    for (int q = 0; q < 4; q++) { int o[9]; pafSeq(q, o); for (int ri = 0; ri < R; ri++) T[ri] += o[ri]; }
    long long E = 0; for (int ri = 0; ri < R; ri++) E += (long long)T[ri] * T[ri];
    const int maxSteps = 200000;
    for (int step = 0; step < maxSteps && E > 0; step++) {
      steps++;
      double temp = 16.0 * pow(0.05 / 16.0, (double)step / maxSteps);
      int q = rng() % 4; auto &o = orbits[rng() % orbits.size()];
      int oldP[9]; pafSeq(q, oldP);
      for (int g : o) seq[q][g] *= -1;
      int newP[9]; pafSeq(q, newP);
      long long dE = 0; int delta[9] = {0};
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
    ev.eval(G, seq, elapsedSince(t0));
  }
  printf("[%s] GS SA%s %s restarts=%lld steps=%lld\n", nowstr().c_str(), sym ? " sym" : "",
         gname.c_str(), restarts, steps);
  ev.summary(elapsedSince(t0));
}

// ---------- base sequences BS(m,18-m) -> T-seq -> GS Z18 (Turyn) ----------
static void base_seq(int m, double secs, uint64_t seed) {
  int n = 18 - m;
  if (m < n || n < 1) { fprintf(stderr, "base_seq needs 9<=m<=17\n"); exit(2); }
  mt19937_64 rng(seed);
  printf("[%s] === base sequences BS(%d,%d) -> T-seq -> GS Z18 secs=%.0f seed=%llu ===\n",
         nowstr().c_str(), m, n, secs, (unsigned long long)seed); fflush(stdout);
  Group Z18 = groupByName("Z18");
  ArrayEval ev; ev.tag = "base_seq" + to_string(m); ev.aEvery = 5;
  auto t0 = chrono::steady_clock::now();
  long long steps = 0, restarts = 0; double lastLog = 0;
  int lens[4] = {m, m, n, n};
  while (elapsedSince(t0) < secs) {
    double el = elapsedSince(t0);
    if (el - lastLog >= 60) {
      lastLog = el;
      printf("[%s] BS(%d,%d) progress sols=%lld restarts=%lld elapsed=%.0f best=%d distGS: %s\n",
             nowstr().c_str(), m, n, ev.sols, restarts, el, ev.globalBest,
             distStr(ev.dist["GS"]).c_str());
      fflush(stdout);
    }
    restarts++;
    int a[4][18] = {};
    for (int q = 0; q < 4; q++) for (int i = 0; i < lens[q]; i++) a[q][i] = (rng() & 1) ? 1 : -1;
    auto naf = [&](int q, int s) {
      int v = 0; for (int i = 0; i + s < lens[q]; i++) v += a[q][i] * a[q][i+s]; return v;
    };
    int T[18] = {0};
    for (int s = 1; s < m; s++) for (int q = 0; q < 4; q++) T[s] += naf(q, s);
    long long E = 0; for (int s = 1; s < m; s++) E += (long long)T[s] * T[s];
    const int maxSteps = 200000;
    for (int step = 0; step < maxSteps && E > 0; step++) {
      steps++;
      double temp = 6.0 * pow(0.02 / 6.0, (double)step / maxSteps);
      int q = rng() % 4, p = rng() % lens[q];
      int oldNaf[18]; for (int s = 1; s < m; s++) oldNaf[s] = naf(q, s);
      a[q][p] *= -1;
      long long dE = 0; int delta[18] = {0};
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
    int TT[4][18] = {};
    for (int i = 0; i < m; i++) { TT[0][i] = (a[0][i] + a[1][i]) / 2; TT[1][i] = (a[0][i] - a[1][i]) / 2; }
    for (int i = 0; i < n; i++) { TT[2][m+i] = (a[2][i] + a[3][i]) / 2; TT[3][m+i] = (a[2][i] - a[3][i]) / 2; }
    vector<vector<int>> seq(4, vector<int>(18));
    for (int i = 0; i < 18; i++) {
      seq[0][i] = TT[0][i] + TT[1][i] + TT[2][i] + TT[3][i];
      seq[1][i] = TT[0][i] + TT[1][i] - TT[2][i] - TT[3][i];
      seq[2][i] = TT[0][i] - TT[1][i] + TT[2][i] - TT[3][i];
      seq[3][i] = TT[0][i] - TT[1][i] - TT[2][i] + TT[3][i];
    }
    ev.eval(Z18, seq, elapsedSince(t0));
  }
  printf("[%s] BS(%d,%d) restarts=%lld steps=%lld\n", nowstr().c_str(), m, n, restarts, steps);
  ev.summary(elapsedSince(t0));
}

// ---------- H36 samplers for doubling ----------
struct H36Sampler {
  Group g9, g33; mt19937_64 &rng;
  // PAF buckets for m=9 seqs (512 masks), per group; sym buckets for Williamson9
  map<string, unordered_map<uint64_t, vector<int>>> buckets;
  map<string, vector<array<int8_t,6>>> pafs;
  H36Sampler(mt19937_64 &r) : g9(groupByName("Z9")), g33(groupByName("Z3xZ3")), rng(r) {
    for (auto *G : {&g9, &g33}) {
      int R = G->reps.size();
      pafs[G->name].assign(512, {});
      for (int mask = 0; mask < 512; mask++) {
        int a[9]; for (int i = 0; i < 9; i++) a[i] = ((mask >> i) & 1) ? 1 : -1;
        uint64_t key = 0;
        for (int ri = 0; ri < R; ri++) {
          int h = G->reps[ri], v = 0;
          for (int g = 0; g < 9; g++) v += a[g] * a[G->add[g][h]];
          pafs[G->name][mask][ri] = (int8_t)v;
          key |= (uint64_t)(v + 9) << (5 * ri);
        }
        buckets[G->name][key].push_back(mask);
      }
    }
  }
  // sample GS/Williamson H36; sym=true restricts to symmetric seqs (Z9)
  MatI sample(const string &gname, bool sym, string *desc) {
    const Group &G = (gname == "Z9" ? g9 : g33);
    int R = G.reps.size();
    while (true) {
      int masks[3];
      for (int q = 0; q < 3; q++) {
        do { masks[q] = rng() % 512; } while (sym && !isSymZ9(masks[q]));
      }
      uint64_t need = 0; bool bad = false;
      for (int ri = 0; ri < R; ri++) {
        int v = -(pafs[gname][masks[0]][ri] + pafs[gname][masks[1]][ri] + pafs[gname][masks[2]][ri]);
        if (v < -9 || v > 9) { bad = true; break; }
        need |= (uint64_t)(v + 9) << (5 * ri);
      }
      if (bad) continue;
      auto it = buckets[gname].find(need);
      if (it == buckets[gname].end()) continue;
      vector<int> cand;
      for (int mm : it->second) if (!sym || isSymZ9(mm)) cand.push_back(mm);
      if (cand.empty()) continue;
      int m4[4] = {masks[0], masks[1], masks[2], cand[rng() % cand.size()]};
      shuffle(m4, m4 + 4, rng);
      vector<vector<int>> seq(4, vector<int>(9));
      for (int q = 0; q < 4; q++) for (int i = 0; i < 9; i++)
        seq[q][i] = ((m4[q] >> i) & 1) ? 1 : -1;
      if (desc) *desc = string(sym ? "Will9seq=" : "GS9") + gname + "seq=" + seqStr(seq);
      return arrayMatI(G, seq, arraySpecs()[sym ? 1 : 0]);
    }
  }
  static bool isSymZ9(int mask) {
    for (int i = 1; i < 9; i++)
      if (((mask >> i) & 1) != ((mask >> (9 - i)) & 1)) return false;
    return true;
  }
};

// ---------- doubling [[A,B],[A,-B]] + weaving ----------
static void doubling(double secs, uint64_t seed) {
  mt19937_64 rng(seed);
  printf("[%s] === doubling [[A,B],[A,-B]] + weave secs=%.0f seed=%llu ===\n",
         nowstr().c_str(), secs, (unsigned long long)seed); fflush(stdout);
  MatI P36 = paleyII36(), P36T = transposeI(P36);
  H36Sampler samp(rng);
  struct TypeInfo { string name; int weight; map<int,long long> dist; long long trials = 0; int best = -1; };
  vector<TypeInfo> types = {
    {"PaleyII/GS9Z9Eq", 18, {}, 0, -1}, {"GS9Z9/PaleyIIEq", 18, {}, 0, -1},
    {"GS9Z9/GS9Z9Eq", 14, {}, 0, -1}, {"PaleyII/PaleyIIEq", 10, {}, 0, -1},
    {"PaleyII/Will9Eq", 6, {}, 0, -1}, {"Will9/PaleyIIEq", 6, {}, 0, -1},
    {"PaleyII/GS9Z3xZ3Eq", 8, {}, 0, -1}, {"GS9Z3xZ3/PaleyIIEq", 8, {}, 0, -1},
    {"Weave2x36row", 3, {}, 0, -1}, {"Weave2x36col", 3, {}, 0, -1},
    {"Weave36x2row", 3, {}, 0, -1}, {"Weave36x2col", 3, {}, 0, -1}};
  int totW = 0; for (auto &t : types) totW += t.weight;
  auto t0 = chrono::steady_clock::now();
  long long trials = 0; int best = -1; double lastLog = 0;
  while (true) {
    double el = elapsedSince(t0);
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
    MatI H(72, vector<int>(72)); string desc;
    if (ti < 8) {
      MatI A, Bbase; string dA, dB;
      switch (ti) {
        case 0: A = P36; dA = "PaleyII36"; Bbase = samp.sample("Z9", false, &dB); break;
        case 1: A = samp.sample("Z9", false, &dA); Bbase = P36; dB = "PaleyII36"; break;
        case 2: A = samp.sample("Z9", false, &dA); Bbase = samp.sample("Z9", false, &dB); break;
        case 3: A = P36; dA = "PaleyII36"; Bbase = (rng() & 1) ? P36 : P36T; dB = "PaleyII36(/T)"; break;
        case 4: A = P36; dA = "PaleyII36"; Bbase = samp.sample("Z9", true, &dB); break;
        case 5: A = samp.sample("Z9", true, &dA); Bbase = P36; dB = "PaleyII36"; break;
        case 6: A = P36; dA = "PaleyII36"; Bbase = samp.sample("Z3xZ3", false, &dB); break;
        default: A = samp.sample("Z3xZ3", false, &dA); Bbase = P36; dB = "PaleyII36"; break;
      }
      MatI B = randEquiv(Bbase, rng);
      for (int i = 0; i < 36; i++) for (int j = 0; j < 36; j++) {
        H[i][j] = A[i][j]; H[i][36+j] = B[i][j]; H[36+i][j] = A[i][j]; H[36+i][36+j] = -B[i][j];
      }
      desc = "A=" + dA + " B=" + dB + " (B rand equiv, seed-stream)";
    } else {
      int s = (ti < 10) ? 2 : 36, t = 72 / s, mode = ti % 2;
      MatI bs = (s == 2) ? MatI{{1,1},{1,-1}} : P36;
      MatI bt = (t == 2) ? MatI{{1,1},{1,-1}} : P36;
      MatI Hs = randEquiv(bs, rng);
      vector<MatI> A;
      for (int i = 0; i < s; i++) A.push_back(randEquiv(bt, rng));
      for (int i = 0; i < s; i++) for (int j = 0; j < s; j++) {
        const MatI &blk = (mode == 0 ? A[i] : A[j]);
        for (int x = 0; x < t; x++) for (int y = 0; y < t; y++)
          H[i*t+x][j*t+y] = Hs[i][j] * blk[x][y];
      }
      desc = "weave (rand equivs, seed-stream)";
    }
    Rows rb = rowsOf(H);
    trials++; types[ti].trials++;
    if (trials <= 20 || trials % 100000 == 0) {
      if (!isHadamard(rb)) { fprintf(stderr, "FATAL doubling not Hadamard type=%s\n", types[ti].name.c_str()); exit(2); }
    }
    NuRes r = nuMax(rb); types[ti].dist[r.nu]++; types[ti].best = max(types[ti].best, r.nu);
    if (r.nu > best) {
      best = r.nu;
      printf("[%s] doubling trial=%lld type=%s new best nu=%d triple=%d,%d,%d spectrum={%s} %s elapsed=%.1f\n",
             nowstr().c_str(), trials, types[ti].name.c_str(), best, r.triple[0], r.triple[1], r.triple[2],
             spectrumStr(r.spectrum).c_str(), desc.c_str(), el);
      fflush(stdout);
      if (best >= 552) saveMatrix("best73_doubling_" + to_string(best) + ".txt", rb,
                                  "doubling " + types[ti].name + " " + desc);
      if (best >= 584) printf("[%s] *** WIN nu=584 mu=182 doubling type=%s ***\n",
                              nowstr().c_str(), types[ti].name.c_str());
    }
  }
  double el = elapsedSince(t0);
  printf("[%s] doubling DONE trials=%lld elapsed=%.1f rate=%.0f/s best=%d\n",
         nowstr().c_str(), trials, el, trials / el, best);
  for (auto &t : types) printf("[%s]   %s trials=%lld best=%d dist: %s\n",
         nowstr().c_str(), t.name.c_str(), t.trials, t.best, distStr(t.dist).c_str());
  fflush(stdout);
}

// ---------- bicirculant-type [[A,B],[-B^T,A^T]], A,B group-developed 36 ----------
static void bicirc(const string &gname, double secs, uint64_t seed) {
  Group G = groupByName(gname); mt19937_64 rng(seed);
  int R = G.reps.size();
  printf("[%s] === bicirc [[A,B],[-B^T,A^T]] group=%s secs=%.0f seed=%llu reps=%d ===\n",
         nowstr().c_str(), gname.c_str(), secs, (unsigned long long)seed, R); fflush(stdout);
  auto t0 = chrono::steady_clock::now();
  map<int,long long> dist, distT; long long sols = 0, steps = 0, restarts = 0;
  int best = -1; string bestSeq; double lastLog = 0;
  while (elapsedSince(t0) < secs) {
    double el = elapsedSince(t0);
    if (el - lastLog >= 60) {
      lastLog = el;
      printf("[%s] bicirc %s progress sols=%lld restarts=%lld elapsed=%.0f best=%d dist: %s\n",
             nowstr().c_str(), gname.c_str(), sols, restarts, el, best, distStr(dist).c_str());
      fflush(stdout);
    }
    restarts++;
    int seq[2][36];
    for (int q = 0; q < 2; q++) for (int i = 0; i < 36; i++) seq[q][i] = (rng() & 1) ? 1 : -1;
    auto pafSeq = [&](int q, vector<int> &out) {
      out.assign(R, 0);
      for (int ri = 0; ri < R; ri++) {
        int h = G.reps[ri], v = 0;
        for (int g = 0; g < 36; g++) v += seq[q][g] * seq[q][G.add[g][h]];
        out[ri] = v;
      }
    };
    vector<int> T(R, 0);
    for (int q = 0; q < 2; q++) { vector<int> o; pafSeq(q, o); for (int ri = 0; ri < R; ri++) T[ri] += o[ri]; }
    long long E = 0; for (int ri = 0; ri < R; ri++) E += (long long)T[ri] * T[ri];
    const int maxSteps = 2000000;
    for (int step = 0; step < maxSteps && E > 0; step++) {
      steps++;
      double temp = 24.0 * pow(0.05 / 24.0, (double)step / maxSteps);
      int q = rng() % 2, p = rng() % 36;
      long long dE = 0; int delta[36];
      for (int ri = 0; ri < R; ri++) {
        int h = G.reps[ri];
        delta[ri] = -2 * seq[q][p] * (seq[q][G.add[p][h]] + seq[q][G.add[p][G.neg[h]]]);
        long long nt = T[ri] + delta[ri]; dE += nt*nt - (long long)T[ri]*T[ri];
      }
      if (dE <= 0 || uniform_real_distribution<double>(0,1)(rng) < exp(-(double)dE / temp)) {
        for (int ri = 0; ri < R; ri++) T[ri] += delta[ri];
        E += dE; seq[q][p] *= -1;
      }
    }
    if (E != 0) continue;
    sols++;
    MatI H(72, vector<int>(72));
    auto blk = [&](int q, bool transp, int x, int y) {
      return transp ? seq[q][G.add[x][G.neg[y]]] : seq[q][G.add[y][G.neg[x]]];
    };
    for (int x = 0; x < 36; x++) for (int y = 0; y < 36; y++) {
      H[x][y] = blk(0, false, x, y); H[x][36+y] = blk(1, false, x, y);
      H[36+x][y] = -blk(1, true, x, y); H[36+x][36+y] = blk(0, true, x, y);
    }
    Rows rb = rowsOf(H);
    if (sols <= 20 || sols % 1000 == 0) {
      if (!isHadamard(rb)) { fprintf(stderr, "FATAL bicirc %s not Hadamard\n", gname.c_str()); exit(2); }
    }
    NuRes r = nuMax(rb); dist[r.nu]++;
    if (sols % 10 == 0) distT[nuMax(transposeRows(rb)).nu]++;
    string sd;
    for (int q = 0; q < 2; q++) { if (q) sd += '/'; for (int i = 0; i < 36; i++) sd += seq[q][i] > 0 ? '+' : '-'; }
    if (r.nu > best) {
      best = r.nu; bestSeq = sd;
      printf("[%s] bicirc %s sol=%lld new best nu=%d triple=%d,%d,%d spectrum={%s} seq=%s elapsed=%.1f\n",
             nowstr().c_str(), gname.c_str(), sols, best, r.triple[0], r.triple[1], r.triple[2],
             spectrumStr(r.spectrum).c_str(), sd.c_str(), elapsedSince(t0));
      fflush(stdout);
      if (best >= 552) saveMatrix("best73_bicirc_" + gname + "_" + to_string(best) + ".txt", rb,
                                  "bicirc " + gname + " seq=" + sd);
      if (best >= 584) printf("[%s] *** WIN nu=584 mu=182 bicirc %s seq=%s ***\n",
                              nowstr().c_str(), gname.c_str(), sd.c_str());
    }
  }
  double el = elapsedSince(t0);
  printf("[%s] bicirc %s DONE sols=%lld restarts=%lld steps=%lld elapsed=%.1f rate=%.1f/s best=%d bestseq=%s\n",
         nowstr().c_str(), gname.c_str(), sols, restarts, steps, el, sols / el, best, bestSeq.c_str());
  printf("[%s] bicirc %s nu dist: %s\n", nowstr().c_str(), gname.c_str(), distStr(dist).c_str());
  printf("[%s] bicirc %s ^T (every 10th) nu dist: %s\n", nowstr().c_str(), gname.c_str(), distStr(distT).c_str());
  fflush(stdout);
}


// ---------- bicirc ILS (greedy flips + kicks) ----------
static void bicirc_ils(const string &gname, double secs, uint64_t seed) {
  Group G = groupByName(gname); mt19937_64 rng(seed);
  int R = G.reps.size();
  printf("[%s] === bicirc ILS [[A,B],[-B^T,A^T]] group=%s secs=%.0f seed=%llu reps=%d ===\n",
         nowstr().c_str(), gname.c_str(), secs, (unsigned long long)seed, R); fflush(stdout);
  auto t0 = chrono::steady_clock::now();
  map<int,long long> dist, distT; long long sols = 0, iters = 0, restarts = 0;
  int best = -1, bestEglobal = INT_MAX; string bestSeq; double lastLog = 0;
  int seq[2][36], T[36];
  auto pafAll = [&]() {
    for (int ri = 0; ri < R; ri++) T[ri] = 0;
    for (int q = 0; q < 2; q++) for (int ri = 0; ri < R; ri++) {
      int h = G.reps[ri], v = 0;
      for (int g = 0; g < 36; g++) v += seq[q][g] * seq[q][G.add[g][h]];
      T[ri] += v;
    }
    long long E = 0; for (int ri = 0; ri < R; ri++) E += (long long)T[ri]*T[ri];
    return E;
  };
  auto flipDelta = [&](int q, int p, int delta[36]) {
    long long dE = 0;
    for (int ri = 0; ri < R; ri++) {
      int h = G.reps[ri];
      delta[ri] = -2 * seq[q][p] * (seq[q][G.add[p][h]] + seq[q][G.add[p][G.neg[h]]]);
      long long nt = T[ri] + delta[ri]; dE += nt*nt - (long long)T[ri]*T[ri];
    }
    return dE;
  };
  while (elapsedSince(t0) < secs) {
    double el = elapsedSince(t0);
    if (el - lastLog >= 60) {
      lastLog = el;
      printf("[%s] bicircILS %s progress sols=%lld restarts=%lld iters=%lld elapsed=%.0f best=%d bestE=%d dist: %s\n",
             nowstr().c_str(), gname.c_str(), sols, restarts, iters, el, best, bestEglobal, distStr(dist).c_str());
      fflush(stdout);
    }
    restarts++;
    for (int q = 0; q < 2; q++) for (int i = 0; i < 36; i++) seq[q][i] = (rng() & 1) ? 1 : -1;
    long long E = pafAll();
    int sinceImprove = 0; long long bestE = E;
    for (long long it = 0; it < 200000 && E > 0; it++) {
      iters++;
      // evaluate all 72 flips, pick min dE (random tie-break via shuffle order offset)
      long long bestdE = LLONG_MAX; int bq = 0, bp = 0, bdelta[36];
      int off = rng() % 72;
      for (int t = 0; t < 72; t++) {
        int idx = (off + t) % 72, q = idx / 36, p = idx % 36, delta[36];
        long long dE = flipDelta(q, p, delta);
        if (dE < bestdE) { bestdE = dE; bq = q; bp = p; memcpy(bdelta, delta, sizeof delta); }
      }
      if (bestdE < 0 || (bestdE == 0 && sinceImprove < 200)) {
        for (int ri = 0; ri < R; ri++) T[ri] += bdelta[ri];
        E += bestdE; seq[bq][bp] *= -1;
      } else {
        // kick: 3-8 random flips
        int k = 3 + rng() % 6;
        for (int i = 0; i < k; i++) {
          int q = rng() % 2, p = rng() % 36, delta[36];
          long long dE = flipDelta(q, p, delta);
          for (int ri = 0; ri < R; ri++) T[ri] += delta[ri];
          E += dE; seq[q][p] *= -1;
        }
        sinceImprove = 0;
      }
      if (E < bestE) { bestE = E; sinceImprove = 0; } else sinceImprove++;
      if (sinceImprove > 3000) break;
    }
    bestEglobal = min(bestEglobal, (int)bestE);
    if (E != 0) continue;
    sols++;
    MatI H(72, vector<int>(72));
    auto blk = [&](int q, bool transp, int x, int y) {
      return transp ? seq[q][G.add[x][G.neg[y]]] : seq[q][G.add[y][G.neg[x]]];
    };
    for (int x = 0; x < 36; x++) for (int y = 0; y < 36; y++) {
      H[x][y] = blk(0, false, x, y); H[x][36+y] = blk(1, false, x, y);
      H[36+x][y] = -blk(1, true, x, y); H[36+x][36+y] = blk(0, true, x, y);
    }
    Rows rb = rowsOf(H);
    if (!isHadamard(rb)) { fprintf(stderr, "FATAL bicircILS %s not Hadamard\n", gname.c_str()); exit(2); }
    NuRes r = nuMax(rb); dist[r.nu]++;
    if (sols % 10 == 0) distT[nuMax(transposeRows(rb)).nu]++;
    string sd;
    for (int q = 0; q < 2; q++) { if (q) sd += '/'; for (int i = 0; i < 36; i++) sd += seq[q][i] > 0 ? '+' : '-'; }
    if (r.nu > best) {
      best = r.nu; bestSeq = sd;
      printf("[%s] bicircILS %s sol=%lld new best nu=%d spectrum={%s} seq=%s elapsed=%.1f\n",
             nowstr().c_str(), gname.c_str(), sols, best, spectrumStr(r.spectrum).c_str(),
             sd.c_str(), elapsedSince(t0));
      fflush(stdout);
      if (best >= 552) saveMatrix("best73_bicircILS_" + gname + "_" + to_string(best) + ".txt", rb,
                                  "bicircILS " + gname + " seq=" + sd);
      if (best >= 584) printf("[%s] *** WIN nu=584 mu=182 bicircILS %s seq=%s ***\n",
                              nowstr().c_str(), gname.c_str(), sd.c_str());
    }
  }
  double el = elapsedSince(t0);
  printf("[%s] bicircILS %s DONE sols=%lld restarts=%lld iters=%lld elapsed=%.1f rate=%.2f/s best=%d bestE=%d bestseq=%s\n",
         nowstr().c_str(), gname.c_str(), sols, restarts, iters, el, sols / el, best, bestEglobal, bestSeq.c_str());
  printf("[%s] bicircILS %s nu dist: %s\n", nowstr().c_str(), gname.c_str(), distStr(dist).c_str());
  printf("[%s] bicircILS %s ^T (every 10th) nu dist: %s\n", nowstr().c_str(), gname.c_str(), distStr(distT).c_str());
  fflush(stdout);
}

// ---------- direct 3-normalized SA, fixed spectrum ----------
static void direct_sa(int targetNu, double secs, uint64_t seed) {
  // t = block sum; |s|=4|t|. Spectra: 584: t=4^4,2^65 ; 568: 4^5,2^61,0^3 ; 552: 4^6,2^57,0^6
  vector<int> tspec;
  if (targetNu == 584) { tspec.assign(4,4); tspec.insert(tspec.end(),65,2); }
  else if (targetNu == 568) { tspec.assign(5,4); tspec.insert(tspec.end(),61,2); tspec.insert(tspec.end(),3,0); }
  else if (targetNu == 552) { tspec.assign(6,4); tspec.insert(tspec.end(),57,2); tspec.insert(tspec.end(),6,0); }
  else { fprintf(stderr, "direct target must be 584/568/552\n"); exit(2); }
  mt19937_64 rng(seed);
  printf("[%s] === direct 3-normalized SA target nu=%d secs=%.0f seed=%llu ===\n",
         nowstr().c_str(), targetNu, secs, (unsigned long long)seed); fflush(stdout);
  auto t0 = chrono::steady_clock::now();
  long long steps = 0, restarts = 0; long long bestEglobal = LLONG_MAX; double lastLog = 0;
  static int H[72][72]; static int D[72][72];
  const int pat[4][3] = {{1,1,1},{-1,-1,1},{-1,1,-1},{1,-1,-1}};
  while (elapsedSince(t0) < secs) {
    double el = elapsedSince(t0);
    if (el - lastLog >= 60) {
      lastLog = el;
      printf("[%s] direct%d progress restarts=%lld steps=%lld elapsed=%.0f bestE=%lld\n",
             nowstr().c_str(), targetNu, restarts, steps, el, bestEglobal);
      fflush(stdout);
    }
    restarts++;
    for (int b = 0; b < 4; b++) for (int j = 0; j < 18; j++)
      for (int i = 0; i < 3; i++) H[i][b*18+j] = pat[b][i];
    vector<int> tt = tspec; shuffle(tt.begin(), tt.end(), rng);
    for (int i = 3; i < 72; i++) {
      int t = tt[i-3], nplus = (18 + t) / 2;
      for (int b = 0; b < 4; b++) {
        vector<int> cols(18); iota(cols.begin(), cols.end(), 0); shuffle(cols.begin(), cols.end(), rng);
        for (int j = 0; j < 18; j++) H[i][b*18+j] = -1;
        for (int j = 0; j < nplus; j++) H[i][b*18+cols[j]] = 1;
      }
    }
    for (int i = 0; i < 72; i++) for (int k = 0; k < 72; k++) {
      int s = 0; for (int j = 0; j < 72; j++) s += H[i][j]*H[k][j]; D[i][k] = s;
    }
    long long E = 0;
    for (int i = 0; i < 72; i++) for (int k = i+1; k < 72; k++) E += (long long)D[i][k]*D[i][k];
    const long long maxSteps = 3000000;
    long long bestE = E;
    for (long long step = 0; step < maxSteps && E > 0; step++) {
      steps++;
      double temp = 30.0 * pow(0.1 / 30.0, (double)step / maxSteps);
      // sample K candidate swaps, take best dE
      const int K = 16;
      long long bestdE = LLONG_MAX; int bi=-1,bp=-1,bq=-1;
      for (int cand = 0; cand < K; cand++) {
        int i = 3 + rng() % 69, b = rng() % 4;
        int p = b*18 + rng() % 18, q = b*18 + rng() % 18;
        if (H[i][p] == H[i][q]) continue;
        long long dE = 0;
        for (int k = 0; k < 72; k++) if (k != i) {
          int delta = -2*(H[i][p]*H[k][p] + H[i][q]*H[k][q]);
          long long nd = D[i][k] + delta;
          dE += nd*nd - (long long)D[i][k]*D[i][k];
        }
        if (dE < bestdE) { bestdE = dE; bi = i; bp = p; bq = q; }
      }
      if (bi < 0) continue;
      if (bestdE <= 0 || uniform_real_distribution<double>(0,1)(rng) < exp(-(double)bestdE / temp)) {
        for (int k = 0; k < 72; k++) if (k != bi) {
          int delta = -2*(H[bi][bp]*H[k][bp] + H[bi][bq]*H[k][bq]);
          D[bi][k] += delta; D[k][bi] += delta;
        }
        H[bi][bp] *= -1; H[bi][bq] *= -1; E += bestdE;
        if (E < bestE) bestE = E;
      }
    }
    bestEglobal = min(bestEglobal, bestE);
    if (E == 0) {
      MatI M(72, vector<int>(72));
      for (int i = 0; i < 72; i++) for (int j = 0; j < 72; j++) M[i][j] = H[i][j];
      Rows rb = rowsOf(M);
      printf("[%s] direct%d FOUND E=0 hadamard=%d nu_max=%d\n", nowstr().c_str(), targetNu,
             (int)isHadamard(rb), nuMax(rb).nu); fflush(stdout);
      saveMatrix("best73_direct_" + to_string(targetNu) + ".txt", rb,
                 "direct SA target " + to_string(targetNu));
      if (targetNu >= 584) printf("[%s] *** WIN nu=584 mu=182 direct ***\n", nowstr().c_str());
      break;
    }
  }
  printf("[%s] direct%d DONE restarts=%lld steps=%lld elapsed=%.1f bestE=%lld (E=0 needed)\n",
         nowstr().c_str(), targetNu, restarts, steps, elapsedSince(t0), bestEglobal);
  fflush(stdout);
}

int main(int argc, char **argv) {
  if (argc < 2) { fprintf(stderr, "usage: %s deterministic|gs_mitm|gs_sa|gs_sa_sym|base_seq|doubling|bicirc ...\n", argv[0]); return 2; }
  string mode = argv[1];
  if (mode == "deterministic") deterministic(argc > 2 ? stoull(argv[2]) : 1);
  else if (mode == "gs_mitm") gs_mitm(argv[2], atof(argv[3]), stoull(argv[4]));
  else if (mode == "gs_mitm_sym") gs_mitm_sym(argv[2], atof(argv[3]), stoull(argv[4]));
  else if (mode == "gs_sa") gs_sa(argv[2], atof(argv[3]), stoull(argv[4]), false);
  else if (mode == "gs_sa_sym") gs_sa(argv[2], atof(argv[3]), stoull(argv[4]), true);
  else if (mode == "base_seq") base_seq(atoi(argv[2]), atof(argv[3]), stoull(argv[4]));
  else if (mode == "doubling") doubling(atof(argv[2]), stoull(argv[3]));
  else if (mode == "bicirc") bicirc(argv[2], atof(argv[3]), stoull(argv[4]));
  else if (mode == "bicirc_ils") bicirc_ils(argv[2], atof(argv[3]), stoull(argv[4]));
  else if (mode == "direct") direct_sa(atoi(argv[2]), atof(argv[3]), stoull(argv[4]));
  else { fprintf(stderr, "unknown mode %s\n", mode.c_str()); return 2; }
  return 0;
}
