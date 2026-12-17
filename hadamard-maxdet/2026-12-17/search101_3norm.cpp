// Hadamard maximal determinant n=101, 3-normalized search.
// nu(H) = max over row triples {a,b,c} of sum_i |(H c)_i|,
//   c_j = H[a][j]*H[b][j]*H[c][j]   (triple rows contribute 0)
// OS lift det = 2^100 * mu * 25^49, mu=(200+nu)/4. Record needs nu>=940 (mu>=285).
//
// THEORETICAL CAP (any H100): normalize columns so row a is all +1; rows b,c
// split columns into 4 groups of 25 by their signs. For i not in {a,b,c},
// group sums x1..x4 of row i satisfy x2=x3=-x1, x4=x1 (orthogonality to
// a,b,c), so (Hc)_i = 4*x1 with x1 odd (sum of 25 signs): |(Hc)_i| in
// {4,12,20,...}. Also sum_i (Hc)_i^2 = 100^2 over the 97 non-triple rows.
// With y_i=|(Hc)_i|/4 (odd, >=1): sum y_i^2 = 625, and y <= (y^2+3)/4
// (since (y-1)(y-3)>=0), so sum y_i <= (625+3*97)/4 = 229, nu <= 916 < 940.
// Equality needs spectrum 4^31, 12^66. Hence OS lift from ANY H100 cannot
// beat the incumbent 7110*25^48*2^100 (mu max 279 < 285, ratio <= 279*25/7110
// = 0.981). This program measures how close Paley II / Williamson /
// Goethals-Seidel constructions get to the cap 916.
#include <bits/stdc++.h>
using namespace std;
const int M = 100, m = 25, HP = 12;  // PAF shifts 1..12
using Mat = array<array<int, M>, M>;
using Seq = array<array<int, m>, 4>;

static string nowstr() {
  time_t t = time(nullptr); char buf[64];
  strftime(buf, sizeof buf, "%Y-%m-%dT%H:%M:%S%z", localtime(&t));
  return buf;
}
static bool isHadamard(const Mat &H) {
  for (int i = 0; i < M; i++)
    for (int j = 0; j < M; j++)
      if (H[i][j] != 1 && H[i][j] != -1) return false;
  for (int i = 0; i < M; i++)
    for (int k = 0; k < M; k++) {
      int s = 0;
      for (int j = 0; j < M; j++) s += H[i][j] * H[k][j];
      if (s != (i == k ? M : 0)) return false;
    }
  return true;
}
struct NuRes { int nu; array<int,3> triple; map<int,int> spectrum; long long triples; };
static NuRes nuMax(const Mat &H) {
  uint64_t rb[M][2];
  for (int i = 0; i < M; i++) {
    rb[i][0] = rb[i][1] = 0;
    for (int j = 0; j < M; j++) if (H[i][j] < 0) rb[i][j/64] |= 1ULL << (j%64);
  }
  NuRes best{-1, {0,0,0}, {}, 0};
  for (int a = 0; a < M; a++) for (int b = a+1; b < M; b++) for (int c = b+1; c < M; c++) {
    uint64_t c0 = rb[a][0]^rb[b][0]^rb[c][0];
    uint64_t c1 = rb[a][1]^rb[b][1]^rb[c][1];
    int nu = 0;
    for (int i = 0; i < M; i++) {
      int d = __builtin_popcountll(rb[i][0]^c0) + __builtin_popcountll(rb[i][1]^c1);
      nu += abs(M - 2*d);
    }
    best.triples++;
    if (nu > best.nu) { best.nu = nu; best.triple = {a,b,c}; }
  }
  auto [a,b,c] = best.triple;
  int check = 0;
  for (int i = 0; i < M; i++) {
    int s = 0;
    for (int j = 0; j < M; j++) s += H[i][j] * H[a][j] * H[b][j] * H[c][j];
    best.spectrum[abs(s)]++;
    check += abs(s);
  }
  if (check != best.nu) { fprintf(stderr, "FATAL nu mismatch %d vs %d\n", check, best.nu); exit(2); }
  return best;
}
static Mat transposeMat(const Mat &H) {
  Mat T; for (int i=0;i<M;i++) for(int j=0;j<M;j++) T[i][j]=H[j][i]; return T;
}
static string spectrumStr(const map<int,int> &sp) {
  string s; for (auto &kv : sp) { if(!s.empty()) s+=","; s += to_string(kv.first)+"^"+to_string(kv.second); }
  return s;
}
static NuRes reportH(const string &label, const Mat &H) {
  bool ok = isHadamard(H);
  NuRes r = nuMax(H);
  printf("[%s] %s hadamard=%d triples=%lld nu_max=%d mu=%.1f best_triple=%d,%d,%d spectrum={%s}\n",
         nowstr().c_str(), label.c_str(), (int)ok, r.triples, r.nu, (200.0+r.nu)/4,
         r.triple[0], r.triple[1], r.triple[2], spectrumStr(r.spectrum).c_str());
  fflush(stdout);
  if (!ok) { fprintf(stderr, "FATAL not Hadamard: %s\n", label.c_str()); exit(2); }
  return r;
}

// ---------- Paley II q=49, GF(49)=F7[x]/(x^2+1) ----------
struct GF { int a, b; };  // a + b x, x^2 = -1 (irreducible over F7: -1 nonsquare mod 7)
static GF gfAdd(GF u, GF v){ return {(u.a+v.a)%7,(u.b+v.b)%7}; }
static GF gfSub(GF u, GF v){ return {(u.a-v.a+7)%7,(u.b-v.b+7)%7}; }
static GF gfMul(GF u, GF v){ return {((u.a*v.a-u.b*v.b)%7+7)%7,(u.a*v.b+u.b*v.a)%7}; }
static GF gfPow(GF u, int e){ GF r{1,0}; while(e){ if(e&1) r=gfMul(r,u); u=gfMul(u,u); e>>=1; } return r; }
static int gfChi(GF u){  // quadratic character: u^24 = +-1
  if (u.a==0 && u.b==0) return 0;
  GF p = gfPow(u,24);
  if (p.a==1 && p.b==0) return 1;
  if (p.a==6 && p.b==0) return -1;
  fprintf(stderr,"FATAL chi\n"); exit(2);
}
static Mat paleyII(GF mult, int variant) {
  const int n = 50;  // conference order q+1
  GF el[49]; int idx=0;
  for (int b=0;b<7;b++) for (int a=0;a<7;a++) el[idx++]={a,b};
  int C[50][50] = {};
  for (int j=0;j<49;j++){ C[0][1+j]=1; C[1+j][0]=1; }  // q=1 mod 4: symmetric conference
  for (int i=0;i<49;i++) for(int j=0;j<49;j++)
    C[1+i][1+j]=gfChi(gfMul(mult,gfSub(el[j],el[i])));
  Mat H{};
  for (int i=0;i<n;i++) for(int j=0;j<n;j++) {
    int d = (i==j);
    if (variant==0){ H[i][j]=C[i][j]+d; H[i][n+j]=C[i][j]-d; H[n+i][j]=C[i][j]-d; H[n+i][n+j]=-C[i][j]-d; }
    else if (variant==1){ H[i][j]=C[i][j]+d; H[i][n+j]=C[i][j]-d; H[n+i][j]=-C[i][j]+d; H[n+i][n+j]=C[i][j]+d; }
    else if (variant==2){ H[i][j]=C[i][j]-d; H[i][n+j]=C[i][j]+d; H[n+i][j]=C[i][j]+d; H[n+i][n+j]=-C[i][j]+d; }
    else { H[i][j]=C[i][j]+d; H[i][n+j]=-C[i][j]+d; H[n+i][j]=C[i][j]-d; H[n+i][n+j]=C[i][j]+d; }
  }
  return H;
}

// ---------- Williamson / Goethals-Seidel ----------
static array<int,13> pafSum(const Seq &a) {
  array<int,13> T{}; T.fill(0);
  for (int q=0;q<4;q++) for(int s=0;s<=HP;s++){
    int v=0; for(int i=0;i<m;i++) v += a[q][i]*a[q][(i+s)%m];
    T[s]+=v;
  }
  return T;
}
static int energyOf(const array<int,13> &T){ int E=0; for(int s=1;s<=HP;s++) E+=T[s]*T[s]; return E; }
using Block = array<array<int,m>,m>;
static Block circulant(const array<int,m> &a){
  Block A; for(int i=0;i<m;i++) for(int j=0;j<m;j++) A[i][j]=a[((j-i)%m+m)%m]; return A;
}
static Block matMul(const Block &X, const Block &Y){
  Block Z{}; for(int i=0;i<m;i++) for(int j=0;j<m;j++){ int s=0; for(int k=0;k<m;k++) s+=X[i][k]*Y[k][j]; Z[i][j]=s; } return Z;
}
static Block transposeB(const Block &X){ Block Z; for(int i=0;i<m;i++)for(int j=0;j<m;j++)Z[i][j]=X[j][i]; return Z; }
static Block negB(Block X){ for(auto &r:X) for(auto &v:r) v=-v; return X; }
static Mat assemble(const Block B[4][4]){
  Mat H; for(int bi=0;bi<4;bi++)for(int bj=0;bj<4;bj++)
    for(int i=0;i<m;i++)for(int j=0;j<m;j++) H[bi*m+i][bj*m+j]=B[bi][bj][i][j];
  return H;
}
static Mat williamsonH(const Seq &a){
  Block A=circulant(a[0]),B=circulant(a[1]),C=circulant(a[2]),D=circulant(a[3]);
  Block bl[4][4] = {{A,B,C,D},{negB(B),A,negB(D),C},{negB(C),D,A,negB(B)},{negB(D),negB(C),B,A}};
  return assemble(bl);
}
static Mat goethalsSeidelH(const Seq &a){
  Block A=circulant(a[0]),B=circulant(a[1]),C=circulant(a[2]),D=circulant(a[3]);
  Block R{}; for(int i=0;i<m;i++)for(int j=0;j<m;j++) R[i][j]=(((i+j)%m)==0);
  Block BR=matMul(B,R), CR=matMul(C,R), DR=matMul(D,R);
  Block BtR=matMul(transposeB(B),R), CtR=matMul(transposeB(C),R), DtR=matMul(transposeB(D),R);
  Block bl[4][4] = {{A,BR,CR,DR},
                    {negB(BR),A,negB(DtR),CtR},
                    {negB(CR),DtR,A,negB(BtR)},
                    {negB(DR),negB(CtR),BtR,A}};
  return assemble(bl);
}
static string seqStr(const Seq &a){
  string s; for(int q=0;q<4;q++){ if(q)s+="/"; for(int i=0;i<m;i++) s += (a[q][i]>0?'+':'-'); } return s;
}
static bool parseSeq(const string &s, Seq &a){
  int q=0,i=0;
  for(char ch: s){
    if(ch=='/'){ q++; i=0; if(q>3) return false; }
    else if(ch=='+'||ch=='-'){ if(i>=m) return false; a[q][i++]=(ch=='+'?1:-1); }
    else return false;
  }
  return q==3 && i==m;
}
static Seq shifted(const Seq &a, array<int,4> t){
  Seq b; for(int q=0;q<4;q++) for(int i=0;i<m;i++) b[q][i]=a[q][((i+t[q])%m+m)%m]; return b;
}


// ---------- group Z5 x Z5 variant (index 5*i+j) ----------
static int gAdd(int x,int y){ return 5*(((x/5)+(y/5))%5)+(((x%5)+(y%5))%5); }
static int gNeg(int x){ return 5*((5-(x/5))%5)+((5-(x%5))%5); }
static int gSub(int x,int y){ return gAdd(x,gNeg(y)); }
static vector<int> gReps(){
  vector<int> r; for(int g=1;g<25;g++) if(g<gNeg(g)) r.push_back(g); return r;
}
static array<int,13> pafSum5(const Seq &a){
  auto reps=gReps(); array<int,13> T{}; T.fill(0);
  for(int q=0;q<4;q++) for(int si=0;si<12;si++){ int s=reps[si]; int v=0;
    for(int x=0;x<m;x++) v+=a[q][x]*a[q][gAdd(x,s)]; T[si+1]+=v; }
  return T;
}
static Block developed5(const array<int,m> &a){
  Block A; for(int g=0;g<m;g++) for(int h=0;h<m;h++) A[g][h]=a[gSub(h,g)]; return A;
}
static Mat williamsonH5(const Seq &a){
  Block A=developed5(a[0]),B=developed5(a[1]),C=developed5(a[2]),D=developed5(a[3]);
  Block bl[4][4] = {{A,B,C,D},{negB(B),A,negB(D),C},{negB(C),D,A,negB(B)},{negB(D),negB(C),B,A}};
  return assemble(bl);
}
static Mat goethalsSeidelH5(const Seq &a){
  Block A=developed5(a[0]),B=developed5(a[1]),C=developed5(a[2]),D=developed5(a[3]);
  Block R{}; for(int g=0;g<m;g++) for(int h=0;h<m;h++) R[g][h]=(h==gNeg(g));
  Block BR=matMul(B,R), CR=matMul(C,R), DR=matMul(D,R);
  Block BtR=matMul(transposeB(B),R), CtR=matMul(transposeB(C),R), DtR=matMul(transposeB(D),R);
  Block bl[4][4] = {{A,BR,CR,DR},
                    {negB(BR),A,negB(DtR),CtR},
                    {negB(CR),DtR,A,negB(BtR)},
                    {negB(DR),negB(CtR),BtR,A}};
  return assemble(bl);
}
static Seq symSeq5(int mask){
  auto reps=gReps(); Seq a{}; // single sequence stored in a[0] by caller convention not used
  (void)a; Seq r{}; r[0][0]=1;
  for(int k=0;k<12;k++){ int v=((mask>>k)&1)?1:-1; r[0][reps[k]]=v; r[0][gNeg(reps[k])]=v; }
  return r;
}
static bool saSolve5(mt19937_64 &rng, Seq &out, long long &stepsUsed,
                     long long maxStepsPerRestart=300000, int maxRestarts=50) {
  auto reps=gReps();
  uniform_real_distribution<double> U(0,1);
  for (int restart=0; restart<maxRestarts; restart++) {
    Seq a; for(int q=0;q<4;q++) for(int i=0;i<m;i++) a[q][i]=(rng()&1)?1:-1;
    auto T=pafSum5(a); int E=energyOf(T);
    double T0=16.0,T1=0.15;
    for(long long step=0; step<maxStepsPerRestart; step++){
      stepsUsed++;
      if(E==0){ out=a; return true; }
      double temp=T0*pow(T1/T0,(double)step/maxStepsPerRestart);
      int q=rng()%4, p=rng()%m;
      int delta[13]={0};
      for(int si=0;si<12;si++){ int s=reps[si];
        delta[si+1] += -2*a[q][p]*(a[q][gAdd(p,s)]+a[q][gSub(p,s)]); }
      int dE=0; for(int si=1;si<=12;si++){ int nt=T[si]+delta[si]; dE+=nt*nt-T[si]*T[si]; }
      if(dE<=0 || U(rng)<exp(-dE/temp)){ for(int si=1;si<=12;si++) T[si]+=delta[si]; E+=dE; a[q][p]*=-1; }
    }
    if(E==0){ out=a; return true; }
  }
  return false;
}

// SA with incremental PAF delta. symmetric=true: Williamson type sequences.
// symmetric=false: Goethals-Seidel type (arbitrary sequences).
static bool saSolve(mt19937_64 &rng, bool symmetric, Seq &out, long long &stepsUsed,
                    long long maxStepsPerRestart=300000, int maxRestarts=100000) {
  uniform_real_distribution<double> U(0,1);
  for (int restart=0; restart<maxRestarts; restart++) {
    Seq a;
    for (int q=0;q<4;q++){
      if (symmetric){
        a[q][0] = (rng()&1)?1:-1;
        for(int k=1;k<=HP;k++){ int v=(rng()&1)?1:-1; a[q][k]=v; a[q][m-k]=v; }
      } else for(int i=0;i<m;i++) a[q][i]=(rng()&1)?1:-1;
    }
    auto T = pafSum(a); int E = energyOf(T);
    double T0 = 16.0, T1 = 0.15;
    for (long long step=0; step<maxStepsPerRestart; step++) {
      stepsUsed++;
      if (E==0){ out=a; return true; }
      double temp = T0 * pow(T1/T0, (double)step/maxStepsPerRestart);
      int q = rng()%4;
      int pos[2]; int npos;
      if (symmetric){ int k=rng()%(HP+1); if(k==0){pos[0]=0;npos=1;} else {pos[0]=k;pos[1]=m-k;npos=2;} }
      else { pos[0]=rng()%m; npos=1; }
      int delta[13] = {0};
      for (int t=0;t<npos;t++){
        int p=pos[t];
        for(int s=1;s<=HP;s++)
          delta[s] += -2*a[q][p]*(a[q][(p+s)%m] + a[q][(p-s+m)%m]);
        a[q][p]*=-1;
      }
      int dE=0;
      for(int s=1;s<=HP;s++){ int nt=T[s]+delta[s]; dE += nt*nt - T[s]*T[s]; }
      if (dE<=0 || U(rng) < exp(-dE/temp)) {
        for(int s=1;s<=HP;s++) T[s]+=delta[s];
        E+=dE;
      } else {
        for(int t=0;t<npos;t++) a[q][pos[t]]*=-1;
      }
    }
    if (E==0){ out=a; return true; }
  }
  return false;
}

static void saveBest(const string &path, int nu, const string &kind, const NuRes &r,
                     const string &seq, const string &extra){
  FILE *f=fopen(path.c_str(),"w");
  if(f){ fprintf(f,"nu_max=%d kind=%s triple=%d,%d,%d spectrum={%s}\nseq=%s\n%s\n",
                 nu, kind.c_str(), r.triple[0],r.triple[1],r.triple[2],
                 spectrumStr(r.spectrum).c_str(), seq.c_str(), extra.c_str()); fclose(f); }
}

int main(int argc, char**argv){
  string mode = argc>1?argv[1]:"paley";
  if (mode=="bound"){
    printf("[%s] BOUND nu<=916 for ANY H100 (see header proof); need nu>=940; "
           "mu_max=279 < 285; cap spectrum 4^31,12^66 (+0^3); "
           "OS lift from H100 cannot beat incumbent, ratio<=0.981013\n", nowstr().c_str());
    return 0;
  }
  if (mode=="paley"){
    printf("[%s] === Paley II q=49 GF(49)=F7[x]/(x^2+1) ===\n", nowstr().c_str()); fflush(stdout);
    // find a nonsquare multiplier and a nontrivial square multiplier
    GF nonsq{0,0}, sq{0,1}; bool found=false;
    for(int b=0;b<7 && !found;b++) for(int a=0;a<7;a++)
      if((a||b) && gfChi({a,b})==-1){ nonsq={a,b}; found=true; break; }
    printf("[%s] chi(1)=%d chi(x)=%d chi(nonsq=%d+%dx)=%d\n", nowstr().c_str(),
           gfChi({1,0}), gfChi(sq), nonsq.a, nonsq.b, gfChi(nonsq)); fflush(stdout);
    struct Mult{string name; GF g;};
    vector<Mult> mults={{"1",{1,0}},{"x",sq},
                        {"nonsq"+to_string(nonsq.a)+"+"+to_string(nonsq.b)+"x",nonsq}};
    for (auto &mu : mults) for (int variant=0; variant<4; variant++){
      Mat H = paleyII(mu.g, variant);
      char label[160]; snprintf(label,sizeof label,"PaleyII q=49 mult=%s variant=%d",mu.name.c_str(),variant);
      if (isHadamard(H)) reportH(label, H);
      else { printf("[%s] %s hadamard=0 (skipped)\n", nowstr().c_str(), label); fflush(stdout); }
    }
    reportH("PaleyII q=49 mult=1 variant=0 transpose", transposeMat(paleyII({1,0},0)));
    reportH("PaleyII q=49 mult=nonsq variant=0 transpose", transposeMat(paleyII(nonsq,0)));
    return 0;
  }
  if (mode=="satest"){
    bool sym = argc>2 && string(argv[2])=="sym";
    double seconds = argc>3?atof(argv[3]):10;
    uint64_t seed = argc>4?strtoull(argv[4],nullptr,10):1;
    mt19937_64 rng(seed);
    auto t0=chrono::steady_clock::now();
    long long sols=0, steps=0;
    while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<seconds){
      Seq a; long long st=0;
      if(saSolve(rng,sym,a,st,300000,20)){ sols++; if(sols<=3) printf("sol seq=%s\n",seqStr(a).c_str()); }
      steps+=st;
    }
    printf("satest sym=%d seconds=%.0f seed=%llu solutions=%lld steps=%lld\n",
           (int)sym,seconds,(unsigned long long)seed,sols,steps);
    return 0;
  }
  if (mode=="evalseq"){
    // args: seq  -- evaluate Williamson, GS and transposes (seq must be PAF solution)
    Seq a; if(argc<3 || !parseSeq(argv[2],a)){ fprintf(stderr,"bad seq\n"); return 1; }
    if(energyOf(pafSum(a))!=0){ fprintf(stderr,"seq is not a PAF solution\n"); return 1; }
    reportH("Williamson(evalseq)", williamsonH(a));
    reportH("Williamson^T(evalseq)", transposeMat(williamsonH(a)));
    reportH("GS(evalseq)", goethalsSeidelH(a));
    reportH("GS^T(evalseq)", transposeMat(goethalsSeidelH(a)));
    return 0;
  }
  if (mode=="search" ){
    // args: kind(gs|sym) seconds seed bestpath shiftsPerSol
    string kind = argc>2?argv[2]:"gs";
    bool sym = (kind=="sym");
    double seconds = argc>3?atof(argv[3]):1800;
    uint64_t seed = argc>4?strtoull(argv[4],nullptr,10):20261217ULL;
    string bestPath = argc>5?argv[5]:"best101_3norm.txt";
    int shiftsPerSol = argc>6?atoi(argv[6]):20;
    printf("[%s] === %s SA search seconds=%.0f seed=%llu shifts_per_sol=%d ===\n",
           nowstr().c_str(), kind.c_str(), seconds, (unsigned long long)seed, shiftsPerSol); fflush(stdout);
    mt19937_64 rng(seed);
    auto t0=chrono::steady_clock::now();
    auto elapsed=[&]{ return chrono::duration<double>(chrono::steady_clock::now()-t0).count(); };
    set<string> seen;
    long long attempts=0,solutions=0,unique=0,steps=0,evals=0;
    map<string,long long> cntByKind; map<string,int> bestByKind; map<int,long long> hist;
    int globalBest=-1; string globalBestDesc; double lastSummary=0;
    auto evaluate=[&](const string& k, const Mat& H, const string& ss, bool logAlways=true){
      if(!isHadamard(H)){ fprintf(stderr,"FATAL %s not Hadamard %s\n",k.c_str(),ss.c_str()); exit(2); }
      NuRes r=nuMax(H); evals++; cntByKind[k]++; hist[r.nu]++;
      if(r.nu>bestByKind[k]) bestByKind[k]=r.nu;
      if(logAlways){
        printf("[%s] sol=%lld uniq=%lld kind=%s nu_max=%d triple=%d,%d,%d spectrum={%s} seq=%s\n",
               nowstr().c_str(), solutions, unique, k.c_str(), r.nu,
               r.triple[0],r.triple[1],r.triple[2], spectrumStr(r.spectrum).c_str(), ss.c_str());
        fflush(stdout);
      }
      if(r.nu>globalBest){
        globalBest=r.nu; globalBestDesc=k+" seq="+ss;
        saveBest(bestPath,r.nu,k,r,ss,"seed="+to_string(seed)+" elapsed="+to_string(elapsed()));
        printf("[%s] NEW GLOBAL BEST nu=%d kind=%s (saved %s)\n",nowstr().c_str(),r.nu,k.c_str(),bestPath.c_str());
        fflush(stdout);
        if(r.nu>=940){
          saveBest("win101_3norm.txt",r.nu,k,r,ss,"WIN nu>=940");
          printf("[%s] *** nu>=940 WIN saved win101_3norm.txt ***\n",nowstr().c_str()); fflush(stdout);
        }
      }
    };
    while(elapsed()<seconds){
      attempts++;
      Seq a; long long st=0;
      bool ok=saSolve(rng,sym,a,st,300000,50);
      steps+=st;
      if(!ok){ printf("[%s] SA attempt failed steps=%lld\n",nowstr().c_str(),st); fflush(stdout); continue; }
      solutions++;
      if(energyOf(pafSum(a))!=0){ fprintf(stderr,"FATAL PAF nonzero\n"); return 2; }
      string ss=seqStr(a);
      vector<string> parts; { string cur; for(char ch:ss){ if(ch=='/'){parts.push_back(cur);cur="";} else cur+=ch; } parts.push_back(cur); }
      sort(parts.begin(),parts.end());
      string canon; for(auto &p:parts){ canon+=p; canon+="/"; }
      if(seen.count(canon)) continue;
      seen.insert(canon); unique++;
      if (sym) {
        Mat Hw=williamsonH(a);
        evaluate("Williamson",Hw,ss);
        evaluate("Williamson^T",transposeMat(Hw),ss);
        Mat Hg=goethalsSeidelH(a);
        evaluate("GS(symseq)",Hg,ss);
        evaluate("GS(symseq)^T",transposeMat(Hg),ss);
      } else {
        Mat H=goethalsSeidelH(a);
        evaluate("GoethalsSeidel",H,ss);
        evaluate("GoethalsSeidel^T",transposeMat(H),ss);
      }
      for(int sh=0; sh<shiftsPerSol; sh++){
        array<int,4> t; for(int q=0;q<4;q++) t[q]=rng()%m;
        Seq b=shifted(a,t);
        if(energyOf(pafSum(b))!=0){ fprintf(stderr,"FATAL shift PAF\n"); return 2; }
        Mat Hb=goethalsSeidelH(b);
        string sb=seqStr(b);
        evaluate("GS-shift",Hb,sb,false);
        evaluate("GS-shift^T",transposeMat(Hb),sb,false);
      }
      if(elapsed()-lastSummary>=60){
        lastSummary=elapsed();
        printf("[%s] SUMMARY elapsed=%.0fs attempts=%lld solutions=%lld unique=%lld evals=%lld sa_steps=%lld global_best_nu=%d (%s)\n",
               nowstr().c_str(),elapsed(),attempts,solutions,unique,evals,steps,globalBest,globalBestDesc.c_str());
        for(auto &kv:cntByKind) printf("  kind=%s count=%lld best_nu=%d\n",kv.first.c_str(),kv.second,bestByKind[kv.first]);
        printf("  nu_hist:"); for(auto &kv:hist) printf(" %d:%lld",kv.first,kv.second); printf("\n"); fflush(stdout);
      }
    }
    printf("[%s] === DONE kind=%s elapsed=%.0fs attempts=%lld solutions=%lld unique=%lld evals=%lld sa_steps=%lld global_best_nu=%d (%s) ===\n",
           nowstr().c_str(),kind.c_str(),elapsed(),attempts,solutions,unique,evals,steps,globalBest,globalBestDesc.c_str());
    for(auto &kv:cntByKind) printf("  kind=%s count=%lld best_nu=%d\n",kv.first.c_str(),kv.second,bestByKind[kv.first]);
    printf("  nu_hist:"); for(auto &kv:hist) printf(" %d:%lld",kv.first,kv.second); printf("\n"); fflush(stdout);
    return 0;
  }
  if (mode=="shifts"){
    // Exhaustive relative cyclic shifts (t0=0) of a given quadruple, GS array.
    // args: seq t1lo t1hi bestpath
    Seq a; if(argc<3 || !parseSeq(argv[2],a)){ fprintf(stderr,"bad seq\n"); return 1; }
    int t1lo=argc>3?atoi(argv[3]):0, t1hi=argc>4?atoi(argv[4]):25;
    string bestPath=argc>5?argv[5]:"best101_shifts.txt";
    if(energyOf(pafSum(a))!=0){ fprintf(stderr,"seq is not a PAF solution\n"); return 1; }
    printf("[%s] === exhaustive GS shifts t1 in [%d,%d) seq=%s ===\n",nowstr().c_str(),t1lo,t1hi,argv[2]); fflush(stdout);
    long long evals=0; int best=-1; map<int,long long> hist; string bestDesc;
    for(int t1=t1lo;t1<t1hi;t1++) for(int t2=0;t2<m;t2++) for(int t3=0;t3<m;t3++){
      Seq b=shifted(a,{0,t1,t2,t3});
      Mat H=goethalsSeidelH(b);
      for(int tr=0;tr<2;tr++){
        Mat HH=tr?transposeMat(H):H;
        if(!isHadamard(HH)){ fprintf(stderr,"FATAL shift not Hadamard\n"); return 2; }
        NuRes r=nuMax(HH); evals++; hist[r.nu]++;
        if(r.nu>best){
          best=r.nu; bestDesc=string(tr?"GS-shift^T":"GS-shift")+" t=0,"+to_string(t1)+","+to_string(t2)+","+to_string(t3);
          saveBest(bestPath,r.nu,bestDesc,r,seqStr(b),"base_seq="+string(argv[2]));
          printf("[%s] NEW BEST nu=%d %s triple=%d,%d,%d spectrum={%s} seq=%s\n",
                 nowstr().c_str(),r.nu,bestDesc.c_str(),r.triple[0],r.triple[1],r.triple[2],
                 spectrumStr(r.spectrum).c_str(),seqStr(b).c_str());
          fflush(stdout);
        }
      }
    }
    printf("[%s] === shifts DONE evals=%lld best_nu=%d (%s) ===\n",nowstr().c_str(),evals,best,bestDesc.c_str());
    printf("  nu_hist:"); for(auto &kv:hist) printf(" %d:%lld",kv.first,kv.second); printf("\n"); fflush(stdout);
    return 0;
  }

  if (mode=="enumW"){
    // All symmetric sequences with a0=+1 (sign-flip canonical): 4096.
    // Meet-in-the-middle on PAF pair sums (8,390,656 pairs, sorted) ->
    // ALL Williamson quadruples m=25 up to permutation + per-seq sign.
    // Saves quadruple mask-indices to enumW101_quads.txt; evaluation is
    // separate (evalquads) so the count is known before spending time.
    printf("[%s] === Williamson m=25 exhaustive enumeration (meet-in-the-middle) ===\n", nowstr().c_str()); fflush(stdout);
    struct Item { array<int,m> a; array<int,12> paf; };
    vector<Item> items;
    for (int mask=0; mask<4096; mask++){
      Item it; it.a[0]=1;
      for(int k=1;k<=12;k++){ int v=((mask>>(k-1))&1)?1:-1; it.a[k]=v; it.a[m-k]=v; }
      for(int s=1;s<=12;s++){ int v=0; for(int i=0;i<m;i++) v+=it.a[i]*it.a[(i+s)%m]; it.paf[s-1]=v; }
      items.push_back(it);
    }
    struct PairE { array<int8_t,12> key; uint16_t i, j; };
    vector<PairE> pairs; pairs.reserve(8390656);
    for(int i=0;i<4096;i++) for(int j=i;j<4096;j++){
      PairE e; e.i=i; e.j=j;
      for(int s=0;s<12;s++) e.key[s]=(int8_t)(items[i].paf[s]+items[j].paf[s]);
      pairs.push_back(e);
    }
    printf("[%s] pair_sums=%zu sorting...\n", nowstr().c_str(), pairs.size()); fflush(stdout);
    sort(pairs.begin(), pairs.end(), [](const PairE& x, const PairE& y){
      if (x.key!=y.key) return x.key<y.key;
      if (x.i!=y.i) return x.i<y.i;
      return x.j<y.j;
    });
    vector<array<uint16_t,4>> quads;
    auto keyLess = [](const PairE& e, const array<int8_t,12>& k){ return e.key<k; };
    size_t pos=0; long long groups=0;
    while(pos<pairs.size()){
      size_t pos2=pos+1;
      while(pos2<pairs.size() && pairs[pos2].key==pairs[pos].key) pos2++;
      groups++;
      array<int8_t,12> comp; for(int s=0;s<12;s++) comp[s]=(int8_t)-pairs[pos].key[s];
      if (pairs[pos].key < comp){
        auto lo = lower_bound(pairs.begin(), pairs.end(), comp, keyLess);
        auto hi = lo; while(hi!=pairs.end() && hi->key==comp) hi++;
        for(size_t x=pos;x<pos2;x++) for(auto y=lo;y<hi;y++){
          array<uint16_t,4> q={pairs[x].i,pairs[x].j,y->i,y->j};
          sort(q.begin(),q.end()); quads.push_back(q);
        }
      } else if (pairs[pos].key == comp){
        for(size_t x=pos;x<pos2;x++) for(size_t y=x;y<pos2;y++){
          array<uint16_t,4> q={pairs[x].i,pairs[x].j,pairs[y].i,pairs[y].j};
          sort(q.begin(),q.end()); quads.push_back(q);
        }
      }
      pos=pos2;
    }
    sort(quads.begin(), quads.end());
    quads.erase(unique(quads.begin(), quads.end()), quads.end());
    printf("[%s] symmetric seqs=4096 (a0=+1) pair_sum_groups=%lld quadruples=%zu (up to perm + per-seq sign)\n",
           nowstr().c_str(), groups, quads.size()); fflush(stdout);
    FILE* f=fopen("enumW101_quads.txt","w");
    for(auto &q: quads) fprintf(f,"%d %d %d %d\n",q[0],q[1],q[2],q[3]);
    fclose(f);
    printf("[%s] saved enumW101_quads.txt\n", nowstr().c_str()); fflush(stdout);
    return 0;
  }
  if (mode=="evalquads"){
    // args: shard nshards bestpath -- evaluate Williamson/GS(symseq)+transposes
    // for quadruples in enumW101_quads.txt with idx%nshards==shard
    int shard=argc>2?atoi(argv[2]):0, nshards=argc>3?atoi(argv[3]):1;
    string bestPath=argc>4?argv[4]:"best101_enumW.txt";
    vector<array<int,4>> quads;
    { FILE* f=fopen("enumW101_quads.txt","r"); if(!f){fprintf(stderr,"no quads file\n");return 1;}
      int a,b,c,d; while(fscanf(f,"%d %d %d %d",&a,&b,&c,&d)==4) quads.push_back({a,b,c,d}); fclose(f); }
    printf("[%s] === evalquads shard=%d/%d quadruples=%zu ===\n",nowstr().c_str(),shard,nshards,quads.size()); fflush(stdout);
    map<string,int> bestByKind; map<int,long long> hist; long long evals=0; int globalBest=-1; string globalBestDesc;
    for(size_t idx=0; idx<quads.size(); idx++){
      if((int)(idx%nshards)!=shard) continue;
      Seq a;
      for(int t=0;t<4;t++){ int mask=quads[idx][t]; a[t][0]=1;
        for(int k=1;k<=12;k++){ int v=((mask>>(k-1))&1)?1:-1; a[t][k]=v; a[t][m-k]=v; } }
      if (energyOf(pafSum(a))!=0){ fprintf(stderr,"FATAL quad PAF\n"); return 2; }
      string ss=seqStr(a);
      struct Kind{string name; Mat H;};
      vector<Kind> kinds={{"Williamson",williamsonH(a)},{"GS(symseq)",goethalsSeidelH(a)}};
      for(auto &k: kinds) for(int tr=0;tr<2;tr++){
        Mat H=tr?transposeMat(k.H):k.H;
        string kind=k.name+(tr?"^T":"");
        if(!isHadamard(H)){ fprintf(stderr,"FATAL %s not Hadamard %s\n",kind.c_str(),ss.c_str()); return 2; }
        NuRes r=nuMax(H); evals++; hist[r.nu]++;
        if(r.nu>bestByKind[kind]) bestByKind[kind]=r.nu;
        printf("[%s] quad=%zu/%zu kind=%s nu_max=%d triple=%d,%d,%d spectrum={%s} seq=%s\n",
               nowstr().c_str(), idx+1, quads.size(), kind.c_str(), r.nu,
               r.triple[0],r.triple[1],r.triple[2], spectrumStr(r.spectrum).c_str(), ss.c_str());
        fflush(stdout);
        if(r.nu>globalBest){ globalBest=r.nu; globalBestDesc=kind+" quad="+to_string(idx+1)+" seq="+ss;
          saveBest(bestPath,r.nu,kind,r,ss,"quad="+to_string(idx+1)); }
      }
    }
    printf("[%s] === evalquads DONE shard=%d evals=%lld global_best_nu=%d (%s) ===\n",
           nowstr().c_str(),shard,evals,globalBest,globalBestDesc.c_str());
    for(auto &kv:bestByKind) printf("  kind=%s best_nu=%d\n",kv.first.c_str(),kv.second);
    printf("  nu_hist:"); for(auto &kv:hist) printf(" %d:%lld",kv.first,kv.second); printf("\n"); fflush(stdout);
    return 0;
  }

  if (mode=="shiftsAll"){
    // Exhaustive relative cyclic shifts (t0=0) of ALL 65 Williamson
    // quadruples, GS array + transpose. args: shard nshards bestpath
    int shard=argc>2?atoi(argv[2]):0, nshards=argc>3?atoi(argv[3]):1;
    string bestPath=argc>4?argv[4]:"best101_shiftsAll.txt";
    vector<array<int,4>> quads;
    { FILE* f=fopen("enumW101_quads.txt","r"); if(!f){fprintf(stderr,"no quads file\n");return 1;}
      int a,b,c,d; while(fscanf(f,"%d %d %d %d",&a,&b,&c,&d)==4) quads.push_back({a,b,c,d}); fclose(f); }
    printf("[%s] === shiftsAll shard=%d/%d quadruples=%zu ===\n",nowstr().c_str(),shard,nshards,quads.size()); fflush(stdout);
    long long evals=0; int best=-1; map<int,long long> hist; string bestDesc;
    for(size_t idx=0; idx<quads.size(); idx++){
      if((int)(idx%nshards)!=shard) continue;
      Seq a;
      for(int t=0;t<4;t++){ int mask=quads[idx][t]; a[t][0]=1;
        for(int k=1;k<=12;k++){ int v=((mask>>(k-1))&1)?1:-1; a[t][k]=v; a[t][m-k]=v; } }
      int quadBest=-1; map<int,long long> quadHist;
      for(int t1=0;t1<m;t1++) for(int t2=0;t2<m;t2++) for(int t3=0;t3<m;t3++){
        Seq b=shifted(a,{0,t1,t2,t3});
        Mat H=goethalsSeidelH(b);
        for(int tr=0;tr<2;tr++){
          Mat HH=tr?transposeMat(H):H;
          if(!isHadamard(HH)){ fprintf(stderr,"FATAL shiftsAll not Hadamard\n"); return 2; }
          NuRes r=nuMax(HH); evals++; hist[r.nu]++; quadHist[r.nu]++;
          if(r.nu>quadBest) quadBest=r.nu;
          if(r.nu>best){
            best=r.nu; bestDesc=string(tr?"GS-shift^T":"GS-shift")+" quad="+to_string(idx+1)+" t=0,"+to_string(t1)+","+to_string(t2)+","+to_string(t3);
            saveBest(bestPath,r.nu,bestDesc,r,seqStr(b),"base_seq="+seqStr(a));
            printf("[%s] NEW BEST nu=%d %s seq=%s\n",nowstr().c_str(),r.nu,bestDesc.c_str(),seqStr(b).c_str()); fflush(stdout);
          }
        }
      }
      printf("[%s] quad=%zu/%zu base_seq=%s shift_best_nu=%d hist:",nowstr().c_str(),idx+1,quads.size(),seqStr(a).c_str(),quadBest);
      for(auto &kv:quadHist) printf(" %d:%lld",kv.first,kv.second);
      printf("\n"); fflush(stdout);
    }
    printf("[%s] === shiftsAll DONE shard=%d evals=%lld best_nu=%d (%s) ===\n",nowstr().c_str(),shard,evals,best,bestDesc.c_str());
    printf("  nu_hist:"); for(auto &kv:hist) printf(" %d:%lld",kv.first,kv.second); printf("\n"); fflush(stdout);
    return 0;
  }
  if (mode=="enumW5" || mode=="evalquads5"){
    // Williamson over Z5xZ5: symmetric seqs a0=+1: 4096, MITM enumeration.
    auto reps=gReps();
    if (mode=="enumW5"){
      printf("[%s] === Williamson Z5xZ5 m=25 exhaustive enumeration (MITM) ===\n", nowstr().c_str()); fflush(stdout);
      struct Item { array<int,m> a; array<int,12> paf; };
      vector<Item> items;
      for(int mask=0;mask<4096;mask++){
        Item it; it.a=symSeq5(mask)[0];
        Seq one{}; one[0]=it.a; auto T=pafSum5(one);
        for(int si=0;si<12;si++) it.paf[si]=T[si+1];
        items.push_back(it);
      }
      struct PairE { array<int8_t,12> key; uint16_t i,j; };
      vector<PairE> pairs; pairs.reserve(8390656);
      for(int i=0;i<4096;i++) for(int j=i;j<4096;j++){
        PairE e; e.i=i; e.j=j;
        for(int s2=0;s2<12;s2++) e.key[s2]=(int8_t)(items[i].paf[s2]+items[j].paf[s2]);
        pairs.push_back(e);
      }
      sort(pairs.begin(), pairs.end(), [](const PairE& x, const PairE& y){
        if(x.key!=y.key) return x.key<y.key; if(x.i!=y.i) return x.i<y.i; return x.j<y.j; });
      vector<array<uint16_t,4>> quads;
      auto keyLess=[](const PairE& e, const array<int8_t,12>& k){ return e.key<k; };
      size_t pos=0;
      while(pos<pairs.size()){
        size_t pos2=pos+1; while(pos2<pairs.size() && pairs[pos2].key==pairs[pos].key) pos2++;
        array<int8_t,12> comp; for(int s2=0;s2<12;s2++) comp[s2]=(int8_t)-pairs[pos].key[s2];
        if(pairs[pos].key<comp){
          auto lo=lower_bound(pairs.begin(),pairs.end(),comp,keyLess);
          auto hi=lo; while(hi!=pairs.end() && hi->key==comp) hi++;
          for(size_t x=pos;x<pos2;x++) for(auto y=lo;y<hi;y++){
            array<uint16_t,4> q={pairs[x].i,pairs[x].j,y->i,y->j}; sort(q.begin(),q.end()); quads.push_back(q); }
        } else if(pairs[pos].key==comp){
          for(size_t x=pos;x<pos2;x++) for(size_t y=x;y<pos2;y++){
            array<uint16_t,4> q={pairs[x].i,pairs[x].j,pairs[y].i,pairs[y].j}; sort(q.begin(),q.end()); quads.push_back(q); }
        }
        pos=pos2;
      }
      sort(quads.begin(),quads.end()); quads.erase(unique(quads.begin(),quads.end()),quads.end());
      printf("[%s] Z5xZ5 symmetric seqs=4096 quadruples=%zu (up to perm + per-seq sign)\n",nowstr().c_str(),quads.size()); fflush(stdout);
      FILE* f=fopen("enumW5_101_quads.txt","w");
      for(auto &q:quads) fprintf(f,"%d %d %d %d\n",q[0],q[1],q[2],q[3]);
      fclose(f); return 0;
    }
    int shard=argc>2?atoi(argv[2]):0, nshards=argc>3?atoi(argv[3]):1;
    string bestPath=argc>4?argv[4]:"best101_enumW5.txt";
    vector<array<int,4>> quads;
    { FILE* f=fopen("enumW5_101_quads.txt","r"); if(!f){fprintf(stderr,"no quads5 file\n");return 1;}
      int a,b,c,d; while(fscanf(f,"%d %d %d %d",&a,&b,&c,&d)==4) quads.push_back({a,b,c,d}); fclose(f); }
    printf("[%s] === evalquads5 shard=%d/%d quadruples=%zu ===\n",nowstr().c_str(),shard,nshards,quads.size()); fflush(stdout);
    map<string,int> bestByKind; map<int,long long> hist; long long evals=0; int globalBest=-1; string globalBestDesc;
    for(size_t idx=0;idx<quads.size();idx++){
      if((int)(idx%nshards)!=shard) continue;
      Seq a; for(int t=0;t<4;t++) a[t]=symSeq5(quads[idx][t])[0];
      if(energyOf(pafSum5(a))!=0){ fprintf(stderr,"FATAL quad5 PAF\n"); return 2; }
      string ss=seqStr(a);
      struct Kind{string name; Mat H;};
      vector<Kind> kinds={{"Williamson5",williamsonH5(a)},{"GS5(symseq)",goethalsSeidelH5(a)}};
      for(auto &k:kinds) for(int tr=0;tr<2;tr++){
        Mat H=tr?transposeMat(k.H):k.H; string kind=k.name+(tr?"^T":"");
        if(!isHadamard(H)){ fprintf(stderr,"FATAL %s not Hadamard %s\n",kind.c_str(),ss.c_str()); return 2; }
        NuRes r=nuMax(H); evals++; hist[r.nu]++;
        if(r.nu>bestByKind[kind]) bestByKind[kind]=r.nu;
        printf("[%s] quad5=%zu/%zu kind=%s nu_max=%d triple=%d,%d,%d spectrum={%s} seq=%s\n",
               nowstr().c_str(),idx+1,quads.size(),kind.c_str(),r.nu,
               r.triple[0],r.triple[1],r.triple[2],spectrumStr(r.spectrum).c_str(),ss.c_str()); fflush(stdout);
        if(r.nu>globalBest){ globalBest=r.nu; globalBestDesc=kind+" quad5="+to_string(idx+1)+" seq="+ss;
          saveBest(bestPath,r.nu,kind,r,ss,"quad5="+to_string(idx+1)); }
      }
    }
    printf("[%s] === evalquads5 DONE shard=%d evals=%lld global_best_nu=%d (%s) ===\n",
           nowstr().c_str(),shard,evals,globalBest,globalBestDesc.c_str());
    for(auto &kv:bestByKind) printf("  kind=%s best_nu=%d\n",kv.first.c_str(),kv.second);
    printf("  nu_hist:"); for(auto &kv:hist) printf(" %d:%lld",kv.first,kv.second); printf("\n"); fflush(stdout);
    return 0;
  }
  if (mode=="search5"){
    // GS over Z5xZ5, SA. args: seconds seed bestpath shiftsPerSol
    double seconds=argc>2?atof(argv[2]):600;
    uint64_t seed=argc>3?strtoull(argv[3],nullptr,10):1;
    string bestPath=argc>4?argv[4]:"best101_gs5.txt";
    int shiftsPerSol=argc>5?atoi(argv[5]):20;
    printf("[%s] === GS5 (Z5xZ5) SA search seconds=%.0f seed=%llu shifts_per_sol=%d ===\n",
           nowstr().c_str(),seconds,(unsigned long long)seed,shiftsPerSol); fflush(stdout);
    mt19937_64 rng(seed);
    auto t0=chrono::steady_clock::now();
    auto elapsed=[&]{ return chrono::duration<double>(chrono::steady_clock::now()-t0).count(); };
    set<string> seen; long long attempts=0,solutions=0,unique=0,steps=0,evals=0;
    map<string,long long> cntByKind; map<string,int> bestByKind; map<int,long long> hist;
    int globalBest=-1; string globalBestDesc; double lastSummary=0;
    auto evaluate=[&](const string& k, const Mat& H, const string& ss, bool logAlways=true){
      if(!isHadamard(H)){ fprintf(stderr,"FATAL %s not Hadamard %s\n",k.c_str(),ss.c_str()); exit(2); }
      NuRes r=nuMax(H); evals++; cntByKind[k]++; hist[r.nu]++;
      if(r.nu>bestByKind[k]) bestByKind[k]=r.nu;
      if(logAlways){ printf("[%s] sol=%lld uniq=%lld kind=%s nu_max=%d triple=%d,%d,%d spectrum={%s} seq=%s\n",
          nowstr().c_str(),solutions,unique,k.c_str(),r.nu,r.triple[0],r.triple[1],r.triple[2],
          spectrumStr(r.spectrum).c_str(),ss.c_str()); fflush(stdout); }
      if(r.nu>globalBest){ globalBest=r.nu; globalBestDesc=k+" seq="+ss;
        saveBest(bestPath,r.nu,k,r,ss,"seed="+to_string(seed)+" elapsed="+to_string(elapsed()));
        printf("[%s] NEW GLOBAL BEST nu=%d kind=%s (saved %s)\n",nowstr().c_str(),r.nu,k.c_str(),bestPath.c_str()); fflush(stdout); }
    };
    while(elapsed()<seconds){
      attempts++; Seq a; long long st=0;
      bool ok=saSolve5(rng,a,st); steps+=st;
      if(!ok){ printf("[%s] SA5 attempt failed steps=%lld\n",nowstr().c_str(),st); fflush(stdout); continue; }
      solutions++;
      if(energyOf(pafSum5(a))!=0){ fprintf(stderr,"FATAL PAF5 nonzero\n"); return 2; }
      string ss=seqStr(a);
      vector<string> parts; { string cur; for(char ch:ss){ if(ch=='/'){parts.push_back(cur);cur="";} else cur+=ch; } parts.push_back(cur); }
      sort(parts.begin(),parts.end()); string canon; for(auto &pp:parts){ canon+=pp; canon+="/"; }
      if(seen.count(canon)) continue;
      seen.insert(canon); unique++;
      Mat H=goethalsSeidelH5(a);
      evaluate("GS5",H,ss); evaluate("GS5^T",transposeMat(H),ss);
      for(int sh=0;sh<shiftsPerSol;sh++){
        Seq b; for(int q=0;q<4;q++){ int t=rng()%25; for(int x=0;x<m;x++) b[q][x]=a[q][gAdd(x,t)]; }
        if(energyOf(pafSum5(b))!=0){ fprintf(stderr,"FATAL shift5 PAF\n"); return 2; }
        Mat Hb=goethalsSeidelH5(b); string sb=seqStr(b);
        evaluate("GS5-shift",Hb,sb,false); evaluate("GS5-shift^T",transposeMat(Hb),sb,false);
      }
      if(elapsed()-lastSummary>=60){ lastSummary=elapsed();
        printf("[%s] SUMMARY elapsed=%.0fs attempts=%lld solutions=%lld unique=%lld evals=%lld sa_steps=%lld global_best_nu=%d (%s)\n",
          nowstr().c_str(),elapsed(),attempts,solutions,unique,evals,steps,globalBest,globalBestDesc.c_str());
        for(auto &kv:cntByKind) printf("  kind=%s count=%lld best_nu=%d\n",kv.first.c_str(),kv.second,bestByKind[kv.first]);
        printf("  nu_hist:"); for(auto &kv:hist) printf(" %d:%lld",kv.first,kv.second); printf("\n"); fflush(stdout); }
    }
    printf("[%s] === DONE GS5 elapsed=%.0fs attempts=%lld solutions=%lld unique=%lld evals=%lld sa_steps=%lld global_best_nu=%d (%s) ===\n",
      nowstr().c_str(),elapsed(),attempts,solutions,unique,evals,steps,globalBest,globalBestDesc.c_str());
    for(auto &kv:cntByKind) printf("  kind=%s count=%lld best_nu=%d\n",kv.first.c_str(),kv.second,bestByKind[kv.first]);
    printf("  nu_hist:"); for(auto &kv:hist) printf(" %d:%lld",kv.first,kv.second); printf("\n"); fflush(stdout);
    return 0;
  }
  fprintf(stderr,"usage: %s bound|paley|satest sym|gs <sec> <seed>|search gs|sym <sec> <seed> <bestpath> <shifts>|evalseq <seq>|shifts <seq> <t1lo> <t1hi> <bestpath>\n",argv[0]);
  return 1;
}
