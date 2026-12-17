// Hadamard maximal determinant n=85, 3-normalized search.
// nu(H) = max over row triples {a,b,c} of sum_i |(H c)_i|,
//   c_j = H[a][j]*H[b][j]*H[c][j]   (triple rows contribute 0)
// OS lift det = 2^84 * mu * 21^41, mu=(168+nu)/4. Record needs nu>=692.
// NOTE: for any H84, |(Hc)_i| in {4,12,20,...} (block sums over 21 cols are odd)
// and sum (Hc)_i^2 = 84^2 over 81 nonzero rows, so nu <= 36*4+45*12 = 684.
// Hence nu>=692 is unattainable from any H84; this program measures how close
// Paley II / Williamson / Goethals-Seidel constructions get.
#include <bits/stdc++.h>
using namespace std;
const int M = 84, m = 21;
using Mat = array<array<int, M>, M>;
using Seq = array<array<int,m>,4>;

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
         nowstr().c_str(), label.c_str(), (int)ok, r.triples, r.nu, (168.0+r.nu)/4,
         r.triple[0], r.triple[1], r.triple[2], spectrumStr(r.spectrum).c_str());
  fflush(stdout);
  if (!ok) { fprintf(stderr, "FATAL not Hadamard: %s\n", label.c_str()); exit(2); }
  return r;
}

// ---------- Paley ----------
static Mat paleyI(int mult) {
  int p = 83; vector<int> qr(p,0);
  for (int i=1;i<p;i++) qr[i*i%p]=1;
  auto chi=[&](int x){ x=((x%p)+p)%p; return x==0?0:(qr[x]?1:-1); };
  Mat H{}; H[0][0]=1;
  for (int j=0;j<p;j++){ H[0][1+j]=1; H[1+j][0]=-1; }
  for (int i=0;i<p;i++) for(int j=0;j<p;j++) H[1+i][1+j]=chi(mult*(j-i))+(i==j);
  return H;
}
static Mat paleyII(int mult, int variant) {
  int q=41, n=42; vector<int> qr(q,0);
  for (int i=1;i<q;i++) qr[i*i%q]=1;
  auto chi=[&](int x){ x=((x%q)+q)%q; return x==0?0:(qr[x]?1:-1); };
  int C[42][42] = {};
  for (int j=0;j<q;j++){ C[0][1+j]=1; C[1+j][0]=1; }
  for (int i=0;i<q;i++) for(int j=0;j<q;j++) C[1+i][1+j]=chi(mult*(j-i));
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
static array<int,11> pafSum(const Seq &a) {
  array<int,11> T{}; T.fill(0);
  for (int q=0;q<4;q++) for(int s=0;s<=10;s++){
    int v=0; for(int i=0;i<m;i++) v += a[q][i]*a[q][(i+s)%m];
    T[s]+=v;
  }
  return T;
}
static int energyOf(const array<int,11> &T){ int E=0; for(int s=1;s<=10;s++) E+=T[s]*T[s]; return E; }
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

// SA with incremental PAF delta. symmetric=true: Williamson type (rare: only
// 34 quadruples up to perm/sign, see enumW). symmetric=false: GS type.
static bool saSolve(mt19937_64 &rng, bool symmetric, Seq &out, long long &stepsUsed,
                    long long maxStepsPerRestart=300000, int maxRestarts=100000) {
  uniform_real_distribution<double> U(0,1);
  for (int restart=0; restart<maxRestarts; restart++) {
    Seq a;
    for (int q=0;q<4;q++){
      if (symmetric){
        a[q][0] = (rng()&1)?1:-1;
        for(int k=1;k<=10;k++){ int v=(rng()&1)?1:-1; a[q][k]=v; a[q][m-k]=v; }
      } else for(int i=0;i<m;i++) a[q][i]=(rng()&1)?1:-1;
    }
    auto T = pafSum(a); int E = energyOf(T);
    double T0 = 14.0, T1 = 0.15;
    for (long long step=0; step<maxStepsPerRestart; step++) {
      stepsUsed++;
      if (E==0){ out=a; return true; }
      double temp = T0 * pow(T1/T0, (double)step/maxStepsPerRestart);
      int q = rng()%4;
      int pos[2]; int npos;
      if (symmetric){ int k=rng()%11; if(k==0){pos[0]=0;npos=1;} else {pos[0]=k;pos[1]=m-k;npos=2;} }
      else { pos[0]=rng()%m; npos=1; }
      int delta[11] = {0};
      for (int t=0;t<npos;t++){
        int p=pos[t];
        for(int s=1;s<=10;s++)
          delta[s] += -2*a[q][p]*(a[q][(p+s)%m] + a[q][(p-s+m)%m]);
        a[q][p]*=-1;
      }
      int dE=0;
      for(int s=1;s<=10;s++){ int nt=T[s]+delta[s]; dE += nt*nt - T[s]*T[s]; }
      if (dE<=0 || U(rng) < exp(-dE/temp)) {
        for(int s=1;s<=10;s++) T[s]+=delta[s];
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
  if (mode=="paley"){
    printf("[%s] === Paley (validation: Paley I known nu_max=660) ===\n", nowstr().c_str()); fflush(stdout);
    reportH("PaleyI q=83 mult=1", paleyI(1));
    reportH("PaleyI q=83 mult=1 transpose", transposeMat(paleyI(1)));
    for (int mult : {1,3}) for (int variant=0; variant<4; variant++){
      Mat H = paleyII(mult, variant);
      char label[128]; snprintf(label,sizeof label,"PaleyII q=41 mult=%d variant=%d",mult,variant);
      if (isHadamard(H)) reportH(label, H);
      else { printf("[%s] %s hadamard=0 (skipped)\n", nowstr().c_str(), label); fflush(stdout); }
    }
    reportH("PaleyII q=41 mult=1 variant=0 transpose", transposeMat(paleyII(1,0)));
    reportH("PaleyII q=41 mult=3 variant=0 transpose", transposeMat(paleyII(3,0)));
    return 0;
  }
  if (mode=="enumW"){
    // All symmetric sequences with a0=+1 (sign-flip canonical): 1024.
    // Meet-in-the-middle on PAF vectors -> ALL Williamson quadruples m=21
    // up to permutation of the 4 sequences and per-sequence sign flips.
    printf("[%s] === Williamson m=21 exhaustive enumeration (meet-in-the-middle) ===\n", nowstr().c_str()); fflush(stdout);
    struct Item { array<int,m> a; array<int,10> paf; };
    vector<Item> items;
    for (int mask=0; mask<1024; mask++){
      Item it; it.a[0]=1;
      for(int k=1;k<=10;k++){ int v=((mask>>(k-1))&1)?1:-1; it.a[k]=v; it.a[m-k]=v; }
      for(int s=1;s<=10;s++){ int v=0; for(int i=0;i<m;i++) v+=it.a[i]*it.a[(i+s)%m]; it.paf[s-1]=v; }
      items.push_back(it);
    }
    auto keyOf=[&](const array<int,10>&v){ string s; s.resize(10); for(int i=0;i<10;i++) s[i]=char(v[i]+64); return s; };
    unordered_map<string, vector<pair<int,int>>> pairs;
    pairs.reserve(600000);
    for(int i=0;i<1024;i++) for(int j=i;j<1024;j++){
      array<int,10> v; for(int s=0;s<10;s++) v[s]=items[i].paf[s]+items[j].paf[s];
      pairs[keyOf(v)].push_back({i,j});
    }
    set<array<int,4>> quads;
    for(auto &kv: pairs){
      array<int,10> comp; for(int s=0;s<10;s++) comp[s]=-(int(kv.first[s])-64);
      auto it=pairs.find(keyOf(comp));
      if(it==pairs.end()) continue;
      for(auto &p1: kv.second) for(auto &p2: it->second){
        array<int,4> q={p1.first,p1.second,p2.first,p2.second};
        sort(q.begin(),q.end()); quads.insert(q);
      }
    }
    printf("[%s] symmetric seqs=1024 (a0=+1) pair_sums=%zu quadruples=%zu (up to perm + per-seq sign)\n",
           nowstr().c_str(), pairs.size(), quads.size()); fflush(stdout);
    map<string,int> bestByKind; map<int,long long> hist; int idx=0;
    for(auto &q: quads){
      idx++;
      Seq a; for(int t=0;t<4;t++) a[t]=items[q[t]].a;
      if (energyOf(pafSum(a))!=0){ fprintf(stderr,"FATAL enum PAF\n"); return 2; }
      string ss=seqStr(a);
      struct Kind{string name; Mat H;};
      vector<Kind> kinds={{"Williamson",williamsonH(a)},{"GS(symseq)",goethalsSeidelH(a)}};
      for(auto &k: kinds) for(int tr=0;tr<2;tr++){
        Mat H=tr?transposeMat(k.H):k.H;
        string kind=k.name+(tr?"^T":"");
        if(!isHadamard(H)){ fprintf(stderr,"FATAL %s not Hadamard %s\n",kind.c_str(),ss.c_str()); return 2; }
        NuRes r=nuMax(H); hist[r.nu]++;
        if(r.nu>bestByKind[kind]) bestByKind[kind]=r.nu;
        printf("[%s] quad=%d/%zu kind=%s nu_max=%d triple=%d,%d,%d spectrum={%s} seq=%s\n",
               nowstr().c_str(), idx, quads.size(), kind.c_str(), r.nu,
               r.triple[0],r.triple[1],r.triple[2], spectrumStr(r.spectrum).c_str(), ss.c_str());
        fflush(stdout);
      }
    }
    printf("[%s] === enumW DONE quadruples=%zu ===\n", nowstr().c_str(), quads.size());
    for(auto &kv:bestByKind) printf("  kind=%s best_nu=%d\n",kv.first.c_str(),kv.second);
    printf("  nu_hist:"); for(auto &kv:hist) printf(" %d:%lld",kv.first,kv.second); printf("\n"); fflush(stdout);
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
      // cap each attempt so the test respects the time budget roughly
      if(saSolve(rng,sym,a,st,300000,20)){ sols++; if(sols<=3) printf("sol seq=%s\n",seqStr(a).c_str()); }
      steps+=st;
    }
    printf("satest sym=%d seconds=%.0f seed=%llu solutions=%lld steps=%lld\n",
           (int)sym,seconds,(unsigned long long)seed,sols,steps);
    return 0;
  }
  if (mode=="searchGS"){
    double seconds = argc>2?atof(argv[2]):1800;
    uint64_t seed = argc>3?strtoull(argv[3],nullptr,10):20261217ULL;
    string bestPath = argc>4?argv[4]:"best85_3norm.txt";
    int shiftsPerSol = argc>5?atoi(argv[5]):20;
    printf("[%s] === GS SA search seconds=%.0f seed=%llu shifts_per_sol=%d ===\n",
           nowstr().c_str(), seconds, (unsigned long long)seed, shiftsPerSol); fflush(stdout);
    mt19937_64 rng(seed);
    auto t0=chrono::steady_clock::now();
    auto elapsed=[&]{ return chrono::duration<double>(chrono::steady_clock::now()-t0).count(); };
    set<string> seen;
    long long attempts=0,solutions=0,unique=0,steps=0,evals=0;
    map<string,long long> cntByKind; map<string,int> bestByKind; map<int,long long> hist;
    int globalBest=-1; string globalBestDesc; double lastSummary=0;
    auto evaluate=[&](const string& kind, const Mat& H, const string& ss, bool logAlways=true){
      if(!isHadamard(H)){ fprintf(stderr,"FATAL %s not Hadamard %s\n",kind.c_str(),ss.c_str()); exit(2); }
      NuRes r=nuMax(H); evals++; cntByKind[kind]++; hist[r.nu]++;
      if(r.nu>bestByKind[kind]) bestByKind[kind]=r.nu;
      if(logAlways){
        printf("[%s] sol=%lld uniq=%lld kind=%s nu_max=%d triple=%d,%d,%d spectrum={%s} seq=%s\n",
               nowstr().c_str(), solutions, unique, kind.c_str(), r.nu,
               r.triple[0],r.triple[1],r.triple[2], spectrumStr(r.spectrum).c_str(), ss.c_str());
        fflush(stdout);
      }
      if(r.nu>globalBest){
        globalBest=r.nu; globalBestDesc=kind+" seq="+ss;
        saveBest(bestPath,r.nu,kind,r,ss,"seed="+to_string(seed)+" elapsed="+to_string(elapsed()));
        printf("[%s] NEW GLOBAL BEST nu=%d kind=%s (saved %s)\n",nowstr().c_str(),r.nu,kind.c_str(),bestPath.c_str());
        fflush(stdout);
        if(r.nu>=692){
          saveBest("win85_3norm.txt",r.nu,kind,r,ss,"WIN nu>=692");
          printf("[%s] *** nu>=692 WIN saved win85_3norm.txt ***\n",nowstr().c_str()); fflush(stdout);
        }
      }
    };
    while(elapsed()<seconds){
      attempts++;
      Seq a; long long st=0;
      bool ok=saSolve(rng,false,a,st,300000,50);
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
      Mat H=goethalsSeidelH(a);
      evaluate("GoethalsSeidel",H,ss);
      evaluate("GoethalsSeidel^T",transposeMat(H),ss);
      // cyclic shifts of each sequence preserve PAF -> more GS matrices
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
    printf("[%s] === DONE elapsed=%.0fs attempts=%lld solutions=%lld unique=%lld evals=%lld sa_steps=%lld global_best_nu=%d (%s) ===\n",
           nowstr().c_str(),elapsed(),attempts,solutions,unique,evals,steps,globalBest,globalBestDesc.c_str());
    for(auto &kv:cntByKind) printf("  kind=%s count=%lld best_nu=%d\n",kv.first.c_str(),kv.second,bestByKind[kv.first]);
    printf("  nu_hist:"); for(auto &kv:hist) printf(" %d:%lld",kv.first,kv.second); printf("\n"); fflush(stdout);
    return 0;
  }
  if (mode=="shifts"){
    // Exhaustive relative cyclic shifts (t0=0) of a given quadruple, GS array.
    // args: seq t1lo t1hi bestpath   (shard over t1)
    Seq a; if(argc<3 || !parseSeq(argv[2],a)){ fprintf(stderr,"bad seq\n"); return 1; }
    int t1lo=argc>3?atoi(argv[3]):0, t1hi=argc>4?atoi(argv[4]):21;
    string bestPath=argc>5?argv[5]:"best85_shifts.txt";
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
  if (mode=="shiftsAll"){
    // Exhaustive relative shifts of ALL 34 Williamson quadruples, GS array.
    // args: shard nshards bestpath
    int shard=argc>2?atoi(argv[2]):0, nshards=argc>3?atoi(argv[3]):1;
    string bestPath=argc>4?argv[4]:"best85_shiftsAll.txt";
    struct Item { array<int,m> a; array<int,10> paf; };
    vector<Item> items;
    for (int mask=0; mask<1024; mask++){
      Item it; it.a[0]=1;
      for(int k=1;k<=10;k++){ int v=((mask>>(k-1))&1)?1:-1; it.a[k]=v; it.a[m-k]=v; }
      for(int s=1;s<=10;s++){ int v=0; for(int i=0;i<m;i++) v+=it.a[i]*it.a[(i+s)%m]; it.paf[s-1]=v; }
      items.push_back(it);
    }
    auto keyOf=[&](const array<int,10>&v){ string s; s.resize(10); for(int i=0;i<10;i++) s[i]=char(v[i]+64); return s; };
    unordered_map<string, vector<pair<int,int>>> pairs; pairs.reserve(600000);
    for(int i=0;i<1024;i++) for(int j=i;j<1024;j++){
      array<int,10> v; for(int s=0;s<10;s++) v[s]=items[i].paf[s]+items[j].paf[s];
      pairs[keyOf(v)].push_back({i,j});
    }
    set<array<int,4>> quads;
    for(auto &kv: pairs){
      array<int,10> comp; for(int s=0;s<10;s++) comp[s]=-(int(kv.first[s])-64);
      auto it=pairs.find(keyOf(comp)); if(it==pairs.end()) continue;
      for(auto &p1: kv.second) for(auto &p2: it->second){
        array<int,4> q={p1.first,p1.second,p2.first,p2.second};
        sort(q.begin(),q.end()); quads.insert(q);
      }
    }
    printf("[%s] === shiftsAll shard=%d/%d quadruples=%zu ===\n",nowstr().c_str(),shard,nshards,quads.size()); fflush(stdout);
    long long evals=0; int best=-1; map<int,long long> hist; string bestDesc; int idx=0;
    for(auto &q: quads){
      idx++; if((idx-1)%nshards!=shard) continue;
      Seq a; for(int t=0;t<4;t++) a[t]=items[q[t]].a;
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
            best=r.nu; bestDesc=string(tr?"GS-shift^T":"GS-shift")+" quad="+to_string(idx)+" t=0,"+to_string(t1)+","+to_string(t2)+","+to_string(t3);
            saveBest(bestPath,r.nu,bestDesc,r,seqStr(b),"base_seq="+seqStr(a));
            printf("[%s] NEW BEST nu=%d %s seq=%s\n",nowstr().c_str(),r.nu,bestDesc.c_str(),seqStr(b).c_str()); fflush(stdout);
          }
        }
      }
      printf("[%s] quad=%d/%zu base_seq=%s shift_best_nu=%d hist:",nowstr().c_str(),idx,quads.size(),seqStr(a).c_str(),quadBest);
      for(auto &kv:quadHist) printf(" %d:%lld",kv.first,kv.second);
      printf("\n"); fflush(stdout);
    }
    printf("[%s] === shiftsAll DONE shard=%d evals=%lld best_nu=%d (%s) ===\n",nowstr().c_str(),shard,evals,best,bestDesc.c_str());
    printf("  nu_hist:"); for(auto &kv:hist) printf(" %d:%lld",kv.first,kv.second); printf("\n"); fflush(stdout);
    return 0;
  }
  fprintf(stderr,"usage: %s paley|enumW|satest sym|gs <sec> <seed>|searchGS <sec> <seed> <bestpath> <shifts>|shifts <seq> <t1lo> <t1hi> <bestpath>|shiftsAll <shard> <nshards> <bestpath>\n",argv[0]);
  return 1;
}
