// Generalized covering-code SA probe: K_q(n,R) <= M ?
// usage: probe q n R M seconds seed outfile
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <functional>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>
using namespace std;

int q,n,R,M;
vector<int> pw;
vector<vector<uint8_t>> ball; // digit offsets, wt<=R (offset digit = change flag value? store target-relative: we store pattern p where covered word digits differ from codeword in coords where p!=0; actual digit = any != codeword)
 // Instead ball patterns as masks+choices are awkward for q>2.
 // We enumerate covered words directly: for codeword c, covered = all w with dist<=R.
 // Precompute ball as list of (mask, digits) where digits give w digit where mask bit set... but w digit can be any != c.
 // Simpler: precompute all words' digits, and for a codeword iterate over all N words? N<=32768, M small.
 // Incremental move: iterate all N, compute dist to old and new via precomputed digit table (uint8). N=16384, ~16k*7 ops/step ~ 100k, maybe 50k steps/s. Acceptable for probe? Use ball enumeration instead:
vector<vector<uint8_t>> ballPat; // each: digits d_i in [0,q): covered word digit = (c_i + d_i) % q ; wt = #{d_i!=0} <= R. This covers each w exactly once.
vector<int> coverCnt;
vector<vector<uint8_t>> code; // M x n
int uncovered=0;
mt19937_64 rng;

int idxOf(const vector<uint8_t>& d){int s=0;for(int i=0;i<n;i++)s+=d[i]*pw[i];return s;}

// apply codeword c with delta +1/-1 to coverCnt, return change in uncovered
int applyBall(const vector<uint8_t>& c,int delta){
  int du=0;
  vector<uint8_t> w(n);
  for(auto &p: ballPat){
    int id=0;
    for(int i=0;i<n;i++){int d=c[i]+p[i]; if(d>=q)d-=q; id+=d*pw[i];}
    int before=coverCnt[id];
    int after=before+delta;
    coverCnt[id]=after;
    if(before==0&&after>0)du--;
    if(before>0&&after==0)du++;
  }
  return du;
}

int main(int argc,char**argv){
  q=atoi(argv[1]);n=atoi(argv[2]);R=atoi(argv[3]);M=atoi(argv[4]);
  double secs=atof(argv[5]); uint64_t seed=strtoull(argv[6],0,10);
  const char* out=argv[7];
  rng.seed(seed);
  pw.assign(n+1,1); for(int i=1;i<=n;i++)pw[i]=pw[i-1]*q;
  int N=pw[n];
  // ball patterns
  vector<uint8_t> pat(n,0);
  function<void(int,int)> gen=[&](int pos,int wt){
    if(pos==n){ if(wt<=R) ballPat.push_back(pat); return;}
    for(int d=0;d<q;d++){pat[pos]=d; gen(pos+1,wt+(d!=0));}
  };
  gen(0,0);
  // all words digits for picking uncovered
  vector<vector<uint8_t>> words(N, vector<uint8_t>(n));
  for(int x=0;x<N;x++){int t=x;for(int i=0;i<n;i++){words[x][i]=t%q;t/=q;}}
  coverCnt.assign(N,0);
  code.assign(M, vector<uint8_t>(n));
  for(int i=0;i<M;i++)for(int j=0;j<n;j++)code[i][j]=rng()%q;
  uncovered=N;
  for(auto &c:code) uncovered+=applyBall(c,+1);
  int best=uncovered; auto bestCode=code;
  auto t0=chrono::steady_clock::now();
  long long steps=0, accepts=0;
  double T0=25.0, T1=0.3;
  // temperature scaled by typical delta; cycles of secs/6
  while(true){
    double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
    if(el>=secs)break;
    double cyc=fmod(el, secs/6.0)/(secs/6.0);
    double T=T0*pow(T1/T0,cyc);
    // restart from best at cycle boundaries (approx: when cyc small and steps>0)
    // handled by periodic check below
    int ci=rng()%M;
    vector<uint8_t> nw=code[ci];
    int mode=rng()%100;
    if(mode<20){
      // guided: pick uncovered word (sample tries), move codeword near it
      int u=-1;
      for(int t=0;t<200;t++){int cand=rng()%N; if(coverCnt[cand]==0){u=cand;break;}}
      if(u<0) continue;
      nw=words[u];
      int t=rng()%(R+1);
      for(int k=0;k<t;k++){int j=rng()%n; nw[j]=rng()%q;}
    }else if(mode<95){
      int flips=1+(rng()%3==0);
      for(int k=0;k<flips;k++){int j=rng()%n; nw[j]=rng()%q;}
    }else{
      for(int j=0;j<n;j++)nw[j]=rng()%q;
    }
    if(nw==code[ci]) continue;
    int du=0;
    du+=applyBall(code[ci],-1);
    du+=applyBall(nw,+1);
    steps++;
    bool acc = du<=0 || uniform_real_distribution<double>(0,1)(rng) < exp(-du/T);
    if(acc){
      code[ci]=nw; uncovered+=du; accepts++;
      if(uncovered<best){best=uncovered;bestCode=code;
        printf("t=%.1f best_uncovered=%d steps=%lld\n",el,best,steps);fflush(stdout);
        if(best==0)break;
      }
    }else{
      applyBall(nw,-1);
      applyBall(code[ci],+1);
    }
    if(steps%200000==0){
      // sanity + restart from best sometimes
      int cnt=0; for(int v:coverCnt) if(v==0)cnt++;
      if(cnt!=uncovered){printf("MISMATCH %d vs %d\n",cnt,uncovered);return 1;}
    }
  }
  printf("RESULT q=%d n=%d R=%d M=%d best_uncovered=%d steps=%lld accepts=%lld ball=%zu N=%d\n",q,n,R,M,best,steps,accepts,ballPat.size(),N);
  FILE* f=fopen(out,"w");
  fprintf(f,"q=%d n=%d R=%d M=%d best_uncovered=%d seed=%llu\n",q,n,R,M,best,(unsigned long long)seed);
  for(auto &c:bestCode){for(int j=0;j<n;j++)fprintf(f,"%d",c[j]);fprintf(f,"\n");}
  fclose(f);
  return 0;
}
