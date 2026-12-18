// Matrix-method SA for K5(n,R): code = {x in F5^n : Hx in S}, H=[I_r|A]
// size = M * 5^(n-r); uncovered syndromes = #{t in F5^r : t not in S+B},
// B = {sum a_i col_i : wt(a) <= R}. Usage: matrix5 n R r M secs seed outfile
#include <bits/stdc++.h>
using namespace std;
int n,R,r,M,Ns;
vector<int> pw5;
mt19937_64 rng;
struct Pat{ vector<pair<int,int>> v; }; // (col index, multiplier)
vector<Pat> pats;
vector<int> seen; int seenMark=1;
int addmod(int a,int b){ int s=a+b; return s>=5?s-5:s; }
// syndrome encoded base5 digits; add scalar*col
inline int addScaled(int syn,int scalar,const vector<uint8_t>& col){
  int out=0;
  for(int i=r-1;i>=0;i--){
    int d=(syn/pw5[i])%5;
    d=(d+scalar*col[i])%5;
    out=out*5+d;
  }
  return out;
}
int evalCost(const vector<vector<uint8_t>>& col,const vector<int>& S, vector<int>* ballOut=nullptr){
  // build B
  vector<int> B; B.reserve(pats.size());
  ++seenMark;
  for(auto &p:pats){
    int syn=0;
    for(auto [idx,mult]:p.v) syn=addScaled(syn,mult,col[idx]);
    if(seen[syn]!=seenMark){seen[syn]=seenMark;B.push_back(syn);}
  }
  if(ballOut) *ballOut=B;
  ++seenMark;
  int covered=0;
  for(int s:S) for(int b:B){
    // add s+b digitwise
    int out=0, ss=s, bb=b;
    // decode from least significant
    int digits[12];
    for(int i=0;i<r;i++){digits[i]=(ss%5+bb%5)%5;ss/=5;bb/=5;}
    for(int i=r-1;i>=0;i--) out=out*5+digits[i];
    if(seen[out]!=seenMark){seen[out]=seenMark;covered++;}
  }
  return Ns-covered;
}
int main(int argc,char**argv){
  n=atoi(argv[1]);R=atoi(argv[2]);r=atoi(argv[3]);M=atoi(argv[4]);
  double secs=atof(argv[5]); rng.seed(strtoull(argv[6],0,10));
  const char* out=argv[7];
  pw5.assign(13,1); for(int i=1;i<13;i++)pw5[i]=pw5[i-1]*5;
  Ns=pw5[r]; seen.assign(Ns,0);
  // patterns wt<=R
  vector<pair<int,int>> cur;
  function<void(int,int)> gen=[&](int pos,int wt){
    if(pos==n){ if(wt<=R) pats.push_back({cur}); return; }
    gen(pos+1,wt);
    if(wt<R) for(int mlt=1;mlt<5;mlt++){cur.push_back({pos,mlt});gen(pos+1,wt+1);cur.pop_back();}
  };
  gen(0,0);
  auto randCol=[&](){ vector<uint8_t> c(r); for(int i=0;i<r;i++)c[i]=rng()%5; return c; };
  vector<vector<uint8_t>> col(n, vector<uint8_t>(r,0));
  for(int i=0;i<r && i<n;i++) col[i][i]=1;
  for(int i=r;i<n;i++) col[i]=randCol();
  vector<int> S(M); for(int i=0;i<M;i++) S[i]=rng()%Ns;
  int cost=evalCost(col,S);
  int best=cost; auto bestCol=col; auto bestS=S;
  auto t0=chrono::steady_clock::now();
  long long steps=0,accepts=0,restarts=0;
  double lastRestart=0;
  while(true){
    double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
    if(el>=secs) break;
    if(el-lastRestart>secs/8 && steps>0){ // restart from best with kick, or fresh sometimes
      lastRestart=el; restarts++;
      if(restarts%3==0){ for(int i=r;i<n;i++)col[i]=randCol(); for(int i=0;i<M;i++)S[i]=rng()%Ns; }
      else { col=bestCol; S=bestS;
        for(int k=0;k<3;k++){ if(n>r && rng()%2){int i=r+rng()%(n-r);col[i][rng()%r]=rng()%5;} else S[rng()%M]=rng()%Ns; } }
      cost=evalCost(col,S); continue;
    }
    double cyc=fmod(el,secs/8)/(secs/8);
    double T=8.0*pow(0.05/8.0,cyc);
    // move: change S element or free column coordinate
    bool moveS = (n==r) || (rng()%100<55);
    int si=-1,ci=-1,coord=-1,oldS=0; uint8_t oldV=0;
    if(moveS){ si=rng()%M; oldS=S[si];
      if(rng()%100<70){ int d=rng()%r; int dig=(oldS/pw5[d])%5; int nd=rng()%5; S[si]=oldS+(nd-dig)*pw5[d]; }
      else S[si]=rng()%Ns;
    }else{ ci=r+rng()%(n-r); coord=rng()%r; oldV=col[ci][coord]; col[ci][coord]=rng()%5; }
    int nc=evalCost(col,S); steps++;
    bool acc = nc<=cost || uniform_real_distribution<double>(0,1)(rng)<exp(-(nc-cost)/T);
    if(acc){ cost=nc; accepts++;
      if(cost<best){best=cost;bestCol=col;bestS=S;
        printf("t=%.1f best_uncovered_syndromes=%d steps=%lld\n",el,best,steps);fflush(stdout);
        if(best==0) break; }
    }else{
      if(moveS) S[si]=oldS; else col[ci][coord]=oldV;
    }
  }
  long long size=(long long)M*pw5[n-r];
  printf("RESULT K5(%d,%d) r=%d M=%d size=%lld best_uncovered_syndromes=%d/%d steps=%lld accepts=%lld restarts=%lld\n",
         n,R,r,M,size,best,Ns,steps,accepts,restarts);
  FILE* f=fopen(out,"w");
  fprintf(f,"K5 n=%d R=%d r=%d M=%d size=%lld best_uncovered_syndromes=%d seed=%s\n",n,R,r,M,size,best,argv[6]);
  fprintf(f,"cols:\n");
  for(auto &c:bestCol){ for(int i=0;i<r;i++)fprintf(f,"%d",c[i]); fprintf(f,"\n"); }
  fprintf(f,"S:\n");
  for(int s:bestS){ for(int i=r-1;i>=0;i--)fprintf(f,"%d",(s/pw5[i])%5); fprintf(f,"\n"); }
  fclose(f);
  return 0;
}
