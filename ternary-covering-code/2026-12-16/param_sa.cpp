// Parameterized local search for ternary covering; params from argv for program/parameter search
#include <bits/stdc++.h>
using namespace std;
int main(int argc,char**argv){
 int n=atoi(argv[1]),R=atoi(argv[2]),M=atoi(argv[3]); double secs=atof(argv[4]); unsigned seed=atoi(argv[5]);
 // params: t0 t1 tabu wupd restart_frac noise
 double t0=atof(argv[6]),t1=atof(argv[7]); int tabu=atoi(argv[8]); double wupd=atof(argv[9]);
 double restart_frac=atof(argv[10]); double noise=atof(argv[11]);
 mt19937 rng(seed);
 int N=1; for(int i=0;i<n;i++)N*=3;
 vector<array<int,14>> dig(N);
 for(int x=0;x<N;x++){int t=x;for(int i=0;i<n;i++){dig[x][i]=t%3;t/=3;}}
 vector<vector<int>> ball(N), coverers(N);
 for(int x=0;x<N;x++)for(int y=0;y<N;y++){int d=0;for(int i=0;i<n;i++)d+=dig[x][i]!=dig[y][i];if(d<=R){ball[x].push_back(y);coverers[y].push_back(x);}}
 vector<int> code(M), cover(N,0), tabu_until(N,0);
 vector<double> weight(N,1.0);
 auto add=[&](int c,int delta){for(int y:ball[c])cover[y]+=delta;};
 for(int i=0;i<M;i++){code[i]=rng()%N;add(code[i],1);}
 auto uncovered=[&]{int u=0;for(int v:cover)u+=v==0;return u;};
 auto wscore=[&]{double s=0;for(int i=0;i<N;i++)if(cover[i]==0)s+=weight[i];return s;};
 int best=uncovered(); vector<int> bestcode=code;
 auto tstart=chrono::steady_clock::now(); long long iters=0;
 int since_improve=0;
 while(chrono::duration<double>(chrono::steady_clock::now()-tstart).count()<secs){
  iters++; since_improve++;
  double frac=chrono::duration<double>(chrono::steady_clock::now()-tstart).count()/secs;
  double T=t0*pow(t1/t0,frac);
  // pick uncovered word
  int u=-1; for(int tries=0;tries<50;tries++){int c=rng()%N;if(cover[c]==0){u=c;break;}}
  if(u<0){if(uncovered()==0){best=0;bestcode=code;break;}else continue;}
  // weight update (PAWS-like)
  if(wupd>0 && rng()%1000 < wupd*1000) weight[u]+=1.0;
  // candidate codeword to add: coverer of u; remove: random or low unique
  int addc=coverers[u][rng()%coverers[u].size()];
  int remi=rng()%M;
  if(uniform_real_distribution<>(0,1)(rng)<noise){ /* random move */ }
  else{
    // choose removal minimizing weighted loss
    double bestloss=1e18;
    for(int t=0;t<8;t++){int i=rng()%M;int c=code[i];double loss=0;
      for(int y:ball[c])if(cover[y]==1)loss+=weight[y];
      if(loss<bestloss){bestloss=loss;remi=i;}}
  }
  int old=code[remi];
  if(old==addc) continue;
  double before=wscore();
  add(old,-1); add(addc,1);
  double after=wscore();
  bool accept = after<=before || uniform_real_distribution<>(0,1)(rng)<exp(-(after-before)/max(T,1e-9));
  if(iters<tabu_until[addc] && after>=before) accept=false;
  if(accept){code[remi]=addc; tabu_until[old]=iters+tabu;
    int uu=uncovered();
    if(uu<best){best=uu;bestcode=code;since_improve=0;printf("best %d iters %lld\n",best,iters);fflush(stdout);if(best==0)break;}
  }else{add(addc,-1);add(old,1);}
  if(since_improve>restart_frac*2000000){
    // restart from best with perturbation
    fill(cover.begin(),cover.end(),0); code=bestcode;
    for(int i=0;i<M;i++)add(code[i],1);
    for(int p=0;p<3;p++){int i=rng()%M;add(code[i],-1);code[i]=rng()%N;add(code[i],1);}
    since_improve=0;
  }
 }
 printf("RESULT n=%d R=%d M=%d seed=%u iters=%lld best=%d params=%.3g,%.3g,%d,%.3g,%.3g,%.3g\n",n,R,M,seed,iters,best,t0,t1,tabu,wupd,restart_frac,noise);
 if(best==0){for(int c:bestcode){for(int i=0;i<n;i++)printf("%d",dig[c][i]);printf("\n");}}
 return 0;
}
