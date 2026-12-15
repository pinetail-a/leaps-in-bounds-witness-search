#include <bits/stdc++.h>
using namespace std;
int main(int argc,char**argv){
 int n=atoi(argv[1]),R=atoi(argv[2]),M=atoi(argv[3]); // M orbits of size 3 under +111..1
 double secs=atof(argv[4]); unsigned seed=atoi(argv[5]);
 mt19937 rng(seed);
 int N=1;for(int i=0;i<n;i++)N*=3;
 vector<array<int,14>> dig(N);
 for(int x=0;x<N;x++){int t=x;for(int i=0;i<n;i++){dig[x][i]=t%3;t/=3;}}
 vector<vector<int>> ball(N);
 for(int x=0;x<N;x++)for(int y=0;y<N;y++){int d=0;for(int i=0;i<n;i++)d+=dig[x][i]!=dig[y][i];if(d<=R)ball[x].push_back(y);}
 auto shift=[&](int x,int s){int w=0,p=1;for(int i=0;i<n;i++){w+=((dig[x][i]+s)%3)*p;p*=3;}return w;};
 vector<int> reps(M); vector<int> cover(N,0);
 auto addrep=[&](int r,int delta){for(int s=0;s<3;s++)for(int y:ball[shift(r,s)])cover[y]+=delta;};
 auto t0=chrono::steady_clock::now(); int best=1e9; vector<int> bestreps; long long iters=0;
 while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<secs){
  fill(cover.begin(),cover.end(),0);
  for(int i=0;i<M;i++){reps[i]=rng()%N;addrep(reps[i],1);}
  int cur=0;for(int v:cover)cur+=v==0;
  int maxit=200000;
  for(int it=0;it<maxit&&cur>0;it++){
   iters++;
   double T=2.0*pow(0.05/2.0,(double)it/maxit);
   int u;do{u=rng()%N;}while(cover[u]>0);
   int nw=(rng()%3==0)?u:ball[u][rng()%ball[u].size()];
   int ci=rng()%M;int old=reps[ci];
   addrep(old,-1);
   int delta=0;
   // recompute delta via uncovered count diff approx: count after removal
   int after=0;for(int v:cover)after+=v==0;
   addrep(nw,1);
   int nc=0;for(int v:cover)nc+=v==0;
   if(nc<=cur||uniform_real_distribution<>(0,1)(rng)<exp(-(nc-cur)/T)){reps[ci]=nw;cur=nc;
     if(cur<best){best=cur;bestreps=reps;printf("best %d iters %lld\n",best,iters);fflush(stdout);if(best==0)goto done;}
   }else{addrep(nw,-1);addrep(old,1);}
  }
 }
 done:
 printf("n=%d R=%d orbits=%d seed=%u iters=%lld best_uncovered=%d\n",n,R,M,seed,iters,best);
 for(int r:bestreps){for(int i=0;i<n;i++)printf("%d",dig[r][i]);printf("\n");}
 return 0;
}
