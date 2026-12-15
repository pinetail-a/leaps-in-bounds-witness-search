#include <bits/stdc++.h>
using namespace std;
int main(int argc,char**argv){
 int n=atoi(argv[1]),R=atoi(argv[2]),M=atoi(argv[3]);
 double secs=atof(argv[4]); unsigned seed=atoi(argv[5]);
 mt19937 rng(seed);
 int N=1; for(int i=0;i<n;i++)N*=3;
 vector<vector<int>> ball(N);
 vector<array<int,14>> dig(N);
 for(int x=0;x<N;x++){int t=x;for(int i=0;i<n;i++){dig[x][i]=t%3;t/=3;}}
 for(int x=0;x<N;x++)for(int y=0;y<N;y++){int d=0;for(int i=0;i<n;i++)d+=dig[x][i]!=dig[y][i];if(d<=R)ball[x].push_back(y);}
 auto t0=chrono::steady_clock::now();
 int best=1e9; vector<int> bestcode; long long iters=0;
 vector<int> code(M),cover(N);
 while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<secs){
  for(int i=0;i<M;i++)code[i]=rng()%N;
  fill(cover.begin(),cover.end(),0);
  for(int c:code)for(int y:ball[c])cover[y]++;
  int cur=0; for(int v:cover)cur+=v==0;
  double T0=2.0,T1=0.05;
  int maxit=300000;
  for(int it=0;it<maxit && cur>0;it++){
   iters++;
   double T=T0*pow(T1/T0,(double)it/maxit);
   int u; do{u=rng()%N;}while(cover[u]>0);
   int nw = (rng()%3==0)? u : ball[u][rng()%ball[u].size()];
   int ci=rng()%M; int old=code[ci]; if(old==nw)continue;
   int delta=0;
   for(int y:ball[old]) if(cover[y]==1) delta++;
   for(int y:ball[old])cover[y]--;
   for(int y:ball[nw]) if(cover[y]==0) delta--;
   if(delta<=0 || uniform_real_distribution<>(0,1)(rng)<exp(-delta/T)){
     for(int y:ball[nw])cover[y]++;
     code[ci]=nw; cur+=delta;
     if(cur<best){best=cur;bestcode=code;printf("best %d iters %lld\n",best,iters);fflush(stdout);if(best==0)goto done;}
   }else for(int y:ball[old])cover[y]++;
  }
 }
 done:
 printf("n=%d R=%d M=%d seed=%u iters=%lld best_uncovered=%d\n",n,R,M,seed,iters,best);
 if(best==0){for(int c:bestcode){for(int i=0;i<n;i++)printf("%d",dig[c][i]);printf("\n");}}
 return 0;
}
