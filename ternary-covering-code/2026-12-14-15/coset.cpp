#include <bits/stdc++.h>
using namespace std;
int main(int argc,char**argv){
 int n=atoi(argv[1]),R=atoi(argv[2]),k=atoi(argv[3]);
 double secs=atof(argv[4]); unsigned seed=atoi(argv[5]);
 mt19937 rng(seed);
 int N=1; for(int i=0;i<n;i++)N*=3;
 vector<array<int,14>> dig(N);
 for(int x=0;x<N;x++){int t=x;for(int i=0;i<n;i++){dig[x][i]=t%3;t/=3;}}
 vector<vector<int>> ball(N);
 for(int x=0;x<N;x++)for(int y=0;y<N;y++){int d=0;for(int i=0;i<n;i++)d+=dig[x][i]!=dig[y][i];if(d<=R)ball[x].push_back(y);}
 int C=1; for(int i=0;i<k;i++)C*=3;
 vector<int> G(k*n);
 auto codewords=[&]{
   vector<int> cw;
   for(int a=0;a<C;a++){int t=a;int coef[12];for(int i=0;i<k;i++){coef[i]=t%3;t/=3;}
     int w=0,p=1; for(int j=0;j<n;j++){int s=0;for(int i=0;i<k;i++)s+=coef[i]*G[i*n+j]; w+=(s%3)*p;p*=3;}
     cw.push_back(w);}
   sort(cw.begin(),cw.end()); cw.erase(unique(cw.begin(),cw.end()),cw.end());
   return cw;};
 auto cost=[&]{
   auto cw=codewords(); vector<char> cov(N,0);
   for(int c:cw)for(int y:ball[c])cov[y]=1;
   int u=0;for(char v:cov)u+=!v; return u;};
 auto t0=chrono::steady_clock::now();
 int best=1e9; vector<int> bestG; long long iters=0;
 while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<secs){
  for(int&g:G)g=rng()%3;
  int cur=cost();
  int maxit=60000;
  for(int it=0;it<maxit;it++){
   iters++;
   double T=30.0*pow(0.5/30.0,(double)it/maxit);
   int idx=rng()%(k*n); int old=G[idx]; int nw=rng()%3; if(nw==old)continue;
   G[idx]=nw; int nc=cost();
   if(nc<=cur||uniform_real_distribution<>(0,1)(rng)<exp(-(nc-cur)/T)){cur=nc;
     if(cur<best){best=cur;bestG=G;printf("best uncovered %d iters %lld\n",best,iters);fflush(stdout);}
   }else G[idx]=old;
  }
 }
 printf("n=%d R=%d k=%d seed=%u iters=%lld best_uncovered=%d\n",n,R,k,seed,iters,best);
 printf("G:\n"); for(int i=0;i<k;i++){for(int j=0;j<n;j++)printf("%d",bestG[i*n+j]);printf("\n");}
 return 0;
}
