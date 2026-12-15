#include <bits/stdc++.h>
using namespace std;
int main(int argc,char**argv){
 int n=atoi(argv[1]),r=atoi(argv[2]),M=atoi(argv[3]);
 double secs=atof(argv[4]); unsigned seed=atoi(argv[5]);
 mt19937 rng(seed);
 int S3=1; for(int i=0;i<r;i++)S3*=3;
 vector<array<int,12>> dig(S3);
 for(int x=0;x<S3;x++){int t=x;for(int i=0;i<r;i++){dig[x][i]=t%3;t/=3;}}
 auto add=[&](int a,int b,int sgn){int v=0,p=1;for(int i=0;i<r;i++){v+=((dig[a][i]+sgn*dig[b][i])%3+3)%3*p;p*=3;}return v;};
 vector<int> H(n),S(M);
 auto cost=[&]{
   vector<char> cov(S3,0);
   for(int s:S){cov[s]=1;for(int h:H){cov[add(s,h,1)]=1;cov[add(s,h,-1)]=1;}}
   int u=0;for(char c:cov)u+=!c;return u;};
 auto t0=chrono::steady_clock::now();
 int best=1e9; vector<int> bestH,bestS; long long iters=0;
 while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<secs){
  for(int&h:H)h=rng()%S3;
  for(int&s:S)s=rng()%S3;
  int cur=cost();
  int maxit=200000;
  for(int it=0;it<maxit&&cur>0;it++){
   iters++;
   double T=1.5*pow(0.02/1.5,(double)it/maxit);
   bool col=rng()%2;
   int idx=col?rng()%n:rng()%M;
   int old=col?H[idx]:S[idx];
   int nw=rng()%S3; if(nw==old)continue;
   if(col)H[idx]=nw;else S[idx]=nw;
   int nc=cost();
   if(nc<=cur||uniform_real_distribution<>(0,1)(rng)<exp(-(nc-cur)/T)){cur=nc;
     if(cur<best){best=cur;bestH=H;bestS=S;printf("best %d iters %lld\n",best,iters);fflush(stdout);if(best==0)goto done;}
   }else{if(col)H[idx]=old;else S[idx]=old;}
  }
 }
 done:
 printf("n=%d r=%d M=%d seed=%u iters=%lld best_uncovered_syndromes=%d\n",n,r,M,seed,iters,best);
 if(best==0){
   printf("H columns:\n"); for(int h:bestH){for(int i=0;i<r;i++)printf("%d",dig[h][i]);printf("\n");}
   printf("S:\n"); for(int s:bestS){for(int i=0;i<r;i++)printf("%d",dig[s][i]);printf("\n");}
 }
 return 0;
}
