#include <bits/stdc++.h>
using namespace std;
// binary matrix method: n,R,r,M ; code size M*2^(n-r)
int n,R,r,M;
int uncovered(const vector<int>&col,const vector<int>&S){
 int N=1<<r; vector<char>ball(N,0),cov(N,0);
 ball[0]=1;
 for(int i=0;i<n;i++)ball[col[i]]=1;
 for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)ball[col[i]^col[j]]=1;
 if(R>=3)for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)for(int k=j+1;k<n;k++)ball[col[i]^col[j]^col[k]]=1;
 vector<int>bl; for(int x=0;x<N;x++)if(ball[x])bl.push_back(x);
 for(int s:S)for(int b:bl)cov[s^b]=1;
 int u=0; for(char c:cov)if(!c)u++;
 return u;
}
int main(int argc,char**argv){
 n=atoi(argv[1]);R=atoi(argv[2]);r=atoi(argv[3]);M=atoi(argv[4]);double secs=atof(argv[5]);unsigned seed=atoi(argv[6]);
 mt19937 rng(seed); int N=1<<r;
 vector<int>col(n),S(M);
 for(int i=0;i<n;i++)col[i]=(i<r)?(1<<i):(rng()%N);
 for(auto&s:S)s=rng()%N;
 int cur=uncovered(col,S),best=cur; vector<int>bc=col,bs=S;
 auto t0=chrono::steady_clock::now(); long long it=0;
 while(true){double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count(); if(el>secs)break;
  double T=8*pow(0.05/8,el/secs); it++;
  int which=rng()%2, idx, old;
  if(which==0){idx=r+rng()%(n-r); old=col[idx]; col[idx]=rng()%N;}
  else{idx=rng()%M; old=S[idx]; S[idx]=rng()%N;}
  int nu=uncovered(col,S);
  if(nu<=cur||uniform_real_distribution<double>(0,1)(rng)<exp((cur-nu)/T))cur=nu;
  else if(which==0)col[idx]=old; else S[idx]=old;
  if(cur<best){best=cur;bc=col;bs=S;printf("it %lld unc %d\n",it,best);fflush(stdout); if(best==0)break;}
 }
 printf("done iters %lld best %d size %d\ncols:",it,best,M*(1<<(n-r)));
 for(int c:bc)printf(" %d",c); printf("\nS:"); for(int s:bs)printf(" %d",s); printf("\n");
}
