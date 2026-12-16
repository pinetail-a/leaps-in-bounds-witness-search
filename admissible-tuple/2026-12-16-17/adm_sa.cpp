#include <bits/stdc++.h>
using namespace std;
int main(int argc,char**argv){
 int K=atoi(argv[1]); int N=atoi(argv[2]); double secs=atof(argv[3]); unsigned seed=atoi(argv[4]);
 const char* initfile=argc>5?argv[5]:nullptr;
 mt19937 rng(seed);
 vector<int> P; vector<bool> isP(K+1,true);
 for(int i=2;i<=K;i++)if(isP[i]){if(i>2)P.push_back(i);for(int j=i*i;j<=K;j+=i)isP[j]=false;}
 vector<char> inS(N,0);
 if(initfile){ifstream in(initfile); long long x; while(in>>x){int v=x/2; if(v<N)inS[v]=1;}}
 int cnt=0; for(char v:inS)cnt+=v;
 while(cnt>K){int x=rng()%N; if(inS[x]){inS[x]=0;cnt--;}}
 while(cnt<K){int x=rng()%N; if(!inS[x]){inS[x]=1;cnt++;}}
 vector<vector<short>> counts(P.size());
 vector<int> zeros(P.size());
 for(size_t pi=0;pi<P.size();pi++){counts[pi].assign(P[pi],0);for(int x=0;x<N;x++)if(inS[x])counts[pi][x%P[pi]]++;
   zeros[pi]=0;for(short c:counts[pi])zeros[pi]+=c==0;}
 auto pen=[&]{double s=0;for(int z:zeros)s+=exp(-2.0*z);return s;};
 auto viol=[&]{int v=0;for(int z:zeros)v+=z==0;return v;};
 double cur=pen(); int bestv=viol(); double bestp=cur;
 vector<char> bestS=inS;
 auto t0=chrono::steady_clock::now(); long long iters=0; int since=0;
 while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<secs){
  iters++; since++;
  double frac=chrono::duration<double>(chrono::steady_clock::now()-t0).count()/secs;
  double T=0.05*pow(0.0005/0.05,frac);
  int out,inn;
  do{out=rng()%N;}while(!inS[out]);
  do{inn=rng()%N;}while(inS[inn]);
  double delta=0;
  for(size_t pi=0;pi<P.size();pi++){int p=P[pi];int ro=out%p,ri=inn%p;if(ro==ri)continue;
    int z=zeros[pi]; int z2=z-(counts[pi][ri]==0)+(counts[pi][ro]==1);
    delta+=exp(-2.0*z2)-exp(-2.0*z);}
  if(delta<=0||uniform_real_distribution<>(0,1)(rng)<exp(-delta/T)){
    for(size_t pi=0;pi<P.size();pi++){int p=P[pi];int ro=out%p,ri=inn%p;if(ro==ri)continue;
      if(counts[pi][ri]==0)zeros[pi]--; if(counts[pi][ro]==1)zeros[pi]++;
      counts[pi][ro]--;counts[pi][ri]++;}
    inS[out]=0;inS[inn]=1;cur+=delta;
    int v=viol();
    if(v<bestv||(v==bestv&&cur<bestp)){bestv=v;bestp=cur;bestS=inS;since=0;
      printf("best viol=%d pen=%.3f iters=%lld\n",bestv,bestp,iters);fflush(stdout);
      if(bestv==0)break;}
  }
  if(since>3000000){
    // restart from best + perturb
    inS=bestS;
    for(int q=0;q<10;q++){int o,i2;do{o=rng()%N;}while(!inS[o]);do{i2=rng()%N;}while(inS[i2]);inS[o]=0;inS[i2]=1;}
    for(size_t pi=0;pi<P.size();pi++){fill(counts[pi].begin(),counts[pi].end(),0);
      for(int x=0;x<N;x++)if(inS[x])counts[pi][x%P[pi]]++;
      zeros[pi]=0;for(short c:counts[pi])zeros[pi]+=c==0;}
    cur=pen();since=0;
  }
 }
 printf("RESULT K=%d N=%d seed=%u iters=%lld best_viol=%d best_pen=%.3f\n",K,N,seed,iters,bestv,bestp);
 if(bestv==0){for(int x=0;x<N;x++)if(bestS[x])printf("%d ",2*x);printf("\n");}
 return 0;
}
