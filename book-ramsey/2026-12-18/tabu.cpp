#include <bits/stdc++.h>
using namespace std;
int V,m,n;
int excess(const vector<unsigned>&adj){
 int E=0;
 for(int i=0;i<V;i++)for(int j=i+1;j<V;j++){
  if(adj[i]>>j&1){int c=__builtin_popcount(adj[i]&adj[j]); if(c>m-1)E+=c-(m-1);}
  else{unsigned ni=~adj[i],nj=~adj[j]; int c=__builtin_popcount(ni&nj&((1u<<V)-1)); c-=2; if(c>n-1)E+=c-(n-1);}
 }
 return E;
}
int main(int argc,char**argv){
 V=atoi(argv[1]);m=atoi(argv[2]);n=atoi(argv[3]);double secs=atof(argv[4]);unsigned seed=atoi(argv[5]);
 mt19937 rng(seed); vector<unsigned>adj(V,0);
 for(int i=0;i<V;i++)for(int j=i+1;j<V;j++)if(rng()%2){adj[i]|=1u<<j;adj[j]|=1u<<i;}
 int cur=excess(adj),best=cur; vector<unsigned>ba=adj;
 auto t0=chrono::steady_clock::now(); long long it=0;
 while(true){double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count(); if(el>secs)break;
  double T=1.5*pow(0.02/1.5,el/secs); it++;
  int i=rng()%V,j=rng()%V; if(i==j)continue;
  adj[i]^=1u<<j; adj[j]^=1u<<i;
  int ne=excess(adj);
  if(ne<=cur||uniform_real_distribution<double>(0,1)(rng)<exp((cur-ne)/T))cur=ne;
  else{adj[i]^=1u<<j;adj[j]^=1u<<i;}
  if(cur<best){best=cur;ba=adj;printf("it %lld E %d\n",it,best);fflush(stdout);if(best==0)break;}
 }
 printf("done iters %lld bestE %d\n",it,best);
 for(int i=0;i<V;i++){for(int j=0;j<V;j++)printf("%d",(ba[i]>>j&1)?1:0);printf("\n");}
}
