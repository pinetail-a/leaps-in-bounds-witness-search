#include <bits/stdc++.h>
using namespace std;
int n,R,k;
vector<vector<int>> ball;
vector<array<int,14>> dig;
int N;
int evalG(const vector<int>&G){
 int C=1; for(int i=0;i<k;i++)C*=3;
 vector<char> cov(N,0);
 for(int a=0;a<C;a++){int t=a,coef[12];for(int i=0;i<k;i++){coef[i]=t%3;t/=3;}
  int w=0,p=1; for(int j=0;j<n;j++){int s=0;for(int i=0;i<k;i++)s+=coef[i]*G[i*n+j];w+=(s%3)*p;p*=3;}
  for(int y:ball[w])cov[y]=1;}
 int u=0;for(char v:cov)u+=!v;return u;
}
int main(int argc,char**argv){
 n=atoi(argv[1]);R=atoi(argv[2]);k=atoi(argv[3]);
 N=1;for(int i=0;i<n;i++)N*=3;
 dig.resize(N);
 for(int x=0;x<N;x++){int t=x;for(int i=0;i<n;i++){dig[x][i]=t%3;t/=3;}}
 ball.assign(N,{});
 for(int x=0;x<N;x++)for(int y=0;y<N;y++){int d=0;for(int i=0;i<n;i++)d+=dig[x][i]!=dig[y][i];if(d<=R)ball[x].push_back(y);}
 // enumerate RREF: choose pivot columns, free entries
 vector<int> piv(k);
 function<void(int,int)> choose=[&](int pos,int start){
  if(pos==k){
   vector<int> freepos;
   vector<char> ispiv(n,0); for(int p:piv)ispiv[p]=1;
   for(int i=0;i<k;i++)for(int j=piv[i]+1;j<n;j++)if(!ispiv[j])freepos.push_back(i*n+j);
   int F=freepos.size(); long long total=1; for(int i=0;i<F;i++)total*=3;
   for(long long mask=0;mask<total;mask++){
     vector<int>G(k*n,0);
     for(int i=0;i<k;i++)G[i*n+piv[i]]=1;
     long long t=mask; for(int fp:freepos){G[fp]=t%3;t/=3;}
     int u=evalG(G);
     static int best=1e9;
     if(u<best){best=u;printf("best uncovered %d G:",u);for(int i=0;i<k;i++){printf(" ");for(int j=0;j<n;j++)printf("%d",G[i*n+j]);}printf("\n");fflush(stdout);}
   }
   return;
  }
  for(int c=start;c<=n-k+pos;c++){piv[pos]=c;choose(pos+1,c+1);}
 };
 choose(0,0);
 return 0;
}
