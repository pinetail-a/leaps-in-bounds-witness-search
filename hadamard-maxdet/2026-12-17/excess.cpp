#include <bits/stdc++.h>
using namespace std;
int main(int argc,char**argv){
 int p=83,m=84; double secs=atof(argv[1]); unsigned seed=atoi(argv[2]); int mult=atoi(argv[3]);
 vector<int> qr(p,0); for(int i=1;i<p;i++)qr[(i*i)%p]=1;
 auto chi=[&](int a){a=((a%p)+p)%p; return a==0?0:(qr[a]?1:-1);};
 static int H[84][84];
 H[0][0]=1; for(int j=0;j<p;j++){H[0][1+j]=1;H[1+j][0]=-1;}
 for(int i=0;i<p;i++)for(int j=0;j<p;j++)H[1+i][1+j]=chi(mult*(j-i))+(i==j);
 mt19937 rng(seed);
 vector<int>u(m,1),v(m,1),Hv(m,0),uH(m,0);
 for(int i=0;i<m;i++)for(int j=0;j<m;j++){Hv[i]+=H[i][j];uH[j]+=H[i][j];}
 long S=0; for(int x:Hv)S+=x; long best=S; vector<int>bu=u,bv=v;
 auto t0=chrono::steady_clock::now(); long long it=0;
 while(true){ double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count(); if(el>secs)break;
  double T=30*pow(0.5/30,el/secs); it++;
  if(rng()%2){int i=rng()%m; long d=-2L*u[i]*Hv[i];
   if(d>=0||uniform_real_distribution<double>(0,1)(rng)<exp(d/T)){for(int j=0;j<m;j++)uH[j]-=2*u[i]*H[i][j];u[i]*=-1;S+=d;}}
  else{int j=rng()%m; long d=-2L*v[j]*uH[j];
   if(d>=0||uniform_real_distribution<double>(0,1)(rng)<exp(d/T)){for(int i=0;i<m;i++)Hv[i]-=2*v[j]*H[i][j];v[j]*=-1;S+=d;}}
  if(S>best){best=S;bu=u;bv=v;printf("it %lld S %ld\n",it,best);fflush(stdout);}
 }
 printf("done iters %lld bestS %ld log10det %.8f\nu=",it,best,42*log10(84.0)+log10(1+best/84.0));
 for(int x:bu)printf("%c",x>0?'+':'-'); printf("\nv="); for(int x:bv)printf("%c",x>0?'+':'-'); printf("\n");
}
