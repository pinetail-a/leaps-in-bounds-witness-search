#include <bits/stdc++.h>
using namespace std;
int main(int argc,char**argv){
 int mult=atoi(argv[1]); int p=83,m=84;
 vector<int>qr(p,0); for(int i=1;i<p;i++)qr[i*i%p]=1;
 auto chi=[&](int a){a=((a%p)+p)%p;return a==0?0:(qr[a]?1:-1);};
 static int H[84][84]; H[0][0]=1;
 for(int j=0;j<p;j++){H[0][1+j]=1;H[1+j][0]=-1;}
 for(int i=0;i<p;i++)for(int j=0;j<p;j++)H[1+i][1+j]=chi(mult*(j-i))+(i==j);
 int best=-1e9; array<int,3>bt;
 for(int a=0;a<m;a++)for(int b=a+1;b<m;b++)for(int c=b+1;c<m;c++){
   int cs[84]; for(int j=0;j<m;j++)cs[j]=H[a][j]*H[b][j]*H[c][j];
   int nu=0;
   for(int i=0;i<m;i++){int s=0;for(int j=0;j<m;j++)s+=H[i][j]*cs[j]; nu+=(i==a||i==b||i==c)?s:abs(s);}
   if(nu>best){best=nu;bt={a,b,c};}
 }
 printf("mult %d best nu %d triple %d %d %d\n",mult,best,bt[0],bt[1],bt[2]);
}
