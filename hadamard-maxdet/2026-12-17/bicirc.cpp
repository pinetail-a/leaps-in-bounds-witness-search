#include <bits/stdc++.h>
using namespace std;
// bordered bicirculant order 2m+1: [[1, j^T, -j^T],[j,A,B],[j,-B,-A^T]], A,B circulant first rows a,b
int m; vector<complex<double>> W; // DFT matrix m x m
double logdet_ab(const vector<int>&a,const vector<int>&b){
  // modes k=1..m-1: 2x2 block [[ah,bh],[-bh, -conj(ah)]] det = -|ah|^2+|bh|^2? compute directly
  double ld=0;
  for(int k=1;k<m;k++){
    complex<double> ah=0,bh=0;
    for(int i=0;i<m;i++){ ah+=(double)a[i]*W[k*m+i]; bh+=(double)b[i]*W[k*m+i]; }
    complex<double> d = ah*(-conj(ah)) - bh*(-bh);
    ld += log(abs(d));
  }
  // k=0 + border: 3x3 [[1, sqrt(m), -sqrt(m)],[sqrt(m), ah0, bh0],[sqrt(m), -bh0, -ah0]]
  double ah0=0,bh0=0; for(int i=0;i<m;i++){ah0+=a[i];bh0+=b[i];}
  double s=sqrt((double)m);
  double M[3][3]={{1,s,-s},{s,ah0,bh0},{s,-bh0,-ah0}};
  double det=M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])-M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])+M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]);
  ld += log(fabs(det));
  return ld/log(10.0);
}
int main(int argc,char**argv){
  m=atoi(argv[1]); double secs=atof(argv[2]); unsigned seed=atoi(argv[3]);
  W.resize(m*m);
  for(int k=0;k<m;k++)for(int i=0;i<m;i++) W[k*m+i]=polar(1.0,-2*M_PI*k*i/m);
  mt19937 rng(seed);
  vector<int>a(m),b(m);
  for(auto&x:a)x=rng()%2?1:-1; for(auto&x:b)x=rng()%2?1:-1;
  double cur=logdet_ab(a,b), best=cur; vector<int>ba=a,bb=b;
  auto t0=chrono::steady_clock::now(); long long it=0;
  while(true){
    double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
    if(el>secs)break;
    double frac=el/secs; double T=0.02*pow(0.0005/0.02,frac);
    int which=rng()%2, pos=rng()%m;
    if(which)a[pos]*=-1; else b[pos]*=-1;
    double nl=logdet_ab(a,b); it++;
    if(nl>=cur || uniform_real_distribution<double>(0,1)(rng)<exp((nl-cur)/T)) cur=nl;
    else { if(which)a[pos]*=-1; else b[pos]*=-1; }
    if(cur>best){best=cur;ba=a;bb=b; printf("it %lld log10det %.8f\n",it,best); fflush(stdout);}
  }
  printf("done iters %lld best %.8f\na=",it,best); for(int x:ba)printf("%c",x>0?'+':'-');
  printf("\nb="); for(int x:bb)printf("%c",x>0?'+':'-'); printf("\n");
}
