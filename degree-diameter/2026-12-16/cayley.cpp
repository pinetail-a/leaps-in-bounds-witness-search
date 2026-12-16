#include <bits/stdc++.h>
using namespace std;
// Cayley graph on Z_m x Z_s, (a,b)(c,e)=(a+r^b c, b+e)
int main(int argc,char**argv){
 int D=atoi(argv[1]); double secs=atof(argv[2]); unsigned seed=atoi(argv[3]);
 mt19937 rng(seed);
 auto t0=chrono::steady_clock::now(); long long tries=0; int bestN=0;
 while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<secs){
  tries++;
  // pick group order 58..62 factorizations
  vector<array<int,3>> groups;
  for(int N=58;N<=62;N++)for(int s=1;s<=N;s++)if(N%s==0){int m=N/s;
    for(int r=1;r<m;r++){int p=1;for(int i=0;i<s;i++)p=p*r%m;if(p==1)groups.push_back({m,s,r});}}
  auto [m,s,r]=groups[rng()%groups.size()];
  int N=m*s;
  auto mul=[&](pair<int,int> x,pair<int,int> y){
    int rb=1; for(int i=0;i<x.second;i++)rb=rb*r%m;
    return make_pair((x.first+rb*y.first)%m,(x.second+y.second)%s);};
  auto inv=[&](pair<int,int> x){
    // solve (a,b)(c,e)=(0,0): e=-b, a+r^b c=0
    int rb=1; for(int i=0;i<x.second;i++)rb=rb*r%m;
    for(int c=0;c<m;c++)if((x.first+rb*c)%m==0)return make_pair(c,(s-x.second)%s);
    return make_pair(0,0);};
  vector<pair<int,int>> elems;
  for(int a=0;a<m;a++)for(int b=0;b<s;b++)if(a||b)elems.push_back({a,b});
  shuffle(elems.begin(),elems.end(),rng);
  vector<pair<int,int>> conn;
  for(auto e:elems){
    if((int)conn.size()>=D)break;
    auto ei=inv(e);
    if(ei==e){conn.push_back(e);}
    else if((int)conn.size()+2<=D){conn.push_back(e);conn.push_back(ei);}
  }
  if((int)conn.size()<D)continue;
  // BFS from identity, diameter<=2 iff all reached in 2 steps
  vector<char> seen(N,0); seen[0]=1;
  vector<pair<int,int>> frontier={{0,0}};
  for(int step=0;step<2;step++){
    vector<pair<int,int>> nf;
    for(auto x:frontier)for(auto c:conn){auto y=mul(x,c);int id=y.first*s+y.second;if(!seen[id]){seen[id]=1;nf.push_back(y);}}
    frontier=nf;
  }
  int reached=0;for(char v:seen)reached+=v;
  if(reached==N){
    printf("FOUND N=%d m=%d s=%d r=%d conn:",N,m,s,r);
    for(auto c:conn)printf(" (%d,%d)",c.first,c.second);
    printf("\n"); return 0;
  }
  if(reached>bestN){bestN=reached;printf("best reached %d/%d tries %lld\n",reached,N,tries);fflush(stdout);}
 }
 printf("RESULT tries=%lld bestN=%d\n",tries,bestN);
 return 0;
}
