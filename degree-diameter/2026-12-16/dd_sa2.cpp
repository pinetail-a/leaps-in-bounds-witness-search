#include <bits/stdc++.h>
using namespace std;
int main(int argc,char**argv){
 int D=atoi(argv[1]),N=atoi(argv[2]); double secs=atof(argv[3]); unsigned seed=atoi(argv[4]);
 mt19937 rng(seed);
 vector<vector<char>> adj(N,vector<char>(N,0));
 vector<int> deg(N,0);
 vector<pair<int,int>> pairs;
 for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)pairs.push_back({i,j});
 if(argc>5){ifstream in(argv[5]);string line;int i=0;while(getline(in,line)&&i<N){for(int j=0;j<N&&j<(int)line.size();j++)adj[i][j]=line[j]=='1';i++;}
   for(int i=0;i<N;i++){deg[i]=0;for(int j=0;j<N;j++)deg[i]+=adj[i][j];}}
 else{shuffle(pairs.begin(),pairs.end(),rng);
 for(auto [i,j]:pairs) if(deg[i]<D&&deg[j]<D){adj[i][j]=adj[j][i]=1;deg[i]++;deg[j]++;}}
 vector<vector<short>> common(N,vector<short>(N,0));
 for(int k=0;k<N;k++)for(int i=0;i<N;i++)if(adj[k][i])for(int j=0;j<N;j++)if(adj[k][j])common[i][j]++;
 auto pairbad=[&](int i,int j){return (!adj[i][j]&&common[i][j]==0)?1:0;};
 int bad=0; for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)bad+=pairbad(i,j);
 auto toggle=[&](int a,int b){
   // toggle edge a-b, update common and bad
   int delta = adj[a][b]?-1:1;
   // pairs (a,j) and (b,j) bad status before
   for(int j=0;j<N;j++){ if(j!=a) bad-=pairbad(min(a,j),max(a,j)); if(j!=b&&j!=a) bad-=pairbad(min(b,j),max(b,j)); }
   // update common: for neighbors
   if(delta==1){
     for(int j=0;j<N;j++){ if(adj[b][j]){common[a][j]++;common[j][a]++;} if(adj[a][j]){common[b][j]++;common[j][b]++;} }
     common[a][b]++;common[b][a]++; // a,b share? a adjacent b now: common[a][b] counts k adj both; k=a? no self. Actually increment wrong; fix below
     common[a][b]--;common[b][a]--;
     adj[a][b]=adj[b][a]=1;deg[a]++;deg[b]++;
   }else{
     adj[a][b]=adj[b][a]=0;deg[a]--;deg[b]--;
     for(int j=0;j<N;j++){ if(adj[b][j]){common[a][j]--;common[j][a]--;} if(adj[a][j]){common[b][j]--;common[j][b]--;} }
   }
   for(int j=0;j<N;j++){ if(j!=a) bad+=pairbad(min(a,j),max(a,j)); if(j!=b&&j!=a) bad+=pairbad(min(b,j),max(b,j)); }
 };
 int cur=bad,best=bad; auto bestadj=adj;
 auto t0=chrono::steady_clock::now(); long long iters=0;
 vector<pair<int,int>> edges;
 while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<secs){
  iters++;
  double frac=chrono::duration<double>(chrono::steady_clock::now()-t0).count()/secs;
  double T=1.0*pow(0.005/1.0,frac);
  int a,b,c,d;
  if(rng()%10<8){
    // pick bad pair
    int bi=-1,bj=-1;
    for(int t=0;t<200;t++){int i=rng()%N,j=rng()%N;if(i<j&&!adj[i][j]&&common[i][j]==0){bi=i;bj=j;break;}}
    if(bi<0){do{a=rng()%N;b=rng()%N;}while(a==b||!adj[a][b]);do{c=rng()%N;d=rng()%N;}while(c==d||adj[c][d]);}
    else{
      // add edge bi-x (x neighbor of bj) or bj-x
      if(rng()%2)swap(bi,bj);
      vector<int> nb; for(int j=0;j<N;j++)if(adj[bj][j]&&j!=bi&&!adj[bi][j])nb.push_back(j);
      if(nb.empty())continue;
      c=bi; d=nb[rng()%nb.size()];
      // remove random edge incident to c or d (not creating direct issue)
      int rem = rng()%2?c:d;
      vector<int> rn; for(int j=0;j<N;j++)if(adj[rem][j]&&j!=c&&j!=d)rn.push_back(j);
      if(rn.empty())continue;
      a=rem; b=rn[rng()%rn.size()];
    }
  }else{
  do{a=rng()%N;b=rng()%N;}while(a==b||!adj[a][b]);
  do{c=rng()%N;d=rng()%N;}while(c==d||adj[c][d]||deg[c]>=D+2||deg[d]>=D+2);
  }
  int before=bad;
  toggle(a,b); toggle(c,d);
  int over=0; for(int x:deg)over+=max(0,x-D)*5;
  int nc=bad+over;
  if(nc<=cur||uniform_real_distribution<>(0,1)(rng)<exp(-(nc-cur)/T)){
    cur=nc;
    if(bad<best&&over==0){best=bad;bestadj=adj;printf("best %d iters %lld\n",best,iters);fflush(stdout);if(best==0)break;}
  }else{toggle(c,d);toggle(a,b);}
 }
 printf("RESULT D=%d N=%d seed=%u iters=%lld best=%d\n",D,N,seed,iters,best);
 if(best==0){for(int i=0;i<N;i++){for(int j=0;j<N;j++)printf("%d",(int)bestadj[i][j]);printf("\n");}}
 return 0;
}
