// Fixed-weight SA: minimize #K_{t,t} at weight W. args: matrix.txt t W seconds seed out.txt
#include <bits/stdc++.h>
using namespace std;
int n,t,W;
vector<unsigned long long> rows; // bitmask per row (n<=64)
mt19937_64 rng;
long long energy(){
    long long E=0;
    vector<int> idx(t);
    function<void(int,int,unsigned long long)> dfs=[&](int start,int depth,unsigned long long mask){
        if(depth==t){ int c=__builtin_popcountll(mask); if(c>=t){ long long v=1; for(int i=0;i<t;i++) v=v*(c-i)/(i+1); E+=v; } return; }
        for(int i=start;i<=n-(t-depth);i++) dfs(i+1,depth+1,mask&rows[i]);
    };
    dfs(0,0,~0ULL);
    return E;
}
int main(int argc,char**argv){
    ifstream f(argv[1]); vector<string> g; string s; while(f>>s) g.push_back(s);
    n=g.size(); t=atoi(argv[2]); W=atoi(argv[3]); double secs=atof(argv[4]); rng.seed(strtoull(argv[5],0,10));
    rows.assign(n,0); int w=0;
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) if(g[i][j]=='1'){ rows[i]|=1ULL<<j; w++; }
    // adjust weight to W randomly
    while(w<W){ int i=rng()%n,j=rng()%n; if(!(rows[i]>>j&1)){ rows[i]|=1ULL<<j; w++; } }
    while(w>W){ int i=rng()%n,j=rng()%n; if(rows[i]>>j&1){ rows[i]&=~(1ULL<<j); w--; } }
    auto t0=chrono::steady_clock::now();
    auto elapsed=[&]{ return chrono::duration<double>(chrono::steady_clock::now()-t0).count(); };
    long long E=energy(), bestE=E; vector<unsigned long long> best=rows;
    printf("n=%d t=%d W=%d startE=%lld\n",n,t,W,E); fflush(stdout);
    long long it=0;
    while(elapsed()<secs && bestE>0){
        it++;
        double frac=elapsed()/secs;
        double T=2.0*pow(0.02,frac); // 2 -> 0.04
        int i1=rng()%n,j1=rng()%n,i2=rng()%n,j2=rng()%n;
        if(!(rows[i1]>>j1&1) || (rows[i2]>>j2&1)) continue;
        if(i1==i2&&j1==j2) continue;
        rows[i1]&=~(1ULL<<j1); rows[i2]|=1ULL<<j2;
        long long E2=energy();
        if(E2<=E || uniform_real_distribution<>(0,1)(rng)<exp(-(E2-E)/T)){ E=E2; if(E<bestE){bestE=E;best=rows; printf("it=%lld E=%lld t=%.1f\n",it,E,elapsed()); fflush(stdout);} }
        else { rows[i1]|=1ULL<<j1; rows[i2]&=~(1ULL<<j2); }
        if(it%200000==0 && E>bestE+20){ rows=best; E=bestE; } // restart from best
    }
    printf("FINAL bestE=%lld iters=%lld\n",bestE,it);
    ofstream o(argv[6]);
    for(int i=0;i<n;i++){ for(int j=0;j<n;j++) o<<((best[i]>>j&1)?'1':'0'); o<<"\n"; }
    return 0;
}
