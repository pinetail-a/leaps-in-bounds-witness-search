// False-twin blow-up packing: maximize sum c_v s.t. for all v: sum_{w in N(v)} c_w <= D - deg(v)
// Input: edge list file: first line "n m", then m lines "a b". Args: file D seconds seed [initfile]
#include <bits/stdc++.h>
using namespace std;
int main(int argc,char**argv){
    if(argc<5){cerr<<"usage: twin_sa edges D sec seed [init]\n";return 1;}
    ifstream in(argv[1]); int n,m; in>>n>>m;
    vector<vector<int>> adj(n);
    for(int i=0;i<m;i++){int a,b;in>>a>>b;adj[a].push_back(b);adj[b].push_back(a);}
    int D=atoi(argv[2]); double sec=atof(argv[3]); uint64_t seed=strtoull(argv[4],nullptr,10);
    vector<int> slack(n),ub(n);
    for(int v=0;v<n;v++) slack[v]=D-(int)adj[v].size();
    for(int v=0;v<n;v++){int u=INT_MAX; for(int w:adj[v]) u=min(u,slack[w]); ub[v]=adj[v].empty()?0:max(0,u);}
    mt19937_64 rng(seed);
    vector<int> c(n,0),load(n,0);
    long long sumc=0,viol=0;
    auto viol_of=[&](int v){return max(0,load[v]-slack[v]);};
    if(argc>5){ifstream ii(argv[5]); for(int v=0;v<n;v++){int x;ii>>x;c[v]=min(x,ub[v]);sumc+=c[v];}
        for(int v=0;v<n;v++) for(int w:adj[v]) load[v]+=c[w];
        for(int v=0;v<n;v++) viol+=viol_of(v);}
    const double P=3.0;
    auto score=[&](){return (double)sumc - P*(double)viol;};
    vector<int> best=c; long long best_feas = (viol==0?sumc:-1);
    auto t0=chrono::steady_clock::now();
    long long iter=0;
    double T0=0.7,T1=0.02;
    // candidate vertices with ub>0
    vector<int> cand; for(int v=0;v<n;v++) if(ub[v]>0) cand.push_back(v);
    if(cand.empty()){cout<<"n="<<n<<" D="<<D<<" added=0 total="<<n<<" iter=0\nC"; for(int v=0;v<n;v++) cout<<" 0"; cout<<"\n"; return 0;}
    while(true){
        iter++;
        if((iter&0x3FFF)==0){
            double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
            if(el>=sec) break;
        }
        double frac=chrono::duration<double>(chrono::steady_clock::now()-t0).count()/sec;
        double T=T0*pow(T1/T0,min(1.0,frac));
        int v=cand[rng()%cand.size()];
        int delta;
        if(c[v]==0) delta=1;
        else if(c[v]>=ub[v]) delta=-1;
        else delta=(rng()&1)?1:-1;
        // delta score: sumc change delta; viol change over neighbors w of v (load[w] changes)
        long long dviol=0;
        for(int w:adj[v]){
            int before=max(0,load[w]-slack[w]);
            int after=max(0,load[w]+delta-slack[w]);
            dviol+=after-before;
        }
        double dscore=delta - P*(double)dviol;
        if(dscore>=0 || uniform_real_distribution<double>(0,1)(rng)<exp(dscore/T)){
            c[v]+=delta; sumc+=delta; viol+=dviol;
            for(int w:adj[v]) load[w]+=delta;
            if(viol==0 && sumc>best_feas){best_feas=sumc;best=c;}
        }
        // occasional restart from best with perturbation if far along
        if(iter%2000000==0 && best_feas>=0 && frac<0.9){
            c=best; sumc=best_feas; fill(load.begin(),load.end(),0);
            for(int v=0;v<n;v++) for(int w:adj[v]) load[v]+=c[w];
            viol=0; for(int v=0;v<n;v++) viol+=viol_of(v);
            // perturb: random decrements
            for(int i=0;i<n/50+1;i++){int v=cand[rng()%cand.size()]; if(c[v]>0){c[v]--;sumc--;for(int w:adj[v])load[w]--;}}
            viol=0; for(int v=0;v<n;v++) viol+=viol_of(v);
        }
    }
    cout<<"n="<<n<<" D="<<D<<" added="<<best_feas<<" total="<<n+best_feas<<" iter="<<iter<<"\n";
    cout<<"C";
    for(int v=0;v<n;v++) cout<<" "<<best[v];
    cout<<"\n";
    return 0;
}
