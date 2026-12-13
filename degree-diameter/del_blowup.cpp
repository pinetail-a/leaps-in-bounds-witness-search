// Delete + blow-up: multiplicities m_v>=0 (0=deleted). For kept v: sum_{w in N(v)} m_w <= D.
// Diameter of quotient (kept induced subgraph) must be <= K. Maximize sum m.
// Args: edges D K seconds seed init_c_file
#include <bits/stdc++.h>
using namespace std;
int n; vector<vector<int>> adj; int D,K;
bool diameter_ok(const vector<int>& m){
    vector<int> dist(n);
    vector<int> q; q.reserve(n);
    int kept=0; for(int v=0;v<n;v++) if(m[v]>0) kept++;
    for(int s=0;s<n;s++) if(m[s]>0){
        fill(dist.begin(),dist.end(),-1); q.clear(); q.push_back(s); dist[s]=0;
        size_t head=0; int seen=0;
        while(head<q.size()){
            int v=q[head++]; seen++;
            if(dist[v]==K) continue;
            for(int w:adj[v]) if(m[w]>0 && dist[w]<0){dist[w]=dist[v]+1;q.push_back(w);}
        }
        if(seen<kept) return false;
    }
    return true;
}
int main(int argc,char**argv){
    ifstream in(argv[1]); int mm; in>>n>>mm; adj.assign(n,{});
    for(int i=0;i<mm;i++){int a,b;in>>a>>b;adj[a].push_back(b);adj[b].push_back(a);}
    D=atoi(argv[2]); K=atoi(argv[3]); double sec=atof(argv[4]); uint64_t seed=strtoull(argv[5],nullptr,10);
    vector<int> m(n,1);
    if(argc>6){ifstream ii(argv[6]); for(int v=0;v<n;v++){int c;ii>>c;m[v]=1+c;}}
    mt19937_64 rng(seed);
    auto total=[&](const vector<int>& x){long long s=0;for(int v:x)s+=v;return s;};
    vector<int> best=m; long long best_tot=total(m);
    cout<<"init total="<<best_tot<<" diam_ok="<<diameter_ok(m)<<"\n"<<flush;
    auto t0=chrono::steady_clock::now();
    long long rounds=0;
    vector<int> load(n), cand;
    while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<sec){
        rounds++;
        vector<int> x=best;
        // delete t random kept vertices (bias: sometimes high multiplicity)
        int t=1+rng()%8;
        for(int i=0;i<t;i++){
            int v=rng()%n;
            if(rng()%3==0){ // pick max m among few samples
                for(int j=0;j<8;j++){int u=rng()%n; if(x[u]>x[v]) v=u;}
            }
            x[v]=0;
        }
        // SA refill: c_v = x_v-1 for kept, 0 fixed for deleted. load[v]=sum_{N(v)} x
        fill(load.begin(),load.end(),0);
        for(int v=0;v<n;v++) if(x[v]>0) for(int w:adj[v]) load[w]+=x[v];
        // viol over kept v: max(0, load[v]-D)
        long long viol=0,sumx=total(x);
        for(int v=0;v<n;v++) if(x[v]>0) viol+=max(0,load[v]-D);
        cand.clear(); for(int v=0;v<n;v++) if(x[v]>0) cand.push_back(v);
        const double P=3.0;
        vector<int> local_best=x; long long local_best_tot=(viol==0?sumx:-1);
        int iters=400000;
        for(int it=0;it<iters;it++){
            double frac=(double)it/iters;
            double T=0.6*pow(0.02/0.6,frac);
            int v=cand[rng()%cand.size()];
            int delta;
            if(x[v]<=1) delta=1;
            else if(x[v]>=6) delta=-1;
            else delta=(rng()&1)?1:-1;
            long long dviol=0;
            for(int w:adj[v]) if(x[w]>0){
                dviol+=max(0,load[w]+delta-D)-max(0,load[w]-D);
            }
            double dscore=delta-P*(double)dviol;
            if(dscore>=0||uniform_real_distribution<double>(0,1)(rng)<exp(dscore/T)){
                x[v]+=delta; sumx+=delta; viol+=dviol;
                for(int w:adj[v]) load[w]+=delta;
                if(viol==0&&sumx>local_best_tot){local_best_tot=sumx;local_best=x;}
            }
        }
        if(local_best_tot>=best_tot && diameter_ok(local_best) && (local_best_tot>best_tot || rng()%4==0)){
            best=local_best; best_tot=local_best_tot;
            cout<<"round "<<rounds<<" new best total="<<best_tot<<" deleted=";
            int del=0; for(int v=0;v<n;v++) if(best[v]==0) del++;
            cout<<del<<"\n"<<flush;
        }
    }
    int del=0; for(int v=0;v<n;v++) if(best[v]==0) del++;
    cout<<"FINAL total="<<best_tot<<" deleted="<<del<<" rounds="<<rounds<<" diam_ok="<<diameter_ok(best)<<"\n";
    cout<<"M"; for(int v=0;v<n;v++) cout<<" "<<best[v]; cout<<"\n";
    return 0;
}
