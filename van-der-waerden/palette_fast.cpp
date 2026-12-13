// W(10,4) palette product search: width-5, 3-subsets of Z5 over W(6,4) base.
// Random per-residue permutations/reversals + two-sided DFS extension.
// Args: base.txt seconds seed [out.txt]
#include <bits/stdc++.h>
using namespace std;
vector<int8_t> base, base_rev;
int B;
array<vector<int8_t>,5> res_colors;

inline int forbidden_mask(const vector<int8_t>& C){
    int N=C.size(); const int8_t* p=C.data(); int mask=0;
    int maxd=N/3;
    for(int d=1;d<=maxd;d++){
        int8_t c=p[N-d];
        if(p[N-2*d]==c && p[N-3*d]==c) mask|=1<<c;
        if(mask==0x3FF) break;
    }
    return mask;
}
int dfs_ext(vector<int8_t>& C,int depth,int& nodes,vector<int8_t>& best){
    if(depth==0||nodes<=0) return 0;
    int mask=forbidden_mask(C);
    int bestlen=0;
    for(int c=0;c<10;c++){
        if(mask>>c&1) continue;
        if(nodes<=0) break;
        --nodes;
        C.push_back((int8_t)c);
        vector<int8_t> sub;
        int sl=dfs_ext(C,depth-1,nodes,sub);
        C.pop_back();
        if(1+sl>bestlen){bestlen=1+sl;best.clear();best.push_back((int8_t)c);
            best.insert(best.end(),sub.begin(),sub.end());}
    }
    return bestlen;
}
// extension total both ends, modifies C to extended coloring
int extend_both(vector<int8_t>& C,int nodecap){
    int nodes=nodecap; vector<int8_t> ext;
    int r=dfs_ext(C,24,nodes,ext);
    for(auto c:ext)C.push_back(c);
    reverse(C.begin(),C.end());
    nodes=nodecap; ext.clear();
    int l=dfs_ext(C,24,nodes,ext);
    for(auto c:ext)C.push_back(c);
    reverse(C.begin(),C.end());
    return r+l;
}
long long full_verify(const vector<int8_t>& C){
    int N=C.size(); long long bad=0;
    for(int d=1;d<=(N-1)/3;d++) for(int a=0;a<N-3*d;a++){
        int8_t c=C[a]; if(C[a+d]==c&&C[a+2*d]==c&&C[a+3*d]==c) bad++;
    }
    return bad;
}
struct Params{ array<array<int8_t,6>,5> perm; array<int,5> rev; };
vector<int8_t> build(const Params& P){
    vector<int8_t> C(5*B);
    for(int j=0;j<5;j++){
        const auto& src=P.rev[j]?base_rev:base;
        for(int q=0;q<B;q++) C[5*q+j]=P.perm[j][src[q]];
    }
    return C;
}
int main(int argc,char**argv){
    ifstream f(argv[1]); char ch;
    while(f.get(ch)) if(ch>='0'&&ch<='9') base.push_back(ch-'0');
    B=base.size(); base_rev=base; reverse(base_rev.begin(),base_rev.end());
    double sec=atof(argv[2]); uint64_t seed=strtoull(argv[3],nullptr,10);
    string outp=argc>4?argv[4]:"best-10-4.txt";
    int cid=0;
    for(int a=0;a<5;a++)for(int b=a+1;b<5;b++)for(int c=b+1;c<5;c++){
        res_colors[a].push_back(cid);res_colors[b].push_back(cid);res_colors[c].push_back(cid);cid++;
    }
    mt19937_64 rng(seed);
    auto t0=chrono::steady_clock::now();
    int best_tot=5*B, best_ext=0; vector<int8_t> best_C; Params best_P;
    long long trials=0; map<int,long long> hist;
    Params cur; int cur_ext=-1;
    while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<sec && best_ext<12){
        trials++;
        Params P;
        bool mutate = cur_ext>=8 && (rng()%2);
        if(mutate){
            P=cur;
            int j=rng()%5;
            if(rng()%4==0) P.rev[j]^=1;
            else {int a=rng()%6,b=rng()%6; swap(P.perm[j][a],P.perm[j][b]);}
        }else{
            for(int j=0;j<5;j++){
                auto p=res_colors[j]; shuffle(p.begin(),p.end(),rng);
                for(int i=0;i<6;i++)P.perm[j][i]=p[i];
                P.rev[j]=rng()&1;
            }
        }
        vector<int8_t> C=build(P);
        int ext=extend_both(C,300);
        hist[ext]++;
        if(ext>=cur_ext || !mutate){cur=P;cur_ext=ext;}
        if((int)C.size()>best_tot){
            // deeper extension attempt
            vector<int8_t> C2=build(P);
            int ext2=extend_both(C2,20000);
            if((int)C2.size()>(int)C.size()){C=C2;ext=ext2;}
            best_tot=C.size(); best_ext=ext; best_C=C; best_P=P;
            double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
            printf("[%.1fs trial=%lld] best N=%d bound>=%d ext=%d\n",el,trials,best_tot,best_tot+1,best_ext);
            fflush(stdout);
        }
    }
    printf("trials=%lld best N=%d bound>=%d ext=%d\n",trials,best_tot,best_tot+1,best_ext);
    printf("ext hist:"); for(auto&kv:hist) printf(" %d:%lld",kv.first,kv.second); printf("\n");
    if(!best_C.empty()){
        long long bad=full_verify(best_C);
        printf("verify bad=%lld\n",bad);
        if(bad==0){ofstream o(outp); for(auto c:best_C)o.put('0'+c); o.put('\n');}
    }
    return 0;
}
