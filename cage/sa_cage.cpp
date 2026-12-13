#include <iostream>
#include <vector>
#include <algorithm>
#include <random>
#include <chrono>
#include <cassert>

using namespace std;

struct Mat { int a, b, c, d; };

struct PGL {
    int p, n, p2, p3;
    bool bipartite;
    vector<int> invp, is_sq, key_to_id, inv_id;
    vector<Mat> elems;
    vector<int> cand_invs, cand_non_invs;

    inline int modp(int x) const { int r = x % p; return r < 0 ? r + p : r; }

    inline int norm_key(int a, int b, int c, int d) const {
        if (a != 0) {
            int iv = invp[a];
            return (((b * iv) % p) * p + ((c * iv) % p)) * p + ((d * iv) % p);
        } else {
            int iv = invp[b];
            return p3 + ((c * iv) % p) * p + ((d * iv) % p);
        }
    }

    inline int mult(int id1, int id2) const {
        const Mat& A = elems[id1];
        const Mat& B = elems[id2];
        int na = (A.a * B.a + A.b * B.c) % p;
        int nb = (A.a * B.b + A.b * B.d) % p;
        int nc = (A.c * B.a + A.d * B.c) % p;
        int nd = (A.c * B.b + A.d * B.d) % p;
        return key_to_id[norm_key(na, nb, nc, nd)];
    }

    int elem_order(int id, int cap) const {
        int cur = id;
        for (int o = 1; o <= cap; ++o) {
            if (cur == 0) return o;
            cur = mult(cur, id);
        }
        return cap + 1;
    }

    void init(int p_, bool bip_) {
        p = p_; bipartite = bip_; p2 = p * p; p3 = p * p * p;
        invp.assign(p, 0);
        for (int x = 1; x < p; ++x)
            for (int y = 1; y < p; ++y)
                if ((x * y) % p == 1) invp[x] = y;
        is_sq.assign(p, 0);
        for (int x = 1; x < p; ++x) is_sq[(x * x) % p] = 1;

        key_to_id.assign(p3 + p2, -1);
        elems.clear();
        auto add_mat = [&](int a, int b, int c, int d) {
            int det = modp(a * d - b * c);
            if (det == 0) return;
            if (!bipartite && !is_sq[det]) return;
            int k = norm_key(a, b, c, d);
            if (key_to_id[k] == -1) {
                key_to_id[k] = elems.size();
                if (a != 0) {
                    int iv = invp[a];
                    elems.push_back({1, (b*iv)%p, (c*iv)%p, (d*iv)%p});
                } else {
                    int iv = invp[b];
                    elems.push_back({0, 1, (c*iv)%p, (d*iv)%p});
                }
            }
        };
        add_mat(1, 0, 0, 1);
        for (int b = 0; b < p; ++b)
            for (int c = 0; c < p; ++c)
                for (int d = 0; d < p; ++d)
                    add_mat(1, b, c, d);
        for (int c = 1; c < p; ++c)
            for (int d = 0; d < p; ++d)
                add_mat(0, 1, c, d);

        n = elems.size();
        inv_id.assign(n, 0);
        cand_invs.clear();
        cand_non_invs.clear();
        for (int i = 0; i < n; ++i) {
            const Mat& M = elems[i];
            int det = modp(M.a * M.d - M.b * M.c);
            int iv = key_to_id[norm_key(M.d, modp(-M.b), modp(-M.c), M.a)];
            inv_id[i] = iv;
            if (i == 0) continue;
            if (bipartite && is_sq[det]) continue;
            if (iv == i) cand_invs.push_back(i);
            else if (i < iv) cand_non_invs.push_back(i);
        }
    }
};


struct WordEval {
    const PGL& G;
    vector<int> seen;
    int stamp=0;
    vector<int> touched;
    WordEval(const PGL& G_):G(G_),seen(G_.n,0){touched.reserve(30000);}
    // gens: 6 ids, invidx[i] = index of inverse generator
    // returns weighted collision score; 0 iff girth>=13
    int eval(const vector<int>& gens, const vector<int>& invidx, int* distinct_out=nullptr){
        stamp++; touched.clear();
        int score=0; int distinct=0;
        // DFS stack: mat, depth, last gen idx
        struct Node{int a,b,c,d,depth,last;};
        vector<Node> st; st.reserve(30000);
        st.push_back({1,0,0,1,0,-1});
        int p=G.p;
        while(!st.empty()){
            Node cur=st.back(); st.pop_back();
            int id=G.key_to_id[G.norm_key(cur.a,cur.b,cur.c,cur.d)];
            if(seen[id]==stamp){ score += (7-cur.depth)*(7-cur.depth); }
            else { seen[id]=stamp; touched.push_back(id); distinct++; }
            if(cur.depth>=6) continue;
            for(int i=0;i<6;i++){
                if(cur.last>=0 && i==invidx[cur.last]) continue;
                const Mat& M=G.elems[gens[i]];
                Node nx;
                nx.a=(cur.a*M.a+cur.b*M.c)%p;
                nx.b=(cur.a*M.b+cur.b*M.d)%p;
                nx.c=(cur.c*M.a+cur.d*M.c)%p;
                nx.d=(cur.c*M.b+cur.d*M.d)%p;
                nx.depth=cur.depth+1; nx.last=i;
                st.push_back(nx);
            }
        }
        if(distinct_out) *distinct_out=distinct;
        return score;
    }
};

int main(int argc,char**argv){
    if(argc<6){cerr<<"Usage: "<<argv[0]<<" <p> <bip> <ninvs> <sec> <seed>\n";return 1;}
    int p=stoi(argv[1]); bool bip=stoi(argv[2])!=0; int ninvs=stoi(argv[3]);
    double max_sec=stod(argv[4]); uint64_t seed=stoull(argv[5]);
    int npairs=(6-ninvs)/2;
    PGL G; G.init(p,bip);
    vector<int> good_pairs;
    for(int id:G.cand_non_invs) if(G.elem_order(id,12)>=13) good_pairs.push_back(id);
    cerr<<"n="<<G.n<<" cand_invs="<<G.cand_invs.size()<<" good_pairs="<<good_pairs.size()<<endl;
    mt19937_64 rng(seed);
    WordEval ev(G);
    auto t0=chrono::steady_clock::now();
    long long iters=0, restarts=0;
    int global_best=1e9;
    while(true){
        double elapsed=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
        if(elapsed>=max_sec) break;
        restarts++;
        // random initial gens: pairs first (2*npairs), then invs
        vector<int> gens; vector<int> invidx;
        for(int i=0;i<npairs;i++){
            int g=good_pairs[rng()%good_pairs.size()];
            gens.push_back(g); gens.push_back(G.inv_id[g]);
            invidx.push_back(2*i+1); invidx.push_back(2*i);
        }
        for(int i=0;i<ninvs;i++){
            int g=G.cand_invs[rng()%G.cand_invs.size()];
            gens.push_back(g); invidx.push_back((int)gens.size()-1);
        }
        int distinct=0;
        int cur=ev.eval(gens,invidx,&distinct);
        int best=cur;
        double T0=30.0;
        long long local_iters=200000;
        for(long long it=0;it<local_iters;it++){
            iters++;
            if((it&1023)==0){
                double e=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
                if(e>=max_sec) break;
            }
            double frac=(double)it/local_iters;
            double T=T0*pow(0.001,frac);
            // propose replace a random pair or involution
            vector<int> ngens=gens;
            if(npairs>0 && (ninvs==0 || (rng()%2==0))){
                int i=rng()%npairs;
                int g=good_pairs[rng()%good_pairs.size()];
                ngens[2*i]=g; ngens[2*i+1]=G.inv_id[g];
            }else{
                int i=2*npairs+(rng()%ninvs);
                ngens[i]=G.cand_invs[rng()%G.cand_invs.size()];
            }
            int nd=0;
            int ns=ev.eval(ngens,invidx,&nd);
            if(ns==0){
                cout<<"WIN!!! "<<(bip?"PGL":"PSL")<<"(2,"<<p<<") n="<<G.n<<" k=6 g>=13 inv="<<ninvs
                    <<" distinct="<<nd<<" iters="<<iters<<" restarts="<<restarts<<endl;
                cout<<"GENS:";
                for(int id:ngens){const Mat&M=G.elems[id];cout<<" ("<<M.a<<","<<M.b<<","<<M.c<<","<<M.d<<")";}
                cout<<endl;
                return 0;
            }
            if(ns<=cur || uniform_real_distribution<double>(0,1)(rng)<exp(-(ns-cur)/T)){
                gens=ngens; cur=ns;
                if(cur<best) best=cur;
            }
        }
        if(best<global_best){
            global_best=best;
            cerr<<"restart "<<restarts<<" best_score="<<best<<" elapsed="<<chrono::duration<double>(chrono::steady_clock::now()-t0).count()<<endl;
        }
    }
    cout<<"FAIL "<<(bip?"PGL":"PSL")<<"(2,"<<p<<") n="<<G.n<<" inv="<<ninvs<<" iters="<<iters<<" restarts="<<restarts<<" best_score="<<global_best<<endl;
    return 2;
}
