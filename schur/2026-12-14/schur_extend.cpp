// Schur coloring extension: append + WalkSAT/tabu repair, perturbation restarts.
#include <bits/stdc++.h>
using namespace std;
int R,N;
vector<int> col;
mt19937_64 rng;
unordered_set<long long> confset;
vector<long long> confvec;
inline long long key3(int x,int z){ return ((long long)x<<32)|z; }
inline bool isconf(int x,int y,int z){ return col[x]==col[y]&&col[y]==col[z]; }
void rebuild_conf(){
    confset.clear(); confvec.clear();
    for(int z=2;z<=N;z++) for(int x=1;x<=z-x;x++){ int y=z-x;
        if(isconf(x,y,z)){ confset.insert(key3(x,z)); confvec.push_back(key3(x,z)); } }
}
// call before and after changing col[p]: mode 0=remove old conflicts, 1=add new
void update_conf(int p,int mode){
    auto upd=[&](int x,int y,int z){
        if(z>N||x<1||y<1) return;
        long long k=key3(x,z);
        if(mode==0){ if(isconf(x,y,z)) confset.erase(k); }
        else if(isconf(x,y,z) && !confset.count(k)){ confset.insert(k); confvec.push_back(k); }
    };
    for(int x=1;x<=p-x;x++) upd(x,p-x,p);                    // p as z
    for(int b=p;b<=N-p;b++) upd(p,b,p+b);                    // p as x (b>=p)
    for(int b=1;b<p && b+p<=N;b++) upd(b,p,b+p);             // p as y
}
int conf_at(int p,int c){
    int cnt=0;
    for(int x=1;x<p-x;x++){ int y=p-x; if(col[x]==c&&col[y]==c) cnt++; }
    if(p%2==0&&col[p/2]==c) cnt++;
    for(int y=1;y<=N-p;y++){ int z=p+y; if(y==p){ if(col[z]==c) cnt++; } else if(col[y]==c&&col[z]==c) cnt++; }
    return cnt;
}
long long total_conf(){
    long long t=0;
    for(int z=2;z<=N;z++) for(int x=1;x<=z-x;x++){ int y=z-x; if(isconf(x,y,z)) t++; }
    return t;
}
bool walksat(long long max_iter){
    vector<int> tabu(N+1,0);
    rebuild_conf();
    for(long long it=1;it<=max_iter;it++){
        if(confset.empty()) return true;
        long long k;
        do{ k=confvec[rng()%confvec.size()]; }while(!confset.count(k));
        int x=k>>32, z=k&0xffffffff, y=z-x;
        int cand[3]={x,y,z};
        int bestp=-1,bestc=-1; long long bestd=LLONG_MAX;
        for(int p:cand) for(int c=0;c<R;c++){ if(c==col[p]) continue;
            if(tabu[p]>it && confset.size()>1) continue;
            long long d=(long long)conf_at(p,c)-conf_at(p,col[p]);
            if(d<bestd){bestd=d;bestp=p;bestc=c;}
        }
        if(bestp<0||rng()%100<3){
            bestp=cand[rng()%3]; bestc=rng()%R; if(bestc==col[bestp]) bestc=(bestc+1)%R;
        }
        update_conf(bestp,0); col[bestp]=bestc; update_conf(bestp,1);
        tabu[bestp]=it+10+(rng()%20);
        if(confvec.size()>200000){ confvec.assign(confset.begin(),confset.end()); }
    }
    return confset.empty();
}
int main(int argc,char**argv){
    R=atoi(argv[1]); string in=argv[2],out=argv[3]; double secs=atof(argv[4]);
    rng.seed(strtoull(argv[5],0,10));
    ifstream f(in); string s; f>>s;
    vector<int> seedcol(s.size()+1);
    for(size_t i=0;i<s.size();i++) seedcol[i+1]=s[i]-'0';
    int seedN=s.size();
    auto t0=chrono::steady_clock::now();
    auto elapsed=[&]{ return chrono::duration<double>(chrono::steady_clock::now()-t0).count(); };
    int bestN=seedN; vector<int> best=seedcol;
    col=seedcol; N=seedN;
    printf("seed N=%d conflicts=%lld\n",N,total_conf()); fflush(stdout);
    int round=0;
    while(elapsed()<secs){
        round++;
        col=best; N=bestN;
        if(round>1){
            int k=1+rng()%max(2,bestN/40);
            for(int i=0;i<k;i++) col[1+rng()%N]=rng()%R;
            if(!walksat(100000)) { printf("round %d perturb-repair FAIL t=%.1f\n",round,elapsed()); fflush(stdout); continue; }
        }
        while(elapsed()<secs){
            N++; col.resize(N+1);
            int bc=0,bcnt=INT_MAX;
            for(int c=0;c<R;c++){ col[N]=c; int v=conf_at(N,c); if(v<bcnt){bcnt=v;bc=c;} }
            col[N]=bc;
            if(bcnt==0||walksat(200000)){
                if(N>bestN){ bestN=N; best=col;
                    printf("round %d NEW BEST N=%d t=%.1f\n",round,N,elapsed()); fflush(stdout);
                    ofstream o(out); for(int i=1;i<=bestN;i++) o<<char('0'+best[i]); o<<"\n";
                }
            } else break;
        }
        printf("round %d done bestN=%d t=%.1f\n",round,bestN,elapsed()); fflush(stdout);
    }
    col=best; N=bestN;
    printf("FINAL bestN=%d verify_conflicts=%lld rounds=%d\n",bestN,total_conf(),round);
    ofstream o(out); for(int i=1;i<=bestN;i++) o<<char('0'+best[i]); o<<"\n";
    return 0;
}
