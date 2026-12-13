// Append one position with min-conflict color, WalkSAT/tabu recolor to 0 conflicts.
// Repeat. Args: r input.txt output.txt seconds seed
#include <bits/stdc++.h>
using namespace std;
struct AP{int a,d;};
int R;
inline int count_through(const vector<int8_t>& C,int pos,int col,int cap){
    int N=C.size(),cnt=0;
    const int8_t* p=C.data();
    for(int j=0;j<4;j++){
        int maxd=N;
        if(j>0)maxd=min(maxd,pos/j);
        if(j<3)maxd=min(maxd,(N-1-pos)/(3-j));
        for(int d=1;d<=maxd;d++){
            int a=pos-j*d;
            // quick checks on adjacent terms
            if(j>0 && p[pos-d]!=col) continue;
            if(j<3 && p[pos+d]!=col) continue;
            bool mono=true;
            for(int i=0;i<4;i++){ if(i!=j && p[a+i*d]!=col){mono=false;break;} }
            if(mono && ++cnt>cap) return cnt;
        }
    }
    return cnt;
}
inline void count_all(const vector<int8_t>& C,int pos,int* counts){
    for(int c=0;c<R;c++)counts[c]=0;
    int N=C.size(); const int8_t* p=C.data();
    for(int j=0;j<4;j++){
        int maxd=N;
        if(j>0)maxd=min(maxd,pos/j);
        if(j<3)maxd=min(maxd,(N-1-pos)/(3-j));
        for(int d=1;d<=maxd;d++){
            int a=pos-j*d;
            int c=-1; bool mono=true;
            for(int i=0;i<4;i++){
                if(i==j)continue;
                int cc=p[a+i*d];
                if(c<0)c=cc; else if(cc!=c){mono=false;break;}
            }
            if(mono)counts[c]++;
        }
    }
}
void collect_through(const vector<int8_t>& C,int pos,int col,vector<AP>& out){
    int N=C.size(); const int8_t* p=C.data();
    for(int j=0;j<4;j++){
        int maxd=N;
        if(j>0)maxd=min(maxd,pos/j);
        if(j<3)maxd=min(maxd,(N-1-pos)/(3-j));
        for(int d=1;d<=maxd;d++){
            int a=pos-j*d;
            if(j>0 && p[pos-d]!=col) continue;
            if(j<3 && p[pos+d]!=col) continue;
            bool mono=true;
            for(int i=0;i<4;i++){ if(i!=j && p[a+i*d]!=col){mono=false;break;} }
            if(mono) out.push_back({a,d});
        }
    }
}
inline bool contains(const AP& ap,int pos){
    int diff=pos-ap.a; return diff>=0&&diff<=3*ap.d&&diff%ap.d==0;
}
long long full_verify(const vector<int8_t>& C){
    int N=C.size(); long long bad=0;
    for(int d=1;d<=(N-1)/3;d++)for(int a=0;a<N-3*d;a++){
        int8_t c=C[a]; if(C[a+d]==c&&C[a+2*d]==c&&C[a+3*d]==c)bad++;
    }
    return bad;
}
bool try_extend(vector<int8_t>& C,mt19937_64& rng,int max_steps){
    int N=C.size();
    // rank append colors by conflicts
    vector<pair<int,int>> cc;
    C.push_back(0);
    for(int c=0;c<R;c++){C[N]=c;cc.push_back({count_through(C,N,c,1000000),c});}
    sort(cc.begin(),cc.end());
    vector<int8_t> backup(C.begin(),C.begin()+N);
    // printf("append conflicts:"); for(auto&x:cc)printf(" %d:%d",x.second,x.first); printf("\n");
    if(cc[0].first==0){C[N]=cc[0].second;return true;}
    vector<int> tabu((N+1)*R,0);
    for(int ci=0;ci<min(R,4);ci++){
        if(cc[ci].first>cc[0].first+6)break;
        for(int tr=0;tr<3;tr++){
            C=backup; C.push_back((int8_t)cc[ci].second);
            fill(tabu.begin(),tabu.end(),0);
            vector<AP> conf; collect_through(C,N,cc[ci].second,conf);
            int tenure=8+(tr%4)*6;
            for(int step=1;step<=max_steps;step++){
                if(conf.empty())return true;
                AP target=conf[rng()%conf.size()];
                int best_pos=-1,best_col=-1,best_delta=1e9,ties=0;
                for(int i=0;i<4;i++){
                    int pos=target.a+i*target.d;
                    int removed=0; for(auto&ap:conf)if(contains(ap,pos))removed++;
                    int counts[16]; count_all(C,pos,counts);
                    for(int nc=0;nc<R;nc++){
                        if(nc==C[pos])continue;
                        if(tabu[pos*R+nc]>step)continue;
                        int added=counts[nc];
                        int delta=added-removed;
                        if(delta<best_delta){best_delta=delta;best_pos=pos;best_col=nc;ties=1;}
                        else if(delta==best_delta && (int)(rng()%(++ties))==0){best_pos=pos;best_col=nc;}
                    }
                }
                if(best_pos==-1||(best_delta>0&&rng()%100<10)){
                    int i=rng()%4; best_pos=target.a+i*target.d;
                    best_col=(C[best_pos]+1+rng()%(R-1))%R;
                }
                int old=C[best_pos]; C[best_pos]=best_col;
                tabu[best_pos*R+old]=step+tenure+rng()%8;
                size_t w=0;
                for(size_t idx=0;idx<conf.size();idx++)if(!contains(conf[idx],best_pos))conf[w++]=conf[idx];
                conf.resize(w);
                collect_through(C,best_pos,best_col,conf);
                if((int)conf.size()>300)break;
            }
        }
    }
    C=backup; return false;
}
int main(int argc,char**argv){
    R=atoi(argv[1]);
    ifstream f(argv[2]); vector<int8_t> C; char ch;
    while(f.get(ch))if(ch>='0'&&ch<='9')C.push_back(ch-'0');
    double sec=atof(argv[4]); mt19937_64 rng(strtoull(argv[5],nullptr,10));
    int orig=C.size();
    printf("start N=%d bound>=%d verify=%lld\n",orig,orig+1,full_verify(C)); fflush(stdout);
    auto t0=chrono::steady_clock::now();
    int fails=0;
    while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<sec){
        if(try_extend(C,rng,1500)){
            fails=0;
            double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
            printf("[%.1fs] extended N=%zu bound>=%zu verify=%lld\n",el,C.size(),C.size()+1,full_verify(C));
            fflush(stdout);
            ofstream o(argv[3]); for(auto c:C)o.put('0'+c); o.put('\n');
        }else{
            reverse(C.begin(),C.end());
            if(++fails>=6)break;
            printf("fail %d (reversed)\n",fails); fflush(stdout);
        }
    }
    printf("final N=%zu bound>=%zu (+%zu)\n",C.size(),C.size()+1,C.size()-orig);
    if((int)C.size()>orig && full_verify(C)==0){
        ofstream o(argv[3]); for(auto c:C)o.put('0'+c); o.put('\n');
    }
    return 0;
}
