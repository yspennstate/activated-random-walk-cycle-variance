// Symmetric activated random walk on a cycle. C++17, no dependencies.
// Run without NDEBUG. Each standard error uses independent path averages,
// never overlapping windows as though they were independent paths.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <deque>
#include <iomanip>
#include <iostream>
#include <map>
#include <random>
#include <set>
#include <string>
#include <utility>
#include <vector>
using namespace std;

struct Random {
    mt19937_64 gen;
    explicit Random(uint64_t seed): gen(seed) {}
    int draw(int k) {
        assert(k>0);
        uint64_t d=k, m=(-d)%d;
        uint64_t x;
        do {x=gen();} while(x<m);
        return int(x%d);
    }
};

struct Path {
    vector<int> a;
    vector<long long> current, gross, used, jumps;
    bool operator==(const Path& y) const {
        return a==y.a && current==y.current && gross==y.gross &&
               used==y.used && jumps==y.jumps;
    }
};

using Book = vector<vector<int>>;
Path finish(const vector<int>& start, int p, int q, Random& R,
            Book* book, bool replay) {
    int L=int(start.size());
    Path f{start, vector<long long>(L), vector<long long>(L),
           vector<long long>(L), vector<long long>(L)};
    deque<int> active;
    vector<char> pending(L);
    auto add=[&](int v){
        if(f.a[v]>0 && !pending[v]){
            pending[v]=1;
            active.push_back(v);
        }
    };
    for(int i=0;i<L;i++) add(i);
    while(!active.empty()){
        int v;
        if(replay) { v=active.back();active.pop_back(); }
        else { v=active.front();active.pop_front(); }
        assert(pending[v] && f.a[v]>0);
        pending[v]=0;
        int mv;
        if(replay) {
            assert(book && size_t(f.used[v])<(*book)[v].size());
            mv=(*book)[v][size_t(f.used[v])];
        } else {
            int z=R.draw(2*(p+q));
            mv=z<2*p ? 0 : (z<2*p+q ? -1 : 1);
            if(book) (*book)[v].push_back(mv);
        }
        ++f.used[v];
        if(!mv){
            if(f.a[v]==1) f.a[v]=-1;
        } else {
            int u=(v+mv+L)%L, e=mv==1 ? v : u;
            --f.a[v];
            f.a[u]=abs(f.a[u])+1;
            ++f.jumps[v]; ++f.gross[e]; f.current[e]+=mv;
            add(u);
        }
        add(v);
    }
    for(int j=0;j<L;j++){
        assert(f.a[j]==-1 || f.a[j]==0);
        assert(f.current[j]-f.current[(j+L-1)%L]==start[j]+f.a[j]);
    }
    return f;
}

struct Mean {
    int n=0;
    long double m=0, s=0;
    void put(long double x) {
        long double d=x-m;
        m+=d/(++n); s+=d*(x-m);
    }
    void show() const {
        assert(n>1);
        cout<<","<<double(m)<<","<<double(sqrtl(s/(n-1)/n));
    }
};

struct Row {
    Mean initial, final_count, mixed, square, gap;
};

void run(int L,int N,int p,int q,int trials,uint64_t seed){
    Random R(seed);
    set<int> lengths;
    for(int k=1;k<=L/2;k*=2) lengths.insert(k);
    lengths.insert(L/2);
    map<int,Row> data;
    Mean maximum, full_range, sup_y, jumps, gross2, net2, cos2, cosmix;
    vector<double> wave(L);
    for(int i=0;i<L;i++) wave[i]=cos(2*acos(-1.)*i/L);
    int replays=0;
    for(int t=0;t<trials;t++){
        vector<int> x(L);
        for(int j=0;j<N;j++) ++x[R.draw(L)];
        bool log=t<64;
        Book book(log ? L : 0);
        auto f=finish(x,p,q,R,log?&book:nullptr,false);
        if(log){
            auto g=finish(x,p,q,R,&book,true);
            assert(f==g);
            ++replays;
        }
        vector<long long> ax(2*L+1), ay(2*L+1);
        long long top=0, low=0, bridge=0;
        long double sx=0, sd=0, gross=0, net=0, V=0;
        for(int i=0;i<2*L;i++){
            int j=i%L;
            ax[i+1]=ax[i]+x[j];ay[i+1]=ay[i]-f.a[j];
            if(i>=L)continue;
            top=max(top, ay[i+1]-ax[i+1]);
            low=min(low, ay[i+1]-ax[i+1]);
            bridge=max(bridge,abs(L*ay[i+1]-1LL*(i+1)*N));
            gross+=(long double)f.gross[j]*f.gross[j];
            net+=(long double)f.current[j]*f.current[j];
            V+=f.jumps[j];
            sx+=wave[j]*(x[j]-double(N)/L);
            sd+=wave[j]*(-f.a[j]-x[j]);
        }
        assert(ax[L]==N && ay[L]==N);
        maximum.put(max(top,-low));
        full_range.put(top-low);
        sup_y.put(bridge/((long double)L*sqrtl(N)));
        jumps.put(V/L); gross2.put(gross/L); net2.put(net/L);
        cos2.put(sd*sd); cosmix.put(sx*sd);
        for(int d:lengths){
            long long xx=0, yy=0, xd=0, dd=0;
            for(int i=0;i<L;i++){
                auto a=ax[i+d]-ax[i], b=ay[i+d]-ay[i], diff=b-a;
                assert(diff==f.current[(i+L-1)%L]-f.current[(i+d-1)%L]);
                xx+=a*a; yy+=b*b; xd+=a*diff; dd+=diff*diff;
            }
            assert(yy-xx==2*xd+dd);
            Row& r=data[d];
            long double mu=(long double)d*N/L;
            r.initial.put((long double)xx/L-mu*mu);
            r.final_count.put((long double)yy/L-mu*mu);
            r.mixed.put((long double)xd/L);
            r.square.put((long double)dd/L);
            r.gap.put((long double)(yy-xx)/L);
        }
    }
    for(auto& kv:data){
        int d=kv.first; auto& r=kv.second;
        assert(fabsl(r.gap.m-2*r.mixed.m-r.square.m)<1e-10L);
        cout<<L<<","<<N<<","<<p<<","<<q<<","<<trials<<","<<seed
            <<","<<replays<<","<<d;
        for(auto* m:{&r.initial,&r.final_count,&r.mixed,&r.square,&r.gap,
                     &maximum,&full_range,&sup_y,&jumps,&gross2,&net2,&cos2,&cosmix})
            m->show();
        cout<<"\n";
    }
    cout.flush();
}
int main(int argc, char** argv){
#ifdef NDEBUG
    return 3;
#endif
    cout<<setprecision(12);
    cout<<"L,N,p,q,trials,seed,replays,length";
    for(string k:{"initial","final","mixed","d2","gap","prefix_max","all_max",
                  "sup_y","jumps","gross2","net2","cos2","cosmix"})
        cout<<","<<k<<","<<k<<"_se";
    cout<<"\n";
    if(argc==2 && string(argv[1])=="dilute"){
        uint64_t next_seed=831040;
        for(int n:{4,8,16,32,64})
            for(pair<int,int> rate: {make_pair(1,2),make_pair(1,1),make_pair(2,1)})
                run(256,n,rate.first,rate.second,4194304/n,++next_seed);
        return 0;
    }
    if(argc!=1) return 4;
    uint64_t seed=4722913;
    for(int L=32;L<=4096;L*=2)
        run(L,L/4,1,1,min(16384,8388608/L),++seed);
    for(int L:{128,512}){
        run(L,L/4,1,2,8192,++seed);
        run(L,L/4,2,1,8192,++seed);
        run(L,L/8,1,1,8192,++seed);
        run(L,L*7/16,1,1,8192,++seed);
    }
    for(int L=3;L<=6;L++)
        for(int N:{2,3})if(N<L)
            for(pair<int,int> rate: {make_pair(1,2),make_pair(1,1),make_pair(2,1)})
                run(L,N,rate.first,rate.second,65536,++seed);
}
