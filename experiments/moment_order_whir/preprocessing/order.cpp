#include "../algorithm/common.hpp"
using Order=vector<int>;
using IdP=pair<int,P>;

// A deterministic, query-independent divisive two-means order. No axis
// selection or median constraint. Refit rounded centroids twice per split.
// Only the permutation survives construction.
struct TwoMeans {
    vector<IdP> x;
    explicit TwoMeans(const vector<P>& p):x(N){
        for(int i=0;i<N;i++)x[i]={i,p[i]};
    }
    int distant(int a,int b,const P& ref)const{
        int idx=a,dist=-1;
        for(int i=a;i<b;i++){
            int d=distance2(x[i].second,ref);
            if(d>dist || (d==dist&&x[i].first<x[idx].first)){idx=i;dist=d;}
        }
        return idx;
    }
    int divide(int a,int b){
        int i=distant(a,b,x[a].second),j=distant(a,b,x[i].second);
        P l=x[i].second,r=x[j].second;
        if(l==r)return (a+b)/2;
        int middle=a;
        for(int pass=0;pass<3;pass++){
            auto nearLeft=[&](const IdP& e){
                return distance2(e.second,l)<distance2(e.second,r);
            };
            // Explicit partition, independent of the STL's sort heuristics.
            int u=a,v=b;
            while(u<v){
                if(nearLeft(x[u])){u++;continue;}
                swap(x[u],x[--v]);
            }
            middle=u;
            if(middle==a||middle==b)return (a+b)/2;
            if(pass==2)break;
            for(int h=0;h<2;h++){
                int lo=h?middle:a,hi=h?b:middle;
                auto& z=h?r:l;
                int sums[D]={};
                for(int k=lo;k<hi;k++)
                    for(int d=0;d<D;d++)sums[d]+=x[k].second[d];
                for(int d=0;d<D;d++)z[d]=(sums[d]+(hi-lo)/2)/(hi-lo);
            }
        }
        return middle;
    }
    void build(int a,int b,int depth=0){
        if(b-a<=4||depth>56)return;
        int mid=divide(a,b);
        if((1ULL << (depth+1)) <= static_cast<unsigned>(workers())){
            thread worker([&]{build(a,mid,depth+1);});
            build(mid,b,depth+1);worker.join();
        }else{
            build(a,mid,depth+1);build(mid,b,depth+1);
        }
    }
    Order order(){
        build(0,N);Order ids(N);
        for(int i=0;i<N;i++)ids[i]=x[i].first;
        return ids;
    }
};

int main(int argc, char** argv) {
    if (argc != 3) return 2;
    vector<P> points(N);
    ifstream in(argv[1],ios::binary);
    in.read(reinterpret_cast<char*>(points.data()), N*D);
    if (!in || in.peek() != EOF) return 3;
    auto ids = TwoMeans(points).order();
    static_assert(sizeof(int)==4);
    ofstream out(argv[2],ios::binary);
    out.write(reinterpret_cast<const char*>(ids.data()), N*4);
    out.close();
    return !out;
}
