// A local private witness helper. All integer sums stay exact.
// It is entirely outside the verifier's trusted computing base.
#include "common.hpp"
#ifdef PREFIX_JUMPS
#include "jump.hpp"
#ifdef TIGHT_WITNESS
constexpr bool narrow=true;
#else
constexpr bool narrow=false;
#endif
#endif
#include <cstring>
#include <type_traits>
#if defined(__ARM_FEATURE_DOTPROD)
#include <arm_neon.h>
#endif
using U=uint64_t;
using W=__uint128_t;
using i128=__int128_t;
using F=uint32_t;
constexpr int parts=10;
struct Row{F end,exception;int64_t s;U z;};
static_assert(sizeof(Row)==24);
struct Total{
    // Base 2^26 digits. For every coordinate, sum_i x_i[j]*x_i[k] <=
    // 65,025,000,000 < 2^36. Multiplying by one digit leaves >2 spare bits.
    alignas(64) U m[parts][D][D];
    W h[parts][2*D+3]; // sum x, sum norm*x, sum norm, sum norm^2, count
};
struct Kernel{
#ifdef PREFIX_JUMPS
    MomentIndex prefix;
#endif
    vector<P> xs;
    vector<F> order,dist,norms;
    vector<pair<F,F>> ranking;
    vector<Row> rows;
    vector<Total> acc;
    explicit Kernel(string path):xs(N),order(N),dist(N),norms(N),ranking(N),acc(8){
        ifstream a(path+"/ordered.bin",ios::binary),b(path+"/ids.bin",ios::binary);
        a.read((char*)xs.data(),D*N);b.read((char*)order.data(),4*N);
        assert(a&&b);
        vector<bool> seen(N);for(auto j:order){assert(j<N&&!seen[j]);seen[j]=true;}
        P zero{};par(N,[&](int i){norms[i]=distance2(xs[i],zero);});
    }
    void query(P q){
        auto t=Cl::now();
        par(N,[&](int i){dist[i]=distance2(xs[i],q);ranking[i]={dist[i],order[i]};});
        nth_element(ranking.begin(),ranking.begin()+99,ranking.end());
        F cut=ranking[99].first;
        array<F,100> answers;
        for(int i=0;i<100;i++)answers[i]=ranking[i].second;
        sort(answers.begin(),answers.end());
        double scan=sec(t);
        t=Cl::now();
        rows.clear();
#ifdef PREFIX_JUMPS
        prefix.init(N,[&](int j){return ll(dist[j])-cut;});
        prefix.partition([&](int b,bool exc,ll s,ll z){
            rows.push_back(Row{F(b),F(exc),s,U(z)});
        },narrow);
#else
        int m=0;ll s=0;U z=0;
        auto flush=[&](int b){if(m){rows.push_back(Row{F(b),0,s,z});m=0;s=z=0;}};
        for(int j=0;j<N;j++){
            ll x=ll(dist[j])-cut;
            if(x<0){
                flush(j);rows.push_back(Row{F(j+1),1,x,U(x*x)});continue;
            }
            if(m&&(m==1023||i128(s+x)*(s+x)<i128(m)*(z+x*x)))flush(j);
            s+=x;z+=x*x;m++;
        }
        flush(N);
#endif
        double segmentation=sec(t);
        put(cout,cut);put(cout,answers);put(cout,scan);put(cout,segmentation);put(cout,F(rows.size()));
        cout.write((char*)rows.data(),sizeof(Row)*rows.size());cout.flush();
    }
    using Matrix=F[D][D];
    void block(int a,int b,Matrix& M,U* h){
        h[2*D+2]=b-a;
        for(int i=a;i<b;i++){
            U n=norms[i];
            h[2*D]+=n;h[2*D+1]+=n*n;
            for(int d=0;d<D;d++){
                h[d]+=xs[i][d];h[D+d]+=n*xs[i][d];
            }
        }
        // Accumulate the upper triangle in 4x4 blocks.
        int k=a;
#if defined(__ARM_FEATURE_DOTPROD)
        alignas(64) uint8_t buf[4*D];
        for(;k+4<=b;k+=4){
            for(int j=0;j<D;j+=16){
                uint8x16x4_t w;
                for(int i=0;i<4;i++)w.val[i]=vld1q_u8(xs[k+i].data()+j);
                vst4q_u8(buf+j*4,w);
            }
            for(int i=0;i<D;i+=4){
                auto left=vld1q_u8(buf+4*i);
                for(int j=i;j<D;j+=4){
                    auto right=vld1q_u8(buf+4*j);
#define DOT(idx) vst1q_u32(M[i+idx]+j,vdotq_laneq_u32(vld1q_u32(M[i+idx]+j),right,left,idx))
                    DOT(0);DOT(1);DOT(2);DOT(3);
#undef DOT
                }
            }
        }
#endif
        for(;k<b;k++){
            const auto& x=xs[k];
            for(int i=0;i<D;i++){
                for(int j=(i&~3);j<D;j++)M[i][j]+=F(x[i])*x[j];
            }
        }
    }
    void aggregate(){
        auto n=get<F>(cin);assert(n==rows.size()&&n<=40960);
        vector<array<F,parts>> digits(n);
        cin.read((char*)digits.data(),n*parts*sizeof(F));assert(cin);
        auto t=Cl::now();
        par(8,[&](int worker){
            auto &v=acc[worker];memset(&v,0,sizeof(v));
            alignas(64) Matrix tmp;
            for(int idx=worker*n/8;idx<(worker+1)*n/8;idx++){
                int a=idx?rows[idx-1].end:0,b=rows[idx].end;
                assert(a<b&&b<=N&&b-a<=1023);
                memset(tmp,0,sizeof(tmp));U local[2*D+3]={};
                block(a,b,tmp,local);
                for(int l=0;l<parts;l++){
                    F w=digits[idx][l];assert(w<(1u<<26));
                    for(int k=0;k<2*D+3;k++)v.h[l][k]+=W(w)*local[k];
                    for(int i=0;i<D;i++)
                        for(int j=(i&~3);j<D;j++)v.m[l][i][j]+=U(w)*tmp[i][j];
                }
            }
        });
        auto& out=acc[0];
        for(int worker=1;worker<8;worker++){
            auto &v=acc[worker];
            for(int l=0;l<parts;l++){
                for(int i=0;i<D;i++)for(int j=i;j<D;j++)out.m[l][i][j]+=v.m[l][i][j];
                for(int k=0;k<2*D+3;k++)out.h[l][k]+=v.h[l][k];
            }
        }
        double elapsed=sec(t);
        put(cout,elapsed);put(cout,out.m);put(cout,out.h);cout.flush();
    }
};
int main(int argc,char** argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);assert(argc==2);
    Kernel k(argv[1]);cout.put('R');cout.flush();
    char code;
    while(cin.get(code)){
        if(code=='q'){auto q=get<P>(cin);k.query(q);}
        else if(code=='p')k.aggregate();
        else return 1;
    }
    return 0;
}
