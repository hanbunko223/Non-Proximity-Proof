// C++20 / mcl implementation of the public retrieval transcript.
// The service uses the committed-payload profile for SIFT1M.
#pragma once
#include <mcl/bn.hpp>
#include <openssl/sha.h>
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <numeric>
#include <span>
#include <stdexcept>
#include <string>
#include <sys/resource.h>
#include <thread>
#include <vector>
#include <mutex>
#include <queue>
#include <condition_variable>
#ifdef __APPLE__
#include <dispatch/dispatch.h>
#endif

using namespace std;
using F=mcl::bn::Fr;
using Base=mcl::bn::Fp;
using Point=mcl::bn::G1;
using Bytes=vector<uint8_t>;
using Block=array<uint8_t,32>;
using Col=vector<F>;
using Slice=span<const F>;
using Clock=chrono::steady_clock;
using Timer=Clock::time_point;
using Index=vector<int>;
using Times=map<string,double>;
const string REF="results/replication/", DEST="results/paper_controls/", INPUT=DEST+"inputs/";
static int workers=8;
static vector<Point> generators;
static inline void need(bool b,string_view message){if(!b)throw runtime_error(string(message));}
static double sec(Timer t){return chrono::duration<double>(Clock::now()-t).count();}
static int lg(size_t n){need(n!=0,"empty");return bit_width(n-1);}
static int rounded(int n){return 1<<lg(n);}
static int width(int n){return 1<<((lg(n)+1)/2);}
static F invert(const F& x){need(!x.isZero(),"inverse of zero");F y;F::inv(y,x);return y;}
static Col blank(size_t n){return Col(n,F(0));}
template<class Func> static Col column(int n,Func fn){
    auto c=blank(rounded(n));
    for(int i=0;i<n;i++) c[i]=fn(i);
    return c;
}
static Col eqBasis(Slice r){
    Col w(1<<r.size(),F(0));w[0]=1;
    int n=1;
    for(auto &x:r){
        for(int i=0;i<n;i++){w[n+i]=w[i]*x;w[i]-=w[n+i];}
        n*=2;
    }
    return w;
}
static F interpolate(const Col &values,const F &z){
    F sum(0);
    for(int i=0;i<(int)values.size();i++){
        int denom=1; F y=values[i];
        for(int j=0;j<(int)values.size();j++)if(i!=j){denom*=i-j;y*=z-F(j);}
        sum+=y*invert(F(denom));
    }
    return sum;
}
template<class Func> static void parallel(int n,Func fn){
    if(workers==1 || n<2){for(int i=0;i<n;i++)fn(i);return;}
    #ifdef __APPLE__
    struct Work{int n,p;Func* f;};
    Work w{n,min(n,workers),&fn};
    dispatch_apply_f(w.p,DISPATCH_APPLY_AUTO,&w,[](void* arg,size_t k){
        auto& job=*static_cast<Work*>(arg);
        for(int i=(int)k;i<job.n;i+=job.p)(*job.f)(i);
    });
    #else
    int count = min(n,workers);
    vector<thread> pool;
    auto chunk = [&](int start) {
        for (int i=start; i<n; i+=count) fn(i);
    };
    for (int i=1; i<count; ++i) pool.emplace_back(chunk,i);
    chunk(0);
    for (auto& t:pool) t.join();
    #endif
}
static Bytes readFile(const string& p){
    ifstream in(p,ios::binary|ios::ate);need(in.good(),p);
    auto n=in.tellg();need(n>=0&&n<=1LL<<30,"file bounds");
    Bytes b(n);in.seekg(0);need(bool(in.read((char*)b.data(),n)),p);
    return b;
}
static void writeFile(const string& p,const Bytes& b){
    ofstream f(p,ios::binary); f.write((char*)b.data(),b.size()); f.close();need(f.good(),p);
}
template<class T> static T loadLE(const Bytes& v,size_t offset){
    static_assert(endian::native==endian::little);
    need(offset+sizeof(T)<=v.size(),"offset");T x;memcpy(&x,v.data()+offset,sizeof(T));return x;
}
template<class T> static void putLE(Bytes& v,T x){
    auto p=(const uint8_t*)&x;v.insert(v.end(),p,p+sizeof(T));
}
static Block digest(const Bytes& data){
    Block h;SHA256(data.data(),data.size(),h.data());return h;
}
template<class T> static Block big(const T& a){
    Block b;need(a.serialize(b.data(),32)==32,"serialize");reverse(b.begin(),b.end());return b;
}
template<class T> static T decode(Block b){
    T x;x.setBigEndianMod(b.data(),32);need(big(x)==b,"field encoding");return x;
}
static Block compressed(Point p){
    Block b{};
    if(p.isZero()){b[0]=0x40;return b;}
    p.normalize(); b=big(p.x); b[0]|=p.y.isNegative()?0xc0:0x80; return b;
}
static Point decompress(Block b){
    int flag=b[0]>>6;
    Point p;
    if(flag==1){p.clear();need(compressed(p)==b,"infinity");return p;}
    need(flag>=2,"uncompressed");
    b[0]&=63;
    auto x=decode<Base>(b);Base y;
    need(Base::squareRoot(y,x*x*x+Base(2)),"point encoding");
    if(y.isNegative()!=(flag==3))y=-y;
    p.set(x,y,true);
    return p;
}
static void initGroup(){
    mcl::bn::initPairing(mcl::BN254);
    auto raw=readFile(INPUT+"gens");need(raw.size()==65536,"generators");
    for(int i=0;i<1024;i++){
        Block x,y;memcpy(x.data(),raw.data()+64*i,32);memcpy(y.data(),raw.data()+64*i+32,32);
        Point p;p.set(decode<Base>(x),decode<Base>(y),true);
        need(!p.isZero()&&p==decompress(compressed(p)),"generator round trip");
        generators.push_back(p);
    }
}
// Standard unsigned window Pippenger for public benchmarking. This implementation
// and mcl's general scalar multiplication are not constant time.
static Point msm(span<const Point> bases,Slice scalars){
    int n=(int)scalars.size();need((int)bases.size()>=n,"MSM");
    int w=max(2,lg(n)-2),mask=(1<<w)-1;
    vector<Block> digits(n);
    for(int i=0;i<n;i++)scalars[i].serialize(digits[i].data(),32);
    vector<Point> buckets(1<<w);
    Point z;z.clear();
    for(int off=(253/w)*w;off>=0;off-=w){
        for(int j=0;j<w;j++)Point::dbl(z,z);
        for(auto& p:buckets)p.clear();
        for(int i=0;i<n;i++){
            int ix=off/8;
            int a=digits[i][ix];
            if(ix<31)a|=digits[i][ix+1]<<8;
            int digit=(a>>(off%8))&mask;
            if(digit)buckets[digit]+=bases[i];
        }
        Point total;total.clear();
        for(int j=mask;j>0;j--){total+=buckets[j];z+=total;}
    }
    return z;
}
static Point direct(Slice x){
    Point y;y.clear();
    for(int i=0;i<(int)x.size();i++){Point t;Point::mul(t,generators[i],x[i]);y+=t;}
    return y;
}
struct Wire {
    map<string,size_t> ledger;
    string phase="coarse";
    void record(const char* kind, size_t bytes) {ledger[phase+"/"+kind]+=bytes;}
    bool prover;
    Bytes bytes;
    size_t pos=0;
    SHA256_CTX h;
    Times time;
    int commitments=0,openings=0,checks=0,lookups=0;
    Wire(bool prove,Bytes wire,const string& method,const Block& keyHash,const Bytes& query,const Bytes& ans):
        prover(prove),bytes(std::move(wire)){
        string domain="RAG-RETRIEVAL-PAPER-ARGUMENTS-NONHIDING-v2/"+method;
        SHA256_Init(&h);
        SHA256_Update(&h,domain.data(),domain.size());
        SHA256_Update(&h,keyHash.data(),32);
        SHA256_Update(&h,query.data(),query.size());
        SHA256_Update(&h,ans.data(),ans.size());
    }
    void io(uint8_t* v,int n){
        if(prover)bytes.insert(bytes.end(),v,v+n);
        else {need(pos+n<=bytes.size(),"short transcript");memcpy(v,bytes.data()+pos,n);}
        SHA256_Update(&h,v,n);pos+=n;
    }
    F field(F x,const char* tag){
        record(tag,32);
        Block b{};if(prover)b=big(x);io(b.data(),32);return prover?x:decode<F>(b);
    }
    void point(Point& p,const char* tag){
        record(tag,32);
        Block b{};if(prover)b=compressed(p);io(b.data(),32);if(!prover)p=decompress(b);
    }
    F coin(){
        uint8_t sep=255;
        SHA256_Update(&h,&sep,1);
        auto copy=h;Block b;SHA256_Final(b.data(),&copy);SHA256_Update(&h,b.data(),32);
        F x;x.setBigEndianMod(b.data(),32);return x;
    }
    Col coins(int n){Col x(n);for(auto& v:x)v=coin();return x;}
    void permutation(Index& order,int n){
        record("permutation",4*n);
        if(!prover)order.resize(n);
        need((int)order.size()==n,"permutation shape");
        vector<bool> seen(n,false);
        for(auto& j:order){
            io((uint8_t*)&j,4);
            need(j>=0&&j<n&&!seen[j],"permutation");seen[j]=true;
        }
    }
};
