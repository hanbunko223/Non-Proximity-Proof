// Adapted from zkGPT prover.cpp::sumcheckUpdateEach, range_prover.cpp
// and polynomial.cpp. See LICENSE.zkGPT. Each round goes over Wire so
// the other process can verify it without sharing a prover object.
#pragma once
#include "hyrax.hpp"
namespace zk {
struct Reduction { Col r; F terminal; };

// Sum of two multilinears' product. The round message uses coefficients
// (quadratic, linear, constant), exactly the zkGPT quadratic_poly layout.
static Reduction quadratic(Wire& a,F target,Slice lhs,Slice rhs) {
    ++a.checks;
    int n=lhs.size();
    need(rhs.size()==n && n==rounded(n),"quadratic size");
    Col r;
    vector<linear_poly> V,M;
    if (a.prover) {
        V.reserve(n); M.reserve(n);
        for (int i=0;i<n;i++) {
            V.emplace_back(F(0),lhs[i]);
            M.emplace_back(F(0),rhs[i]);
        }
    }
    vector<linear_poly> auxV,auxM;
    F previous(0);
    while (n>1) {
        quadratic_poly polynomial;
        if (a.prover) {
            // prover.cpp::sumcheckUpdateEach. Reuse the two scratch
            // arrays within a reduction. Dense vectors include all zeros.
            auto update=[&](int i,auto& dstV,auto& dstM,quadratic_poly& q) {
                F v0=V[2*i].eval(previous),v1=V[2*i+1].eval(previous);
                F m0=M[2*i].eval(previous),m1=M[2*i+1].eval(previous);
                dstV[i]=linear_poly(v1-v0,v0);
                dstM[i]=linear_poly(m1-m0,m0);
                q=q+dstM[i]*dstV[i];
            };
            if (n<(1<<15)) {
                for (int i=0;i<n/2;i++) update(i,V,M,polynomial);
            } else {
                if (auxV.empty()) {auxV.resize(n/2); auxM.resize(n/2);}
                vector<quadratic_poly> part(workers);
                int block=n/2/1024;
                queued(1024,[&](int j,int b){
                    for (int i=b*block;i<(b+1)*block;i++) update(i,auxV,auxM,part[j]);
                });
                for(auto& q:part) polynomial=polynomial+q;
                for (int i=0;i<n/2;i++) {V[i]=auxV[i];M[i]=auxM[i];}
            }
        }
        polynomial.a=a.field(polynomial.a,"sumcheck_quadratic");
        polynomial.b=a.field(polynomial.b,"sumcheck_quadratic");
        polynomial.c=a.field(polynomial.c,"sumcheck_quadratic");
        need(polynomial.eval(F(0))+polynomial.eval(F(1))==target,"sumcheck round");
        previous=a.coin();
        r.push_back(previous);
        target=polynomial.eval(previous);
        n/=2;
    }
    return {std::move(r),target};
}

static Reduction degree1(Wire& a,F target,Slice x) {
    ++a.checks;
    Col r,f;
    if (a.prover) f.assign(x.begin(),x.end());
    for (int n=x.size();n>1;n/=2) {
        F s0(0),s1(0);
        if (a.prover) for(int i=0;i<n;i+=2) {
            s0+=f[i];s1+=f[i+1];
        }
        s0=a.field(s0,"sumcheck_linear"); s1=a.field(s1,"sumcheck_linear");
        need(s0+s1==target,"sumcheck round");
        F z=a.coin(); r.push_back(z);
        target=s0+z*(s1-s0);
        if (a.prover) {
            Col next(n/2);
            for(int i=0;i<n/2;++i) next[i]=(F(1)-z)*f[i*2]+z*f[i*2+1];
            f.swap(next);
        }
    }
    return {std::move(r),target};
}

// Sum_i eq(z,i) f(i) g(i). Round values at 0,1,2,3, followed by
// polynomial interpolation and the final equality-basis evaluation.
static Reduction degree3(Wire& a,F target,Slice z,Slice f0,Slice g0) {
    ++a.checks;
    int size=f0.size();
    need((1<<z.size())==size && g0.size()==size,"cubic size");
    Col r,f,g,lag;
    array<Col,4> S;
    if (a.prover) {
        f.assign(f0.begin(),f0.end());
        g.assign(g0.begin(),g0.end());
        lag=rangeTable(z);
        for (auto& s:S) s.resize(size);
    }
    for (int n=size;n>1;n/=2) {
        Col vals=blank(4);
        if (a.prover) {
            for (auto& s:S) fill_n(s.begin(),n,F(0));
            #pragma omp parallel for
            for(int i=0;i<n/2;++i) {
                int j=2*i;
                S[0][i]=lag[j]*f[j]*g[j];
                S[1][i]=lag[j+1]*f[j+1]*g[j+1];
                auto two=[&](const Col& t){return t[j+1]+t[j+1]-t[j];};
                auto three=[&](const Col& t){return t[j+1]+t[j+1]+t[j+1]-t[j]-t[j];};
                S[2][i]=two(lag)*two(f)*two(g);
                S[3][i]=three(lag)*three(f)*three(g);
            }
            int parts=n<256?1:8;
            vector<Col> part(parts,blank(4));
            #pragma omp parallel for
            for(int b=0;b<parts;++b) {
                for(int j=(n/2)*b/parts;j<(n/2)*(b+1)/parts;++j)
                    for(int k=0;k<4;k++) part[b][k]+=S[k][j];
            }
            for (auto& block:part) for (int k=0;k<4;k++) vals[k]+=block[k];
        }
        for (auto& v:vals) v=a.field(v,"sumcheck_cubic");
        need(vals[0]+vals[1]==target,"sumcheck round");
        F u=a.coin();r.push_back(u);
        target=poly_eval(vals[0],vals[1],vals[2],vals[3],u);
        if (a.prover) {
            Col L(n/2),X(n/2),Y(n/2);
            #pragma omp parallel for
            for(int i=0;i<n/2;++i) {
                auto fold=[&](const Col& t) {return t[2*i]+u*(t[2*i+1]-t[2*i]);};
                L[i]=fold(lag); X[i]=fold(f); Y[i]=fold(g);
            }
            lag.swap(L);f.swap(X);g.swap(Y);
        }
    }
    return {std::move(r),target};
}
static F equalAt(Slice x,Slice y) {
    need(x.size()==y.size(),"equality arity");
    F p(1);
    for (size_t i=0;i<x.size();i++) p*=x[i]*y[i]+(F(1)-x[i])*(F(1)-y[i]);
    return p;
}
} // namespace zk
