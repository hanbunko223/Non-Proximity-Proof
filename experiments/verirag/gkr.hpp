// Explicit two-phase gate reduction adapted from zkGPT's prover.cpp,
// verifier.cpp and circuit.h. No separate addition-pair shortcut.
#pragma once
#include "packed.hpp"
namespace zk {
struct GateClaims { Col u,v; F left,right; };

// For each g, the layer output is sum_{(g,u,v)} sc * L[u] * R[v].
// Phase 1 fixes the left input claim. Phase 2 uses that value and
// beta_u to reduce the remaining sum to the right input claim.
static GateClaims binary(Argument& a,F claim,Slice out,Slice left,Slice right,
                         const vector<binGate>& gates) {
    auto t=Clock::now();
    Col M=blank(left.size());
    if (a.prover) for (const auto& gate:gates)
        M[gate.u]+=out[gate.g]*right[gate.v]*F((int64_t)gate.sc);
    auto first=quadratic(a,claim,left,M);
    auto beta=zk::betaTable(first.r);
    F vu(0);
    if (a.prover) for(size_t i=0;i<left.size();i++) vu+=beta[i]*left[i];
    vu=a.field(vu,"gate_claims");
    M=blank(right.size());
    for (const auto& gate:gates)
        M[gate.v]+=out[gate.g]*beta[gate.u]*F((int64_t)gate.sc)*vu;
    auto second=quadratic(a,first.terminal,right,M);
    Col weight=zk::betaTable(second.r);
    F wire(0),vv(0);
    for(size_t i=0;i<right.size();i++) {
        wire+=weight[i]*M[i];
        if (a.prover) vv+=weight[i]*right[i];
    }
    vv=a.field(vv,"gate_claims");
    need(wire*vv==second.terminal,"GKR binary terminal");
    a.time["binary_gates"]+=gates.size();
    a.time["binary_reduction_s"]+=sec(t);
    return {std::move(first.r),std::move(second.r),vu,vv};
}

// A unary layer uses only phase 1. A generic weighted sum over its gates
// connects each output to an input address and scalar.
static void unary(Argument& a,F target,Slice beta,Poly input,const vector<uniGate>& gates) {
    auto t=Clock::now();
    Col M=blank(input.size());
    for (const auto& gate:gates) M[gate.u]+=beta[gate.g]*F((int64_t)gate.sc);
    a.dot(target,input,known(std::move(M)));
    a.time["unary_gates"]+=gates.size();
    a.time["unary_reduction_s"]+=sec(t);
}

// Address a pair of independently padded input blocks, with the larger
// first. Both evaluation claims are passed to the phase input reduction.
static Poly pairInput(Poly left,Poly right) {
    need(left.size()>=right.size(),"input block order");
    auto values=make_shared<Col>(blank(2*left.size()));
    copy(left.a->begin(),left.a->end(),values->begin());
    copy(right.a->begin(),right.a->end(),values->begin()+left.size());
    return {values,[left,right](Slice z){
        int j=lg(right.size());
        F factor=z.back();
        for(int i=j;i<lg(left.size());i++) factor*=F(1)-z[i];
        F x=left.open(z.first(lg(left.size())));
        F y=right.open(z.first(j));
        return (F(1)-z.back())*x+factor*y;
    }};
}

// The square-sum layer reads both operands from the difference layer.
// Bind the two terminal values before randomly combining them, as in
// the successive GKR layers of zkGPT.
template<class I,class J>
static void distance(Argument& a,Poly left,Poly right,Poly output,int d,I li,J ri) {
    int n=output.size()*d;
    need(d==rounded(d),"distance dimension");
    auto start=Clock::now();
    Col delta=blank(n);
    vector<binGate> products;
    products.reserve(n);
    for (int i=0;i<n;++i) {
        if(a.prover) delta[i]=left[li(i)]-right[ri(i)];
        products.emplace_back(i/d,i,i,1,1);
    }
    auto z=a.coins(lg(output.size()));
    F total=output.open(z);
    auto q=binary(a,total,zk::betaTable(z),delta,delta,products);
    F alpha=a.coin(),rho=a.coin();
    Col u=zk::betaTable(q.u),v=zk::betaTable(q.v);
    for(int i=0;i<n;++i) u[i]=alpha*u[i]+rho*v[i];
    vector<uniGate> differences;
    differences.reserve(2*n);
    auto inputs=pairInput(left,right);
    for (int i=0;i<n;i++) {
        differences.emplace_back(i,li(i),0,1);
        differences.emplace_back(i,left.size()+ri(i),0,-1);
    }
    unary(a,alpha*q.left+rho*q.right,u,inputs,differences);
    a.time["distance_inclusive_s"]+=sec(start);
}
} // namespace zk
