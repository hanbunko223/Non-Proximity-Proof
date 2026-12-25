// Non-hiding, serialized adaptation of zkGPT hyrax.cpp and hyrax_rp.cpp.
// Copyright TAMUCrypto. See LICENSE.zkGPT and the revision in THIRD_PARTY.md.
#pragma once
#include "upstream.hpp"
#include <queue>
#include <condition_variable>
#include <mutex>

namespace zk {
static Point U;
static void init() {
    mcl::bn::hashAndMapToG1(U,string("VERIRAG-ZKGPT-ID-v1/dot-product"));
    need(!U.isZero() && find(generators.begin(),generators.end(),U)==generators.end(),"IPA base");
}

#include "primitives.inc"

// The prover and verifier run separately. Bind each pair of cross terms
// before deriving c. Send only the final x, never the folded row itself.
static void bullet_reduce(Wire& io,Point gamma,Col a,vector<Point> g,Col x,bool lookup) {
    int n=g.size();
    need(a.size()==n && x.size()==n && n==rounded(n),"IPA shape");
    if (n==1) {
        io.time["last_ipa_scalar_offset_bytes"]=io.pos;
        F last=io.field(x[0],"opening_scalars");
        need(gamma==g[0]*last+U*(last*a[0]),"Hyrax inner product");
        return;
    }
    int m=n/2;
    Point minus,plus;
    if (io.prover) {
        F x1a2(0),x2a1(0);
        for (int i=0;i<m;++i) {
            x1a2+=x[i]*a[i+m];
            x2a1+=x[i+m]*a[i];
        }
        minus=U*x1a2+perdersen_commit(g.data()+m,x.data(),m);
        plus=U*x2a1+perdersen_commit(g.data(),x.data()+m,m);
    }
    if (!io.time.contains("first_ipa_pair_offset_bytes")) io.time["first_ipa_pair_offset_bytes"]=io.pos;
    io.point(minus,"opening_points"); io.point(plus,"opening_points");
    io.time["ipa_rounds"]++;
    F c=io.coin(),inv=invert(c);
    Point next=minus*c*c+plus*inv*inv+gamma;
    Col ap(m),xp=blank(m);
    vector<Point> gp(m);
    for (int i=0;i<m;++i) ap[i]=a[i]*inv+a[i+m]*c;
    foldBases(gp,g,inv,c,lookup);
    if (io.prover) for(int i=0;i<m;++i) xp[i]=c*x[i]+inv*x[i+m];
    bullet_reduce(io,next,std::move(ap),std::move(gp),std::move(xp),lookup);
}

static F open(Wire& io,Slice values,span<const Point> rows,Slice r,int w,bool lookup) {
    auto start=Clock::now();
    ++io.openings;
    int h=rows.size();
    need((size_t)h*w==values.size() && w<=generators.size() && w==rounded(w) &&
         h==rounded(h) && r.size()==lg(w)+lg(h),"Hyrax dimensions");
    Col rowBasis(h),columnBasis(w);
    if (lookup) {
        rowBasis=rangeTable(r.first(lg(h)));
        columnBasis=rangeTable(r.subspan(lg(h)));
    } else {
        // Stacked precommitted lists can be rectangular.
        Col z(r.begin(),r.end());
        if (w==width(values.size())) brute_force_compute_LR(columnBasis.data(),rowBasis.data(),z.data(),r.size());
        else {
            for (int i=0;i<w;i++) columnBasis[i]=lagrange(z.data(),lg(w),i);
            for (int j=0;j<h;j++) rowBasis[j]=lagrange(z.data()+lg(w),lg(h),j);
        }
    }

    Col x=blank(w);
    F value(0);
    Point collapsed;
    if (io.prover) {
        if (lookup) {
            #pragma omp parallel for
            for(int i=0;i<w;i++)
                for (int j=0;j<h;++j) x[i]+=rowBasis[j]*values[i*h+j];
        } else {
            F* rt=nullptr;
            vector<Point> bases(generators.begin(),generators.begin()+w);
            collapsed=compute_RT(values.data(),rowBasis.data(),h,w,bases.data(),rt);
            unique_ptr<F[]> owner(rt);
            x.assign(rt,rt+w);
        }
        for(int i=0;i<w;++i) value+=x[i]*columnBasis[i];
    }
    value=io.field(value,"opening_scalars");
    // mcl may normalize the bases in-place. Never modify the pinned key.
    vector<Point> tk(rows.begin(),rows.end()),g(generators.begin(),generators.begin()+w);
    Point tprime=perdersen_commit(tk.data(),rowBasis.data(),h);
    if(io.prover && !lookup) need(collapsed==tprime,"compute_RT");
    auto ipa=Clock::now();
    bullet_reduce(io,tprime+U*value,std::move(columnBasis),std::move(g),std::move(x),lookup);
    io.time["ipa_s"]+=sec(ipa);
    io.time["open_s"]+=sec(start);
    return value;
}
} // namespace zk
