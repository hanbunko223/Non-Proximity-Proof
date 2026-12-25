// Non-hiding SIFT retrieval adaptation of VeriRAG, Protocol 1.
#pragma once
#include "gkr.hpp"

struct Rank {
    int n,k;
    Poly scores,sorted,difference;
    Rank(Argument& a, int count, int cut, const Integers& distances, const Index& order)
        : n(count), k(cut) {
        need(0<k && k<n && n==rounded(n),"rank dimensions");
        scores=a.hint(n,[&](int i){return F(distances[i]);});
        sorted=a.hint(n,[&](int i){return scores[order[i]];},true);
        // The last position is the zero extension of the n-1 differences.
        difference=a.hint(n-1,[&](int i){return sorted[i+1]-sorted[min(i,k-1)];});
    }
    void pack(PackedInput& in) {
        difference=in.add(difference);
        scores=in.add(scores);
        sorted=in.add(sorted);
    }
    void check(Argument& a, const Index& order) const {
        Poly permutation=known(column(n,[&](int i){return F(order[i]);}));
        a.logup({seq(n),scores},{permutation,sorted},n,order,true);
        auto z=a.coins(lg(n));
        auto w=eqBasis(z);
        vector<zk::uniGate> gates;
        for (int i=0;i<n-1;i++) {
            gates.emplace_back(i,i+1,0,1);
            gates.emplace_back(i,min(i,k-1),0,-1);
        }
        zk::unary(a,difference.open(z),w,sorted,gates);
        a.bounds48(difference);
    }
};

static Poly publicColumn(Argument& a, const Poly& value,bool lookup=false) {
    // Protocol 1 commits q and the output. Here both are public. Also bind
    // their zero extensions, including the 100-to-128 answer padding.
    Poly sent=a.commit(a.prover ? *value.a : blank(value.size()),lookup);
    auto r=a.coins(lg(value.size()));
    need(sent.open(r)==value.open(r),"public commitment mismatch");
    return sent;
}

static Poly coarse(Argument& a,const Database& db,const Bytes& query,Trace& t) {
    auto start=Clock::now();
    auto centroids=db.global(a,0);
    auto q=known(column(db.d,[&](int i){return F(loadLE<int64_t>(query,8*i));}));
    // Bind *all* primary advice and the public permutation before the checks.
    Poly qCommit=a.commit(a.prover ? *q.a : blank(db.d));
    Rank rank(a,db.groups,db.probes,t.distances,t.coarse);
    auto residual=a.hint(db.probes*db.d,[&](int i){return F(t.residuals[i]);});
    a.time["coarse_permutation_offset_bytes"]=a.pos;
    a.permutation(t.coarse,db.groups);
    PackedInput in(a,"coarse");
    auto v1=in.add(centroids), qInput=in.add(qCommit);
    rank.pack(in);
    auto rInput=in.add(residual);
    a.time["coarse_advice_s"]=sec(start);
    auto z=a.coins(lg(db.d));
    need(qInput.open(z)==q.open(z),"public query mismatch");
    // Original SIFT inputs are not unit vectors. Use squared L2 here.
    zk::distance(a,v1,qInput,rank.scores,db.d,
                 [](int i){return i;},[&](int i){return i%db.d;});
    rank.check(a,t.coarse);
    auto r=a.coins(lg(rInput.size()));
    auto eq=eqBasis(r);
    vector<zk::uniGate> gates;
    for (int i=0;i<(int)eq.size();i++) {
        gates.emplace_back(i,v1.size()+i%db.d,0,1);
        gates.emplace_back(i,t.coarse[i/db.d]*db.d+i%db.d,0,-1);
    }
    zk::unary(a,rInput.open(r),eq,zk::pairInput(v1,qInput),gates);
    in.finish();
    return residual; // same underlying commitment reused in the second phase
}

static void fine(Argument& a,const Database& db,Trace& t,Poly residual,Poly valid) {
    auto start=Clock::now();
    int M=db.m, K=db.k, dim=db.subdim(), slots=db.slots(), n=slots*M;
    auto codebook=db.global(a,1);
    auto codes=selected(a,db,t.coarse,0);
    auto lut=a.hint(db.probes*M*K,[&](int i){return F(t.lut[i]);});
    auto dCodes=a.hint(n,[&](int i){return F(t.values[i]);},true);
    Rank rank(a,slots,db.top,t.totals,t.fine);
    a.time["fine_permutation_offset_bytes"]=a.pos;
    a.permutation(t.fine,slots);
    PackedInput in(a,"fine");
    auto v2=in.add(codebook), dc=in.add(dCodes), r=in.add(residual);
    rank.pack(in);
    a.time["fine_advice_s"]=sec(start);
    // Layout (probe, PQ group, codeword, coordinate). One gate per
    // operand, wired to the original input block at its actual address.
    zk::distance(a,v2,r,lut,dim,[&](int i){return i%v2.size();},
                 [=](int i){return i%dim+dim*(i/(K*dim));});

    // Bind each lookup to its probe, subquantizer and registered PQ code.
    // An independent public tag prevents cross-list and cross-column matches.
    Poly tagTable=known(column(lut.size(),[&](int i){return F(i/K);}));
    Poly indexTable=known(column(lut.size(),[&](int i){return F(i%K);}));
    Poly tagRequest=known(column(n,[&](int i){return F(i/(db.cap*M)*M+i%M);}));
    if (!a.prover) t.addresses.resize(n);
    a.logup({tagTable,indexTable,lut},{tagRequest,codes,dc},lut.size(),t.addresses);

    // For padded slots use the registered validity bit and the score sentinel.
    auto z=a.coins(lg(slots));
    auto e=eqBasis(z);
    vector<zk::binGate> gates;
    for(int i=0;i<n;i++) gates.emplace_back(i/M,i,i/M,1,0);
    F target=rank.scores.open(z);
    target-=F(SENTINEL)*(F(1)-valid.open(z));
    auto claims=zk::binary(a,target,e,*dc.a,*valid.a,gates);
    need(dc.open(claims.u)==claims.left,"distance code claim");
    need(valid.open(claims.v)==claims.right,"slot validity claim");
    rank.check(a,t.fine);
    in.finish();
}

static void protocol(Argument& a,const Database& db,const Bytes& query,const Bytes& answer,Trace& t) {
    need(query.size()==8*db.d && answer.size()==4*db.top,"statement length");
    for (int i=0; i<db.d; ++i) need(loadLE<uint64_t>(query,8*i)<65536,"query range");
    Index ids;
    for (int i=0; i<db.top; ++i) {
        int id=loadLE<int>(answer,i*4);
        need(id>=0 && id<db.n && find(ids.begin(),ids.end(),id)==ids.end(),"answer ID");
        ids.push_back(id);
    }
    auto start=Clock::now();
    auto residual=coarse(a,db,query,t);
    a.time["coarse_s"]=sec(start);
    a.time["coarse_end_bytes"]=a.pos;
    start=Clock::now();
    a.phase="fine";
    auto valid=selected(a,db,t.coarse,2);
    fine(a,db,t,residual,valid);
    a.time["fine_s"]=sec(start);
    a.time["fine_end_bytes"]=a.pos;
    start=Clock::now();
    // Phase III uses original row IDs as the payload of a vector lookup.
    a.phase="payload";
    auto table=selected(a,db,t.coarse,1);
    auto positions=known(column(db.top,[&](int j){return F(t.fine[j]);}));
    auto outputs=known(column(db.top,[&](int j){return F(ids[j]);}));
    auto c=publicColumn(a,outputs,true);
    a.logup({seq(db.slots()),table,valid},{positions,c,ones(db.top)},db.slots(),
            Index(t.fine.begin(),t.fine.begin()+db.top));
    need(a.pos==a.bytes.size(),"trailing bytes");
    a.time["payload_s"]=sec(start);
}
