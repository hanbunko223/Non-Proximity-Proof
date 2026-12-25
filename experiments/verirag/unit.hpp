// Sensitivity control for VeriRAG 5.2.2. All coordinates represent a rational
// number with denominator 65535. Offline registration checks all center norms.
#include "gkr.hpp"
static constexpr int64_t scale=65535, squared=scale*scale;
static constexpr bool normalized=false;
static void coarseProof(Argument& a,const Database& db, Poly centers,Poly q,Poly scores) {
    if (!normalized) {
        zk::distance(a,centers,q,scores,db.d,[](int i){return i;},[&](int i){return i%db.d;});
        return;
    }
    // D_i = 2*scale^2 - 2*<c_i,q> on these registered inputs.
    auto z=a.coins(lg(db.groups));
    F target=(F(2*squared)-scores.open(z))*invert(F(2));
    vector<zk::binGate> gates;
    for (int i=0;i<centers.size();++i) gates.emplace_back(i/db.d,i,i%db.d,1,0);
    auto pair=zk::binary(a,target,zk::betaTable(z),*centers.a,*q.a,gates);
    need(centers.open(pair.u)==pair.left,"centroid claim");
    need(q.open(pair.v)==pair.right,"query claim");
}
#include "unit_protocol.hpp"

static Integers readUnit(const Bytes& b, int rows,int d) {
    need(b.size()==rows*d*8,"coordinate count");
    Integers values(rows*d);
    for(int i=0;i<rows;i++) {
        int64_t norm=0;
        for(int j=0;j<d;j++) {
            int64_t x=loadLE<int64_t>(b,8*(i*d+j));
            need(x>=0 && x<=scale,"unit coordinate");
            norm+=x*x;
            values[i*d+j]=x;
        }
        need(norm==squared,"unit norm");
    }
    return values;
}
