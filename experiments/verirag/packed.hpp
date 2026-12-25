// Section 5.4 and the two input-layer reductions in Protocol 1.
// Matrices keep their original Hyrax commitments. No re-commitment to the
// database or to the concatenation is allowed inside the query.
#pragma once
#include "input_layer.hpp"

struct PackedInput {
    struct Evaluation { int column; Col point; F value; };
    Argument& a;
    string phase;
    vector<Poly> raw;
    vector<Evaluation> claims;
    bool sealed = false;

    PackedInput(Argument& arg, string prefix) : a(arg), phase(std::move(prefix)) {}

    // During the GKR and lookup reductions, transmit a claimed evaluation.
    // Defer checking it until all terminal values for this phase are bound.
    Poly add(Poly column) {
        need(!sealed && claims.empty() && column.size()==rounded(column.size()),"packing shape");
        int id=raw.size();
        raw.push_back(column);
        return {column.a,[this,id](Slice r) {
            need(!sealed,"late claim");
            F value(0);
            if (a.prover) {
                Col e=zk::betaTable(r);
                for (int j=0; j<raw[id].size(); ++j) value+=raw[id][j]*e[j];
            }
            value=a.field(value,"input_claims");
            claims.push_back({id, Col(r.begin(),r.end()), value});
            return value;
        }};
    }

    void finish() {
        need(!sealed && !claims.empty(),"empty or repeated aggregation");
        sealed=true;
        auto t=Clock::now();
        // Align each independently padded block by placing wider blocks first.
        // This gives a common low-bit evaluation point for each component.
        Index order(raw.size()), offset(raw.size());
        iota(order.begin(),order.end(),0);
        stable_sort(order.begin(),order.end(),[&](int i,int j){return raw[i].size()>raw[j].size();});
        int used=0;
        for (auto i:order) {
            offset[i]=used;
            need(used%raw[i].size()==0,"misaligned block");
            used+=raw[i].size();
        }
        int length=rounded(used);
        auto packed=make_shared<Col>(blank(length));
        if (a.prover) for (int i:order)
            copy(raw[i].a->begin(),raw[i].a->end(),packed->begin()+offset[i]);

        // Random linear combination of all claims on these *same* committed
        // blocks. W is public and recomputed by the verifier.
        Col weight=blank(length);
        F alpha=a.coin(), power(1), claim(0);
        vector<bool> touched(raw.size());
        for (const auto& e:claims) {
            touched[e.column]=true;
            Col basis=zk::betaTable(e.point,power);
            for (int i=0; i<raw[e.column].size(); ++i)
                weight[offset[e.column]+i]+=basis[i];
            claim+=power*e.value;
            power*=alpha;
        }
        need(find(touched.begin(),touched.end(),false)==touched.end(),"unused input");
        Poly input{packed,[&](Slice r) {
            F result(0);
            for (int i:order) {
                int low=lg(raw[i].size());
                F selector(1);
                for (int j=low; j<(int)r.size(); ++j)
                    selector*=((offset[i]>>j)&1) ? r[j] : F(1)-r[j];
                result+=selector*raw[i].open(r.first(low));
            }
            return result;
        }};
        int before=a.openings;
        a.time[phase+"_aggregate_offset_bytes"]=a.pos;
        zk::inputs::aggregate(a,claim,input,known(std::move(weight)));
        need(a.openings-before==(int)raw.size(),"missing input opening");
        a.time[phase+"_input_claims"]=claims.size();
        a.time[phase+"_input_openings"]=a.openings-before;
        a.time[phase+"_used_elements"]=used;
        a.time[phase+"_packed_elements"]=length;
        a.time[phase+"_aggregate_s"]=sec(t);
    }
};

// The selected commitments have identical width within one column. Stack
// their rows in public probe order. High variables also select the cluster.
// The verifier uses exactly the registered points selected by sigma.
static Poly selected(Argument& a, const Database& db, const Index& sigma, int col) {
    int len=db.length(0,col), w=width(len), h=(len/w)*db.padded();
    need(h<=4096 && w<=(int)generators.size(),"stacked Hyrax dimensions");
    auto values=make_shared<Col>(blank(len*db.padded()));
    vector<Point> rows;
    for (int j=0; j<db.probes; ++j) {
        int g=sigma.at(j);
        if (a.prover) {
            auto v=db.data(g,col);
            copy(v.begin(),v.end(),values->begin()+j*len);
        }
        {
            auto [off,n]=db.rows(g,col);
            rows.insert(rows.end(),db.keys.begin()+off,db.keys.begin()+off+n);
        }
    }
    Point inactive; inactive.clear(); rows.resize(h,inactive);
    return a.hyrax(std::move(*values),std::move(rows),false,w);
}
