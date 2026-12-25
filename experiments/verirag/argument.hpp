#pragma once
#include "hyrax.hpp"

struct Poly {
    shared_ptr<Col> a;
    function<F(Slice)> evaluate;
    int size()const{return (int)a->size();}
    const F& operator[](int i)const{return (*a)[i];}
    F open(Slice r)const{need((1<<r.size())==size(),"polynomial shape");return evaluate(r);}
};
static Poly known(Col x){
    auto y=make_shared<Col>(std::move(x));
    return {y,[y](Slice r){
        auto e=zk::betaTable(r);F z(0);
        for(int i=0;i<(int)e.size();i++)z+=e[i]*(*y)[i];
        return z;
    }};
}
static Poly seq(int n){return known(column(n,[](int i){return F(i);}));}
static Poly ones(int n){return known(column(n,[](int){return F(1);}));}
static Poly combine(vector<Poly> v,F alpha){
    auto a=make_shared<Col>(blank(v.at(0).size()));
    for(auto it=v.rbegin();it!=v.rend();it++){
        need(it->size()==(int)a->size(),"combination length");
        for(int i=0;i<it->size();i++)(*a)[i]=(*a)[i]*alpha+(*it)[i];
    }
    return {a,[v=std::move(v),alpha](Slice r){
        Col x;for(auto &p:v)x.push_back(p.open(r));
        F z(0);for(auto it=x.rbegin();it!=x.rend();it++)z=z*alpha+*it;
        return z;
    }};
}
#include "reductions.hpp"
struct Argument: Wire {
    using Wire::Wire;
    Poly hyrax(Col x,vector<Point> rows,bool lookup=false,int fixedWidth=0) {
        auto v=make_shared<Col>(std::move(x));
        int w=fixedWidth?fixedWidth:width(v->size());
        need(rows.size()*w==v->size(),"row count");
        return {v,[this,v,w,lookup,rows=std::move(rows)](Slice r) {
            return zk::open(*this,*v,rows,r,w,lookup);
        }};
    }
    Poly commit(Col x,bool lookup=false) {
        auto t=Clock::now(); commitments++;
        int w=width(x.size()),h=x.size()/w;
        need(w<=generators.size() && h*w==x.size() && h==rounded(h),"commit dimensions");
        vector<Point> rows;
        if (prover) rows=lookup ? zk::lookupRows(x,w) : zk::arithmeticRows(x,w);
        else rows.resize(h);
        for (auto& p:rows) point(p,lookup?"lookup_commit":"arithmetic_commit");
        time[lookup?"lookup_commit_s":"arithmetic_commit_s"]+=sec(t);
        time[lookup?"lookup_rows":"arithmetic_rows"]+=h;
        return hyrax(std::move(x),std::move(rows),lookup);
    }
    template<class Fn> Poly hint(int n,Fn fn,bool lookup=false) {
        return commit(prover?column(n,fn):blank(rounded(n)),lookup);
    }

    void dot(F claim,Poly x,Poly y) {
        auto q=zk::quadratic(*this,claim,*x.a,*y.a);
        F left=x.open(q.r);
        F right=y.open(q.r);
        need(left*right==q.terminal,"quadratic terminal");
    }

    // Batch inversion as in zkGPT range_prover.cpp::logup (invVec).
    Poly inverseColumn(const Poly& values,const Poly& counts,F pole) {
        auto a=blank(values.size());
        if (prover) {
            Col denominators(values.size());
            for (int i=0;i<values.size();i++) {
                denominators[i]=pole+values[i];
                need(!denominators[i].isZero(),"LogUp pole");
            }
            invVec(a.data(),denominators.data(),a.size());
            for (int i=0;i<values.size();i++) a[i]*=counts[i];
        }
        return commit(std::move(a),true);
    }

    // Two cubic identities and two linear sums. Open at the four
    // resulting points using the recursive argument in hyrax.hpp.
    void logup(vector<Poly> table,vector<Poly> request,int length,const Index& indices,bool perm=false) {
        auto start=Clock::now();
        ++lookups;
        need(!table.empty() && table.size()==request.size() && length==table[0].size() &&
             rounded(indices.size())==request[0].size(),"lookup shape");
        Poly counts;
        if (perm) {
            need(length==indices.size(),"permutation shape");
            time[phase+"_counts_offset_bytes"]=pos;
        }
        {
            Index freq(length);
            if (prover) for(int i:indices) freq.at(i)++;
            counts=hint(length,[&](int i){return F(freq[i]);},true);
        }
        F alpha=coin(),pole=coin();
        Poly t=combine(table,alpha),f=combine(request,alpha);
        Poly active=ones(indices.size());
        Poly G=inverseColumn(f,active,pole);
        Poly H=inverseColumn(t,counts,pole);
        F S(0);
        if (prover) for (const auto& y:*G.a) S+=y;
        S=field(S,"lookup_sums");

        auto cubic=[&](Poly x,Poly inv,Poly mul,bool table_side) {
            Col plus=*x.a;
            if (prover) for(auto& y:plus) y+=pole;
            auto z=coins(lg(x.size()));
            F value=mul.open(z);
            if (table_side && perm) need(value==F(1),"permutation multiplicity");
            auto sc=zk::degree3(*this,value,z,*inv.a,plus);
            return pair{std::move(sc),std::move(z)};
        };
        auto [h,ht]=cubic(t,H,counts,true);
        auto [g,gt]=cubic(f,G,active,false);
        auto sg=zk::degree1(*this,S,*G.a);
        auto sh=zk::degree1(*this,S,*H.a);
        F hInv=H.open(h.r);
        F tVal=t.open(h.r);
        need(zk::equalAt(ht,h.r)*hInv*(tVal+pole)==h.terminal,"table reciprocal");
        F gInv=G.open(g.r);
        F fVal=f.open(g.r);
        need(zk::equalAt(gt,g.r)*gInv*(fVal+pole)==g.terminal,"lookup reciprocal");
        need(G.open(sg.r)==sg.terminal,"request total");
        need(H.open(sh.r)==sh.terminal,"table total");
        time["logup_inclusive_s"]+=sec(start);
    }

    // zkGPT range_prove uses nine-bit limbs. Our 48-bit bound needs a
    // three-bit high limb. Bind the public table and the recomposition.
    void bounds48(Poly difference) {
        vector<Poly> digits;
        for(int shift=0;shift<48;shift+=9) {
            int n=1<<min(9,48-shift);
            Index index(difference.size());
            if(prover) for(int i=0;i<difference.size();i++) {
                auto x=difference[i].getUint64();
                need(x<(1ULL<<48),"score range");
                index[i]=(x>>shift)&(n-1);
            }
            auto f=hint(index.size(),[&](int i){return F(index[i]);},true);
            auto t=hint(n,[](int i){return F(i);},true);
            auto r=coins(lg(n));
            need(t.open(r)==seq(n).open(r),"digit table");
            logup({t},{f},n,index);
            digits.push_back(f);
        }
        auto r=coins(lg(difference.size()));
        F d=difference.open(r);
        F reconstructed=combine(digits,F(512)).open(r);
        need(reconstructed==d,"range recomposition");
    }
};
