// Checked, serialized adaptation of zkGPT verifier.cpp::verifyLasso, lines 658-855.
// Original license in ../large_timing/dependencies/LICENSE.zkGPT. This extension
// specializes the final dot product only. All message checks stay enabled.
#pragma once
#include "index.hpp"
namespace zk {
namespace inputs {
#include "workers.inc"

struct Sums {
    Fr v0=0,v1=0,v2=0;
    void add(const Sums& b) { v0+=b.v0; v1+=b.v1; v2+=b.v2; }
};

// The input arrays for the Large fixture have 2^18 entries. Reuse the two
// arrays of levels from verifyLasso. The original worker writes a pair at a
// time, so every block must have even length and non-overlapping ownership.
static Reduction final_product(Argument& io,F target,const Col& coeff,const Col& data) {
    ++io.checks;
    int n=lg(data.size()),length=data.size();
    need((n==20 || n==21) && (1<<n)==length && coeff.size()==length,"SIFT input size");
    Col x,y,random;
    if (io.prover) { x.resize(2*length); y.resize(2*length); }
    F previous(0);
    int level=0;
    auto start=Clock::now();
    for(int round=0;round<n;++round) {
        int size=length>>round;
        quadratic_poly msg;
        if(io.prover) {
            const Fr* read_1=round<=1?coeff.data():x.data()+level;
            const Fr* read_2=round<=1?data.data():y.data()+level;
            if (round>0) level+=2*size;
            Fr* write_1=x.data()+level;
            Fr* write_2=y.data()+level;
            Sums sum;
            if(round<=9) {
                int jobs=min(1024,size/2),piece=size/jobs;
                need(piece>=2 && piece%2==0,"incomplete Lasso worker pair");
                vector<Sums> parts(workers);
                queued(jobs,[&](int worker,int j){
                    auto& p=parts[worker];
                    const int l=piece*j,r=l+piece;
                    if(round==0) first(p.v0,p.v1,p.v2,read_1,read_2,l,r);
                    else fold(p.v0,p.v1,p.v2,read_1,read_2,write_1,write_2,l,r,previous);
                });
                for(auto& p:parts) sum.add(p);
            } else {
                serial(sum.v0,sum.v1,sum.v2,read_1,read_2,write_1,write_2,size,previous);
            }
            // Convert upstream evaluations at 0, 1, 2 to the original local
            // quadratic coefficients. Derive the next challenge after sending.
            msg.a=(sum.v2+sum.v0)/2-sum.v1;
            msg.b=2*sum.v1-sum.v2/2-3*sum.v0/2;
            msg.c=sum.v0;
        }
        msg.a=io.field(msg.a,"sumcheck_quadratic");
        msg.b=io.field(msg.b,"sumcheck_quadratic");
        msg.c=io.field(msg.c,"sumcheck_quadratic");
        need(msg.eval(F(0))+msg.eval(F(1))==target,"input sumcheck round");
        previous=io.coin();
        random.push_back(previous);
        target=msg.eval(previous);
    }
    io.time[io.phase+"_last_sumcheck_s"]=sec(start);
    return {std::move(random),target};
}

static void aggregate(Argument& io,F claim,const Poly& data,const Poly& weight) {
    auto q=final_product(io,claim,*weight.a,*data.a);
    auto input_eval=data.open(q.r);
    auto coeff_eval=weight.open(q.r);
    need(input_eval*coeff_eval==q.terminal,"input final product");
}
}
}
