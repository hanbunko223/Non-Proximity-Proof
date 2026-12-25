#include "unit.hpp"
#include "meter.hpp"

static void request(const Database& db, const string& dir, int id, double prepare) {
    const auto path=dir+"/"+to_string(id);
    auto q=db.query(id);   // public input already received in both services
    Trace trace;
    Bytes answer, proof;
    auto c0=cpu();
    auto start=Clock::now();
    need(q.size()==8*db.d,"SIFT query shape");
    if (db.proving) answer=db.search(q,trace);
    else {
        // The client has no input file with the retrieved IDs.
        proof=readFile(path+".proof");
    }
    auto core=Clock::now();
    Argument a(db.proving,std::move(proof),"VERIRAG-ZKGPT-BN254-SIFT1M-v1/L4096-M64-P24-C512-K256-D128-T100/"+db.name+"/committed-payload",db.pin,q,Bytes{});
    protocol(a,db,q,answer,trace);
    auto done=Clock::now();
    if (db.proving) {
        writeFile(path+".proof",a.bytes);
        // No second answer message.
    }
    auto end=Clock::now();
    auto c1=cpu();
    rusage u;
    need(getrusage(RUSAGE_SELF,&u)==0,"peak RSS");
    auto ns=chrono::duration_cast<chrono::nanoseconds>(end-start).count();
    cout<<setprecision(17)<<"{\"id\":"<<id<<",\"prepare_s\":"<<prepare
        <<",\"workers\":"<<workers<<",\"online_ns\":"<<ns<<",\"online_s\":"<<ns*1e-9
        <<",\"input_s\":"<<chrono::duration<double>(core-start).count()
        <<",\"core_s\":"<<chrono::duration<double>(done-core).count()
        <<",\"write_s\":"<<chrono::duration<double>(end-done).count()
        <<",\"proof_bytes\":"<<a.bytes.size()<<",\"answer_bytes\":"<<0
        <<",\"high_water_rss\":"<<u.ru_maxrss
        <<",\"commitments\":"<<a.commitments<<",\"openings\":"<<a.openings
        <<",\"sumchecks\":"<<a.checks<<",\"logups\":"<<a.lookups;
    if (db.proving) cout<<",\"real_slots\":"<<trace.real;
    else cout<<",\"verified\":true";
    report(a,c1-c0);
    for (const auto& [k,v]:a.time) cout<<",\""<<k<<"\":"<<v;
    cout<<"}"<<endl;
}
int main(int argc,char** argv) try {
    // This separately executed audit compares the committed payload to
    // the independent ranking. It never runs in either timed process.
    if (argc==5 && string(argv[1])=="audit") {
        initPinned();
        auto ans=readFile(argv[2]), bytes=readFile(argv[3]);
        need(ans.size()==400,"answer count");
        auto values=column(100,[&](int i){return F(loadLE<int>(ans,4*i));});
        auto rows=zk::lookupRows(values,width(values.size()));
        size_t off=stoull(argv[4]);
        for(auto& p:rows){
            auto b=compressed(p);
            need(off+32<=bytes.size() && !memcmp(bytes.data()+off,b.data(),32),"answer commitment");
            off+=32;
        }
        cout<<"matched"<<endl;return 0;
    }
    need(argc>=5,"usage: fidelity prove|verify profile directory id [id...]");
    const string mode=argv[1], name=argv[2], dir=argv[3];
    need(mode=="prove" || mode=="verify","execution mode");
    auto start=Clock::now();
    need(name=="sift","SIFT only");
    initPinned();
    Database db(name,mode=="prove");
    double prep=sec(start);
    for (int j=4; j<argc; ++j) {
        int id=stoi(argv[j]);
        if (db.proving) {
            const auto path=dir+"/"+to_string(id);
            need(!filesystem::exists(path+".ans") && !filesystem::exists(path+".proof"),"existing response");
        }
        request(db,dir,id,prep);
    }
    return 0;
} catch (const exception& e) {
    cerr<<"Rejected: "<<e.what()<<endl;
    return 1;
}
