// Offline only. Use the same data, a fresh generator vector and a fresh key.
// Do not import a generator or commitment from a different mcl preset.
#include "unit.hpp"
int main() try {
    auto start=Clock::now();
    mcl::bn::initPairing(mcl::BN254);
    Bytes gs;
    for(int j=0;j<1024;j++) {
        Point p;
        mcl::bn::hashAndMapToG1(p,"verirag/zkGPT/BN254/registration/v1/"+to_string(j));
        need(!p.isZero() && p.isValid() && p.isValidOrder() &&
             find(generators.begin(),generators.end(),p)==generators.end(),"generator");
        p.normalize();
        need(p==decompress(compressed(p)),"round trip");
        generators.push_back(p);
        for(auto c : {big(p.x),big(p.y)}) gs.insert(gs.end(),c.begin(),c.end());
    }
    Database db("sift",true);
    auto t=Clock::now();
    Bytes vk(db.points()*32);
    parallel(db.groups+1,[&](int j){
        int g=j-1;
        for(int col=0;col<(g<0?2:3);col++) {
            auto x=db.data(g,col);
            auto [off,h]=db.rows(g,col);
            int w=width(x.size());
            for(int i=0;i<h;i++) {
                auto p=compressed(msm(generators,Slice(x).subspan(i*w,w)));
                memcpy(vk.data()+32*(off+i),p.data(),32);
            }
        }
    });
    auto elapsed=sec(t);
    writeFile(INPUT+"gens",gs);
    writeFile(REF+"sift/vk",vk);
    cout<<setprecision(17)<<"{\"curve\":\"mcl::BN254\",\"generator_sha256\":\""<<hexBlock(digest(gs))
        <<"\",\"key_sha256\":\""<<hexBlock(digest(vk))<<"\",\"points\":"<<db.points()
        <<",\"key_build_s\":"<<elapsed<<",\"total_s\":"<<sec(start)<<"}"<<endl;
} catch(const exception& e) {cerr<<e.what()<<endl; return 1;}
