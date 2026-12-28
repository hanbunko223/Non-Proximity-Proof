// A local private witness helper. All integer sums stay exact.
// It is entirely outside the verifier's trusted computing base.
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <psapi.h>
#include <fcntl.h>
#include <io.h>
#else
#include <sys/resource.h>
#endif
#include "common.hpp"
#include "jump.hpp"
using U=uint64_t;
using F=uint32_t;
struct Row{F end,exception;int64_t s;U z;};
static_assert(sizeof(Row)==24);
struct Kernel{
    MomentIndex prefix;
    vector<P> xs;
    vector<F> order,dist;
    vector<pair<F,F>> ranking;
    vector<Row> rows;
    explicit Kernel(string path):xs(N),order(N),dist(N),ranking(N){
        ifstream a(path+"/ordered.bin",ios::binary),b(path+"/ids.bin",ios::binary);
        a.read((char*)xs.data(),D*N);b.read((char*)order.data(),4*N);
        assert(a&&b);
        vector<bool> seen(N);for(auto j:order){assert(j<N&&!seen[j]);seen[j]=true;}
    }
    void query(P q, uint32_t gap_capacity){
        auto t=Cl::now();
        par(N,[&](int i){dist[i]=distance2(xs[i],q);ranking[i]={dist[i],order[i]};});
        nth_element(ranking.begin(),ranking.begin()+99,ranking.end());
        F cut=ranking[99].first;
        array<F,100> answers;
        for(int i=0;i<100;i++)answers[i]=ranking[i].second;
        sort(answers.begin(),answers.end());
        double scan=sec(t);
        t=Cl::now();
        rows.clear();
        prefix.init(N,[&](int j){return ll(dist[j])-cut;});
        prefix.partition([&](int b,bool exc,ll s,ll z){
            rows.push_back(Row{F(b),F(exc),s,U(z)});
        },true);
        double segmentation=sec(t);
        put(cout,cut);put(cout,answers);put(cout,scan);put(cout,segmentation);put(cout,F(rows.size()));
        cout.write((char*)rows.data(),sizeof(Row)*rows.size());
        // Only the local prover receives signed gaps. On overflow the parent
        // consumes the certificate rows and expects no further bytes.
        if (gap_capacity && rows.size() <= gap_capacity) {
            static_assert(sizeof(F) == 4 && D * 65025 < INT32_MAX);
            for (auto &v : dist) v -= cut; // modulo 2^32 encodes signed i32
            cout.write(reinterpret_cast<const char*>(dist.data()), sizeof(F) * N);
        }
        cout.flush();
    }
};
int main(int argc,char** argv){
#ifdef _WIN32
    // Preserve all bytes including CR, LF and Ctrl-Z in both directions.
    if (_setmode(_fileno(stdin), _O_BINARY) < 0 ||
        _setmode(_fileno(stdout), _O_BINARY) < 0) return 2;
#endif
    ios::sync_with_stdio(false);cin.tie(nullptr);assert(argc==2);
    Kernel k(argv[1]);cout.put('R');cout.flush();
    char code;
    while(cin.get(code)){
        if (code == 'q') {
            k.query(get<P>(cin), 0); // original runner and native diagnostics
        } else if (code == 'g') {
            const F cap = get<F>(cin);
            if (cap == 0 || cap > N) return 2;
            k.query(get<P>(cin), cap);
        } else return 1;
    }
#ifdef _WIN32
    PROCESS_MEMORY_COUNTERS usage{};
    if (!GetProcessMemoryInfo(GetCurrentProcess(), &usage, sizeof(usage))) return 3;
    const auto bytes=usage.PeakWorkingSetSize;
#else
    struct rusage usage{};
    if (getrusage(RUSAGE_SELF,&usage)) return 3;
#ifdef __APPLE__
    const auto bytes=usage.ru_maxrss;
#else
    const auto bytes=usage.ru_maxrss * 1024ULL;
#endif
#endif
    cerr << "kernel_maxrss " << bytes << endl;
    return 0;
}
