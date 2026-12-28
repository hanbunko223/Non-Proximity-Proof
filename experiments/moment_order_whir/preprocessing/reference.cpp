// Independent top-100 reference for the original quantized GIST rows.
// Integer distances and original row IDs give a unique deterministic ordering.
#include "../algorithm/common.hpp"
#include <limits>
constexpr int Q=1000, K=100;
using Key=uint64_t;
using Top=array<Key,K>;

int main(int argc, char** argv) {
    static_assert(D==960 && sizeof(uint32_t)==4);
    if (argc!=5) return 2;
    vector<P> x(N), q(Q);
    ifstream data(argv[1], ios::binary), queries(argv[2], ios::binary);
    if (!data.read(reinterpret_cast<char*>(x.data()), N*D) ||
        !queries.read(reinterpret_cast<char*>(q.data()), Q*D)) return 3;
    vector<Top> best(Q);
    par(Q, [&](int i) {
        Top& h=best[i];
        h.fill(numeric_limits<Key>::max());
        for(int j=0;j<N;j++) {
            uint32_t sum=0;
            for(int k=0;k<D;k++) {
                const int diff=int(x[j][k])-int(q[i][k]);
                sum+=diff*diff;
            }
            const Key rank=(Key(sum)<<32)|uint32_t(j);
            if(rank < h.front()){
                pop_heap(h.begin(),h.end());
                h.back()=rank;
                push_heap(h.begin(),h.end());
            }
        }
        sort_heap(h.begin(),h.end());
    });
    ofstream ids(argv[3],ios::binary), d2(argv[4],ios::binary);
    for(const auto& top: best) for(Key k:top) {
        put(ids, uint32_t(k));
        put(d2, uint32_t(k>>32));
    }
    ids.close();
    d2.close();
    return !ids || !d2;
}
