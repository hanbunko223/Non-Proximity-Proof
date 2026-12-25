// The public commitments, score rule and input files are those of the frozen
// C++/mcl and Go controls. No query-time access to the reference predictions.
#pragma once
#include "argument.hpp"
#include <sstream>
#ifdef REGISTER_ONLY
#define LOCAL_VK_SHA ""
#endif

using Integers = vector<int64_t>;
constexpr int64_t SENTINEL = int64_t(1) << 46;
static_assert(sizeof(int) == 4);

static string hexBlock(const Block& bytes) {
    ostringstream out;
    out << hex << setfill('0');
    for (auto x : bytes) out << setw(2) << unsigned(x);
    return out.str();
}

struct Shape {
    int n, d, m, k, groups, probes, top, cap;
    string keySHA;
    int padded() const {return rounded(probes);}
    int slots() const {return padded()*cap;}
    int subdim() const { return d / m; }
    int length(int g, int col) const {
        return g < 0 ? (col ? k : groups) * d : cap * (col ? 1 : m);
    }
    // Offset and count of compressed Hyrax row commitments in the registered key.
    pair<int,int> rows(int g, int col) const {
        auto count = [](int len){return len / width(len);};
        const int first = count(groups * d), second = count(k * d);
        if (g < 0) return col ? pair{first, second} : pair{0, first};
        int codes = count(cap * m), items = count(cap);
        int base = first + second + g * (codes + 2 * items);
        return col ? pair{base + codes + (col-1)*items, items} : pair{base, codes};
    }
    int points() const {
        auto [off, len] = rows(groups-1, 2);
        return off + len;
    }
};

static Shape shape(const string& name) {
    if(name=="sift") return {1000000,128,64,256,4096,24,100,512,LOCAL_VK_SHA};
    throw runtime_error("unknown profile");
}
static void initPinned() {
    need(hexBlock(digest(readFile(INPUT+"gens"))) ==
         "e460b0d79b9d186e0173d6a06df81349309b498a7880e9f7bcc4f98bff7f9c9f",
         "generator pin");
    initGroup();
    zk::init();
}

static Index increasing(const Integers& scores) {
    Index result(scores.size());
    iota(result.begin(), result.end(), 0);
    stable_sort(result.begin(), result.end(), [&](int i, int j){ return scores[i]<scores[j]; });
    return result;
}
struct Trace {
    Index coarse, fine, addresses;
    Integers distances, residuals, lut, values, totals;
    int real = 0;
};

struct Database : Shape {
    string name;
    Block pin;
    bool proving;
    vector<Point> keys;
    Integers centers, books;
    Index offsets, order;
    Bytes codes;

    Database(const string& method, Block expected, vector<Point> authenticated)
        : Shape(shape(method)), name(method), pin(expected), proving(false), keys(std::move(authenticated)) {
        need(hexBlock(pin)==keySHA && keys.size()==points(),"partial key");
    }
    explicit Database(const string& method, bool prover)
        : Shape(shape(method)), name(method), proving(prover) {
#ifndef REGISTER_ONLY
        const auto vk = readFile(REF+name+"/vk");
        pin = digest(vk);
        need(vk.size() == points()*32 && hexBlock(pin) == keySHA, "commitment pin");
        {
            keys.resize(points());
            parallel(points(), [&](int i) {
                Block b;
                memcpy(b.data(), vk.data()+32*i, 32);
                keys[i] = decompress(b);
            });
            if (!prover) return;
        }
#endif
        auto raw = readFile(name=="veri" ? "results/v3db_4096/snapshot.bin"
                                          : INPUT+name+".snapshot");
        size_t cursor = 0;
        auto take = [&](auto& dest, size_t count) {
            size_t size = count * sizeof(typename decay_t<decltype(dest)>::value_type);
            need(cursor+size <= raw.size(), "short snapshot");
            dest.resize(count);
            memcpy(dest.data(), raw.data()+cursor, size);
            cursor += size;
        };
        take(centers, groups*d); take(books, k*d);
        take(offsets, groups+1); take(order, n); take(codes, n*m);
        need(cursor == raw.size() && offsets[0]==0 && offsets.back()==n,"snapshot shape");
        for (int i=0; i<groups; ++i)
            need(0 <= offsets[i] && offsets[i] <= offsets[i+1] && offsets[i+1] <= n
                 && offsets[i+1]-offsets[i] <= cap, "list capacity");
        vector<bool> seen(n, false);
        for (int id : order) {
            need(0<=id && id<n && !seen[id], "row permutation");
            seen[id]=true;
        }
        for (auto v : codes) need(v<k, "PQ code");
        for (auto v : centers) need(v>=0 && v<=65535, "center bound");
        for (auto v : books) need(v>=-65535 && v<=65535, "codebook bound");
    }
    int row(int g, int j) const {
        int i=offsets[g]+j;
        return i < offsets[g+1] ? order[i] : -1;
    }
    // The verifier receives a zero placeholder for each private column. Only
    // committed evaluations, never these placeholders, enter verifier claims.
    Col data(int g, int col) const {
        Col x = blank(length(g,col));
        if (!proving) return x;
        if (g<0) {
            const auto& src = col ? books : centers;
            for (size_t j=0; j<src.size(); ++j) x[j]=src[j];
        } else {
            for (int j=0; j<cap; ++j) {
                int id=row(g,j);
                if (id<0) break;
                if (col) x[j]=(col==1 ? id : 1);
                else for (int l=0; l<m; ++l) x[j*m+l]=codes[id*m+l];
            }
        }
        return x;
    }
    Poly global(Argument& a,int col) const {
        auto [off,count]=rows(-1,col);
        vector<Point> key;
        key.assign(keys.begin()+off,keys.begin()+off+count);
        return a.hyrax(data(-1,col),std::move(key));
    }
    Bytes query(int id) const {
        need(0<=id && id<10000,"query ID");
        return readFile(INPUT+name+"."+to_string(id)+".q");
    }
    Bytes search(const Bytes& q, Trace& t) const {
        need(proving && q.size()==d*8,"search inputs");
        t.distances.assign(groups,0);
        for (int g=0; g<groups; ++g)
            for (int i=0; i<d; ++i) {
                int64_t z=loadLE<int64_t>(q,i*8)-centers[g*d+i];
                t.distances[g]+=z*z;
            }
        t.coarse=increasing(t.distances);
        t.residuals.assign(padded()*d,0);
        t.lut.assign(padded()*m*k,0);
        t.values.resize(slots()*m);
        t.addresses.resize(slots()*m);
        t.totals.assign(slots(),0);
        for (int a=0; a<padded(); ++a) {
            int g=a<probes ? t.coarse[a] : -1;
            for (int i=0; i<d; ++i)
                if(g>=0) t.residuals[a*d+i]=loadLE<int64_t>(q,8*i)-centers[g*d+i];
            for (int j=0; j<m*k; ++j) {
                for (int l=0; l<subdim(); ++l) {
                    int64_t z=t.residuals[a*d+(j/k)*subdim()+l]-books[j*subdim()+l];
                    t.lut[a*m*k+j]+=z*z;
                }
            }
            for (int i=0; i<cap; ++i) {
                int slot=a*cap+i, id=(g<0 ? -1 : row(g,i));
                if (id>=0) ++t.real;
                for (int j=0; j<m; ++j) {
                    int p=slot*m+j;
                    int addr=(a*m+j)*k+(id<0 ? 0 : codes[id*m+j]);
                    t.addresses[p]=addr;
                    t.values[p]=t.lut[addr];
                    t.totals[slot]+=t.values[p];
                }
                need(t.totals[slot]<SENTINEL, "score bound");
                if (id<0) t.totals[slot]=SENTINEL;
            }
        }
        t.fine=increasing(t.totals);
        Bytes answer;
        for (int i=0; i<top; ++i) {
            int pos=t.fine[i]; need(pos<probes*cap,"inactive list"); int id=row(t.coarse[pos/cap],pos%cap);
            need(id>=0,"selected a padding slot");
            putLE(answer,id);
        }
        return answer;
    }
};
