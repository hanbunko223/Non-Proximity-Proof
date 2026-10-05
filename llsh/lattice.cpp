// Experimental lattice bucket encoder and exact membership index. No PCS code.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

struct Key {
  std::array<uint64_t,4> limb{};
  bool operator<(const Key& b) const { return limb < b.limb; }
  bool operator==(const Key& b) const { return limb == b.limb; }
};
static_assert(sizeof(Key)==32);

// Exact closest point in D_n: round, then repair odd parity at minimum cost.
static double dn(const double* x,int n,double shift,int64_t* out) {
  int64_t sum=0; double distance=0,largest=-1,residual_at_largest=0; int which=0;
  for(int j=0;j<n;++j) {
    double y=x[j]-shift;
    out[j]=static_cast<int64_t>(std::floor(y+0.5));
    sum+=out[j];
    double residual=y-out[j]; distance+=residual*residual;
    if(std::abs(residual)>largest) { largest=std::abs(residual);which=j;residual_at_largest=residual; }
  }
  if(sum%2!=0) {
    out[which]+=residual_at_largest>=0 ? 1 : -1;
    distance+=1-2*largest;
  }
  return distance;
}

// family 0=Z^m, 1=D_m, 2=E8^(m/8), 3=D_m^+.
// Return integer parts and one half-coset bit per 8D block (E8) or globally (D+).
static bool decode(const double* x,int m,int family,int64_t* out,uint64_t& cosets) {
  if(m<2 || m>64 || family<0 || family>3 || (family==2 && m%8) || (family==3 && m%2)) return false;
  cosets=0;
  if(family==0) { for(int j=0;j<m;++j) out[j]=static_cast<int64_t>(std::floor(x[j]+0.5)); return true; }
  if(family==1) { dn(x,m,0,out); return true; }
  int block=family==2 ? 8 : m;
  for(int lo=0;lo<m;lo+=block) {
    int64_t half[64];
    double a=dn(x+lo,block,0,out+lo),b=dn(x+lo,block,0.5,half);
    if(b<a) { for(int j=0;j<block;++j) out[lo+j]=half[j]; cosets|=uint64_t(1)<<(lo/block); }
  }
  return true;
}

static bool append(Key& key,uint64_t value,int bit,int width) {
  if(width<1 || width>31 || bit<0 || bit+width>239 || value>=(uint64_t(1)<<width)) return false;
  int limb=bit/64,offset=bit%64;
  key.limb[limb]|=value<<offset;
  if(offset+width>64) key.limb[limb+1]|=value>>(64-offset);
  return true;
}

static bool encode(const double* dot,int m,int family,double scale,const double* shift,int64_t low,int bits,Key& key) {
  if(!(scale>0) || bits<1 || bits>31) return false;
  double x[64]; int64_t q[64]; uint64_t cosets;
  if(m>64) return false;
  for(int j=0;j<m;++j) { x[j]=dot[j]/scale+shift[j]; if(!std::isfinite(x[j]) || std::abs(x[j])>1e12) return false; }
  if(!decode(x,m,family,q,cosets)) return false;
  key=Key{};
  for(int j=0;j<m;++j) if(q[j]<low || !append(key,uint64_t(q[j]-low),j*bits,bits)) return false;
  int extra=family==2 ? m/8 : family==3 ? 1 : 0;
  return !extra || append(key,cosets,m*bits,extra);
}

extern "C" int lattice_coordinates(const double* input,int rows,int m,int family,int64_t* output) {
  for(int i=0;i<rows;++i) {
    int64_t q[64];uint64_t cosets;
    if(!decode(input+size_t(i)*m,m,family,q,cosets)) return -1;
    for(int j=0;j<m;++j) {
      int half=family==2 ? int((cosets>>(j/8))&1) : family==3 ? int(cosets&1) : 0;
      output[size_t(i)*m+j]=2*q[j]+half;
    }
  }
  return 0;
}

extern "C" int lattice_keys(const double* input,int rows,int m,int family,double scale,const double* shift,int64_t low,int bits,Key* output) {
  for(int i=0;i<rows;++i) if(!encode(input+size_t(i)*m,m,family,scale,shift,low,bits,output[i])) return -1;
  return 0;
}

static bool sorted_keys(const double* input,int rows,int m,int family,double scale,const double* shift,int64_t low,int bits,std::vector<Key>& keys) {
  keys.resize(rows);
  if(lattice_keys(input,rows,m,family,scale,shift,low,bits,keys.data())!=0) return false;
  std::sort(keys.begin(),keys.end());
  keys.erase(std::unique(keys.begin(),keys.end()),keys.end());
  return true;
}

extern "C" int lattice_table(const double* db,int rows,const double* queries,int nq,int m,int family,double scale,const double* shift,int64_t low,int bits,uint8_t* empty) {
  std::vector<Key> keys;
  if(!sorted_keys(db,rows,m,family,scale,shift,low,bits,keys)) return -1;
  for(int i=0;i<nq;++i) {
    Key key;
    if(!encode(queries+size_t(i)*m,m,family,scale,shift,low,bits,key)) return -1;
    empty[i]=!std::binary_search(keys.begin(),keys.end(),key);
  }
  return int(keys.size());
}

struct Table { std::vector<Key> keys; std::vector<double> shifts;double scale;int64_t low;int bits; };
struct Index { int m,family;std::vector<Table> tables; };
extern "C" void* lattice_index_new(int m,int family) { return new Index{m,family,{}}; }
extern "C" void lattice_index_free(void* ptr) { delete static_cast<Index*>(ptr); }
extern "C" int lattice_index_add(void* ptr,const double* db,int rows,double scale,const double* shift,int64_t low,int bits) {
  Index& index=*static_cast<Index*>(ptr); Table t;
  t.scale=scale;t.low=low;t.bits=bits;t.shifts.assign(shift,shift+index.m);
  if(!sorted_keys(db,rows,index.m,index.family,scale,shift,low,bits,t.keys)) return -1;
  int count=int(t.keys.size());index.tables.push_back(std::move(t));return count;
}
extern "C" int lattice_index_query(void* ptr,const double* projected,uint8_t* empty) {
  Index& index=*static_cast<Index*>(ptr);int count=0;
  for(size_t i=0;i<index.tables.size();++i) {
    Table& t=index.tables[i];Key key;
    if(!encode(projected+i*index.m,index.m,index.family,t.scale,t.shifts.data(),t.low,t.bits,key)) return -1;
    empty[i]=!std::binary_search(t.keys.begin(),t.keys.end(),key);count+=empty[i];
  }
  return count;
}
