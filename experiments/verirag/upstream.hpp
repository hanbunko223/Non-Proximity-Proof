// Adapted MIT sources from security-Anonymous/zkGPT, 8fcde848. See LICENSE.zkGPT.
// The gate types and signed MSM use zkGPT's types. The field is the same
// Fr as the frozen public-ID control. This file has no model-specific code.
#pragma once
#include "common.hpp"
namespace zk {
using G1=Point;
using Fr=F;
using u8=uint8_t;
using u32=uint32_t;
using ll=__int128;
struct uniGate {
    u32 g, u;
    u8 lu;
    ll sc;
    uniGate(u32 _g, u32 _u, u8 _lu, ll _sc) :
        g(_g), u(_u), lu(_lu), sc(_sc) {
    }
};

struct binGate
{
    u32 g, u, v;
    u8  l;
    ll sc;
    binGate(u32 _g, u32 _u, u32 _v, ll _sc, u8 _l):
        g(_g), u(_u), v(_v), sc(_sc), l(_l)
        {
    }
    [[nodiscard]] u8 getLayerIdU(u8 layer_id) const { return !l ? 0 : layer_id - 1; }
    [[nodiscard]] u8 getLayerIdV(u8 layer_id) const { return !(l & 1) ? 0 : layer_id - 1; }
};


const int COMM_OPT_MAX=65536; //don't optimize if larger than this
const int logmax=16;  /// max number=2^18-1
const int block_num=5;  //2^80


G1 perdersen_commit(G1* g,ll* f,int n,G1* W)
{
    G1 ret;
    ret.clear();

    bool *used=new bool[COMM_OPT_MAX*block_num];
    memset(used,0,sizeof(bool)*COMM_OPT_MAX*block_num);
    ll bar[10];
    ll bar_t=1;
    for(int i=0;i<block_num;i++)
    {
        bar[i]=bar_t;
        bar_t<<=logmax;
    }
    for(int i=0;i<n;i++)
    {
            if(f[i]==0)
                continue;

            if(f[i]<0)
            {
                ll tmp=-f[i];
                for(int j=0;j<block_num;j++)
                {
                    if(tmp<bar[j])
                        break;
                    ll fnow=(tmp>>(logmax*j))&65535;
                    W[fnow+(j<<logmax)]-=g[i];
                    used[fnow+(j<<logmax)]=1;
                }
            }
            else
            {
                ll tmp=f[i];
                for(int j=0;j<block_num;j++)
                {
                    if(tmp<bar[j])
                        break;
                    ll fnow=(tmp>>(logmax*j))&65535;
                    W[fnow+(j<<logmax)]+=g[i];
                    used[fnow+(j<<logmax)]=1;
                }
            }
    }
    G1 gg[logmax*block_num];
    for(int j=0;j<logmax*block_num;j++)
        gg[j].clear();
    for(int j=0;j<COMM_OPT_MAX*block_num;j++)
    {
        if(used[j])
        {
            int jj=j%COMM_OPT_MAX;
            int blk=j/COMM_OPT_MAX;
            for(int k=0;k<logmax;k++)
            {
                if(jj&(1<<k))
                    gg[k+logmax*blk]+=W[j];
            }
            W[j].clear();
            used[j]=0;
        }
    }
    for(int j=0;j<logmax*block_num;j++)
    {
        if(j>60)
        {
            G1 gd=gg[j]*(1ll<<48);
            ret+=gd*(1ll<<(j-48)); //split
        }
        else
            ret+=gg[j]*(1ll<<j);
    }
    delete []used;
    return ret;
}


G1 perdersen_commit(G1* g,Fr* f,int n)
{
    G1 ret;
    G1::mulVec(ret,g,f,n);
    return ret;
}

Fr lagrange(Fr *r,int l,int k)
{
    assert(k>=0 && k<(1<<l));
    Fr ret=1;
    for(int i=0;i<l;i++)
    {
        if(k&(1<<i))
            ret*=r[i];
        else
            ret*=1-r[i];
    }
    return ret;
}
void brute_force_compute_LR(Fr* L,Fr* R,Fr* r,int l)
{
    int halfl=l/2,c=l-halfl;
    for(int k=0;k<(1<<c);k++)
        L[k]=lagrange(r,c,k);
    for(int k=0;k<(1<<halfl);k++)
        R[k]=lagrange(r+c,halfl,k);
}

Fr brute_force_compute_eval(Fr* w,Fr* r,int l)
{
    Fr ret=0;
    for(int k=0;k<(1<<l);k++)
        ret+=lagrange(r,l,k)*w[k];
    return ret;
}



// zkGPT polynomial.h/.cpp, with the field constant localized.
class linear_poly;


//ax^3 + bx^2 + cx + d
class cubic_poly {
public:
	F a, b, c, d;
	cubic_poly();
	cubic_poly(const F &, const F &, const F &, const F &);
	cubic_poly operator + (const cubic_poly &) const;
    cubic_poly operator * (const F &) const;
	F eval(const F &) const;
	void clear();
};

//ax^2 + bx + c
class quadratic_poly {
public:
	F a, b, c;
	quadratic_poly();
	quadratic_poly(const F &, const F &, const F &);
	quadratic_poly operator + (const quadratic_poly &) const;
	quadratic_poly operator + (const linear_poly &) const;
	cubic_poly operator * (const linear_poly &) const;
	quadratic_poly operator * (const F &) const;
	F eval(const F &) const;
	void clear();
};


//ax + b
class linear_poly {
public:
	F a, b;
	linear_poly();
	linear_poly(const F &, const F &);
	linear_poly(const F &);
	linear_poly operator + (const linear_poly &) const;
	quadratic_poly operator * (const linear_poly &) const;
	linear_poly operator * (const F &) const;
	F eval(const F &) const;
	void clear();
};



//ax^4 + bx^3 + cx^2 + dx + e
class quadruple_poly {
public:
	F a, b, c, d, e;
	quadruple_poly();
	quadruple_poly(const F &, const F &, const F &, const F &, const F &);
	quadruple_poly operator + (const quadruple_poly &) const;
	F eval(const F &) const;
	void clear();
};

//ax^5 + bx^4 + cx^3 + dx^2 + ex + f
class quintuple_poly {
public:
	F a, b, c, d, e, f;
	quintuple_poly();
	quintuple_poly(const F &, const F &, const F &, const F &, const F &, const F &);
	quintuple_poly operator + (const quintuple_poly &) const;
	F eval(const F &) const;
	void clear();
};
quintuple_poly::quintuple_poly() { a.clear(); b.clear(); c.clear(); d.clear(); e.clear(); f.clear();}
quintuple_poly::quintuple_poly(const F &aa, const F &bb, const F &cc, const F &dd, const F &ee, const F &ff) {
    a = aa;
    b = bb;
    c = cc;
    d = dd;
    e = ee;
    f = ff;
}

quintuple_poly quintuple_poly::operator + (const quintuple_poly &x) const {
    return quintuple_poly(a + x.a, b + x.b, c + x.c, d + x.d, e + x.e, f + x.f);
}

F quintuple_poly::eval(const F &x) const {
    return (((((a * x) + b) * x + c) * x + d) * x + e) * x + f;
}

void quintuple_poly::clear() {
    a.clear(); b.clear(); c.clear(); d.clear(); e.clear(); f.clear();
}

quadruple_poly::quadruple_poly() {a.clear(); b.clear(); c.clear(); d.clear(); e.clear();}
quadruple_poly::quadruple_poly(const F &aa, const F &bb, const F &cc, const F &dd, const F &ee) {
    a = aa;
    b = bb;
    c = cc;
    d = dd;
    e = ee;
}

quadruple_poly quadruple_poly::operator + (const quadruple_poly &x) const {
    return quadruple_poly(a + x.a, b + x.b, c + x.c, d + x.d, e + x.e);
}

F quadruple_poly::eval(const F &x) const {
    return ((((a * x) + b) * x + c) * x + d) * x + e;
}

void quadruple_poly::clear() {
    a.clear(); b.clear(); c.clear(); d.clear(); e.clear();
}

cubic_poly::cubic_poly() {a.clear(); b.clear(); c.clear(); d.clear();}
cubic_poly::cubic_poly(const F &aa, const F &bb, const F &cc, const F &dd) {
    a = aa;
    b = bb;
    c = cc;
    d = dd;
}

cubic_poly cubic_poly::operator + (const cubic_poly &x) const {
    return cubic_poly(a + x.a, b + x.b, c + x.c, d + x.d);
}

F cubic_poly::eval(const F &x) const {
    return (((a * x) + b) * x + c) * x + d;
}

quadratic_poly::quadratic_poly() {a.clear(); b.clear(); c.clear();}
quadratic_poly::quadratic_poly(const F &aa, const F &bb, const F &cc) {
    a = aa;
    b = bb;
    c = cc;
}

quadratic_poly quadratic_poly::operator + (const quadratic_poly &x) const {
    return quadratic_poly(a + x.a, b + x.b, c + x.c);
}

quadratic_poly quadratic_poly::operator+(const linear_poly &x) const {
    return quadratic_poly(a, b + x.a, c + x.b);
}

cubic_poly quadratic_poly::operator * (const linear_poly &x) const {
    return cubic_poly(a * x.a, a * x.b + b * x.a, b * x.b + c * x.a, c * x.b);
}

cubic_poly cubic_poly::operator * (const F &x) const {
    return cubic_poly(a * x, b * x, c * x, d * x);
}

void cubic_poly::clear() {
    a.clear(); b.clear(); c.clear(); d.clear();
}

quadratic_poly quadratic_poly::operator*(const F &x) const {
    return quadratic_poly(a * x, b * x, c * x);
}

F quadratic_poly::eval(const F &x) const {
    return ((a * x) + b) * x + c;
}

void quadratic_poly::clear() {
    a.clear(); b.clear(); c.clear();
}

linear_poly::linear_poly() {a.clear(); b.clear();}
linear_poly::linear_poly(const F &aa, const F &bb) {
    a = aa;
    b = bb;
}
linear_poly::linear_poly(const F &x) {
    a.clear();
    b = x;
}

linear_poly linear_poly::operator + (const linear_poly &x) const {
    return linear_poly(a + x.a, b + x.b);
}

quadratic_poly linear_poly::operator * (const linear_poly &x) const
{
    if(x.a.isZero())
        return quadratic_poly(F(0), a * x.b, b * x.b);
    else if(x.b.isZero())
        return quadratic_poly(a * x.a,   b * x.a, F(0));
    else
        return quadratic_poly(a * x.a, a * x.b + b * x.a, b * x.b);
}

linear_poly linear_poly::operator*(const F &x) const {
    return linear_poly(a * x, b * x);
}

F linear_poly::eval(const F &x) const
{
    return x.isZero() ? b :a * x + b;
}

void linear_poly::clear() {
    a.clear(); b.clear();
}

} // namespace zk
