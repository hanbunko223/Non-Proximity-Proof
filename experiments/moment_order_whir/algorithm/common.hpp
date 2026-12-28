#pragma once
// Native diagnostics. Exact signed coordinates shifted to [0,255] only internally.
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <utility>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <stdexcept>
#include <thread>
#include <vector>
using namespace std;
using Cl=chrono::steady_clock;
using Time=Cl::time_point;
double sec(Time start){return chrono::duration<double>(Cl::now()-start).count();}
inline int workers(){
    const char* value=std::getenv("RAYON_NUM_THREADS");
    const int n=value ? std::atoi(value) : 8;
    if(n<1 || n>256) throw std::invalid_argument("invalid worker count");
    return n;
}
template<class F> void par(int n,F f){
    vector<thread> th;
    const int t=workers();
    for(int j=0;j<t;j++)th.emplace_back([&,j]{for(int i=j*n/t;i<(j+1)*n/t;i++)f(i);});
    for(auto&t:th)t.join();
}
constexpr int N=1000000,D=DIMENSIONS;
using P=array<uint8_t,D>;
using ll=long long;
int sq(int v){return v*v;}
int distance2(const P& a,const P& b){
    int s=0;for(int i=0;i<D;i++)s+=sq(a[i]-b[i]);return s;
}
template<class T> T get(istream& f){T x;f.read((char*)&x,sizeof(T));assert(f);return x;}
template<class T> void put(ostream& f,const T& x){f.write((const char*)&x,sizeof(T));}
