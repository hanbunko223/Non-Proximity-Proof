#pragma once
// Input is a stream of signed squared-distance gaps in one fixed order.
// Store cumulative scores once. Maximal passing prefixes can be found by
// galloping then bisection since a passing interval has only passing subsets.
// Keep the predicate in signed 128-bit arithmetic. A singleton with a
// negative gap is handled separately as a strict exception.
struct MomentIndex {
    using L=long long;
    std::vector<L> first;
    // A synthetic full prefix can exceed 64 bits. Store it modulo 2^64.
    // Each difference is taken in unsigned arithmetic before conversion:
    // 1023 * (128*255^2)^2 < 2^56, so every queried difference is exact.
    std::vector<unsigned long long> second;
    int tests=0;
    template<class Gap> void init(int n,Gap gap){
        first.resize(n+1);second.resize(n+1);tests=0;
        for(int j=0;j<n;j++){
            L g=gap(j);first[j+1]=first[j]+g;second[j+1]=second[j]+g*g;
        }
    }
    // Splitting a passing group preserves its moment certificate on either
    // side. Narrow slack limbs need a split only if the slack or sum is
    // too large. Even a maximal-distance singleton fits both limits.
    template<class Emit> void fit(int a,int b,Emit& emit){
        L u=first[b]-first[a],v=second[b]-second[a];
        __int128 slack=(__int128)u*u-(__int128)(b-a-1)*v;
        assert(slack>=0&&u>=0);
        if(u>=(1LL<<32)||slack>=(1LL<<48)){
            assert(b-a>1);
            int mid=(a+b)/2;
            fit(a,mid,emit);fit(mid,b,emit);
        }else emit(b,false,u,v);
    }
    template<class Emit> void partition(Emit emit,bool narrow=false){
        const int n=int(first.size())-1;
        for(int a=0;a<n;){
            int lo=1;
            bool exc=first[a+1]<first[a];
            if(!exc){
                int limit=std::min(n-a,1023);
                auto good=[&](int m){
                    ++tests;
                    L v=first[a+m]-first[a],z=second[a+m]-second[a];
                    return v>=0 && (__int128)v*v>=(__int128)(m-1)*z;
                };
                int upper=std::min(limit,17);
                while(lo<upper && good(upper)){
                    lo=upper;
                    upper=std::min(limit,2*upper-1);
                }
                while(lo+1<upper){
                    int mid=(lo+upper)/2;
                    if(good(mid))lo=mid;else upper=mid;
                }
            }
            int b=a+lo;
            if(narrow&&!exc)fit(a,b,emit);
            else emit(b,exc,first[b]-first[a],second[b]-second[a]);
            a=b;
        }
    }
};
