// Exact adjacent-layer transfer for the 17-point, threshold-6 decomposition.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <limits>
#include <string>
#include <vector>

namespace {
using Mask=uint32_t;
using Wide=__int128_t;
constexpr int factorial[]={1,1,2,6,24,120};

Wide power(uint32_t base, int exponent) {
    Wide result=1;
    for(int i=0; i<exponent; ++i) result*=base;
    return result;
}
long double multisets(size_t types, int points) {
    long double result=1;
    for(int i=1; i<=points; ++i) result*=static_cast<long double>(types+i-1)/i;
    return result;
}

struct Transfer {
    const Mask *choices;
    int choice_count, points, other_points;
    Mask next, full;
    bool select_lower;
    std::vector<uint32_t> table;
    std::array<std::array<Mask,32>,6> subsets{};
    Wide total=0;

    Wide count_upper(Mask missing, const std::array<Mask,32> &unions) const {
        const int end=1<<points;
        uint32_t ways=0;
        for(int s=1;s<end;++s) ways+=table[unions[s]|missing];
        return power(ways,other_points);
    }
    Wide complete(const std::array<Mask,32> &masks) const {
        const int end=1<<points;
        Wide ways=0;
        if(select_lower) {
            Mask missing=next;
            while(true) {
                Wide value=count_upper(missing,masks);
                ways+=(__builtin_parity(missing)?-value:value);
                if(!missing)break;
                missing=(missing-1)&next;
            }
        } else {
            if(next&masks[end-1])return 0;
            std::array<uint32_t,32> sums{};
            for(int s=0;s<end;++s)sums[s]=table[masks[s]];
            for(int bit=1;bit<end;bit<<=1)
                for(int s=0;s<end;++s)if(s&bit)sums[s]+=sums[s^bit];
            for(int s=0;s<end;++s){
                Wide value=power(sums[s],other_points);
                ways+=(__builtin_parity((end-1)^s)?-value:value);
            }
        }
        return ways;
    }
    void choose(int depth,int first,int run,int denominator) {
        if(depth==points) {
            total+=complete(subsets[depth])*(factorial[points]/denominator);
            return;
        }
        const int size=1<<depth;
        std::copy_n(subsets[depth].begin(),size,subsets[depth+1].begin());
        for(int i=first; i<choice_count; ++i) {
            for(int s=0;s<size;++s) subsets[depth+1][size+s]=select_lower?
                subsets[depth][s]|choices[i]:subsets[depth][s]&choices[i];
            int copies=depth && i==first ? run+1 : 1;
            choose(depth+1,i,copies,denominator*copies);
        }
    }
};
}

#include "pair_four.hpp"

// Input masks use the packing supplied by three_maxima_reference.py.
// Results for the supported range fit signed 128-bit arithmetic: at most
// (7*2^m)^(a+b)*2^(a*b) <= 2^124 configurations per parent and coloring.
extern "C" int adjacent_count(const uint32_t *A, int na, const uint32_t *B, int nb,
                              int m, uint32_t next, int a, int b, char* result, int capacity) {
    if(m<0||m>11||a<1||a>5||b<1||b>5||m+a+b>17||na<0||nb<0||__builtin_popcount(next)>5
       || next >= (1u<<m) || !result || capacity<41)return 1;
    const uint32_t full=(1u<<(m+3))-1;
    if(na>7*(1<<m)||nb>7*(1<<m))return 1;
    if(a==4 && b==4) {
        for(int i=0;i<na;++i) if(A[i]>full) return 1;
        for(int i=0;i<nb;++i) if(B[i]>full) return 1;
        Wide exact=four_layers(A,na,B,nb,m,next);
        if(exact<0)return 2;
        std::string text;
        do{text+=char('0'+exact%10);exact/=10;}while(exact);
        std::reverse(text.begin(),text.end());
        std::memcpy(result,text.c_str(),text.size()+1);
        return 0;
    }
    const long double lower_cost=multisets(na,a)*((1<<a)-1)*(1<<__builtin_popcount(next));
    const long double upper_cost=multisets(nb,b)*(1<<b)*(b+2);
    const bool lower=lower_cost<=upper_cost;
    Transfer t{lower?A:B,lower?na:nb,lower?a:b,lower?b:a,next,full,lower,
               std::vector<uint32_t>(full+1)};
    const Mask *queried=lower?B:A;
    for(int i=0;i<(lower?nb:na);++i){
        if(queried[i]>full)return 1;
        ++t.table[queried[i]];
    }
    for(int i=0;i<t.choice_count;++i)if(t.choices[i]>full)return 1;
    for(unsigned bit=1;bit<=full;bit<<=1)
        for(unsigned start=0;start<=full;start+=2*bit)
            for(unsigned i=start;i<start+bit;++i) {
                if(lower)t.table[i]+=t.table[i+bit];
                else t.table[i+bit]+=t.table[i];
            }
    t.subsets[0][0]=lower?0:full;
    t.choose(0,0,0,1);
    if(t.total<0)return 2;
    std::string text;
    do{text+=char('0'+t.total%10);t.total/=10;}while(t.total);
    std::reverse(text.begin(),text.end());
    std::memcpy(result,text.c_str(),text.size()+1);
    return 0;
}
