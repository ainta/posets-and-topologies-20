#pragma once
#include <algorithm>
#include <map>
#include <stdexcept>
#include <tuple>
namespace t20_fast_detail {
inline void check_bound(int m,int h,int den){
    static thread_local std::map<std::tuple<int,int,int>,bool> checked;
    auto key=std::make_tuple(m,h,den); if(checked.count(key))return;
    if(m<0||m>11||h<1||m+h>17||den<1||den>60)throw std::runtime_error("unsupported exact-count dimensions");
    // For fixed color-prefix lengths r[0..2] with max r=h, each parent
    // vertex has chain predecessor/successor cuts 0<=a<=b<=h and a
    // nonempty color set c. Membership requires a<=r; nonmembership
    // requires r<=b. Ignore all Q relations for a rigorous upper bound.
    unsigned best=0;
    for(int x=0;x<=h;x++)for(int y=0;y<=h;y++)for(int z=0;z<=h;z++){
      if(std::max({x,y,z})!=h)continue;
      int r[]={x,y,z};unsigned n=0;
      for(int a=0;a<=h;a++)for(int b=a;b<=h;b++)for(int c=1;c<8;c++){
        bool ok=true;for(int i=0;i<3;i++)ok&=(c>>i&1)?a<=r[i]:r[i]<=b;n+=ok;
      }
      best=std::max(best,n);
    }
    Count bound=Count(h+1)*(h+1)*(h+1);auto mul=[&](unsigned v){if(v&&bound>~Count(0)/v)throw std::runtime_error("final exact answer may exceed 128 bits");bound*=v;};
    for(int i=0;i<m;i++)mul(best);
    for(int i=0;i<h;i++)mul(den);
    checked.emplace(key,true);
}

} // namespace t20_fast_detail
