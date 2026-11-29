#pragma once
#ifdef T20_USE_UPSTREAM_MODEL
#include "model.hpp"
#else
#include "standalone_model.hpp"
#endif
#include "fast_bound.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>
#include <memory>
// Color-summed chain evaluation. All arithmetic is unsigned modulo 2^128;
// the inherited conservative bound certifies recovery of the exact result.
struct FastStream {
 const Parent&p;
 int h,limit,den=1,size,cube=1;
 template<class T>struct RowT {T x=0,y=0,z=0;};using Row=RowT<Count>;using Narrow=RowT<uint64_t>;
 struct Node {Mask D,J,R,F; int left,height;};
 struct Gap {
  vector<Node> nodes;
  vector<pair<uint16_t,uint16_t>> outer,inner;
  vector<uint16_t> lookup;
  vector<Mask> terminal_D;vector<pair<uint16_t,uint16_t>> terminal_edges;vector<uint16_t> terminal_lookup;
 };
 struct Reduced {
  vector<uint16_t> nodes,lookup,gather;
  vector<pair<uint16_t,uint16_t>> outer,inner;
 };
 vector<unique_ptr<Reduced>> reduced;
 vector<Gap> gaps;
 vector<uint16_t> interval;
 vector<uint32_t> ternary;
 vector<Mask> twins;
 Mask maxima;
 FastStream(const Parent&q,int length,int width):p(q),h(length),limit(width),size(q.full+1),
  gaps(size),interval(size),ternary(size){
  if(h<1||h>17||limit<1||limit>6)throw invalid_argument("invalid chain dimensions");
  for(int i=2;i<=limit;++i)den=lcm(den,i);
  t20_fast_detail::check_bound(p.m,h,den);
  // Every [D,J] interval is the ideal lattice of the induced Q[J\D].
  // For a topologically ordered parent, the highest set bit is maximal.
  interval[0]=1;
  for(Mask s=1;s<Mask(size);++s){int v=31-__builtin_clz(s);Mask b=1u<<v;
   interval[s]=interval[s^b]+interval[s&~(p.pred[v]|b)];
  }
  vector<int> power(p.m);for(int i=0;i<p.m;++i){power[i]=cube;cube*=3;}
  for(Mask s=1;s<Mask(size);++s){Mask b=s&-s;ternary[s]=ternary[s^b]+power[__builtin_ctz(b)];}
  vector<Mask> succ(p.m);maxima=p.full;
  for(int i=0;i<p.m;++i)for(Mask x=p.pred[i];x;x&=x-1){succ[__builtin_ctz(x)]|=1u<<i;maxima&=~x;}
  Mask used=0;
  for(int i=0;i<p.m;++i)if(!(used>>i&1)){
   Mask g=0;for(int j=i;j<p.m;++j)if(p.pred[i]==p.pred[j]&&succ[i]==succ[j])g|=1u<<j;
   used|=g;if(pc(g)>1)twins.push_back(g);
  }
  reduced.resize(cube);
  auto pl=places(p);
  for(Mask E:p.ideals){auto&gap=gaps[E];gap.lookup.assign(size,UINT16_MAX);
   for(auto[D,J]:pl){if((D&~E)||(E&~J))continue;Mask R=p.available[E]&J,F=E|R;
    gap.lookup[D|(J&~E)]=gap.nodes.size();
    gap.nodes.push_back({D,J,R,F,pc(p.full^F),p.remaining_height[F]});
   }
   gap.terminal_lookup.assign(size,UINT16_MAX);
   for(Mask D:p.ideals)if(!(D&~E)){gap.terminal_lookup[D]=gap.terminal_D.size();gap.terminal_D.push_back(D);}
   for(int bit=0;bit<p.m;++bit)if(E>>bit&1)for(int i=0;i<int(gap.terminal_D.size());++i){
    Mask D=gap.terminal_D[i];if((D>>bit&1)&&gap.terminal_lookup[D^(1u<<bit)]!=UINT16_MAX)
     gap.terminal_edges.emplace_back(gap.terminal_lookup[D^(1u<<bit)],i);
   }
   for(int side=0;side<2;++side)for(int bit=0;bit<p.m;++bit){
    Mask b=1u<<bit;if(bool(E&b)!=bool(side))continue;
    for(int i=0;i<int(gap.nodes.size());++i){const auto&n=gap.nodes[i];Mask key=n.D|(n.J&~E);
     if((key&b)&&gap.lookup[key^b]!=UINT16_MAX)(side?gap.inner:gap.outer).emplace_back(gap.lookup[key^b],i);
    }
   }
  }
 }
 // R consists of maximal vertices of E. All reachable old D avoid R,
 // so the D-zeta output at D is obtained from the smaller cell D\R.
 const Reduced& getplan(Mask E,Mask R){
  auto&ptr=reduced[ternary[E]+ternary[R]];if(ptr)return *ptr;
  ptr=make_unique<Reduced>();auto&rp=*ptr;const auto&gap=gaps[E];
  rp.lookup.assign(gap.nodes.size(),UINT16_MAX);
  for(int i=0;i<int(gap.nodes.size());++i)if(!(gap.nodes[i].D&R)&&pc(gap.nodes[i].R)<limit){
   rp.lookup[i]=rp.nodes.size();rp.nodes.push_back(i);
  }
  for(auto[lo,hi]:gap.outer)if(rp.lookup[hi]!=UINT16_MAX)rp.outer.emplace_back(rp.lookup[lo],rp.lookup[hi]);
  for(auto[lo,hi]:gap.inner)if(rp.lookup[hi]!=UINT16_MAX)rp.inner.emplace_back(rp.lookup[lo],rp.lookup[hi]);
  for(const auto&n:gap.nodes){if(pc(n.R)>=limit){rp.gather.push_back(0);continue;}auto idx=gap.lookup[(n.D&~R)|(n.J&~E)];assert(idx!=UINT16_MAX);assert(rp.lookup[idx]!=UINT16_MAX);rp.gather.push_back(rp.lookup[idx]);}
  return rp;
 }
 struct Prepared {
  uint16_t w=0,idx=UINT16_MAX;uint32_t group=0;
  Mask D=0,E=0,R=0; uint8_t left=0,height=0;
 };
 struct Group {Mask E,R; vector<Row> vals;};
 struct Layer {vector<Group> groups;vector<int> index;vector<uint32_t> touched;
  explicit Layer(int n):index(n,-1){}
  void clear(){for(uint32_t key:touched)index[key]=-1;touched.clear();groups.clear();}
 };
 Count term(Mask missing,bool sym=true){
  vector<Mask> symmetric;
  if(sym)for(Mask g:twins){if(pc(g&missing)>1)symmetric.push_back(g&missing);if(pc(g&~missing)>1)symmetric.push_back(g&~missing);}
  Mask cap=p.full^missing;
  vector<vector<Prepared>> cache(size);
  auto prepare=[&](Mask E)->const vector<Prepared>& {
   auto&out=cache[E];if(!out.empty())return out;
   for(const auto&n:gaps[E].nodes){
    Prepared a;a.D=n.D;a.left=n.left;a.height=n.height;
    if(n.D&missing){out.push_back(a);continue;}
    a.w=interval[(n.J&cap)^n.D];
    if(pc(n.R)>=limit){out.push_back(a);continue;}
    Mask D=n.D,J=n.J,F=n.F,R=n.R;
    for(Mask g:symmetric){int nd=pc(D&g),ne=pc((F&~R&~D)&g),nr=pc(R&g),nj=pc((J&~F)&g);
     D&=~g;J&=~g;F&=~g;R&=~g;Mask x=g;
     for(int t=0;t<nd;++t,x&=x-1){Mask b=x&-x;D|=b;F|=b;J|=b;}
     for(int t=0;t<ne;++t,x&=x-1){Mask b=x&-x;F|=b;J|=b;}
     for(int t=0;t<nr;++t,x&=x-1){Mask b=x&-x;R|=b;F|=b;J|=b;}
     for(int t=0;t<nj;++t,x&=x-1)J|=x&-x;
    }
    a.E=F;a.R=R;a.group=ternary[F]+ternary[R];
    a.idx=gaps[F].lookup[D|(J&~F)];assert(a.idx!=UINT16_MAX);
    out.push_back(a);
   }return out;
  };
  Layer old(cube),next(cube);
  old.index[0]=0;old.touched.push_back(0);const auto&rootplan=getplan(0,0);old.groups.push_back({0,0,vector<Row>(rootplan.nodes.size())});
  old.groups[0].vals[rootplan.lookup[gaps[0].lookup[0]]].z=1;
  Count total=0;array<uint32_t,12> factors{};for(int k=0;k<limit;++k)factors[k]=den/(1+k);
  vector<vector<int>> byE(size);
  vector<Mask> activeE;
  vector<Row> acc;vector<Narrow> narrow;
  for(int step=1;step<h;++step){
   next.clear(); activeE.clear();
   for(int i=0;i<int(old.groups.size());++i){Mask E=old.groups[i].E;if(byE[E].empty())activeE.push_back(E);byE[E].push_back(i);}
   for(Mask E:activeE){const auto&gap=gaps[E];const auto&pr=prepare(E);acc.assign(gap.nodes.size(),{});
    for(int srcid:byE[E]){auto&src=old.groups[srcid];auto&v=src.vals;const auto&rp=getplan(E,src.R);
     auto transfer=[&](auto&values){
     for(auto[lo,hi]:rp.outer){if(!pr[rp.nodes[hi]].w)continue;values[hi].x+=values[lo].x;values[hi].y+=values[lo].y;values[hi].z+=values[lo].z;}
     for(size_t i=0;i<values.size();++i){uint64_t w=pr[rp.nodes[i]].w;if(!w)continue;
      values[i].x+=values[i].y*(2*w)+values[i].z*(3*w*w);values[i].y+=values[i].z*(3*w);
     }
     for(auto[lo,hi]:rp.inner){if(!pr[rp.nodes[hi]].w)continue;values[hi].x+=values[lo].x;values[hi].y+=values[lo].y;values[hi].z+=values[lo].z;}
     for(size_t i=0;i<pr.size();++i){const auto&a=pr[i];const auto&r=values[rp.gather[i]];
      if(a.idx==UINT16_MAX||a.left>(h-step)*(limit-1)||a.height>h-step)continue;
      uint64_t factor=step==1?1:factors[pc(a.D&src.R)];
      acc[i].x+=Count(r.x)*factor;acc[i].y+=Count(r.y)*factor;acc[i].z+=Count(r.z)*factor;
     }
     };
     // Certify that every intermediate subset sum fits uint64_t before
     // selecting the narrow arithmetic path. Otherwise use uint128_t.
     Count sx=0,sy=0,sz=0;bool fits=true;
     for(const auto&r:v){if((r.x>>64)|(r.y>>64)|(r.z>>64)){fits=false;break;}sx+=r.x;sy+=r.y;sz+=r.z;}
     if(fits&&!(sx|sy|sz))continue;
     const uint64_t K=p.ideals.size(),max64=UINT64_MAX;
     if(fits)fits=(sx+2*K*sy+3*K*K*sz<=max64)&&(sy+3*K*sz<=max64)&&(sz<=max64);
     if(fits){narrow.resize(v.size());for(size_t i=0;i<v.size();++i)narrow[i]={uint64_t(v[i].x),uint64_t(v[i].y),uint64_t(v[i].z)};transfer(narrow);}
     else transfer(v);

    }
    byE[E].clear();
    for(size_t i=0;i<acc.size();++i){const auto&a=pr[i];auto&r=acc[i];
     if(!(r.x|r.y|r.z))continue;
     const auto&dp=getplan(a.E,a.R);auto dst=dp.lookup[a.idx];if(dst==UINT16_MAX)continue;
     int&idx=next.index[a.group];if(idx<0){idx=next.groups.size();next.touched.push_back(a.group);next.groups.push_back({a.E,a.R,vector<Row>(dp.nodes.size())});}
     auto&dest=next.groups[idx].vals[dst];dest.x+=r.x;dest.y+=r.y;dest.z+=r.z;
    }
   }
   swap(old,next);
  }
  // Contract the final step: F=Q forces J_new=Q. Transpose the
  // D-zeta once on 64-bit coefficients, then dot with the old 128-bit states.
  struct Coeff{uint64_t x=0,y=0,z=0;};vector<Coeff> coeff;
  for(const auto&src:old.groups){Mask E=src.E,U=p.full^E;
   if(pc(U)>=limit||p.remaining_height[E]>1)continue;
   const auto&gap=gaps[E];coeff.assign(gap.terminal_D.size(),{});
   for(size_t i=0;i<coeff.size();++i){Mask D=gap.terminal_D[i];if(D&missing)continue;
    uint64_t w=interval[cap^D],f=h==1?1:factors[pc(D&src.R)];
    coeff[i]={f*w,f*w*w,f*w*w*w};
   }
   for(auto it=gap.terminal_edges.rbegin();it!=gap.terminal_edges.rend();++it){
    auto[lo,hi]=*it;coeff[lo].x+=coeff[hi].x;coeff[lo].y+=coeff[hi].y;coeff[lo].z+=coeff[hi].z;
   }
   Count subtotal=0;const auto&rp=getplan(E,src.R);
   for(size_t i=0;i<src.vals.size();++i){const auto&r=src.vals[i];if(!(r.x|r.y|r.z))continue;
    Mask D=gap.nodes[rp.nodes[i]].D;if(D&missing)continue;
    uint64_t w=interval[cap^D];const auto&c=coeff[gap.terminal_lookup[D]];
    subtotal+=r.x*c.x+r.y*(2*w*c.x+c.y)+r.z*(3*w*w*c.x+3*w*c.y+c.z);
   }
   total+=subtotal*factors[pc(U)];
  }
  return total;
 }
 Count evaluate(bool sym=true){
  if(p.remaining_height[0]>h)return 0;
  vector<pair<Mask,int>> masks{{0,1}};Mask rest=maxima;
  if(sym)for(Mask g:twins)if((g&maxima)==g){rest&=~g;int t=pc(g);auto base=masks;masks.clear();Mask sub=0,x=g;
   for(int k=0;k<=t;++k){int c=1;for(int j=1;j<=k;++j)c=c*(t+1-j)/j;
    for(auto[s,w]:base)masks.emplace_back(s|sub,w*c);
    if(x){sub|=x&-x;x&=x-1;}
   }
  }
  Count result=0;
  for(Mask s=rest;;s=(s-1)&rest){for(auto[z,w]:masks){Mask missing=s|z;Count v=term(missing,sym)*w;result+=pc(missing)%2?-v:v;}if(!s)break;}
  return result;
 }
};
