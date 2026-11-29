#pragma once
#include "summed_chain.hpp"
// Sum all colorings with a two-pass zeta transform on each gap lattice.
// The outer zeta sums J_old <= J; a 3-state polynomial counts colors ending
// at this boundary; the inner zeta then sums D_old <= D.
struct SummedStream {
    const Parent &p;
    int h,limit,den=1,size;
    vector<Place> pl;
    vector<int> pos_index;
    vector<uint16_t> W;
    struct Gap {vector<int> pos; vector<pair<int,int>> outer,inner;};
    vector<Gap> gaps;
    vector<Mask> twins;
    Mask maxima;
    SummedStream(const Parent &q,int length,int width):p(q),h(length),limit(width),size(q.full+1),pl(places(q)),pos_index(size_t(size)*size,-1),W(size_t(size)*size),gaps(size){
      for(int i=2;i<=limit;i++)den=lcm(den,i);
      for(int i=0;i<(int)pl.size();i++)pos_index[size_t(pl[i].D)*size+pl[i].J]=i;
      for(auto D:p.ideals){auto *f=&W[size_t(D)*size];for(auto I:p.ideals)if(!(D&~I))f[I]=1;for(int b=1;b<size;b*=2)for(int t=0;t<size;t+=2*b)for(int j=t;j<t+b;j++)f[j+b]+=f[j];}
      vector<Mask> succ(p.m); maxima=p.full;
      for(int i=0;i<p.m;i++)for(Mask x=p.pred[i];x;x&=x-1){succ[__builtin_ctz(x)]|=1u<<i;maxima&=~x;}
      Mask used=0;
      for(int i=0;i<p.m;i++)if(!(used>>i&1)){
        Mask g=0;for(int j=i;j<p.m;j++)if(p.pred[i]==p.pred[j]&&succ[i]==succ[j])g|=1u<<j;
        used|=g;if(pc(g)>1)twins.push_back(g);
      }
      for(auto E:p.ideals){auto &gap=gaps[E];vector<int> lookup(size,-1);
        for(int i=0;i<(int)pl.size();i++){auto [D,J]=pl[i];if((D&~E)||(E&~J))continue;lookup[D|(J&~E)]=gap.pos.size();gap.pos.push_back(i);}
        for(int side=0;side<2;side++)for(int bit=0;bit<p.m;bit++){
          Mask b=1u<<bit;if(bool(E&b)!=bool(side))continue;
          for(int i=0;i<(int)gap.pos.size();i++){auto [D,J]=pl[gap.pos[i]];Mask key=D|(J&~E);if((key&b)&&lookup[key^b]>=0)(side?gap.inner:gap.outer).emplace_back(lookup[key^b],i);}
        }
      }
    }
    using Sparse=unordered_map<int,TripleRow>;
    using Groups=unordered_map<Mask,Sparse>;
    Count term(Mask missing, bool sym=true){
      if(p.remaining_height[0]>h)return 0;
      vector<Mask> symmetric;
      if(sym)for(auto g:twins){if(pc(g&missing)>1)symmetric.push_back(g&missing);if(pc(g&~missing)>1)symmetric.push_back(g&~missing);}
      const Mask cap=p.full^missing;
      Groups old,nxt;old[0][0][3]=1;vector<TripleRow> vals;
      for(int step=1;step<=h;step++){
        nxt.clear();
        for(auto &[group,src]:old){
          Mask E=group>>p.m,R0=group&p.full;const auto &gap=gaps[E];
          vals.assign(gap.pos.size(),{});
          for(int i=0;i<(int)gap.pos.size();i++){auto it=src.find(gap.pos[i]);if(it!=src.end())vals[i]=it->second;}
          for(auto [lo,hi]:gap.outer)for(int k=1;k<=3;k++)vals[hi][k]+=vals[lo][k];
          for(int i=0;i<(int)gap.pos.size();i++){
            auto [D,J]=pl[gap.pos[i]];Count w=W[size_t(D)*size+(J&cap)];auto &v=vals[i];
            v[1]+=2*w*v[2]+3*w*w*v[3];v[2]+=3*w*v[3];
          }
          for(auto [lo,hi]:gap.inner)for(int k=1;k<=3;k++)vals[hi][k]+=vals[lo][k];
          for(int i=0;i<(int)gap.pos.size();i++){
            auto v=vals[i];if(!(v[1]|v[2]|v[3]))continue;
            auto [D,J]=pl[gap.pos[i]];if(D&missing)continue;
            Mask R=p.available[E]&J,F=E|R;
            if(pc(R)>=limit||pc(p.full^F)>(h-step)*(limit-1)||p.remaining_height[F]>h-step)continue;
            int factor=step==1?1:den/(1+pc(D&R0));
            for(Mask g:symmetric){
              int nd=pc(D&g),ne=pc((F&~R&~D)&g),nr=pc(R&g),nj=pc((J&~F)&g);
              D&=~g;J&=~g;F&=~g;R&=~g;Mask x=g;
              for(int t=0;t<nd;t++,x&=x-1){Mask b=x&-x;D|=b;F|=b;J|=b;}
              for(int t=0;t<ne;t++,x&=x-1){Mask b=x&-x;F|=b;J|=b;}
              for(int t=0;t<nr;t++,x&=x-1){Mask b=x&-x;R|=b;F|=b;J|=b;}
              for(int t=0;t<nj;t++,x&=x-1)J|=x&-x;
            }
            int dst=pos_index[size_t(D)*size+J];assert(dst>=0);auto &r=nxt[(F<<p.m)|R][dst];
            for(int k=1;k<=3;k++)r[k]+=v[k]*factor;
          }
        }
        old.swap(nxt);
      }
      Count total=0;for(auto &[group,src]:old){if((group>>p.m)!=p.full)continue;int factor=den/(1+pc(group&p.full));for(auto &[i,v]:src){Count w=W[size_t(pl[i].D)*size+cap];total+=factor*(v[1]*w+v[2]*w*w+v[3]*w*w*w);}}
      return total;
    }
    Count evaluate(bool sym=true){
      check_sum_bound(p.m,h,den);
      // Canonicalize missing sets by permutations of maximal structural twins.
      vector<pair<Mask,int>> masks{{0,1}};Mask rest=maxima;
      if(sym)for(auto g:twins)if((g&maxima)==g){
        rest&=~g;int t=pc(g);auto base=masks;masks.clear();Mask sub=0,x=g;
        for(int k=0;k<=t;k++){int c=1;for(int j=1;j<=k;j++)c=c*(t+1-j)/j;for(auto [s,w]:base)masks.emplace_back(s|sub,w*c);if(x){sub|=x&-x;x&=x-1;}}
      }
      Count result=0;
      for(Mask s=rest;;s=(s-1)&rest){for(auto [z,w]:masks){Mask missing=s|z;Count v=term(missing,sym)*w;result+=pc(missing)%2?-v:v;}if(!s)break;}
      return result;
    }
};
