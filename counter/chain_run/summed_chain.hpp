#pragma once
#include "chain.hpp"
// Sum over triples of covering ideals directly, without visiting their color orbits.
// Arithmetic is modulo 2^128, as all Count operations are unsigned.
// The check below bounds the final, nonnegative weighted answer strictly
// below 2^128. Therefore cancellation of large IE terms is harmless.
using TripleRow = array<Count,4>;
inline void check_sum_bound(int m,int h,int den){
    static map<tuple<int,int,int>,bool> checked;
    auto key=make_tuple(m,h,den); if(checked.count(key))return;
    if(m<0||m>11||h<1||m+h>17||den<1||den>60)throw runtime_error("unsupported exact-count dimensions");
    // For fixed color-prefix lengths r[0..2] with max r=h, each parent
    // vertex has chain predecessor/successor cuts 0<=a<=b<=h and a
    // nonempty color set c. Membership requires a<=r; nonmembership
    // requires r<=b. Ignore all Q relations for a rigorous upper bound.
    unsigned best=0;
    for(int x=0;x<=h;x++)for(int y=0;y<=h;y++)for(int z=0;z<=h;z++){
      if(max({x,y,z})!=h)continue;
      int r[]={x,y,z};unsigned n=0;
      for(int a=0;a<=h;a++)for(int b=a;b<=h;b++)for(int c=1;c<8;c++){
        bool ok=true;for(int i=0;i<3;i++)ok&=(c>>i&1)?a<=r[i]:r[i]<=b;n+=ok;
      }
      best=max(best,n);
    }
    Count bound=Count(h+1)*(h+1)*(h+1);auto mul=[&](unsigned v){if(v&&bound>~Count(0)/v)throw runtime_error("final exact answer may exceed 128 bits");bound*=v;};
    for(int i=0;i<m;i++)mul(best);for(int i=0;i<h;i++)mul(den);
    checked.emplace(key,true);
}
inline Count sum_chain(const ChainPlan &plan, uint64_t *visits=nullptr) {
    if(plan.budget_exceeded) throw runtime_error("plan exceeded budget");
    if(plan.stages.empty()) return 0;
    const Parent &p=plan.p;
    check_sum_bound(p.m,plan.h,plan.denominator);
    const int size=p.full+1;
    // W[D,J] counts ideals I in [D,J]. Only construct rows for ideals D.
    vector<uint16_t> W(size_t(size)*size);
    for(auto D:p.ideals){
        auto *f=&W[size_t(D)*size];
        for(auto I:p.ideals) if(!(D&~I)) f[I]=1;
        for(int b=1;b<size;b*=2)
            for(int t=0;t<size;t+=2*b)
                for(int j=t;j<t+b;j++) f[j+b]+=f[j];
    }
    Mask maxima=p.full; for(Mask d:p.pred) maxima &= ~d;
    Count pos=0,neg=0;
    struct Group {int source; Mask J; vector<Arc> arcs;};
    vector<vector<Group>> groups(plan.stages.size());
    for(size_t d=0;d<plan.stages.size();d++){
      auto &stage=plan.stages[d]; unordered_map<uint64_t,int> idx;
      for(auto arc:stage.arcs){
        Mask J=plan.pl[stage.nodes[arc.to].pos].J;
        auto [it,fresh]=idx.emplace((uint64_t(arc.from)<<p.m)|J,groups[d].size());
        if(fresh)groups[d].push_back({arc.from,J,{}});
        groups[d][it->second].arcs.push_back(arc);
      }
    }

    vector<TripleRow> a,b;
    for(Mask missing=maxima;; missing=(missing-1)&maxima){
        a.assign(1,{}); a[0][3]=1;
        vector<State> root{{0,0,0}};
        const vector<State>*prev=&root;
        const Mask cap=p.full^missing;
        for(size_t d=0;d<plan.stages.size();d++){
            const auto &stage=plan.stages[d];
            b.assign(stage.nodes.size(),{});
            for(const auto &g:groups[d]){
                bool any=false;
                for(auto arc:g.arcs)if(!(plan.pl[stage.nodes[arc.to].pos].D&missing)){any=true;break;}
                if(!any)continue;
                const Mask J=g.J&cap;
                TripleRow v{};
                for(int i=stage.offsets[g.source];i<stage.offsets[g.source+1];i++){
                    int id=stage.sources[i];const auto &s=a[id];
                    if(!(s[1]|s[2]|s[3]))continue;
                    Mask D=plan.pl[(*prev)[id].pos].D;
                    Count w=W[size_t(D)*size+J];
                    v[3]+=s[3];
                    v[2]+=s[2]+3*w*s[3];
                    v[1]+=s[1]+2*w*s[2]+3*w*w*s[3];
                    if(visits)++*visits;
                }
                for(auto arc:g.arcs)if(!(plan.pl[stage.nodes[arc.to].pos].D&missing))for(int k=1;k<=3;k++)b[arc.to][k]+=v[k]*arc.factor;
            }
            a.swap(b);prev=&stage.nodes;
        }
        Count total=0;
        for(size_t i=0;i<a.size();i++){
            auto st=prev->at(i);
            if(st.E!=p.full)continue;
            Count w=W[size_t(plan.pl[st.pos].D)*size+cap];
            total+=(a[i][1]*w+a[i][2]*w*w+a[i][3]*w*w*w)*(plan.denominator/(1+pc(st.R)));
        }
        (pc(missing)%2?neg:pos)+=total;
        if(!missing)break;
    }
    return pos-neg;
}
